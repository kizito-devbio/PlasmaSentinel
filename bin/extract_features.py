#!/usr/bin/env python3

"""Extract competitive long-read diagnostic evidence without truth labels."""

import argparse
import csv
import gzip
import json
from collections import defaultdict, Counter
from pathlib import Path
from statistics import mean, median


def species_code(reference):
    code = reference.split("|", 1)[0]
    return code.removesuffix("_DET").removesuffix("_SIM")


def parse_paf(path):
    groups = defaultdict(list)

    with gzip.open(path, "rt") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")

            if len(fields) < 12:
                raise ValueError(f"Invalid PAF record {number}: {path}")

            tags = {}

            for field in fields[12:]:
                parts = field.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]

            if "AS" not in tags or "tp" not in tags:
                raise ValueError(f"Missing AS or tp tag at record {number}")

            qlen = int(fields[1])
            qstart = int(fields[2])
            qend = int(fields[3])
            tlen = int(fields[6])
            tstart = int(fields[7])
            tend = int(fields[8])
            matches = int(fields[9])
            block = int(fields[10])

            if not (
                0 <= qstart < qend <= qlen
                and 0 <= tstart < tend <= tlen
                and 0 <= matches <= block
                and block > 0
            ):
                raise ValueError(f"Invalid coordinates at record {number}")

            record = {
                "read_id": fields[0],
                "query_length": qlen,
                "aligned_query_bases": qend - qstart,
                "reference": fields[5],
                "species": species_code(fields[5]),
                "reference_length": tlen,
                "target_start": tstart,
                "target_end": tend,
                "identity": matches / block,
                "query_coverage": (qend - qstart) / qlen,
                "mapq": int(fields[11]),
                "alignment_score": int(tags["AS"]),
                "alignment_type": tags["tp"],
            }

            groups[record["read_id"]].append(record)

    return groups


def rank_alignment(record):
    return (
        record["alignment_score"],
        record["mapq"],
        record["aligned_query_bases"],
        record["identity"],
        record["reference"],
        record["target_start"],
    )


def union_length(intervals):
    if not intervals:
        return 0

    ordered = sorted(intervals)
    start, end = ordered[0]
    total = 0

    for left, right in ordered[1:]:
        if left <= end:
            end = max(end, right)
        else:
            total += end - start
            start, end = left, right

    return total + end - start


def load_reference_lengths(path):
    lengths = defaultdict(int)
    records = {}

    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["usage"] not in {"detection", "both"}:
                continue

            sequence = row["sequence_id"]
            length = int(row["length_bp"])

            if sequence in records:
                raise ValueError(f"Duplicate reference: {sequence}")

            records[sequence] = length
            lengths[species_code(sequence)] += length

    return lengths, records


def write_tsv(path, rows, columns):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def extract(args):
    config = json.loads(Path(args.config).read_text())
    thresholds = config["evidence_filter"]
    targets = config["diagnostic_targets"]

    genome_lengths, reference_lengths = load_reference_lengths(
        args.references
    )

    for target in targets:
        if genome_lengths[target] <= 0:
            raise ValueError(f"No detection reference for {target}")

    groups = parse_paf(args.paf)

    raw = Counter()
    accepted = defaultdict(list)
    assignments = Counter()
    read_rows = []
    rejected = Counter()

    for read_id, records in sorted(groups.items()):

        for record in records:
            reference = record["reference"]

            if reference not in reference_lengths:
                raise ValueError(f"Unknown reference: {reference}")

            if record["reference_length"] != reference_lengths[reference]:
                raise ValueError(f"Reference length mismatch: {reference}")

        primary = [
            record for record in records
            if record["alignment_type"] == "P"
        ]

        if not primary:
            rejected["no_primary_alignment"] += 1
            continue

        best = max(primary, key=rank_alignment)
        species = best["species"]

        assignments[species] += 1

        if species not in targets:
            continue

        raw[species] += 1

        competitors = [
            record["alignment_score"]
            for record in records
            if record["species"] != species
        ]

        competing_score = max(competitors, default=0)

        margin = (
            best["alignment_score"] - competing_score
        ) / max(best["alignment_score"], 1)

        reasons = []

        if best["mapq"] < thresholds["minimum_mapping_quality"]:
            reasons.append("low_mapq")

        if best["identity"] < thresholds["minimum_alignment_identity"]:
            reasons.append("low_identity")

        if best["query_coverage"] < thresholds["minimum_query_coverage"]:
            reasons.append("low_query_coverage")

        if (
            best["aligned_query_bases"]
            < thresholds["minimum_aligned_query_bases"]
        ):
            reasons.append("short_alignment")

        if margin < thresholds["minimum_relative_species_score_margin"]:
            reasons.append("ambiguous_species")

        passed = not reasons

        if passed:
            accepted[species].append(best)
        else:
            rejected.update(reasons)

        read_rows.append({
            "dataset": args.dataset,
            "sample_id": args.sample,
            "read_id": read_id,
            "species": species,
            "reference": best["reference"],
            "query_length": best["query_length"],
            "aligned_query_bases": best["aligned_query_bases"],
            "identity": best["identity"],
            "query_coverage": best["query_coverage"],
            "mapq": best["mapq"],
            "alignment_score": best["alignment_score"],
            "competing_species_score": competing_score,
            "species_score_margin": margin,
            "target_start": best["target_start"],
            "target_end": best["target_end"],
            "passed_filter": int(passed),
            "rejection_reasons": ";".join(reasons),
        })

    sample_rows = []

    for target in targets:
        records = accepted[target]

        windows = {
            (
                record["reference"],
                record["target_start"]
                // thresholds["genomic_window_size_bp"],
            )
            for record in records
        }

        intervals = defaultdict(list)

        for record in records:
            intervals[record["reference"]].append(
                (record["target_start"], record["target_end"])
            )

        covered = sum(
            union_length(values)
            for values in intervals.values()
        )

        sample_rows.append({
            "dataset": args.dataset,
            "sample_id": args.sample,
            "species": target,
            "raw_primary_reads": raw[target],
            "qualified_reads": len(records),
            "distinct_genomic_windows": len(windows),
            "covered_reference_bases": covered,
            "reference_genome_bases": genome_lengths[target],
            "genome_breadth": covered / genome_lengths[target],
            "mean_identity": (
                mean(r["identity"] for r in records)
                if records else ""
            ),
            "median_mapq": (
                median(r["mapq"] for r in records)
                if records else ""
            ),
            "mean_query_coverage": (
                mean(r["query_coverage"] for r in records)
                if records else ""
            ),
        })

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    prefix = f"{args.dataset}_{args.sample}"

    read_columns = [
        "dataset", "sample_id", "read_id", "species",
        "reference", "query_length", "aligned_query_bases",
        "identity", "query_coverage", "mapq", "alignment_score",
        "competing_species_score", "species_score_margin",
        "target_start", "target_end", "passed_filter",
        "rejection_reasons",
    ]

    write_tsv(
        outdir / f"{prefix}.read_evidence.tsv",
        read_rows,
        read_columns,
    )

    write_tsv(
        outdir / f"{prefix}.features.tsv",
        sample_rows,
        list(sample_rows[0]),
    )

    audit = {
        "dataset": args.dataset,
        "sample_id": args.sample,
        "alignment_records": sum(map(len, groups.values())),
        "unique_aligned_reads": len(groups),
        "primary_species_assignments": dict(assignments),
        "target_primary_reads": sum(raw.values()),
        "qualified_target_reads": sum(map(len, accepted.values())),
        "rejection_reason_counts": dict(rejected),
    }

    (outdir / f"{prefix}.audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )

    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--references", required=True)
    parser.add_argument("--outdir", required=True)

    extract(parser.parse_args())
