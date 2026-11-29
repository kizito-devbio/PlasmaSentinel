#!/usr/bin/env python3

"""Post-evaluation provenance and paired sequencing-error analysis."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
from collections import Counter, defaultdict
from math import exp


def sha256(path):
    digest = hashlib.sha256()

    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()


def read_tsv(path):

    opener = gzip.open if str(path).endswith(".gz") else open

    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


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


def evidence_state(record, organism):

    if record is None:
        return "no_target_primary_assignment"

    if record["species"] != organism:
        return "different_target_assignment"

    if int(record["passed_filter"]) == 1:
        return "qualified_correct_species"

    return "rejected_correct_species"


def run(args):

    audit_dir = Path(args.simulation_audit)
    feature_dir = Path(args.features)
    outdir = Path(args.outdir)

    outdir.mkdir(parents=True, exist_ok=True)

    config = json.loads(Path(args.config).read_text())

    targets = set(config["diagnostic_targets"])

    parameters = json.loads(
        Path(args.simulation_config).read_text()
    )

    provenance_path = audit_dir / "read_provenance.tsv.gz"

    provenance_rows = read_tsv(provenance_path)

    provenance = {
        (r["sample_id"], r["read_id"]): r
        for r in provenance_rows
    }

    assert len(provenance) == len(provenance_rows)

    sample_summary = read_tsv(
        audit_dir / "sample_summary.tsv"
    )

    composition = read_tsv(
        audit_dir / "realised_composition.tsv"
    )

    samples = {r["sample_id"] for r in sample_summary}

    assert samples, "Empty sample summary"
    assert len(samples) == len(sample_summary)

    assert len(provenance) == sum(
        int(r["total_reads"]) for r in sample_summary
    )

    observed_composition = Counter(
        (r["sample_id"], r["organism_code"], r["origin"])
        for r in provenance_rows
    )

    for row in composition:

        key = (
            row["sample_id"],
            row["organism_code"],
            row["origin"],
        )

        assert observed_composition[key] == int(
            row["realised_reads"]
        ), key

    assert sum(
        int(r["realised_reads"]) for r in composition
    ) == len(provenance)

    evidence = {}
    joined = []

    datasets = ["benchmark", "counterfactual"]

    for dataset in datasets:

        for sample in sorted(samples):

            path = feature_dir / (
                f"{dataset}_{sample}.read_evidence.tsv"
            )

            for row in read_tsv(path):

                assert row["dataset"] == dataset
                assert row["sample_id"] == sample

                key = (sample, row["read_id"])

                assert key in provenance, key

                source = provenance[key]

                evidence_key = (dataset, *key)

                assert evidence_key not in evidence

                expected_length = int(
                    source["noisy_length"]
                    if dataset == "benchmark"
                    else source["clean_length"]
                )

                assert int(row["query_length"]) == expected_length, (
                    dataset,
                    key,
                    "Provenance/read length mismatch",
                )

                evidence[evidence_key] = row

                joined.append({
                    **row,
                    "source_organism": source["organism_code"],
                    "source_origin": source["origin"],
                    "source_sequence": source["sequence_id"],
                    "source_species_correct": int(
                        row["species"] == source["organism_code"]
                    ),
                    "simulated_error_rate": (
                        (
                            int(source["substitutions"])
                            + int(source["insertions"])
                            + int(source["deletions"])
                        ) / int(source["clean_length"])
                        if dataset == "benchmark"
                        else 0.0
                    ),
                })

    assert joined

    write_tsv(
        outdir / "target_read_provenance.tsv",
        joined,
        list(joined[0]),
    )

    # Confirm that joined read evidence reproduces
    # the frozen sample-level feature counts.

    raw_counts = Counter()
    qualified_counts = Counter()

    for row in joined:

        key = (
            row["dataset"],
            row["sample_id"],
            row["species"],
        )

        raw_counts[key] += 1

        qualified_counts[key] += int(
            row["passed_filter"]
        )

    for row in read_tsv(feature_dir / "all_features.tsv"):

        key = (
            row["dataset"],
            row["sample_id"],
            row["species"],
        )

        assert raw_counts[key] == int(
            row["raw_primary_reads"]
        )

        assert qualified_counts[key] == int(
            row["qualified_reads"]
        )

    # Summarise the biological origins of all
    # primary diagnostic target assignments.

    origin_counts = Counter()

    for row in joined:

        key = (
            row["dataset"],
            row["sample_id"],
            row["species"],
            row["source_organism"],
            row["source_origin"],
            row["passed_filter"],
        )

        origin_counts[key] += 1

    origin_rows = []

    for key, count in sorted(origin_counts.items()):

        origin_rows.append(dict(zip(
            [
                "dataset",
                "sample_id",
                "assigned_species",
                "source_organism",
                "source_origin",
                "passed_filter",
                "read_count",
            ],
            [*key, count],
        )))

    write_tsv(
        outdir / "evidence_origin_summary.tsv",
        origin_rows,
        list(origin_rows[0]),
    )

    # Compare paired reads from diagnostic organisms.
    # Include infection-derived and reagent-derived reads,
    # even when neither condition produces target evidence.

    paired = []

    for key, source in sorted(provenance.items()):

        sample, read_id = key

        organism = source["organism_code"]

        if organism not in targets:
            continue

        noisy = evidence.get(("benchmark", *key))

        clean = evidence.get(("counterfactual", *key))

        noisy_state = evidence_state(noisy, organism)

        clean_state = evidence_state(clean, organism)

        noisy_pass = int(
            noisy_state == "qualified_correct_species"
        )

        clean_pass = int(
            clean_state == "qualified_correct_species"
        )

        if noisy_pass and clean_pass:
            transition = "qualified_both"

        elif noisy_pass and not clean_pass:
            transition = "gained_in_noisy"

        elif clean_pass and not noisy_pass:
            transition = "lost_in_noisy"

        else:
            transition = "qualified_neither"

        paired.append({
            "sample_id": sample,
            "read_id": read_id,
            "source_organism": organism,
            "source_origin": source["origin"],
            "clean_length": source["clean_length"],
            "noisy_length": source["noisy_length"],
            "substitutions": source["substitutions"],
            "insertions": source["insertions"],
            "deletions": source["deletions"],
            "clean_state": clean_state,
            "noisy_state": noisy_state,
            "clean_pass": clean_pass,
            "noisy_pass": noisy_pass,
            "transition": transition,
            "clean_rejection_reasons": (
                clean["rejection_reasons"] if clean else ""
            ),
            "noisy_rejection_reasons": (
                noisy["rejection_reasons"] if noisy else ""
            ),
        })

    assert paired

    write_tsv(
        outdir / "paired_read_transitions.tsv",
        paired,
        list(paired[0]),
    )

    groups = defaultdict(list)

    for row in paired:

        key = (
            row["sample_id"],
            row["source_organism"],
            row["source_origin"],
        )

        groups[key].append(row)

    transition_summary = []

    for key, records in sorted(groups.items()):

        counts = Counter(
            r["transition"] for r in records
        )

        total = len(records)

        clean_pass = sum(r["clean_pass"] for r in records)

        noisy_pass = sum(r["noisy_pass"] for r in records)

        assert sum(counts.values()) == total

        assert (
            noisy_pass - clean_pass
            == counts["gained_in_noisy"]
            - counts["lost_in_noisy"]
        )

        transition_summary.append({
            "sample_id": key[0],
            "organism": key[1],
            "origin": key[2],
            "generated_reads": total,
            "clean_qualified": clean_pass,
            "noisy_qualified": noisy_pass,
            "qualified_both": counts["qualified_both"],
            "gained_in_noisy": counts["gained_in_noisy"],
            "lost_in_noisy": counts["lost_in_noisy"],
            "qualified_neither": counts["qualified_neither"],
            "clean_retention": clean_pass / total,
            "noisy_retention": noisy_pass / total,
        })

    write_tsv(
        outdir / "paired_transition_summary.tsv",
        transition_summary,
        list(transition_summary[0]),
    )

    # Determine whether infection evidence was
    # absent before sequencing errors were introduced.

    infection_rows = []

    for sample in sample_summary:

        if sample["sample_type"] != "positive":
            continue

        sid = sample["sample_id"]
        target = sample["infection_target"]

        generated = int(sample["infection_reads"])

        recovered = int(
            sample["recovered_genome_equivalents"]
        )

        assert generated == observed_composition[
            (sid, target, "infection")
        ]

        records = groups.get(
            (sid, target, "infection"), []
        )

        assert len(records) == generated

        clean_pass = sum(
            r["clean_pass"] for r in records
        )

        noisy_pass = sum(
            r["noisy_pass"] for r in records
        )

        concentration = float(
            sample["infection_copies_per_ml"]
        )

        molecular_mean = (
            concentration
            * parameters["plasma_volume_ml"]
            * parameters["molecular_recovery_efficiency"]
        )

        fragment_mean = parameters[
            "sequenced_fragments_per_genome_equivalent"
        ]

        if recovered == 0:
            interpretation = "molecular_recovery_dropout"

        elif generated == 0:
            interpretation = "fragment_generation_dropout"

        elif clean_pass > 0 and noisy_pass == 0:
            interpretation = "error_associated_evidence_loss"

        elif clean_pass == 0 and noisy_pass == 0:
            interpretation = "no_qualified_evidence_in_either_condition"

        else:
            interpretation = "qualified_infection_evidence_present"

        infection_rows.append({
            "sample_id": sid,
            "organism": target,
            "copies_per_ml": concentration,
            "expected_recovered_genome_equivalents": molecular_mean,
            "realised_recovered_genome_equivalents": recovered,
            "expected_infection_reads": molecular_mean * fragment_mean,
            "realised_infection_reads": generated,
            "clean_qualified_infection_reads": clean_pass,
            "noisy_qualified_infection_reads": noisy_pass,
            "probability_zero_recovery": exp(-molecular_mean),
            "probability_zero_generated_reads": exp(
                molecular_mean * (exp(-fragment_mean) - 1)
            ),
            "interpretation": interpretation,
        })

    expected_infections = sum(
        row["infection_target"] != "NONE"
        for row in sample_summary
    )

    assert len(infection_rows) == expected_infections

    write_tsv(
        outdir / "infection_failure_analysis.tsv",
        infection_rows,
        list(infection_rows[0]),
    )

    audit = {
        "provenance_path": str(provenance_path),
        "provenance_sha256": sha256(provenance_path),
        "provenance_reads": len(provenance),
        "joined_target_evidence_rows": len(joined),
        "paired_diagnostic_source_reads": len(paired),
        "infection_samples": len(infection_rows),
        "composition_validation": "PASS",
        "read_length_validation": "PASS",
        "feature_count_reconciliation": "PASS",
        "analysis_stage": "post_evaluation",
        "threshold_modification": False,
    }

    (outdir / "error_analysis_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )

    print(json.dumps(audit, indent=2))

    print("\n========== INFECTION FAILURE ANALYSIS ==========")

    for row in infection_rows:

        print(
            row["sample_id"],
            row["organism"],
            "Generated:", row["realised_infection_reads"],
            "Clean qualified:",
            row["clean_qualified_infection_reads"],
            "Noisy qualified:",
            row["noisy_qualified_infection_reads"],
            row["interpretation"],
        )

    print("\n========== PAIRED READ TRANSITIONS ==========")

    for row in transition_summary:
        print(row)

    print("\n========== NEGATIVE SAMPLE TARGET EVIDENCE ==========")

    for row in joined:

        if row["sample_id"].startswith("N"):

            print(
                row["dataset"],
                row["sample_id"],
                row["read_id"],
                "Assigned:", row["species"],
                "Source:", row["source_organism"],
                "Origin:", row["source_origin"],
                "Qualified:", row["passed_filter"],
                "Rejection:", row["rejection_reasons"],
            )

    print("\nPASS: Detailed error analysis completed.")


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--simulation-audit", required=True)
    parser.add_argument("--simulation-config", required=True)
    parser.add_argument("--features", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--outdir", required=True)

    run(parser.parse_args())

