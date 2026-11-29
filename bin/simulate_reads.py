#!/usr/bin/env python3

"""Deterministic, reference-derived ONT-like metagenomic simulation."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import time

from contextlib import contextmanager
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]

BASES = np.frombuffer(b"ACGT", dtype=np.uint8)

COMPLEMENT = bytes.maketrans(
    b"ACGT", b"TGCA"
)

CANONICAL = re.compile(rb"[ACGT]+")


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path):
    digest = hashlib.sha256()

    with open(path, "rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


@contextmanager
def deterministic_gzip(path):
    with open(path, "wb") as raw:
        with gzip.GzipFile(
            filename="",
            mode="wb",
            fileobj=raw,
            compresslevel=1,
            mtime=0,
        ) as handle:
            yield handle


def fasta_records(path):
    identifier = None
    chunks = []

    with open(path, "rb") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(b">"):
                if identifier is not None:
                    yield identifier, b"".join(chunks)

                identifier = line[1:].split()[0].decode()
                chunks = []

            else:
                chunks.append(line.upper())

    if identifier is not None:
        yield identifier, b"".join(chunks)


class ReferenceSampler:

    def __init__(self, path, minimum_length):

        self.sequences = {}
        self.regions = {}
        self.cache = {}

        for identifier, sequence in fasta_records(path):

            reference_id = identifier.split("|")[0]

            code = reference_id.removesuffix("_SIM")

            self.sequences[identifier] = sequence

            for match in CANONICAL.finditer(sequence):

                start, end = match.span()

                if end - start >= minimum_length:

                    self.regions.setdefault(code, []).append(
                        (identifier, start, end)
                    )

        if not self.regions:
            raise ValueError("No usable reference regions found")

    def sample(self, code, length, rng):

        key = (code, length)

        if key not in self.cache:

            eligible = [
                region
                for region in self.regions[code]
                if region[2] - region[1] >= length
            ]

            weights = np.array([
                end - start - length + 1
                for _, start, end in eligible
            ], dtype=np.int64)

            if not len(weights):
                raise RuntimeError(
                    f"No eligible fragment: {code}, {length}"
                )

            cumulative = np.cumsum(weights)

            self.cache[key] = (eligible, cumulative)

        eligible, cumulative = self.cache[key]

        draw = int(
            rng.integers(0, int(cumulative[-1]))
        )

        index = int(
            np.searchsorted(cumulative, draw, side="right")
        )

        identifier, region_start, region_end = eligible[index]

        start = int(
            rng.integers(
                region_start,
                region_end - length + 1
            )
        )

        end = start + length

        sequence = self.sequences[identifier][start:end]

        strand = "+" if rng.random() < 0.5 else "-"

        if strand == "-":
            sequence = sequence.translate(COMPLEMENT)[::-1]

        return sequence, identifier, start, end, strand


def draw_length(rng, config):

    minimum = config["fragment_length_min_bp"]
    maximum = config["fragment_length_max_bp"]

    while True:
        length = int(round(
            rng.lognormal(
                mean=math.log(
                    config["fragment_length_median_bp"]
                ),
                sigma=config["fragment_length_log_sigma"],
            )
        ))

        if minimum <= length <= maximum:
            return length


def mutate(sequence, rng, config):

    source = np.frombuffer(sequence, dtype=np.uint8)

    n = len(source)

    mean = config["mean_error_rate"]
    concentration = config["error_rate_beta_concentration"]

    rate = float(rng.beta(
        mean * concentration,
        (1.0 - mean) * concentration,
    ))

    events = int(rng.binomial(n, rate))

    probabilities = [
        config["substitution_fraction"],
        config["insertion_fraction"],
        config["deletion_fraction"],
    ]

    nsub, nins, ndel = map(
        int,
        rng.multinomial(events, probabilities)
    )

    # Identify bases belonging to homopolymer runs.
    boundaries = np.concatenate((
        [0],
        np.flatnonzero(source[1:] != source[:-1]) + 1,
        [n],
    ))

    run_lengths = np.diff(boundaries)

    homopolymer = np.repeat(
        run_lengths >= config["homopolymer_min_run"],
        run_lengths,
    )

    weights = np.ones(n, dtype=np.float64)

    weights[homopolymer] = config[
        "homopolymer_indel_weight"
    ]

    # Select distinct indel positions with context weighting.
    nindel = nins + ndel

    indel_positions = rng.choice(
        n,
        size=nindel,
        replace=False,
        p=weights / weights.sum(),
    )

    rng.shuffle(indel_positions)

    insertion_positions = indel_positions[:nins]
    deletion_positions = indel_positions[nins:]

    available = np.ones(n, dtype=bool)
    available[indel_positions] = False

    substitution_positions = rng.choice(
        np.flatnonzero(available),
        size=nsub,
        replace=False,
    )

    mutated = source.copy()

    if nsub:

        original_indices = np.searchsorted(
            BASES, source[substitution_positions]
        )

        offsets = rng.integers(1, 4, size=nsub)

        mutated[substitution_positions] = BASES[
            (original_indices + offsets) % 4
        ]

    # Each reference position contributes zero, one or two
    # output bases depending on its assigned error event.
    widths = np.ones(n, dtype=np.int64)

    widths[deletion_positions] = 0
    widths[insertion_positions] = 2

    starts = np.cumsum(widths) - widths

    output = np.empty(
        n + nins - ndel,
        dtype=np.uint8,
    )

    retained = widths > 0

    output[starts[retained]] = mutated[retained]

    if nins:
        output[starts[insertion_positions] + 1] = (
            rng.choice(BASES, size=nins)
        )

    # Synthetic read-level quality, not empirical
    # basecaller-calibrated per-base quality.
    qscore = int(np.clip(
        round(-10 * math.log10(max(rate, 1e-6))),
        2,
        40,
    ))

    quality = bytes([qscore + 33]) * len(output)

    return (
        output.tobytes(),
        quality,
        rate,
        nsub,
        nins,
        ndel,
        int(homopolymer[indel_positions].sum()),
        int(homopolymer.sum()),
    )


def write_fastq(handle, identifier, sequence, quality):

    assert len(sequence) == len(quality)

    handle.write(
        b"@" + identifier.encode()
        + b"\n" + sequence
        + b"\n+\n" + quality + b"\n"
    )


def write_table(path, rows):

    if not rows:
        raise ValueError(f"No records for {path}")

    with open(path, "w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writeheader()
        writer.writerows(rows)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--design",
        type=Path,
        default=ROOT / "assets/benchmark_design.tsv",
    )

    parser.add_argument(
        "--config",
        type=Path,
        default=ROOT / "assets/simulation_parameters.json",
    )

    parser.add_argument(
        "--reference",
        type=Path,
        default=ROOT / "references/processed/simulation.fasta",
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        default=ROOT / "data",
    )

    args = parser.parse_args()

    started = time.monotonic()

    config = json.loads(args.config.read_text())

    design = read_tsv(args.design)

    if not design:
        raise ValueError("Simulation design is empty")

    sample_ids = [row["sample_id"] for row in design]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("Duplicate sample identifiers")

    seed = int(config["seed"])

    assert abs(sum([
        config["substitution_fraction"],
        config["insertion_fraction"],
        config["deletion_fraction"],
    ]) - 1.0) < 1e-9

    primary = args.outdir / "benchmark"
    clean = args.outdir / "counterfactual"
    audit = args.outdir / "simulation_audit"

    for directory in (primary, clean, audit):
        directory.mkdir(parents=True, exist_ok=True)

    sampler = ReferenceSampler(
        args.reference,
        config["fragment_length_min_bp"],
    )

    batch_rng = np.random.default_rng(
        np.random.SeedSequence([seed, 0])
    )

    batch_rates = {}

    for code, settings in config[
        "reagent_contamination"
    ].items():

        shape = settings["gamma_shape"]

        batch_rates[code] = float(
            batch_rng.gamma(
                shape,
                settings["expected_batch_reads"] / shape,
            )
        )

    summaries = []
    composition = []
    checksums = []

    provenance_path = audit / "read_provenance.tsv.gz"

    with deterministic_gzip(provenance_path) as provenance:

        provenance.write((
            "sample_id\tread_id\torganism_code\t"
            "origin\tsequence_id\tstart_0based\t"
            "end_exclusive\tstrand\tclean_length\t"
            "noisy_length\tnominal_error_rate\t"
            "substitutions\tinsertions\tdeletions\t"
            "homopolymer_indels\thomopolymer_bases\n"
        ).encode())

        for sample_index, sample in enumerate(design, 1):

            sample_started = time.monotonic()

            sid = sample["sample_id"]

            streams = np.random.SeedSequence(
                [seed, sample_index]
            ).spawn(4)

            count_rng = np.random.default_rng(streams[0])
            fragment_rng = np.random.default_rng(streams[1])
            error_rng = np.random.default_rng(streams[2])
            shuffle_rng = np.random.default_rng(streams[3])

            plan = []

            def add_reads(code, origin, count, expected):

                count = int(count)

                composition.append({
                    "sample_id": sid,
                    "organism_code": code,
                    "origin": origin,
                    "expected_reads": expected,
                    "realised_reads": count,
                })

                plan.extend([(code, origin)] * count)

            target = sample["infection_target"]

            recovered = 0
            infection_reads = 0

            if target != "NONE":

                copies = float(
                    sample["infection_copies_per_ml"]
                )

                expected_molecules = (
                    copies
                    * config["plasma_volume_ml"]
                    * config["molecular_recovery_efficiency"]
                )

                recovered = int(
                    count_rng.poisson(expected_molecules)
                )

                fraction = config[
                    "sequenced_fragments_per_genome_equivalent"
                ]

                infection_reads = int(
                    count_rng.poisson(recovered * fraction)
                )

                add_reads(
                    target,
                    "infection",
                    infection_reads,
                    expected_molecules * fraction,
                )

            for code, field, origin in [
                ("HOST_CHR22", "expected_host_reads", "host"),
                ("SEPI", "expected_sepi_reads", "background"),
                ("SARG", "expected_sarg_reads", "background"),
                ("KVAR", "expected_kvar_reads", "background"),
            ]:

                expected = int(sample[field])

                add_reads(
                    code,
                    origin,
                    count_rng.poisson(expected),
                    expected,
                )

            exposure = config[
                "sample_contamination_exposure"
            ][sid]

            for code, batch_rate in batch_rates.items():

                expected = batch_rate * exposure

                add_reads(
                    code,
                    "reagent",
                    count_rng.poisson(expected),
                    expected,
                )

            shuffle_rng.shuffle(plan)

            clean_path = clean / f"{sid}.fastq.gz"
            noisy_path = primary / f"{sid}.fastq.gz"

            clean_lengths = []
            noisy_lengths = []

            total_sub = 0
            total_ins = 0
            total_del = 0
            hp_indels = 0
            hp_bases = 0

            with (
                deterministic_gzip(clean_path) as clean_out,
                deterministic_gzip(noisy_path) as noisy_out,
            ):

                for index, (code, origin) in enumerate(plan, 1):

                    read_id = f"{sid}_{index:08d}"

                    length = draw_length(fragment_rng, config)

                    fragment, ref, start, end, strand = (
                        sampler.sample(
                            code, length, fragment_rng
                        )
                    )

                    (
                        noisy_sequence,
                        quality,
                        nominal_rate,
                        substitutions,
                        insertions,
                        deletions,
                        hp_events,
                        hp_count,
                    ) = mutate(fragment, error_rng, config)

                    assert len(noisy_sequence) == (
                        length + insertions - deletions
                    )

                    write_fastq(
                        clean_out,
                        read_id,
                        fragment,
                        b"I" * length,
                    )

                    write_fastq(
                        noisy_out,
                        read_id,
                        noisy_sequence,
                        quality,
                    )

                    clean_lengths.append(length)
                    noisy_lengths.append(len(noisy_sequence))

                    total_sub += substitutions
                    total_ins += insertions
                    total_del += deletions
                    hp_indels += hp_events
                    hp_bases += hp_count

                    provenance.write((
                        f"{sid}\t{read_id}\t{code}\t"
                        f"{origin}\t{ref}\t{start}\t"
                        f"{end}\t{strand}\t{length}\t"
                        f"{len(noisy_sequence)}\t"
                        f"{nominal_rate:.8f}\t"
                        f"{substitutions}\t{insertions}\t"
                        f"{deletions}\t{hp_events}\t"
                        f"{hp_count}\n"
                    ).encode())

            bases = sum(clean_lengths)
            errors = total_sub + total_ins + total_del

            summary = {
                "sample_id": sid,
                "sample_type": sample["sample_type"],
                "infection_target": target,
                "infection_copies_per_ml":
                    sample["infection_copies_per_ml"],
                "recovered_genome_equivalents": recovered,
                "infection_reads": infection_reads,
                "total_reads": len(plan),
                "clean_bases": bases,
                "noisy_bases": sum(noisy_lengths),
                "clean_min_length":
                    min(clean_lengths, default=0),
                "clean_max_length":
                    max(clean_lengths, default=0),
                "noisy_min_length":
                    min(noisy_lengths, default=0),
                "noisy_max_length":
                    max(noisy_lengths, default=0),
                "noisy_median_length":
                    float(np.median(noisy_lengths))
                    if noisy_lengths else 0,
                "substitutions": total_sub,
                "insertions": total_ins,
                "deletions": total_del,
                "realised_error_rate":
                    round(errors / bases, 8) if bases else 0,
                "indel_fraction":
                    round((total_ins + total_del) / errors, 8)
                    if errors else 0,
                "homopolymer_indels": hp_indels,
                "homopolymer_bases": hp_bases,
            }

            summaries.append(summary)

            for path in (clean_path, noisy_path):

                checksums.append({
                    "file": str(path.relative_to(args.outdir)),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                })

            elapsed = time.monotonic() - sample_started

            print(
                f"PASS: {sid} | "
                f"reads={len(plan):,} | "
                f"infection_reads={infection_reads:,} | "
                f"error_rate={summary['realised_error_rate']:.4%} | "
                f"elapsed={elapsed:.2f}s",
                flush=True,
            )

    write_table(
        audit / "sample_summary.tsv",
        summaries,
    )

    write_table(
        audit / "realised_composition.tsv",
        composition,
    )

    checksums.append({
        "file": str(provenance_path.relative_to(args.outdir)),
        "bytes": provenance_path.stat().st_size,
        "sha256": sha256(provenance_path),
    })

    write_table(
        audit / "output_checksums.tsv",
        checksums,
    )

    elapsed = time.monotonic() - started

    report = {
        "seed": seed,
        "numpy_version": np.__version__,
        "samples": len(summaries),
        "primary_fastq_files": len(summaries),
        "counterfactual_fastq_files": len(summaries),
        "total_reads_per_dataset": sum(
            row["total_reads"] for row in summaries
        ),
        "total_clean_bases": sum(
            row["clean_bases"] for row in summaries
        ),
        "total_noisy_bases": sum(
            row["noisy_bases"] for row in summaries
        ),
        "batch_contamination_rates": batch_rates,
        "elapsed_seconds": round(elapsed, 3),
        "runtime_within_10_minutes": elapsed <= 600,
        "reference_sha256": sha256(args.reference),
        "design_sha256": sha256(args.design),
        "configuration_sha256": sha256(args.config),
    }

    (audit / "simulation_summary.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )

    print("\n========== SIMULATION SUMMARY ==========")
    print(json.dumps(report, indent=2))
    print("\nPASS: Simulation completed.")


if __name__ == "__main__":
    main()
