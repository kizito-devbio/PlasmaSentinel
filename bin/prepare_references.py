#!/usr/bin/env python3

"""Build and audit separate simulation and detection databases."""

import csv
import gzip
import hashlib
import json
import time

from pathlib import Path

OUTDIR = Path("references/processed")
OUTDIR.mkdir(parents=True, exist_ok=True)


def sha256(path):
    digest = hashlib.sha256()

    with open(path, "rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def read_manifest(path):
    with open(path) as handle:
        return list(
            csv.DictReader(handle, delimiter="\t")
        )


def read_fasta(path):
    identifier = None
    chunks = []

    with gzip.open(path, "rt") as handle:
        for raw in handle:
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, "".join(chunks)

                identifier = line[1:].split()[0]
                chunks = []
            else:
                if identifier is None:
                    raise ValueError(f"Invalid FASTA: {path}")

                chunks.append(line.upper())

    if identifier is not None:
        yield identifier, "".join(chunks)


def write_fasta(handle, identifier, sequence):
    handle.write(f">{identifier}\n")

    for start in range(0, len(sequence), 80):
        handle.write(sequence[start:start + 80] + "\n")


def main():
    started = time.monotonic()

    bacterial = read_manifest(
        "assets/reference_manifest.tsv"
    )

    host = read_manifest(
        "assets/host_reference_manifest.tsv"
    )

    assert bacterial, "Empty bacterial reference manifest"
    assert host, "Empty host reference manifest"

    paths = {
        "simulation": OUTDIR / "simulation.fasta",
        "detection": OUTDIR / "detection.fasta",
    }

    totals = {
        key: {"sequences": 0, "bases": 0}
        for key in paths
    }

    identifiers = {
        key: set() for key in paths
    }

    records = []

    with (
        paths["simulation"].open("w") as sim,
        paths["detection"].open("w") as det,
    ):

        handles = {
            "simulation": sim,
            "detection": det,
        }

        for row in bacterial + host:

            rid = row["reference_id"]
            source = Path(row["local_fasta"])
            usage = row["usage"]

            assert usage in (
                "simulation", "detection", "both"
            )

            assert row["integrity_status"] == "PASS"

            if sha256(source) != row["sha256"]:
                raise RuntimeError(
                    f"Checksum mismatch: {source}"
                )

            species = (
                rid.removesuffix("_SIM")
                   .removesuffix("_DET")
            )

            observed_bases = 0
            observed_records = 0

            for accession, sequence in read_fasta(source):

                assert sequence

                identifier = f"{rid}|{accession}"

                observed_bases += len(sequence)
                observed_records += 1

                canonical = sum(
                    sequence.count(base)
                    for base in "ACGT"
                )

                records.append({
                    "sequence_id": identifier,
                    "reference_id": rid,
                    "species_code": species,
                    "organism": (
                        row.get("species_name")
                        or row["organism"]
                    ),
                    "assembly_accession":
                        row["assembly_accession"],
                    "sequence_accession": accession,
                    "usage": usage,
                    "length_bp": len(sequence),
                    "canonical_bases": canonical,
                    "ambiguous_bases":
                        len(sequence) - canonical,
                })

                for database, handle in handles.items():

                    if usage not in (database, "both"):
                        continue

                    if identifier in identifiers[database]:
                        raise RuntimeError(
                            f"Duplicate ID: {identifier}"
                        )

                    identifiers[database].add(identifier)

                    write_fasta(
                        handle, identifier, sequence
                    )

                    totals[database]["sequences"] += 1
                    totals[database]["bases"] += len(sequence)

            assert observed_bases == int(
                row["genome_size_bp"]
            )

            assert observed_records == int(
                row["sequence_count"]
            )

            print(
                f"PASS: {rid:12s} | "
                f"{observed_records} sequences | "
                f"{observed_bases:,} bp | "
                f"{usage}"
            )

    assert not any(
        "_SIM|" in x
        for x in identifiers["detection"]
    )

    assert not any(
        "_DET|" in x
        for x in identifiers["simulation"]
    )

    for database in paths:
        selected = [
            row for row in bacterial + host
            if row["usage"] in (database, "both")
        ]

        expected_bases = sum(
            int(row["genome_size_bp"]) for row in selected
        )

        expected_sequences = sum(
            int(row["sequence_count"]) for row in selected
        )

        assert expected_bases > 0
        assert totals[database]["bases"] == expected_bases
        assert totals[database]["sequences"] == expected_sequences

    manifest = OUTDIR / "sequence_manifest.tsv"

    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(records[0]),
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(records)

    summary = {}

    for database, path in paths.items():
        summary[database] = {
            **totals[database],
            "path": str(path),
            "sha256": sha256(path),
        }

    summary["reference_separation"] = "PASS"

    summary["elapsed_seconds"] = round(
        time.monotonic() - started, 3
    )

    (OUTDIR / "database_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print("\n========== DATABASE SUMMARY ==========")
    print(json.dumps(summary, indent=2))

    print("\nPASS: Reference databases constructed.")


if __name__ == "__main__":
    main()
