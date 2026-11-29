#!/usr/bin/env python3

"""
Retrieve a versioned human RefSeq chromosome for
host-background simulation in PlasmaSentinel.

The use of chromosome 22 rather than the complete
human genome is a documented computational simplification.
"""

import csv
import gzip
import hashlib
import time
import urllib.request

from pathlib import Path
from datetime import datetime, timezone

ACCESSION = "NC_000022.11"
ASSEMBLY = "GCF_000001405.40"

OUTDIR = Path("references/raw")
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT = OUTDIR / f"{ACCESSION}_host.fna.gz"

MANIFEST = Path("assets/host_reference_manifest.tsv")

URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    "efetch.fcgi?db=nuccore"
    f"&id={ACCESSION}"
    "&rettype=fasta&retmode=text"
)

EXPECTED_LENGTH = 50_818_468


def main():

    started = time.monotonic()

    print(f"Downloading human reference: {ACCESSION}")
    print(f"Assembly: {ASSEMBLY}")

    request = urllib.request.Request(
        URL,
        headers={
            "User-Agent": "PlasmaSentinel/1.0"
        },
    )

    for attempt in range(1, 4):

        try:
            with urllib.request.urlopen(
                request, timeout=180
            ) as response:
                raw = response.read()

            break

        except Exception as exc:

            print(
                f"Attempt {attempt} failed: {exc}"
            )

            if attempt == 3:
                raise

            time.sleep(attempt * 3)

    lines = raw.splitlines()

    if not lines or not lines[0].startswith(b">"):
        raise RuntimeError(
            "NCBI response is not valid FASTA"
        )

    header = lines[0].decode()

    if header.split()[0] != ">" + ACCESSION:
        raise RuntimeError(
            f"Unexpected reference header: {header}"
        )

    if any(
        line.startswith(b">")
        for line in lines[1:]
    ):
        raise RuntimeError(
            "Expected exactly one chromosome"
        )

    sequence = b"".join(lines[1:]).upper()

    invalid = set(sequence) - set(
        b"ACGTRYSWKMBDHVN"
    )

    if invalid:
        raise RuntimeError(
            f"Invalid nucleotide characters: {invalid}"
        )

    length = len(sequence)

    if length != EXPECTED_LENGTH:
        raise RuntimeError(
            f"Unexpected chromosome length: {length}"
        )

    canonical = sum(
        sequence.count(base)
        for base in (
            b"A", b"C", b"G", b"T"
        )
    )

    ambiguous = length - canonical

    gc = 100 * (
        sequence.count(b"G")
        + sequence.count(b"C")
    ) / canonical

    with OUTPUT.open("wb") as handle:

        with gzip.GzipFile(
            filename="",
            mode="wb",
            fileobj=handle,
            mtime=0,
        ) as compressed:

            compressed.write(raw)

    with gzip.open(OUTPUT, "rb") as handle:

        if handle.read() != raw:
            raise RuntimeError(
                "Compressed FASTA verification failed"
            )

    sha256 = hashlib.sha256(
        OUTPUT.read_bytes()
    ).hexdigest()

    record = {
        "reference_id": "HOST_CHR22",
        "organism": "Homo sapiens",
        "assembly_accession": ASSEMBLY,
        "sequence_accession": ACCESSION,
        "assembly_name": "GRCh38.p14",
        "chromosome": "22",
        "usage": "both",
        "local_fasta": str(OUTPUT),
        "source_url": URL,
        "sequence_count": 1,
        "genome_size_bp": length,
        "canonical_bases": canonical,
        "ambiguous_bases": ambiguous,
        "gc_percent": round(gc, 4),
        "compressed_bytes": OUTPUT.stat().st_size,
        "sha256": sha256,
        "integrity_status": "PASS",
        "retrieved_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "elapsed_seconds": round(
            time.monotonic() - started, 3
        ),
    }

    with MANIFEST.open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(record),
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerow(record)

    print("\n========== HOST REFERENCE AUDIT ==========")

    for key, value in record.items():
        print(f"{key}: {value}")

    print("\nPASS: Human host reference acquired.")
    print(f"Manifest: {MANIFEST}")


if __name__ == "__main__":
    main()
