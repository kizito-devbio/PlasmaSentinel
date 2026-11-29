#!/usr/bin/env python3

"""
Download selected RefSeq assemblies and verify
their integrity against NCBI-provided checksums.
"""

import csv
import gzip
import hashlib
import shutil
import time
import urllib.request

from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor

MANIFEST = Path("assets/reference_selection.tsv")
OUTDIR = Path("references/raw")
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT = Path("assets/reference_manifest.tsv")

VALID_BASES = set(b"ACGTRYSWKMBDHVN")


def checksum(path, algorithm):

    digest = hashlib.new(algorithm)

    with path.open("rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024),
            b"",
        ):
            digest.update(block)

    return digest.hexdigest()


def download(url, destination):

    temporary = destination.with_suffix(
        destination.suffix + ".part"
    )

    for attempt in range(1, 4):

        try:
            request = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "PlasmaSentinel/1.0"
                },
            )

            with urllib.request.urlopen(
                request, timeout=120
            ) as response:

                with temporary.open("wb") as handle:
                    shutil.copyfileobj(
                        response, handle
                    )

            temporary.replace(destination)
            return

        except Exception as exc:

            temporary.unlink(missing_ok=True)

            print(
                f"Download attempt {attempt}: "
                f"{url}: {exc}",
                flush=True,
            )

            if attempt == 3:
                raise

            time.sleep(attempt * 3)


def fasta_statistics(path):

    sequences = 0
    total_bases = 0
    gc_bases = 0
    ambiguous_bases = 0

    identifiers = set()
    current_length = 0

    with gzip.open(path, "rb") as handle:

        for raw_line in handle:

            line = raw_line.strip()

            if not line:
                continue

            if line.startswith(b">"):

                if sequences and current_length == 0:
                    raise ValueError(
                        f"Empty FASTA record: {path}"
                    )

                identifier = line[1:].split()[0]

                if identifier in identifiers:
                    raise ValueError(
                        f"Duplicate identifier: {identifier}"
                    )

                identifiers.add(identifier)
                sequences += 1
                current_length = 0

            else:

                if sequences == 0:
                    raise ValueError(
                        f"Sequence before header: {path}"
                    )

                line = line.upper()

                invalid = set(line) - VALID_BASES

                if invalid:
                    raise ValueError(
                        f"Invalid FASTA bases: {invalid}"
                    )

                current_length += len(line)
                total_bases += len(line)

                gc_bases += (
                    line.count(b"G") +
                    line.count(b"C")
                )

                ambiguous_bases += (
                    len(line)
                    - line.count(b"A")
                    - line.count(b"C")
                    - line.count(b"G")
                    - line.count(b"T")
                )

    if sequences == 0 or current_length == 0:
        raise ValueError(f"Invalid FASTA: {path}")

    canonical_bases = total_bases - ambiguous_bases

    return {
        "sequence_count": sequences,
        "genome_size_bp": total_bases,
        "gc_percent": round(
            100 * gc_bases / canonical_bases, 4
        ) if canonical_bases else 0,
        "ambiguous_bases": ambiguous_bases,
    }


def acquire(row):

    started = time.monotonic()

    reference_id = row["reference_id"]

    ftp = row["refseq_ftp_path"].replace(
        "ftp://", "https://", 1
    ).rstrip("/")

    basename = ftp.rsplit("/", 1)[-1]

    filename = basename + "_genomic.fna.gz"

    destination = OUTDIR / filename

    checksum_file = OUTDIR / (
        reference_id + "_md5checksums.txt"
    )

    report_file = OUTDIR / (
        basename + "_assembly_report.txt"
    )

    genome_url = ftp + "/" + filename

    print(
        f"START: {reference_id} "
        f"{row['assembly_accession']}",
        flush=True,
    )

    download(
        ftp + "/md5checksums.txt",
        checksum_file,
    )

    expected_md5 = None

    for line in checksum_file.read_text().splitlines():

        parts = line.split(maxsplit=1)

        if len(parts) != 2:
            continue

        digest, name = parts

        name = name.lstrip("*").removeprefix("./")

        if name == filename:
            expected_md5 = digest
            break

    if expected_md5 is None:
        raise RuntimeError(
            f"NCBI checksum not found: {filename}"
        )

    if (
        not destination.exists()
        or checksum(destination, "md5") != expected_md5
    ):
        download(genome_url, destination)

    observed_md5 = checksum(destination, "md5")

    if observed_md5 != expected_md5:
        raise RuntimeError(
            f"MD5 verification failed: {filename}"
        )

    download(
        ftp + "/" + basename + "_assembly_report.txt",
        report_file,
    )

    report_text = report_file.read_text()

    if row["assembly_accession"] not in report_text:
        raise RuntimeError(
            f"Assembly accession not found in report: "
            f"{reference_id}"
        )

    stats = fasta_statistics(destination)

    if not (
        1_000_000
        <= stats["genome_size_bp"]
        <= 15_000_000
    ):
        raise RuntimeError(
            f"Unexpected bacterial genome size: "
            f"{reference_id}"
        )

    record = {
        **row,
        "download_url": genome_url,
        "local_fasta": str(destination),
        "assembly_report": str(report_file),
        "compressed_bytes": destination.stat().st_size,
        "ncbi_md5": expected_md5,
        "observed_md5": observed_md5,
        "sha256": checksum(destination, "sha256"),
        **stats,
        "integrity_status": "PASS",
        "retrieved_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "elapsed_seconds": round(
            time.monotonic() - started, 3
        ),
    }

    print(
        f"PASS: {reference_id} | "
        f"{stats['genome_size_bp']:,} bp | "
        f"{stats['sequence_count']} sequences | "
        f"GC={stats['gc_percent']}% | "
        f"MD5 verified",
        flush=True,
    )

    return record


def main():

    started = time.monotonic()

    with MANIFEST.open() as handle:
        rows = list(
            csv.DictReader(handle, delimiter="\t")
        )

    with ThreadPoolExecutor(max_workers=4) as executor:
        records = list(executor.map(acquire, rows))

    with OUTPUT.open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(records[0]),
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(records)

    print("\n========== ACQUISITION SUMMARY ==========")

    print(f"Assemblies verified: {len(records)}")

    print(
        "Total reference bases:",
        f"{sum(r['genome_size_bp'] for r in records):,}",
    )

    print(
        "Total compressed bytes:",
        f"{sum(r['compressed_bytes'] for r in records):,}",
    )

    print(
        "Wall-clock seconds:",
        round(time.monotonic() - started, 3),
    )

    print(f"Reference manifest: {OUTPUT}")


if __name__ == "__main__":
    main()
