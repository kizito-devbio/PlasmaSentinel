#!/usr/bin/env python3

import argparse
import hashlib
from pathlib import Path


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(
        description="Verify independently regenerated benchmark outputs."
    )

    parser.add_argument("--checksums", required=True, type=Path)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)

    args = parser.parse_args()

    records = []
    failures = 0

    for line in args.checksums.read_text().splitlines():
        if not line.strip():
            continue

        expected, relative_path = line.split(maxsplit=1)
        relative_path = relative_path.lstrip("*")
        path = args.root / relative_path

        observed = sha256(path) if path.is_file() else "MISSING"

        status = "PASS" if observed == expected else "FAIL"

        if status == "FAIL":
            failures += 1

        records.append(
            (relative_path, expected, observed, status)
        )

        print(f"{status}: {relative_path}")

    if not records:
        raise ValueError("Checksum manifest is empty")

    args.output.parent.mkdir(parents=True, exist_ok=True)

    with args.output.open("w") as handle:
        handle.write("file\texpected_sha256\tobserved_sha256\tstatus\n")

        for record in records:
            handle.write("\t".join(record) + "\n")

    print(f"Verified files: {len(records)}")
    print(f"Failures: {failures}")

    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
