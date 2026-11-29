#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Merge per-sample diagnostic feature tables."
    )

    parser.add_argument(
        "--inputs",
        nargs="+",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--output",
        type=Path,
        required=True
    )

    args = parser.parse_args()

    files = sorted(args.inputs, key=lambda path: path.name)

    rows = []
    columns = None
    observed = set()

    for path in files:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")

            if columns is None:
                columns = reader.fieldnames

                required = {"dataset", "sample_id", "species"}

                if not columns or not required.issubset(columns):
                    raise ValueError(f"Invalid feature schema: {path}")

            elif reader.fieldnames != columns:
                raise ValueError(f"Inconsistent feature schema: {path}")

            count = 0

            for row in reader:
                key = (
                    row["dataset"],
                    row["sample_id"],
                    row["species"]
                )

                if key in observed:
                    raise ValueError(f"Duplicate feature record: {key}")

                observed.add(key)
                rows.append(row)
                count += 1

            if count == 0:
                raise ValueError(f"Empty feature table: {path}")

    if not rows:
        raise ValueError("No feature records found")

    args.output.parent.mkdir(parents=True, exist_ok=True)

    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

    print(f"Input tables: {len(files)}")
    print(f"Merged records: {len(rows)}")
    print(f"Output: {args.output}")


if __name__ == "__main__":
    main()
