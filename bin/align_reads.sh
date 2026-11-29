#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 4 ]]; then
    echo "Usage: align_reads.sh INDEX FASTQ OUTPUT THREADS" >&2
    exit 1
fi

INDEX="$1"
FASTQ="$2"
OUTPUT="$3"
THREADS="$4"

[[ -s "$INDEX" ]] || {
    echo "ERROR: Missing reference index: $INDEX" >&2
    exit 1
}

[[ -s "$FASTQ" ]] || {
    echo "ERROR: Missing FASTQ: $FASTQ" >&2
    exit 1
}

mkdir -p "$(dirname "$OUTPUT")"

TEMP="${OUTPUT}.tmp"

trap 'rm -f "$TEMP"' EXIT

minimap2 \
    -x map-ont \
    -t "$THREADS" \
    -c \
    --cs=long \
    --secondary=yes \
    -N 20 \
    -p 0.5 \
    "$INDEX" \
    "$FASTQ" \
    | gzip -1 -n > "$TEMP"

gzip -t "$TEMP"

mv "$TEMP" "$OUTPUT"

echo "PASS: Alignment completed: $OUTPUT" >&2

