#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"

cd "$ROOT"

IMAGE="kizitodevbio/plasmasentinel:1.0.0"

INDEX="references/index/detection.map-ont.mmi"

align_dataset() {

    local dataset="$1"

    for sample in B01 N01 N02 N03 P01 P02 P03
    do

        echo "START: $dataset/$sample $(date -Iseconds)"

        docker run \
            --rm \
            --pull=never \
            --user "$(id -u):$(id -g)" \
            -v "$ROOT:/workspace" \
            -w /workspace \
            "$IMAGE" \
            bash bin/align_reads.sh \
            "$INDEX" \
            "data/canonical/$dataset/$sample.fastq.gz" \
            "results/alignments/$dataset/$sample.paf.gz" \
            4 \
            > "logs/alignments/${dataset}_${sample}.log" \
            2>&1

        echo "PASS: $dataset/$sample $(date -Iseconds)"

    done
}

align_dataset benchmark &
PRIMARY_PID=$!

align_dataset counterfactual &
CLEAN_PID=$!

status=0

wait "$PRIMARY_PID" || status=1
wait "$CLEAN_PID" || status=1

if [[ "$status" -ne 0 ]]; then
    echo "FAIL: One or more alignment batches failed."
    exit 1
fi

echo "PASS: All 14 competitive alignments completed."

