#!/usr/bin/env bash

set -euo pipefail

for dataset in benchmark counterfactual
do
    for sample in B01 N01 N02 N03 P01 P02 P03
    do
        echo "========== $dataset/$sample =========="

        python -u bin/extract_features.py \
            --paf "results/alignments/$dataset/$sample.paf.gz" \
            --dataset "$dataset" \
            --sample "$sample" \
            --config conf/detector_parameters.json \
            --references references/processed/sequence_manifest.tsv \
            --outdir results/features
    done
done

echo "PASS: All 14 feature extraction tasks completed."

