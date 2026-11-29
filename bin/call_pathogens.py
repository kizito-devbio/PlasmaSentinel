#!/usr/bin/env python3

"""Contamination-aware pathogen detection without ground-truth access."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from collections import defaultdict

from scipy.stats import nbinom


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def predictive_probability(
    observed,
    blank_count,
    prior_shape,
    prior_rate,
    blank_exposure,
    sample_exposure,
):
    posterior_shape = prior_shape + blank_count
    posterior_rate = prior_rate + blank_exposure

    probability = posterior_rate / (
        posterior_rate + sample_exposure
    )

    tail = float(
        nbinom.sf(
            observed - 1,
            posterior_shape,
            probability,
        )
    )

    log_tail = float(
        nbinom.logsf(
            observed - 1,
            posterior_shape,
            probability,
        )
    )

    expected_background = (
        posterior_shape / posterior_rate
    ) * sample_exposure

    return tail, log_tail, expected_background


def run(args):
    config = json.loads(Path(args.config).read_text())

    targets = config["diagnostic_targets"]
    evidence = config["evidence_filter"]
    contamination = config["contamination_model"]

    blank_id = contamination["blank_sample_id"]

    prior_shape = float(
        contamination["prior_gamma_shape"]
    )

    prior_rate = float(
        contamination["prior_gamma_rate"]
    )

    blank_exposure = float(
        contamination["blank_exposure"]
    )

    sample_exposure = float(
        contamination["sample_exposure"]
    )

    familywise_alpha = float(
        contamination["familywise_alpha"]
    )

    n_targets = int(
        contamination["number_of_targets_per_sample"]
    )

    assert contamination["multiple_testing_method"] == "bonferroni"
    assert n_targets == len(targets)
    assert len(targets) == len(set(targets))

    assert all(
        value > 0
        for value in [
            prior_shape,
            prior_rate,
            blank_exposure,
            sample_exposure,
        ]
    )

    assert 0 < familywise_alpha < 1

    adjusted_alpha = familywise_alpha / n_targets

    with open(args.features) as handle:
        rows = list(
            csv.DictReader(handle, delimiter="\t")
        )

    datasets = defaultdict(list)
    seen = set()

    for row in rows:
        key = (
            row["dataset"],
            row["sample_id"],
            row["species"],
        )

        assert key not in seen, f"Duplicate feature row: {key}"
        seen.add(key)

        assert row["species"] in targets

        raw = int(row["raw_primary_reads"])
        qualified = int(row["qualified_reads"])
        windows = int(row["distinct_genomic_windows"])

        assert 0 <= qualified <= raw
        assert 0 <= windows <= qualified

        datasets[row["dataset"]].append(row)

    predictions = []

    for dataset, records in sorted(datasets.items()):

        sample_targets = defaultdict(set)

        for row in records:
            sample_targets[row["sample_id"]].add(
                row["species"]
            )

        for sample, observed_targets in sample_targets.items():
            assert observed_targets == set(targets), sample

        blank_counts = {
            row["species"]: int(row["qualified_reads"])
            for row in records
            if row["sample_id"] == blank_id
        }

        assert set(blank_counts) == set(targets)

        for row in records:

            sample = row["sample_id"]
            species = row["species"]

            raw = int(row["raw_primary_reads"])
            qualified = int(row["qualified_reads"])
            windows = int(row["distinct_genomic_windows"])

            blank_count = blank_counts[species]

            m1 = raw >= 1

            m2 = (
                qualified >= evidence["minimum_supporting_reads"]
                and windows >= evidence[
                    "minimum_distinct_genomic_windows"
                ]
            )

            is_blank = sample == blank_id

            if is_blank:
                # The blank calibrates the contamination model.
                # It must not be tested against itself.
                tail = None
                log_tail = None
                expected_background = None
                adjusted_p = None
                m3 = None
                reason = "calibration_blank"

            else:
                tail, log_tail, expected_background = (
                    predictive_probability(
                        qualified,
                        blank_count,
                        prior_shape,
                        prior_rate,
                        blank_exposure,
                        sample_exposure,
                    )
                )

                adjusted_p = min(1.0, tail * n_targets)

                significant = (
                    log_tail <= math.log(adjusted_alpha)
                )

                m3 = m2 and significant

                if m3:
                    reason = "genomic_and_statistical_support"

                elif qualified < evidence[
                    "minimum_supporting_reads"
                ]:
                    reason = "insufficient_qualified_reads"

                elif windows < evidence[
                    "minimum_distinct_genomic_windows"
                ]:
                    reason = "insufficient_genomic_windows"

                else:
                    reason = "compatible_with_contamination"

            predictions.append({
                "dataset": dataset,
                "sample_id": sample,
                "species": species,
                "sample_role": (
                    "calibration_blank"
                    if is_blank else "diagnostic_sample"
                ),
                "raw_primary_reads": raw,
                "qualified_reads": qualified,
                "distinct_genomic_windows": windows,
                "genome_breadth": row["genome_breadth"],
                "blank_qualified_reads": blank_count,
                "expected_background_reads": (
                    "" if expected_background is None
                    else expected_background
                ),
                "predictive_tail_probability": (
                    "" if tail is None else tail
                ),
                "log_predictive_tail_probability": (
                    "" if log_tail is None else log_tail
                ),
                "bonferroni_adjusted_probability": (
                    "" if adjusted_p is None else adjusted_p
                ),
                "adjusted_alpha": adjusted_alpha,
                "M1_call": int(m1),
                "M2_call": int(m2),
                "M3_call": "" if m3 is None else int(m3),
                "M3_decision_reason": reason,
            })

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    output = outdir / "diagnostic_calls.tsv"

    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(predictions[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(predictions)

    audit = {
        "feature_sha256": sha256(args.features),
        "configuration_sha256": sha256(args.config),
        "predictions_sha256": sha256(output),
        "datasets": sorted(datasets),
        "prediction_rows": len(predictions),
        "adjusted_alpha": adjusted_alpha,
        "ground_truth_accessed": False,
        "blank_used_for_calibration": True,
        "blank_self_testing": False,
    }

    (outdir / "detector_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )

    print(json.dumps(audit, indent=2))
    print("PASS: Diagnostic inference completed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--features", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--outdir", required=True)

    run(parser.parse_args())
