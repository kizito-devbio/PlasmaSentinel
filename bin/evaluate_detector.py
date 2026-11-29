#!/usr/bin/env python3

"""Evaluate frozen diagnostic predictions against simulation ground truth."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from collections import defaultdict

from scipy.stats import beta


METHODS = ["M1", "M2", "M3"]


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows):
    if not rows:
        raise ValueError(f"No rows to write: {path}")

    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def safe_divide(numerator, denominator):
    if denominator == 0:
        return None
    return numerator / denominator


def exact_interval(successes, total, alpha=0.05):
    if total == 0:
        return None, None

    lower = (
        0.0 if successes == 0
        else float(
            beta.ppf(
                alpha / 2,
                successes,
                total - successes + 1,
            )
        )
    )

    upper = (
        1.0 if successes == total
        else float(
            beta.ppf(
                1 - alpha / 2,
                successes + 1,
                total - successes,
            )
        )
    )

    return lower, upper


def calculate_metrics(records):
    tp = sum(
        r["truth"] == 1 and r["prediction"] == 1
        for r in records
    )

    tn = sum(
        r["truth"] == 0 and r["prediction"] == 0
        for r in records
    )

    fp = sum(
        r["truth"] == 0 and r["prediction"] == 1
        for r in records
    )

    fn = sum(
        r["truth"] == 1 and r["prediction"] == 0
        for r in records
    )

    sensitivity = safe_divide(tp, tp + fn)
    specificity = safe_divide(tn, tn + fp)
    ppv = safe_divide(tp, tp + fp)
    npv = safe_divide(tn, tn + fn)

    f1 = safe_divide(
        2 * tp,
        2 * tp + fp + fn,
    )

    accuracy = safe_divide(
        tp + tn,
        tp + tn + fp + fn,
    )

    balanced_accuracy = (
        (sensitivity + specificity) / 2
        if sensitivity is not None
        and specificity is not None
        else None
    )

    denominator = math.sqrt(
        (tp + fp)
        * (tp + fn)
        * (tn + fp)
        * (tn + fn)
    )

    mcc = safe_divide(
        tp * tn - fp * fn,
        denominator,
    )

    sensitivity_ci = exact_interval(tp, tp + fn)
    specificity_ci = exact_interval(tn, tn + fp)
    ppv_ci = exact_interval(tp, tp + fp)
    npv_ci = exact_interval(tn, tn + fn)

    return {
        "n_pairs": len(records),
        "TP": tp,
        "TN": tn,
        "FP": fp,
        "FN": fn,
        "sensitivity": sensitivity,
        "sensitivity_ci95_lower": sensitivity_ci[0],
        "sensitivity_ci95_upper": sensitivity_ci[1],
        "specificity": specificity,
        "specificity_ci95_lower": specificity_ci[0],
        "specificity_ci95_upper": specificity_ci[1],
        "PPV": ppv,
        "PPV_ci95_lower": ppv_ci[0],
        "PPV_ci95_upper": ppv_ci[1],
        "NPV": npv,
        "NPV_ci95_lower": npv_ci[0],
        "NPV_ci95_upper": npv_ci[1],
        "F1": f1,
        "accuracy": accuracy,
        "balanced_accuracy": balanced_accuracy,
        "MCC": mcc,
    }


def run(args):
    truth_rows = read_tsv(args.truth)
    predictions = read_tsv(args.predictions)

    truth = {}

    for row in truth_rows:
        if row["diagnostic_target"] != "1":
            continue

        key = (
            row["sample_id"],
            row["organism_code"],
        )

        if key in truth:
            raise ValueError(f"Duplicate truth row: {key}")

        label = int(row["true_infection"])

        assert label in {0, 1}

        truth[key] = row

    assert len(truth) == 21
    assert sum(
        int(r["true_infection"])
        for r in truth.values()
    ) == 3

    seen = set()
    evaluated = []
    blank_qc = []

    for row in predictions:

        key = (
            row["sample_id"],
            row["species"],
        )

        full_key = (row["dataset"], *key)

        assert full_key not in seen
        seen.add(full_key)

        if key not in truth:
            raise ValueError(f"Missing ground truth: {key}")

        expected = truth[key]

        label = int(expected["true_infection"])

        if row["sample_role"] == "calibration_blank":

            assert expected["sample_type"] == "blank"
            assert label == 0
            assert row["M3_call"] == ""

            blank_qc.append({
                "dataset": row["dataset"],
                "sample_id": row["sample_id"],
                "species": row["species"],
                "raw_primary_reads": row["raw_primary_reads"],
                "qualified_reads": row["qualified_reads"],
                "M1_call": row["M1_call"],
                "M2_call": row["M2_call"],
                "M3_call": "NA",
                "role": "contamination_calibration",
            })

            continue

        assert expected["sample_type"] != "blank"

        for method in METHODS:

            predicted = int(row[f"{method}_call"])

            assert predicted in {0, 1}

            outcome = {
                (1, 1): "TP",
                (0, 0): "TN",
                (0, 1): "FP",
                (1, 0): "FN",
            }[(label, predicted)]

            evaluated.append({
                "dataset": row["dataset"],
                "sample_id": row["sample_id"],
                "sample_type": expected["sample_type"],
                "species": row["species"],
                "copies_per_ml": expected["copies_per_ml"],
                "method": method,
                "truth": label,
                "prediction": predicted,
                "outcome": outcome,
                "raw_primary_reads": row["raw_primary_reads"],
                "qualified_reads": row["qualified_reads"],
                "distinct_genomic_windows": row[
                    "distinct_genomic_windows"
                ],
                "genome_breadth": row["genome_breadth"],
                "predictive_tail_probability": row[
                    "predictive_tail_probability"
                ],
            })

    assert len(predictions) == 42
    assert len(blank_qc) == 6
    assert len(evaluated) == 108

    datasets = sorted({
        r["dataset"] for r in predictions
    })

    assert datasets == ["benchmark", "counterfactual"]

    for dataset in datasets:
        observed_keys = {
            (sample, species)
            for ds, sample, species in seen
            if ds == dataset
        }

        assert observed_keys == set(truth)

    grouped = defaultdict(list)

    for row in evaluated:
        grouped[
            (row["dataset"], row["method"])
        ].append(row)

    metrics = []

    for (dataset, method), records in sorted(grouped.items()):

        assert len(records) == 18
        assert sum(r["truth"] for r in records) == 3

        metrics.append({
            "dataset": dataset,
            "method": method,
            **calculate_metrics(records),
        })

    species_groups = defaultdict(list)

    for row in evaluated:
        species_groups[
            (
                row["dataset"],
                row["method"],
                row["species"],
            )
        ].append(row)

    species_metrics = []

    for key, records in sorted(species_groups.items()):

        dataset, method, species = key

        assert len(records) == 6

        species_metrics.append({
            "dataset": dataset,
            "method": method,
            "species": species,
            **calculate_metrics(records),
        })

    errors = [
        row for row in evaluated
        if row["outcome"] in {"FP", "FN"}
    ]

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    write_tsv(outdir / "evaluated_pairs.tsv", evaluated)
    write_tsv(outdir / "performance_metrics.tsv", metrics)
    write_tsv(outdir / "species_metrics.tsv", species_metrics)
    write_tsv(outdir / "blank_quality_control.tsv", blank_qc)

    if errors:
        write_tsv(outdir / "diagnostic_errors.tsv", errors)
    else:
        (outdir / "diagnostic_errors.tsv").write_text(
            "\t".join(evaluated[0]) + "\n"
        )

    audit = {
        "prediction_sha256": sha256(args.predictions),
        "ground_truth_sha256": sha256(args.truth),
        "ground_truth_diagnostic_pairs": len(truth),
        "patient_pairs_per_dataset": 18,
        "positive_pairs_per_dataset": 3,
        "negative_pairs_per_dataset": 15,
        "blank_pairs_per_dataset": 3,
        "evaluated_method_pair_records": len(evaluated),
        "metric_rows": len(metrics),
        "species_metric_rows": len(species_metrics),
        "confidence_interval_method": "Clopper-Pearson",
        "confidence_level": 0.95,
        "confidence_interval_limitation": (
            "Descriptive binomial intervals; "
            "within-sample and batch dependence not modelled."
        ),
        "undefined_metrics": "empty TSV field",
        "threshold_tuning_performed": False,
    }

    (outdir / "evaluation_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n"
    )

    print(json.dumps(audit, indent=2))

    print()
    print("========== DIAGNOSTIC PERFORMANCE ==========")

    for row in metrics:
        print(
            row["dataset"],
            row["method"],
            f'TP={row["TP"]}',
            f'TN={row["TN"]}',
            f'FP={row["FP"]}',
            f'FN={row["FN"]}',
            f'Sensitivity={row["sensitivity"]:.4f}',
            f'Specificity={row["specificity"]:.4f}',
            f'PPV={row["PPV"]:.4f}',
            f'F1={row["F1"]:.4f}',
            f'MCC={row["MCC"]:.4f}',
        )

    print()
    print("PASS: Ground-truth evaluation completed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--truth", required=True)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--outdir", required=True)

    run(parser.parse_args())
