#!/usr/bin/env python3

"""Generate the PlasmaSentinel benchmark figure from analysis outputs."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics", required=True, type=Path)
    parser.add_argument("--failure-analysis", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    metrics = pd.read_csv(args.metrics, sep="\t")
    metrics = (
        metrics.loc[metrics["dataset"] == "benchmark"]
        .set_index("method")
        .loc[["M1", "M2", "M3"]]
    )

    failures = pd.read_csv(args.failure_analysis, sep="\t")
    failures = failures.sort_values(
        "copies_per_ml", ascending=False
    ).reset_index(drop=True)

    species_names = {
        "SAUR": r"$\it{S.\ aureus}$",
        "KPNE": r"$\it{K.\ pneumoniae}$",
        "PAER": r"$\it{P.\ aeruginosa}$",
    }

    labels = [
        f"{species_names[row.organism]}\n"
        f"{row.copies_per_ml:,.0f}"
        for row in failures.itertuples()
    ]

    blue = "#356FA3"
    teal = "#26988C"
    orange = "#E69F36"

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "legend.fontsize": 9,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    })

    fig, axes = plt.subplots(
        1, 3,
        figsize=(14.5, 4.8),
        constrained_layout=True
    )

    def annotate(ax, bars, percentage=False):
        for bar in bars:
            value = bar.get_height()

            if percentage:
                label = f"{value:.1f}".rstrip("0").rstrip(".")
            else:
                label = f"{value:,.0f}"

            ax.annotate(
                label,
                (
                    bar.get_x() + bar.get_width() / 2,
                    value
                ),
                xytext=(0, 5),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8.5,
                clip_on=False
            )

    def style_axis(ax):
        ax.set_axisbelow(True)
        ax.grid(
            axis="y",
            color="#D9DEE3",
            linewidth=0.6,
            alpha=0.7
        )
        ax.tick_params(length=3)

    # Panel A: Diagnostic performance

    ax = axes[0]
    x = np.arange(len(metrics))
    width = 0.24

    for offset, field, label, color in [
        (-width, "sensitivity", "Sensitivity", blue),
        (0, "specificity", "Specificity", teal),
        (width, "PPV", "PPV", orange),
    ]:
        bars = ax.bar(
            x + offset,
            metrics[field].to_numpy() * 100,
            width,
            label=label,
            color=color
        )
        annotate(ax, bars, percentage=True)

    ax.set_xticks(x, metrics.index)
    ax.set_ylim(0, 125)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.set_ylabel("Diagnostic performance (%)")
    ax.set_xlabel("Detection method")
    ax.set_title("A  Diagnostic performance", loc="left")
    ax.legend(loc="upper center", ncol=3, fontsize=8)
    style_axis(ax)

    # Panel B: Load-dependent molecular recovery

    ax = axes[1]
    x = np.arange(len(failures))
    width = 0.34

    expected = ax.bar(
        x - width / 2,
        failures["expected_infection_reads"],
        width,
        color=blue,
        label="Expected"
    )

    realised = ax.bar(
        x + width / 2,
        failures["realised_infection_reads"],
        width,
        color=teal,
        label="Realised"
    )

    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(0, 5000)

    annotate(ax, expected)
    annotate(ax, realised)

    ax.set_xticks(x, labels)
    ax.set_ylabel("Infection-derived reads")
    ax.set_xlabel("Pathogen / copies per mL")
    ax.set_title("B  Load-dependent recovery", loc="left")
    ax.legend(loc="upper right")
    style_axis(ax)

    # Panel C: Paired sequencing-error comparison

    ax = axes[2]

    clean = ax.bar(
        x - width / 2,
        failures["clean_qualified_infection_reads"],
        width,
        color=blue,
        label="Error-free"
    )

    noisy = ax.bar(
        x + width / 2,
        failures["noisy_qualified_infection_reads"],
        width,
        color=orange,
        label="ONT-like errors"
    )

    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(0, 5000)

    annotate(ax, clean)
    annotate(ax, noisy)

    ax.set_xticks(x, labels)
    ax.set_ylabel("Qualified infection-derived reads")
    ax.set_xlabel("Pathogen / copies per mL")
    ax.set_title("C  Sequencing-error effects", loc="left")
    ax.legend(loc="upper right")
    style_axis(ax)

    for extension in ["pdf", "png", "svg"]:
        output = args.outdir / f"benchmark_performance.{extension}"

        fig.savefig(
            output,
            dpi=300,
            bbox_inches="tight",
            pad_inches=0.12
        )

        print(f"Generated: {output}")

    plt.close(fig)


if __name__ == "__main__":
    main()
