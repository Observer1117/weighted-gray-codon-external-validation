#!/usr/bin/env python3
"""Create publication figures from frozen result tables."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR",
    "/tmp/article2_external_validation_matplotlib",
)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DATA = ROOT / "data" / "processed" / "primary_missense_snvs.csv"

COLORS = {
    "codon_metric": "#D55E00",
    "grantham": "#7A7A7A",
    "neg_blosum62": "#56B4E9",
    "neg_pam250": "#999999",
    "nucleotide_ridge": "#CC79A7",
    "protein_ridge": "#0072B2",
    "protein_plus_codon": "#C51B7D",
    "protein_plus_saturated_nt": "#009E73",
}
LABELS = {
    "codon_metric": "Fixed codon metric",
    "grantham": "Grantham",
    "neg_blosum62": "-BLOSUM62",
    "neg_pam250": "-PAM250",
    "nucleotide_ridge": "Nucleotide ridge",
    "protein_ridge": "Protein ridge",
    "protein_plus_codon": "Protein + codon",
    "protein_plus_saturated_nt": "Protein + saturated nt",
}


def style() -> None:
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "legend.fontsize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 160,
            "savefig.dpi": 320,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def save(fig: plt.Figure, stem: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        temporary = FIGURES / f"{stem}.{suffix}.part"
        final = FIGURES / f"{stem}.{suffix}"
        fig.savefig(temporary, format=suffix, bbox_inches="tight")
        temporary.replace(final)
    plt.close(fig)


def performance_figure() -> None:
    macro = pd.read_csv(RESULTS / "macro_metrics.csv")
    macro = macro[macro["split"] == "leave_gene_out"].set_index("model")
    assay = pd.read_csv(RESULTS / "metrics_by_assay.csv")
    assay = assay[assay["split"] == "leave_gene_out"].copy()
    order = [
        "codon_metric",
        "grantham",
        "neg_blosum62",
        "neg_pam250",
        "nucleotide_ridge",
        "protein_ridge",
        "protein_plus_codon",
        "protein_plus_saturated_nt",
    ]

    fig, axes = plt.subplots(2, 1, figsize=(7.2, 7.0), constrained_layout=True)
    ax = axes[0]
    values = [macro.loc[model, "spearman"] for model in order]
    y = np.arange(len(order))
    ax.barh(
        y,
        values,
        color=[COLORS[model] for model in order],
        edgecolor="white",
        linewidth=0.6,
    )
    ax.set_yticks(y, [LABELS[model] for model in order])
    ax.invert_yaxis()
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_xlabel("Macro Spearman correlation (leave-one-gene-out)")
    ax.set_xlim(-0.04, 0.29)
    for row, value in enumerate(values):
        ax.text(value + 0.006, row, f"{value:.3f}", va="center", fontsize=8)
    ax.set_title("A. External ranking performance")

    ax = axes[1]
    assay_order = [
        "BAP1_SGE",
        "BRCA1_SGE",
        "BRCA2_HAP1_SGE",
        "BRCA2_mESC_SGE",
        "DDX3X_SGE",
        "RAD51C_SGE",
        "VHL_SGE",
    ]
    models = ["codon_metric", "neg_blosum62", "protein_ridge", "protein_plus_codon"]
    offsets = [-0.18, -0.06, 0.06, 0.18]
    for model, offset in zip(models, offsets, strict=True):
        subset = assay[assay["model"] == model].set_index("assay_id")
        x = [subset.loc[item, "spearman"] for item in assay_order]
        ax.scatter(
            x,
            np.arange(len(assay_order)) + offset,
            s=28,
            color=COLORS[model],
            label=LABELS[model],
            zorder=3,
        )
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_yticks(np.arange(len(assay_order)), assay_order)
    ax.invert_yaxis()
    ax.set_xlim(-0.06, 0.43)
    ax.set_xlabel("Spearman correlation")
    ax.set_title("B. Assay-level held-out performance")
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.6)
    ax.legend(
        ncol=4,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
    )
    save(fig, "external_performance")


def incremental_and_calibration_figure() -> None:
    bootstrap = pd.read_csv(RESULTS / "site_cluster_bootstrap.csv")
    bootstrap = bootstrap[
        bootstrap["estimand"] == "delta_combined_minus_protein"
    ].copy()
    bootstrap["label"] = bootstrap["assay_id"]
    calibration_protein = pd.read_csv(
        RESULTS / "calibration_bins_protein.csv"
    )
    calibration_combined = pd.read_csv(
        RESULTS / "calibration_bins_protein_plus_codon.csv"
    )

    fig, axes = plt.subplots(1, 2, figsize=(8.0, 4.3), constrained_layout=True)
    ax = axes[0]
    y = np.arange(len(bootstrap))
    scale = 1e4
    points = bootstrap["point"].to_numpy() * scale
    lower = (bootstrap["point"] - bootstrap["interval_low"]).to_numpy() * scale
    upper = (bootstrap["interval_high"] - bootstrap["point"]).to_numpy() * scale
    ax.errorbar(
        points,
        y,
        xerr=np.vstack([lower, upper]),
        fmt="o",
        color=COLORS["protein_plus_codon"],
        ecolor="#777777",
        capsize=2.5,
        markersize=4,
        linewidth=1,
    )
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y, bootstrap["label"])
    ax.invert_yaxis()
    ax.set_xlabel(r"$10^4\,\Delta\rho$ (protein + codon minus protein)")
    ax.set_title("A. Site-cluster bootstrap")
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.6)

    ax = axes[1]
    for data, model, marker in [
        (calibration_protein, "protein_ridge", "o"),
        (calibration_combined, "protein_plus_codon", "s"),
    ]:
        ax.plot(
            data["mean_prediction"],
            data["mean_observed"],
            marker=marker,
            markersize=4,
            linewidth=1.3,
            color=COLORS[model],
            label=LABELS[model],
        )
    limits = [
        min(
            calibration_protein["mean_prediction"].min(),
            calibration_combined["mean_prediction"].min(),
            calibration_protein["mean_observed"].min(),
            calibration_combined["mean_observed"].min(),
        ),
        max(
            calibration_protein["mean_prediction"].max(),
            calibration_combined["mean_prediction"].max(),
            calibration_protein["mean_observed"].max(),
            calibration_combined["mean_observed"].max(),
        ),
    ]
    ax.plot(limits, limits, linestyle="--", color="#777777", linewidth=0.8)
    ax.set_xlabel("Mean held-out prediction")
    ax.set_ylabel("Mean observed normalized effect")
    ax.set_title("B. Continuous calibration by prediction decile")
    ax.legend(frameon=False)
    save(fig, "incremental_effect_and_calibration")


def codon_level_figure() -> None:
    table = pd.read_csv(DATA)
    summary = (
        table.groupby("codon_metric")["outcome"]
        .agg(
            count="size",
            mean="mean",
            median="median",
            q25=lambda x: x.quantile(0.25),
            q75=lambda x: x.quantile(0.75),
        )
        .reset_index()
    )
    fig, ax = plt.subplots(figsize=(7.2, 4.2), constrained_layout=True)
    x = np.arange(len(summary))
    ax.vlines(
        x,
        summary["q25"],
        summary["q75"],
        color=COLORS["codon_metric"],
        linewidth=5,
        alpha=0.55,
    )
    ax.scatter(
        x,
        summary["median"],
        color=COLORS["codon_metric"],
        s=34,
        zorder=3,
        label="Median and IQR",
    )
    ax.plot(
        x,
        summary["mean"],
        color="#222222",
        marker="x",
        linewidth=1,
        label="Mean",
    )
    ax.set_xticks(
        x,
        [
            f"{int(row.codon_metric)}\n(n={int(row.count)})"
            for row in summary.itertuples()
        ],
    )
    ax.set_xlabel("Fixed codon metric value")
    ax.set_ylabel("Normalized functional effect")
    ax.axhline(0, color="#777777", linestyle="--", linewidth=0.7)
    ax.set_title("Outcome distributions across the metric's nine attainable SNV levels")
    ax.legend(frameon=False)
    save(fig, "codon_metric_levels")


def main() -> None:
    style()
    performance_figure()
    incremental_and_calibration_figure()
    codon_level_figure()


if __name__ == "__main__":
    main()
