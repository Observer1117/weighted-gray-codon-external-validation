#!/usr/bin/env python3
"""Site-cluster uncertainty and calibration diagnostics."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DATA = ROOT / "data" / "processed" / "primary_missense_snvs.csv"
PREDICTIONS = RESULTS / "out_of_fold_predictions.csv.gz"
SEED = 20260727
REPLICATES = 2000


def rho(left: np.ndarray, right: np.ndarray) -> float:
    if len(np.unique(right)) < 2:
        return math.nan
    return float(spearmanr(left, right).statistic)


def site_bootstrap(group: pd.DataFrame, rng: np.random.Generator) -> list[dict]:
    sites = sorted(group["protein_position"].unique())
    site_indices = {
        site: group.index[group["protein_position"] == site].to_numpy()
        for site in sites
    }
    observed = group["outcome"].to_numpy(dtype=float)
    codon = group["codon_metric"].to_numpy(dtype=float)
    protein = group["protein_ridge"].to_numpy(dtype=float)
    combined = group["protein_plus_codon"].to_numpy(dtype=float)
    index_to_local = {index: local for local, index in enumerate(group.index)}
    arrays = {
        site: np.asarray([index_to_local[index] for index in indices], dtype=int)
        for site, indices in site_indices.items()
    }

    draws = {
        "codon_metric": np.empty(REPLICATES),
        "protein_ridge": np.empty(REPLICATES),
        "protein_plus_codon": np.empty(REPLICATES),
        "delta_combined_minus_protein": np.empty(REPLICATES),
    }
    for replicate in range(REPLICATES):
        sampled = rng.choice(sites, size=len(sites), replace=True)
        indices = np.concatenate([arrays[site] for site in sampled])
        codon_rho = rho(observed[indices], codon[indices])
        protein_rho = rho(observed[indices], protein[indices])
        combined_rho = rho(observed[indices], combined[indices])
        draws["codon_metric"][replicate] = codon_rho
        draws["protein_ridge"][replicate] = protein_rho
        draws["protein_plus_codon"][replicate] = combined_rho
        draws["delta_combined_minus_protein"][replicate] = (
            combined_rho - protein_rho
        )

    points = {
        "codon_metric": rho(observed, codon),
        "protein_ridge": rho(observed, protein),
        "protein_plus_codon": rho(observed, combined),
        "delta_combined_minus_protein": rho(observed, combined)
        - rho(observed, protein),
    }
    rows = []
    for estimand, values in draws.items():
        finite = values[np.isfinite(values)]
        low, high = np.quantile(finite, [0.025, 0.975])
        rows.append(
            {
                "estimand": estimand,
                "point": points[estimand],
                "bootstrap_mean": float(np.mean(finite)),
                "interval_low": float(low),
                "interval_high": float(high),
                "replicates": len(finite),
                "n_sites": len(sites),
            }
        )
    return rows


def expected_calibration_error(labels: np.ndarray, probabilities: np.ndarray) -> float:
    edges = np.linspace(0.0, 1.0, 11)
    total = len(labels)
    error = 0.0
    for index in range(10):
        if index == 9:
            keep = (probabilities >= edges[index]) & (probabilities <= edges[index + 1])
        else:
            keep = (probabilities >= edges[index]) & (probabilities < edges[index + 1])
        if keep.any():
            error += keep.sum() / total * abs(
                float(np.mean(probabilities[keep])) - float(np.mean(labels[keep]))
            )
    return error


def main() -> None:
    data = pd.read_csv(DATA).reset_index(drop=True)
    predictions = pd.read_csv(PREDICTIONS)
    predictions = predictions[predictions["split"] == "leave_gene_out"]
    key_models = ["codon_metric", "protein_ridge", "protein_plus_codon"]
    wide = (
        predictions[predictions["model"].isin(key_models)]
        .pivot(index="row_id", columns="model", values="prediction")
        .join(data[["gene", "assay_id", "protein_position", "outcome"]])
    )
    rng = np.random.default_rng(SEED)

    bootstrap_rows = []
    for (gene, assay_id), group in wide.groupby(["gene", "assay_id"], sort=True):
        for row in site_bootstrap(group, rng):
            bootstrap_rows.append(
                {"gene": gene, "assay_id": assay_id, **row}
            )
    bootstrap = pd.DataFrame(bootstrap_rows)
    bootstrap.to_csv(RESULTS / "site_cluster_bootstrap.csv", index=False)

    annotated = predictions.merge(
        data[["gene", "assay_id", "outcome"]],
        left_on="row_id",
        right_index=True,
        validate="many_to_one",
    )
    calibration_rows = []
    for (gene, assay_id, model), group in annotated[
        annotated["model"].isin(["protein_ridge", "protein_plus_codon"])
    ].groupby(["gene", "assay_id", "model"], sort=True):
        observed = group["outcome"].to_numpy(dtype=float)
        keep = (observed <= 0.3) | (observed >= 0.7)
        labels = (observed[keep] >= 0.7).astype(int)
        probabilities = group.loc[keep, "probability"].to_numpy(dtype=float)
        valid = np.isfinite(probabilities)
        labels = labels[valid]
        probabilities = probabilities[valid]
        calibration_rows.append(
            {
                "gene": gene,
                "assay_id": assay_id,
                "model": model,
                "n": len(labels),
                "prevalence": float(np.mean(labels)),
                "mean_probability": float(np.mean(probabilities)),
                "expected_calibration_error_10_bins": expected_calibration_error(
                    labels, probabilities
                ),
            }
        )
    calibration = pd.DataFrame(calibration_rows)
    calibration.to_csv(
        RESULTS / "binary_calibration_by_assay.csv", index=False
    )
    summary = {
        "site_bootstrap_replicates": REPLICATES,
        "site_bootstrap_rows": len(bootstrap),
        "maximum_absolute_point_delta": float(
            bootstrap[
                bootstrap["estimand"] == "delta_combined_minus_protein"
            ]["point"].abs().max()
        ),
        "mean_binary_ece_protein": float(
            calibration[calibration["model"] == "protein_ridge"][
                "expected_calibration_error_10_bins"
            ].mean()
        ),
        "mean_binary_ece_combined": float(
            calibration[calibration["model"] == "protein_plus_codon"][
                "expected_calibration_error_10_bins"
            ].mean()
        ),
    }
    (RESULTS / "uncertainty_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
