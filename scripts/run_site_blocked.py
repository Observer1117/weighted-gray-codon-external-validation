#!/usr/bin/env python3
"""Diagnostic five-block within-assay protein-position validation."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_models import (
    evaluate_predictions,
    feature_matrices,
    fit_ridge,
    logistic_calibrator,
    select_alpha,
    write_predictions_verified,
)


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "primary_missense_snvs.csv"
RESULTS = ROOT / "results"


def contiguous_site_blocks(table: pd.DataFrame) -> np.ndarray:
    blocks = np.full(len(table), -1, dtype=int)
    for assay_id, indices in table.groupby("assay_id").groups.items():
        positions = sorted(table.loc[indices, "protein_position"].astype(int).unique())
        for block, position_chunk in enumerate(np.array_split(positions, 5)):
            mask = table.loc[indices, "protein_position"].isin(position_chunk)
            blocks[np.asarray(indices)[mask.to_numpy()]] = block
    if np.any(blocks < 0):
        raise AssertionError("not every row was assigned to a site block")
    return blocks


def main() -> None:
    table = pd.read_csv(INPUT).reset_index(drop=True)
    outcome = table["outcome"].to_numpy(dtype=float)
    matrices = feature_matrices(table)
    blocks = contiguous_site_blocks(table)
    all_indices = np.arange(len(table))

    scalar_scores = {
        "codon_metric": table["codon_metric"].to_numpy(dtype=float),
        "position_weight": table["position_weight"].to_numpy(dtype=float),
        "transversion": 1.0 - table["transition"].to_numpy(dtype=float),
        "grantham": table["grantham_exact"].to_numpy(dtype=float),
        "neg_blosum62": table["neg_blosum62"].to_numpy(dtype=float),
        "neg_pam250": table["neg_pam250"].to_numpy(dtype=float),
    }
    prediction_parts = []
    selection_rows = []
    block_rows = []

    for assay_id in sorted(table["assay_id"].unique()):
        assay_indices = all_indices[table["assay_id"].to_numpy() == assay_id]
        assay_blocks = blocks[assay_indices]
        for block in range(5):
            test = assay_indices[assay_blocks == block]
            train = assay_indices[assay_blocks != block]
            held_out = f"{assay_id}:block{block + 1}"
            if len(test) == 0:
                raise AssertionError(f"{held_out}: empty block")
            block_rows.append(
                {
                    "assay_id": assay_id,
                    "block": block + 1,
                    "n_variants": len(test),
                    "n_sites": int(table.loc[test, "protein_position"].nunique()),
                    "minimum_position": int(table.loc[test, "protein_position"].min()),
                    "maximum_position": int(table.loc[test, "protein_position"].max()),
                }
            )

            constant = np.full(len(test), float(np.mean(outcome[train])))
            calibrator = logistic_calibrator(
                np.full(len(train), float(np.mean(outcome[train]))), outcome[train]
            )
            probability = (
                calibrator.predict_proba(constant.reshape(-1, 1))[:, 1]
                if calibrator is not None
                else np.full(len(test), np.nan)
            )
            prediction_parts.append(
                pd.DataFrame(
                    {
                        "row_id": test,
                        "split": "site_blocked",
                        "held_out_group": held_out,
                        "model": "constant",
                        "prediction": constant,
                        "probability": probability,
                    }
                )
            )

            for model_name, score in scalar_scores.items():
                calibrator = logistic_calibrator(score[train], outcome[train])
                probability = (
                    calibrator.predict_proba(score[test].reshape(-1, 1))[:, 1]
                    if calibrator is not None
                    else np.full(len(test), np.nan)
                )
                prediction_parts.append(
                    pd.DataFrame(
                        {
                            "row_id": test,
                            "split": "site_blocked",
                            "held_out_group": held_out,
                            "model": model_name,
                            "prediction": score[test],
                            "probability": probability,
                        }
                    )
                )

            for model_name, matrix in matrices.items():
                selected, scores = select_alpha(
                    matrix, outcome, blocks, train
                )
                model = fit_ridge(matrix[train], outcome[train], selected)
                train_prediction = model.predict(matrix[train])
                test_prediction = model.predict(matrix[test])
                calibrator = logistic_calibrator(train_prediction, outcome[train])
                probability = (
                    calibrator.predict_proba(test_prediction.reshape(-1, 1))[:, 1]
                    if calibrator is not None
                    else np.full(len(test), np.nan)
                )
                prediction_parts.append(
                    pd.DataFrame(
                        {
                            "row_id": test,
                            "split": "site_blocked",
                            "held_out_group": held_out,
                            "model": model_name,
                            "prediction": test_prediction,
                            "probability": probability,
                        }
                    )
                )
                for alpha, score in scores.items():
                    selection_rows.append(
                        {
                            "split": "site_blocked",
                            "assay_id": assay_id,
                            "held_out_group": held_out,
                            "model": model_name,
                            "alpha": alpha,
                            "inner_macro_rmse": score,
                            "selected": int(alpha == selected),
                        }
                    )

    predictions = pd.concat(prediction_parts, ignore_index=True)
    expected_models = 11
    if len(predictions) != len(table) * expected_models:
        raise AssertionError("site-blocked prediction table is incomplete")
    if predictions.duplicated(["row_id", "model"]).any():
        raise AssertionError("site-blocked prediction table has duplicates")

    path = RESULTS / "site_blocked_predictions.csv.gz"
    write_predictions_verified(predictions, path)
    pd.DataFrame(selection_rows).to_csv(
        RESULTS / "site_blocked_alpha_selection.csv", index=False
    )
    pd.DataFrame(block_rows).to_csv(RESULTS / "site_blocks.csv", index=False)

    _, assay_metrics, gene_metrics, macro_metrics = evaluate_predictions(
        table, predictions
    )
    assay_metrics.to_csv(RESULTS / "site_blocked_metrics_by_assay.csv", index=False)
    gene_metrics.to_csv(RESULTS / "site_blocked_metrics_by_gene.csv", index=False)
    macro_metrics.to_csv(RESULTS / "site_blocked_macro_metrics.csv", index=False)
    summary = macro_metrics[
        macro_metrics["model"].isin(
            ["codon_metric", "protein_ridge", "protein_plus_codon"]
        )
    ][["model", "spearman", "rmse", "r2", "auroc", "brier"]]
    print(summary.to_json(orient="records", indent=2))


if __name__ == "__main__":
    main()
