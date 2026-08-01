#!/usr/bin/env python3
"""Grouped external validation, calibration, and predeclared failure gates."""

from __future__ import annotations

import argparse
from itertools import product
import json
import math
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    mean_absolute_error,
    mean_squared_error,
    r2_score,
    roc_auc_score,
)

from biology import AA20


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "primary_missense_snvs.csv"
RESULTS = ROOT / "results"
ALPHAS = (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)
RANDOM_SEED = 20260727


def one_hot(
    values: Iterable[str], categories: tuple[str, ...]
) -> sparse.csr_matrix:
    mapping = {category: index for index, category in enumerate(categories)}
    values = list(values)
    rows = []
    cols = []
    for row, value in enumerate(values):
        column = mapping.get(str(value))
        if column is not None:
            rows.append(row)
            cols.append(column)
    data = np.ones(len(rows), dtype=np.float64)
    return sparse.csr_matrix(
        (data, (rows, cols)), shape=(len(values), len(categories)), dtype=np.float64
    )


def numeric_column(values: Iterable[float], scale: float = 1.0) -> sparse.csr_matrix:
    array = np.asarray(list(values), dtype=np.float64) / scale
    return sparse.csr_matrix(array.reshape(-1, 1))


def feature_matrices(table: pd.DataFrame) -> dict[str, sparse.csr_matrix]:
    n = len(table)
    aa_pairs = tuple(f"{left}>{right}" for left in AA20 for right in AA20 if left != right)
    window_alphabet = tuple("-" + "".join(AA20))

    protein_parts = [
        numeric_column(table["grantham_exact"], 100.0),
        numeric_column(table["neg_blosum62"], 5.0),
        numeric_column(table["neg_pam250"], 10.0),
        numeric_column(table["normalized_protein_position"]),
        numeric_column(table["terminal_distance"]),
        one_hot(table["reference_aa"], AA20),
        one_hot(table["alternate_aa"], AA20),
        one_hot(table["directed_aa_change"], aa_pairs),
    ]
    windows = table["local_window_11"].astype(str).tolist()
    for offset in range(11):
        protein_parts.append(one_hot((window[offset] for window in windows), window_alphabet))
    protein = sparse.hstack(protein_parts, format="csr")

    nt_changes = tuple(
        f"{left}>{right}" for left in "ACGT" for right in "ACGT" if left != right
    )
    positions = ("1", "2", "3")
    interactions = tuple(
        f"{position}:{change}" for position in positions for change in nt_changes
    )
    position_values = table["codon_position"].astype(int).astype(str)
    change_values = table["directed_nt_change"].astype(str)
    interaction_values = position_values + ":" + change_values
    nucleotide = sparse.hstack(
        [
            one_hot(position_values, positions),
            one_hot(change_values, nt_changes),
            one_hot(interaction_values, interactions),
        ],
        format="csr",
    )
    codon = numeric_column(table["codon_metric"], 20.0)

    matrices = {
        "nucleotide_ridge": nucleotide,
        "protein_ridge": protein,
        "protein_plus_codon": sparse.hstack([protein, codon], format="csr"),
        "protein_plus_saturated_nt": sparse.hstack(
            [protein, nucleotide], format="csr"
        ),
    }
    if any(matrix.shape[0] != n for matrix in matrices.values()):
        raise AssertionError("feature matrix row mismatch")
    return matrices


def fit_ridge(
    matrix: sparse.csr_matrix, outcome: np.ndarray, alpha: float
) -> Ridge:
    model = Ridge(
        alpha=alpha,
        fit_intercept=True,
        solver="lsqr",
        tol=1e-6,
        max_iter=5000,
    )
    model.fit(matrix, outcome)
    return model


def select_alpha(
    matrix: sparse.csr_matrix,
    outcome: np.ndarray,
    groups: np.ndarray,
    training_indices: np.ndarray,
) -> tuple[float, dict[float, float]]:
    training_groups = sorted(set(groups[training_indices]))
    scores: dict[float, list[float]] = {alpha: [] for alpha in ALPHAS}
    for validation_group in training_groups:
        validation = training_indices[groups[training_indices] == validation_group]
        inner_training = training_indices[groups[training_indices] != validation_group]
        for alpha in ALPHAS:
            model = fit_ridge(matrix[inner_training], outcome[inner_training], alpha)
            prediction = model.predict(matrix[validation])
            scores[alpha].append(
                math.sqrt(mean_squared_error(outcome[validation], prediction))
            )
    macro_scores = {alpha: float(np.mean(values)) for alpha, values in scores.items()}
    selected = min(ALPHAS, key=lambda alpha: (macro_scores[alpha], alpha))
    return selected, macro_scores


def logistic_calibrator(
    prediction: np.ndarray, outcome: np.ndarray
) -> LogisticRegression | None:
    keep = (outcome <= 0.3) | (outcome >= 0.7)
    labels = (outcome[keep] >= 0.7).astype(int)
    if keep.sum() < 20 or len(np.unique(labels)) < 2:
        return None
    model = LogisticRegression(
        C=1e6,
        solver="lbfgs",
        max_iter=2000,
        random_state=RANDOM_SEED,
    )
    model.fit(prediction[keep].reshape(-1, 1), labels)
    return model


def grouped_predictions(
    table: pd.DataFrame,
    matrices: dict[str, sparse.csr_matrix],
    split_name: str,
    group_column: str,
    selected_alphas: dict[tuple[str, str], float] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    outcome = table["outcome"].to_numpy(dtype=float)
    groups = table[group_column].astype(str).to_numpy()
    all_indices = np.arange(len(table))
    prediction_parts: list[pd.DataFrame] = []
    selection_rows: list[dict] = []

    scalar_scores = {
        "codon_metric": table["codon_metric"].to_numpy(dtype=float),
        "position_weight": table["position_weight"].to_numpy(dtype=float),
        "transversion": 1.0 - table["transition"].to_numpy(dtype=float),
        "grantham": table["grantham_exact"].to_numpy(dtype=float),
        "neg_blosum62": table["neg_blosum62"].to_numpy(dtype=float),
        "neg_pam250": table["neg_pam250"].to_numpy(dtype=float),
    }

    for held_out in sorted(set(groups)):
        test = all_indices[groups == held_out]
        train = all_indices[groups != held_out]

        # Constant and scalar scores still receive fold-specific binary
        # calibration, but no outcome-dependent continuous refitting.
        constant_prediction = np.full(len(test), float(np.mean(outcome[train])))
        constant_calibrator = logistic_calibrator(
            np.full(len(train), float(np.mean(outcome[train]))), outcome[train]
        )
        constant_probability = (
            constant_calibrator.predict_proba(constant_prediction.reshape(-1, 1))[:, 1]
            if constant_calibrator is not None
            else np.full(len(test), float(np.mean(outcome[train] >= 0.7)))
        )
        prediction_parts.append(
            pd.DataFrame(
                {
                    "row_id": test,
                    "split": split_name,
                    "held_out_group": held_out,
                    "model": "constant",
                    "prediction": constant_prediction,
                    "probability": constant_probability,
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
                        "split": split_name,
                        "held_out_group": held_out,
                        "model": model_name,
                        "prediction": score[test],
                        "probability": probability,
                    }
                )
            )

        for model_name, matrix in matrices.items():
            if selected_alphas is None:
                selected, alpha_scores = select_alpha(
                    matrix, outcome, groups, train
                )
            else:
                selected = selected_alphas[(held_out, model_name)]
                alpha_scores = {}
            model = fit_ridge(matrix[train], outcome[train], selected)
            training_prediction = model.predict(matrix[train])
            test_prediction = model.predict(matrix[test])
            calibrator = logistic_calibrator(training_prediction, outcome[train])
            probability = (
                calibrator.predict_proba(test_prediction.reshape(-1, 1))[:, 1]
                if calibrator is not None
                else np.full(len(test), np.nan)
            )
            prediction_parts.append(
                pd.DataFrame(
                    {
                        "row_id": test,
                        "split": split_name,
                        "held_out_group": held_out,
                        "model": model_name,
                        "prediction": test_prediction,
                        "probability": probability,
                    }
                )
            )
            if alpha_scores:
                for alpha, score in alpha_scores.items():
                    selection_rows.append(
                        {
                            "split": split_name,
                            "held_out_group": held_out,
                            "model": model_name,
                            "alpha": alpha,
                            "inner_macro_rmse": score,
                            "selected": int(alpha == selected),
                        }
                    )

    predictions = pd.concat(prediction_parts, ignore_index=True)
    if predictions.duplicated(["row_id", "model"]).any():
        raise AssertionError(f"{split_name}: duplicate out-of-fold predictions")
    expected_models = 1 + len(scalar_scores) + len(matrices)
    if len(predictions) != len(table) * expected_models:
        raise AssertionError(f"{split_name}: incomplete out-of-fold predictions")
    return predictions, pd.DataFrame(selection_rows)


def calibration_line(observed: np.ndarray, predicted: np.ndarray) -> tuple[float, float]:
    design = np.column_stack([np.ones(len(predicted)), predicted])
    coefficients, *_ = np.linalg.lstsq(design, observed, rcond=None)
    return float(coefficients[0]), float(coefficients[1])


def safe_spearman(observed: np.ndarray, predicted: np.ndarray) -> float:
    if len(np.unique(predicted)) < 2:
        return math.nan
    return float(spearmanr(observed, predicted).statistic)


def safe_pearson(observed: np.ndarray, predicted: np.ndarray) -> float:
    if len(np.unique(predicted)) < 2:
        return math.nan
    return float(pearsonr(observed, predicted).statistic)


def metrics_for_group(group: pd.DataFrame) -> dict:
    model_name = str(group["model"].iloc[0])
    observed = group["outcome"].to_numpy(dtype=float)
    predicted = group["prediction"].to_numpy(dtype=float)
    scalar_ranking_models = {
        "codon_metric",
        "position_weight",
        "transversion",
        "grantham",
        "neg_blosum62",
        "neg_pam250",
    }
    if model_name in scalar_ranking_models:
        intercept, slope = math.nan, math.nan
        rmse, mae, r_squared = math.nan, math.nan, math.nan
    else:
        intercept, slope = calibration_line(observed, predicted)
        rmse = math.sqrt(mean_squared_error(observed, predicted))
        mae = mean_absolute_error(observed, predicted)
        r_squared = r2_score(observed, predicted)
    result = {
        "n": len(group),
        "spearman": safe_spearman(observed, predicted),
        "pearson": safe_pearson(observed, predicted),
        "rmse": rmse,
        "mae": mae,
        "r2": r_squared,
        "calibration_intercept": intercept,
        "calibration_slope": slope,
    }
    high_confidence = (observed <= 0.3) | (observed >= 0.7)
    labels = (observed[high_confidence] >= 0.7).astype(int)
    probability = group.loc[high_confidence, "probability"].to_numpy(dtype=float)
    valid = np.isfinite(probability)
    labels = labels[valid]
    probability = probability[valid]
    result["n_binary"] = len(labels)
    result["binary_prevalence"] = float(np.mean(labels)) if len(labels) else math.nan
    if len(labels) and len(np.unique(labels)) == 2:
        result["auroc"] = roc_auc_score(labels, probability)
        result["average_precision"] = average_precision_score(labels, probability)
        result["brier"] = brier_score_loss(labels, probability)
    else:
        result["auroc"] = math.nan
        result["average_precision"] = math.nan
        result["brier"] = math.nan
    return result


def evaluate_predictions(
    table: pd.DataFrame, predictions: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    annotated = predictions.merge(
        table[
            [
                "gene",
                "assay_id",
                "outcome",
                "codon_metric",
                "protein_position",
            ]
        ],
        left_on="row_id",
        right_index=True,
        validate="many_to_one",
    )
    assay_rows = []
    for (split, model, assay_id, gene), group in annotated.groupby(
        ["split", "model", "assay_id", "gene"], sort=True
    ):
        assay_rows.append(
            {
                "split": split,
                "model": model,
                "assay_id": assay_id,
                "gene": gene,
                **metrics_for_group(group),
            }
        )
    assay_metrics = pd.DataFrame(assay_rows)

    numeric = [
        column
        for column in assay_metrics.columns
        if column not in ("split", "model", "assay_id", "gene")
    ]
    gene_metrics = (
        assay_metrics.groupby(["split", "model", "gene"], as_index=False)[numeric]
        .mean(numeric_only=True)
    )
    macro_metrics = (
        gene_metrics.groupby(["split", "model"], as_index=False)[numeric]
        .mean(numeric_only=True)
    )
    return annotated, assay_metrics, gene_metrics, macro_metrics


def bootstrap_delta(
    deltas: np.ndarray, replicates: int = 10_000
) -> tuple[float, float]:
    rng = np.random.default_rng(RANDOM_SEED)
    draws = rng.choice(deltas, size=(replicates, len(deltas)), replace=True).mean(axis=1)
    return tuple(float(x) for x in np.quantile(draws, [0.025, 0.975]))


def exact_sign_flip_p(deltas: np.ndarray) -> float:
    observed = abs(float(np.mean(deltas)))
    values = []
    for signs in product((-1.0, 1.0), repeat=len(deltas)):
        values.append(abs(float(np.mean(deltas * np.asarray(signs)))))
    return float(np.mean(np.asarray(values) >= observed - 1e-15))


def failure_gate(
    gene_metrics: pd.DataFrame,
    macro_metrics: pd.DataFrame,
) -> tuple[dict, pd.DataFrame]:
    primary = gene_metrics[gene_metrics["split"] == "leave_gene_out"]
    protein = primary[primary["model"] == "protein_ridge"].set_index("gene")
    combined = primary[primary["model"] == "protein_plus_codon"].set_index("gene")
    genes = sorted(set(protein.index) & set(combined.index))
    paired = pd.DataFrame(
        {
            "gene": genes,
            "protein_spearman": [protein.loc[g, "spearman"] for g in genes],
            "combined_spearman": [combined.loc[g, "spearman"] for g in genes],
            "protein_rmse": [protein.loc[g, "rmse"] for g in genes],
            "combined_rmse": [combined.loc[g, "rmse"] for g in genes],
        }
    )
    paired["delta_spearman"] = (
        paired["combined_spearman"] - paired["protein_spearman"]
    )
    paired["relative_rmse_change"] = (
        paired["combined_rmse"] - paired["protein_rmse"]
    ) / paired["protein_rmse"]
    deltas = paired["delta_spearman"].to_numpy(dtype=float)
    ci_low, ci_high = bootstrap_delta(deltas)

    macro = macro_metrics.set_index(["split", "model"])
    delta_gene = float(
        macro.loc[("leave_gene_out", "protein_plus_codon"), "spearman"]
        - macro.loc[("leave_gene_out", "protein_ridge"), "spearman"]
    )
    delta_assay = float(
        macro.loc[("leave_assay_out", "protein_plus_codon"), "spearman"]
        - macro.loc[("leave_assay_out", "protein_ridge"), "spearman"]
    )
    relative_rmse = float(
        (
            macro.loc[("leave_gene_out", "protein_plus_codon"), "rmse"]
            - macro.loc[("leave_gene_out", "protein_ridge"), "rmse"]
        )
        / macro.loc[("leave_gene_out", "protein_ridge"), "rmse"]
    )
    codon_macro = float(
        macro.loc[("leave_gene_out", "codon_metric"), "spearman"]
    )
    gates = {
        "delta_macro_spearman_at_least_0_02": delta_gene >= 0.02,
        "bootstrap_lower_bound_above_zero": ci_low > 0.0,
        "positive_in_at_least_five_of_six_genes": int(np.sum(deltas > 0)) >= 5,
        "rmse_not_worse_by_more_than_2pct": relative_rmse <= 0.02,
        "leave_assay_out_delta_positive": delta_assay > 0.0,
    }
    result = {
        "claim_supported": bool(all(gates.values())),
        "gates": gates,
        "delta_macro_spearman_leave_gene_out": delta_gene,
        "gene_cluster_bootstrap_95_interval": [ci_low, ci_high],
        "exact_two_sided_sign_flip_p": exact_sign_flip_p(deltas),
        "positive_gene_count": int(np.sum(deltas > 0)),
        "relative_macro_rmse_change": relative_rmse,
        "delta_macro_spearman_leave_assay_out": delta_assay,
        "codon_only_macro_spearman": codon_macro,
        "codon_only_practically_weak_below_0_10": codon_macro < 0.10,
    }
    return result, paired


def failure_analysis(
    annotated_gene: pd.DataFrame, assay_metrics: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    wide = annotated_gene.pivot(
        index="row_id", columns="model", values="prediction"
    ).rename(columns={"codon_metric": "codon_score"}).join(
        annotated_gene.drop_duplicates("row_id").set_index("row_id")[
            ["gene", "assay_id", "outcome"]
        ]
    )
    wide["protein_residual"] = wide["outcome"] - wide["protein_ridge"]
    wide["combined_residual"] = wide["outcome"] - wide["protein_plus_codon"]
    rows = []
    for (gene, assay_id), group in wide.groupby(["gene", "assay_id"]):
        rows.append(
            {
                "gene": gene,
                "assay_id": assay_id,
                "n": len(group),
                "codon_raw_spearman": safe_spearman(
                    group["outcome"].to_numpy(), group["codon_score"].to_numpy()
                ),
                "codon_vs_protein_residual_spearman": safe_spearman(
                    group["protein_residual"].to_numpy(),
                    group["codon_score"].to_numpy(),
                ),
                "protein_residual_rmse": math.sqrt(
                    float(np.mean(group["protein_residual"] ** 2))
                ),
                "combined_residual_rmse": math.sqrt(
                    float(np.mean(group["combined_residual"] ** 2))
                ),
            }
        )
    by_assay = pd.DataFrame(rows)

    levels = (
        annotated_gene.drop_duplicates("row_id")
        .groupby("codon_metric")["outcome"]
        .agg(["count", "mean", "median", "std"])
        .reset_index()
    )
    return by_assay, levels


def calibration_bins(annotated: pd.DataFrame, model: str) -> pd.DataFrame:
    subset = annotated[annotated["model"] == model].copy()
    subset["prediction_decile"] = pd.qcut(
        subset["prediction"], 10, labels=False, duplicates="drop"
    )
    return (
        subset.groupby("prediction_decile")
        .agg(
            n=("outcome", "size"),
            mean_prediction=("prediction", "mean"),
            mean_observed=("outcome", "mean"),
            sd_observed=("outcome", "std"),
        )
        .reset_index()
    )


def write_predictions_verified(table: pd.DataFrame, path: Path) -> None:
    temporary = path.with_suffix(path.suffix + ".part")
    table.to_csv(
        temporary,
        index=False,
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0},
    )
    observed = len(pd.read_csv(temporary, compression="gzip", usecols=["row_id"]))
    if observed != len(table):
        raise IOError(
            f"{path.name}: checkpoint has {observed} rows, expected {len(table)}"
        )
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--reuse-predictions",
        action="store_true",
        help="reuse the saved out-of-fold prediction checkpoint",
    )
    parser.add_argument(
        "--reuse-alpha-selection",
        action="store_true",
        help="reuse saved nested-CV alpha choices and refit outer models only",
    )
    args = parser.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)
    table = pd.read_csv(INPUT)
    table = table.reset_index(drop=True)
    matrices = feature_matrices(table)
    feature_summary = {
        name: {"rows": matrix.shape[0], "columns": matrix.shape[1], "nnz": matrix.nnz}
        for name, matrix in matrices.items()
    }
    (RESULTS / "feature_matrix_summary.json").write_text(
        json.dumps(feature_summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    prediction_path = RESULTS / "out_of_fold_predictions.csv.gz"
    selection_path = RESULTS / "ridge_alpha_selection.csv"
    if args.reuse_predictions:
        if not prediction_path.exists() or not selection_path.exists():
            raise FileNotFoundError("saved prediction checkpoint is incomplete")
        predictions = pd.read_csv(prediction_path)
        selection = pd.read_csv(selection_path)
    else:
        selected_gene = selected_assay = None
        if args.reuse_alpha_selection:
            if not selection_path.exists():
                raise FileNotFoundError("saved alpha-selection table is missing")
            selection = pd.read_csv(selection_path)
            chosen = selection[selection["selected"] == 1].copy()
            if len(chosen) != 52:
                raise ValueError(
                    f"expected 52 selected outer penalties, found {len(chosen)}"
                )
            selected_gene = {
                (str(row.held_out_group), str(row.model)): float(row.alpha)
                for row in chosen[chosen["split"] == "leave_gene_out"].itertuples()
            }
            selected_assay = {
                (str(row.held_out_group), str(row.model)): float(row.alpha)
                for row in chosen[chosen["split"] == "leave_assay_out"].itertuples()
            }
        gene_predictions, gene_selection = grouped_predictions(
            table,
            matrices,
            "leave_gene_out",
            "gene",
            selected_alphas=selected_gene,
        )
        assay_predictions, assay_selection = grouped_predictions(
            table,
            matrices,
            "leave_assay_out",
            "assay_id",
            selected_alphas=selected_assay,
        )
        predictions = pd.concat(
            [gene_predictions, assay_predictions], ignore_index=True
        )
        if not args.reuse_alpha_selection:
            selection = pd.concat(
                [gene_selection, assay_selection], ignore_index=True
            )

        # Persist the expensive out-of-fold computation before downstream
        # diagnostics. This also gives a recoverable checkpoint if a report-only
        # step fails.
        write_predictions_verified(predictions, prediction_path)
        selection.to_csv(selection_path, index=False)

    annotated, assay_metrics, gene_metrics, macro_metrics = evaluate_predictions(
        table, predictions
    )
    gate, paired = failure_gate(gene_metrics, macro_metrics)
    annotated_gene = annotated[annotated["split"] == "leave_gene_out"]
    failure_by_assay, codon_levels = failure_analysis(annotated_gene, assay_metrics)

    assay_metrics.to_csv(RESULTS / "metrics_by_assay.csv", index=False)
    gene_metrics.to_csv(RESULTS / "metrics_by_gene.csv", index=False)
    macro_metrics.to_csv(RESULTS / "macro_metrics.csv", index=False)
    paired.to_csv(RESULTS / "paired_gene_differences.csv", index=False)
    failure_by_assay.to_csv(RESULTS / "failure_analysis_by_assay.csv", index=False)
    codon_levels.to_csv(RESULTS / "codon_metric_level_outcomes.csv", index=False)
    calibration_bins(annotated_gene, "protein_ridge").to_csv(
        RESULTS / "calibration_bins_protein.csv", index=False
    )
    calibration_bins(annotated_gene, "protein_plus_codon").to_csv(
        RESULTS / "calibration_bins_protein_plus_codon.csv", index=False
    )
    (RESULTS / "failure_gate.json").write_text(
        json.dumps(gate, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    print(json.dumps({"feature_matrices": feature_summary, "failure_gate": gate}, indent=2))


if __name__ == "__main__":
    main()
