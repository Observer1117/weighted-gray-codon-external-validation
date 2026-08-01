#!/usr/bin/env python3
"""Convert frozen result tables into LaTeX macros and compact tables."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
MANUSCRIPT = ROOT / "manuscript"


def tex(text: object) -> str:
    value = str(text)
    replacements = {
        "\\": r"\textbackslash{}",
        "_": r"\_",
        "&": r"\&",
        "%": r"\%",
        "#": r"\#",
    }
    for old, new in replacements.items():
        value = value.replace(old, new)
    return value


def value_or_dash(value: float, digits: int = 3) -> str:
    return "--" if not math.isfinite(float(value)) else f"{float(value):.{digits}f}"


def sci_tex(value: float, digits: int = 3) -> str:
    value = float(value)
    if value == 0:
        return "0"
    exponent = math.floor(math.log10(abs(value)))
    coefficient = value / (10**exponent)
    return f"{coefficient:.{digits}f}\\times10^{{{exponent}}}"


def main() -> None:
    MANUSCRIPT.mkdir(parents=True, exist_ok=True)
    data_summary = json.loads((RESULTS / "data_summary.json").read_text())
    gate = json.loads((RESULTS / "failure_gate.json").read_text())
    qc = pd.read_csv(RESULTS / "assay_qc.csv")
    assay = pd.read_csv(RESULTS / "metrics_by_assay.csv")
    gene = pd.read_csv(RESULTS / "metrics_by_gene.csv")
    macro = pd.read_csv(RESULTS / "macro_metrics.csv").set_index(["split", "model"])
    paired = pd.read_csv(RESULTS / "paired_gene_differences.csv")
    site_macro = pd.read_csv(RESULTS / "site_blocked_macro_metrics.csv").set_index(
        ["split", "model"]
    )
    bootstrap = pd.read_csv(RESULTS / "site_cluster_bootstrap.csv")
    uncertainty = json.loads((RESULTS / "uncertainty_summary.json").read_text())

    def macro_value(split: str, model: str, metric: str) -> float:
        return float(macro.loc[(split, model), metric])

    ci_low, ci_high = gate["gene_cluster_bootstrap_95_interval"]
    macros = {
        "NAssays": str(data_summary["n_assays"]),
        "NGenes": str(data_summary["n_genes"]),
        "NVariants": f"{data_summary['n_primary_missense']:,}",
        "NSites": f"{data_summary['n_unique_sites']:,}",
        "NMetricLevels": str(data_summary["n_unique_codon_metric_values"]),
        "CodonMacroRho": f"{macro_value('leave_gene_out', 'codon_metric', 'spearman'):.6f}",
        "GranthamMacroRho": f"{macro_value('leave_gene_out', 'grantham', 'spearman'):.6f}",
        "BlosumMacroRho": f"{macro_value('leave_gene_out', 'neg_blosum62', 'spearman'):.6f}",
        "PamMacroRho": f"{macro_value('leave_gene_out', 'neg_pam250', 'spearman'):.6f}",
        "ProteinMacroRho": f"{macro_value('leave_gene_out', 'protein_ridge', 'spearman'):.6f}",
        "CombinedMacroRho": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'spearman'):.6f}",
        "SaturatedMacroRho": f"{macro_value('leave_gene_out', 'protein_plus_saturated_nt', 'spearman'):.6f}",
        "DeltaGeneRho": sci_tex(gate["delta_macro_spearman_leave_gene_out"]),
        "DeltaAssayRho": sci_tex(gate["delta_macro_spearman_leave_assay_out"]),
        "DeltaCILow": sci_tex(ci_low),
        "DeltaCIHigh": sci_tex(ci_high),
        "SignFlipP": f"{gate['exact_two_sided_sign_flip_p']:.3f}",
        "PositiveGeneCount": str(gate["positive_gene_count"]),
        "RelativeRMSEChange": f"{100 * gate['relative_macro_rmse_change']:.4f}\\%",
        "ProteinRMSE": f"{macro_value('leave_gene_out', 'protein_ridge', 'rmse'):.6f}",
        "CombinedRMSE": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'rmse'):.6f}",
        "ProteinRtwo": f"{macro_value('leave_gene_out', 'protein_ridge', 'r2'):.6f}",
        "CombinedRtwo": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'r2'):.6f}",
        "ProteinAUROC": f"{macro_value('leave_gene_out', 'protein_ridge', 'auroc'):.6f}",
        "CombinedAUROC": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'auroc'):.6f}",
        "ProteinAP": f"{macro_value('leave_gene_out', 'protein_ridge', 'average_precision'):.6f}",
        "CombinedAP": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'average_precision'):.6f}",
        "ProteinBrier": f"{macro_value('leave_gene_out', 'protein_ridge', 'brier'):.6f}",
        "CombinedBrier": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'brier'):.6f}",
        "ProteinCalibrationSlope": f"{macro_value('leave_gene_out', 'protein_ridge', 'calibration_slope'):.4f}",
        "CombinedCalibrationSlope": f"{macro_value('leave_gene_out', 'protein_plus_codon', 'calibration_slope'):.4f}",
        "SiteProteinRho": f"{float(site_macro.loc[('site_blocked', 'protein_ridge'), 'spearman']):.6f}",
        "SiteCombinedRho": f"{float(site_macro.loc[('site_blocked', 'protein_plus_codon'), 'spearman']):.6f}",
        "SiteDeltaRho": sci_tex(
            float(
                site_macro.loc[
                    ("site_blocked", "protein_plus_codon"), "spearman"
                ]
                - site_macro.loc[("site_blocked", "protein_ridge"), "spearman"]
            )
        ),
        "MeanProteinECE": f"{uncertainty['mean_binary_ece_protein']:.4f}",
        "MeanCombinedECE": f"{uncertainty['mean_binary_ece_combined']:.4f}",
    }
    macro_lines = [
        f"\\newcommand{{\\{name}}}{{{value}}}" for name, value in macros.items()
    ]
    (MANUSCRIPT / "generated_macros.tex").write_text(
        "\n".join(macro_lines) + "\n", encoding="utf-8"
    )

    # Dataset/QC table.
    dataset_lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Frozen assay panel and reconstruction quality control. All syntactically eligible coding SNVs matched the declared transcript reference.}",
        r"\label{tab:datasets}",
        r"\small",
        r"\begin{tabular}{llrrrr}",
        r"\toprule",
        r"Assay & Transcript & Missense & Syn. ctrl & Stop ctrl & Mismatch \\",
        r"\midrule",
    ]
    for row in qc.sort_values("assay_id").itertuples():
        dataset_lines.append(
            f"\\texttt{{{tex(row.assay_id)}}} & "
            f"\\texttt{{{tex(row.transcript)}}} & "
            f"{int(row.n_primary_missense):,} & "
            f"{int(row.n_synonymous_controls):,} & "
            f"{int(row.n_nonsense_controls):,} & "
            f"{100 * float(row.reference_mismatch_rate):.2f}\\% \\\\"
        )
    dataset_lines.extend(
        [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    )

    # Primary model table.
    models = [
        ("codon_metric", "Fixed codon metric"),
        ("grantham", "Grantham"),
        ("neg_blosum62", "$-$BLOSUM62"),
        ("neg_pam250", "$-$PAM250"),
        ("nucleotide_ridge", "Nucleotide ridge"),
        ("protein_ridge", "Protein ridge"),
        ("protein_plus_codon", "Protein + codon"),
        ("protein_plus_saturated_nt", "Protein + saturated nt"),
    ]
    model_lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Leave-one-gene-out macro performance. RMSE and \(R^2\) are omitted for unfitted scalar ranking scores because their raw scales are not outcome-calibrated. Binary metrics use the predeclared high-confidence subset.}",
        r"\label{tab:primary-performance}",
        r"\small",
        r"\begin{tabular}{lrrrrrr}",
        r"\toprule",
        r"Model & Spearman & RMSE & \(R^2\) & AUROC & AP & Brier \\",
        r"\midrule",
    ]
    for model, label in models:
        row = macro.loc[("leave_gene_out", model)]
        model_lines.append(
            f"{label} & {row.spearman:.3f} & "
            f"{value_or_dash(row.rmse)} & {value_or_dash(row.r2)} & "
            f"{row.auroc:.3f} & {row.average_precision:.3f} & {row.brier:.3f} \\\\"
        )
    model_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table}", ""])

    # Assay correlations.
    primary_assay = assay[assay["split"] == "leave_gene_out"]
    wide = primary_assay.pivot(
        index=["assay_id", "gene"], columns="model", values="spearman"
    ).reset_index()
    assay_lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Assay-level Spearman correlations under the gene-held-out predictions.}",
        r"\label{tab:assay-rho}",
        r"\small",
        r"\begin{tabular}{llrrrr}",
        r"\toprule",
        r"Assay & Gene & Codon & \( - \)BLOSUM62 & Protein & Protein+codon \\",
        r"\midrule",
    ]
    for row in wide.sort_values("assay_id").itertuples():
        assay_lines.append(
            f"\\texttt{{{tex(row.assay_id)}}} & {tex(row.gene)} & "
            f"{row.codon_metric:.3f} & {row.neg_blosum62:.3f} & "
            f"{row.protein_ridge:.3f} & {row.protein_plus_codon:.3f} \\\\"
        )
    assay_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table}", ""])

    # Failure gates.
    gate_rows = [
        ("Macro $\\Delta\\rho\\geq0.02$", f"$\\displaystyle {sci_tex(gate['delta_macro_spearman_leave_gene_out'])}$", "Fail"),
        ("Bootstrap lower bound $>0$", f"$\\displaystyle {sci_tex(ci_low)}$", "Fail"),
        ("Positive in $\\geq5/6$ genes", f"{gate['positive_gene_count']}/6", "Fail"),
        ("RMSE worsening $\\leq2\\%$", f"{100 * gate['relative_macro_rmse_change']:.4f}\\%", "Pass"),
        ("Assay-held-out $\\Delta\\rho>0$", f"$\\displaystyle {sci_tex(gate['delta_macro_spearman_leave_assay_out'])}$", "Fail"),
    ]
    gate_lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Predeclared incremental-prediction gates for protein+codon versus protein-only. All five gates were required.}",
        r"\label{tab:gates}",
        r"\small",
        r"\begin{tabular}{lrl}",
        r"\toprule",
        r"Criterion & Observed & Decision \\",
        r"\midrule",
    ]
    for criterion, observed, decision in gate_rows:
        gate_lines.append(f"{criterion} & {observed} & \\textbf{{{decision}}} \\\\")
    gate_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table}", ""])

    # Paired gene differences.
    paired_lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Paired gene-level incremental effects. BRCA2 is the equal-weight mean of its two assays.}",
        r"\label{tab:paired}",
        r"\small",
        r"\begin{tabular}{lrrr}",
        r"\toprule",
        r"Gene & Protein \(\rho\) & Protein+codon \(\rho\) & \(\Delta\rho\) \\",
        r"\midrule",
    ]
    for row in paired.sort_values("gene").itertuples():
        paired_lines.append(
            f"{tex(row.gene)} & {row.protein_spearman:.6f} & "
            f"{row.combined_spearman:.6f} & ${sci_tex(row.delta_spearman)}$ \\\\"
        )
    paired_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table}", ""])

    # Site bootstrap appendix.
    boot = bootstrap[
        bootstrap["estimand"] == "delta_combined_minus_protein"
    ].sort_values("assay_id")
    bootstrap_lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Site-cluster bootstrap intervals for assay-level \(\Delta\rho\). Intervals are finite-panel sensitivity intervals.}",
        r"\label{tab:site-bootstrap}",
        r"\small",
        r"\begin{tabular}{lrrr}",
        r"\toprule",
        r"Assay & Point & 2.5\% & 97.5\% \\",
        r"\midrule",
    ]
    for row in boot.itertuples():
        bootstrap_lines.append(
            f"\\texttt{{{tex(row.assay_id)}}} & ${sci_tex(row.point)}$ & "
            f"${sci_tex(row.interval_low)}$ & ${sci_tex(row.interval_high)}$ \\\\"
        )
    bootstrap_lines.extend([r"\bottomrule", r"\end{tabular}", r"\end{table}", ""])

    (MANUSCRIPT / "generated_tables.tex").write_text(
        "\n".join(
            dataset_lines
            + model_lines
            + assay_lines
            + gate_lines
            + paired_lines
            + bootstrap_lines
        )
        + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
