#!/usr/bin/env python3
"""Reconstruct coding SNVs and create the frozen missense cohort."""

from __future__ import annotations

from collections import Counter
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from biology import (
    STANDARD_CODE,
    codon_metric,
    grantham_exact,
    is_transition,
    load_fasta,
    local_window,
    parse_ncbi_matrix,
    parse_simple_c_hgvs,
    translate_cds,
    POSITION_WEIGHTS,
)


ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "data" / "dataset_registry.json"
FASTA = ROOT / "data" / "reference" / "transcripts_cds.fasta"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"


def finite_number(value: object) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def pooled_control_mad(
    synonymous: np.ndarray, nonsense: np.ndarray, syn_median: float, stop_median: float
) -> float:
    deviations = np.concatenate(
        [np.abs(synonymous - syn_median), np.abs(nonsense - stop_median)]
    )
    return float(np.median(deviations))


def write_csv_verified(table: pd.DataFrame, path: Path) -> None:
    """Write atomically and verify the row count before publication."""
    temporary = path.with_suffix(path.suffix + ".part")
    table.to_csv(temporary, index=False)
    observed = sum(1 for _ in temporary.open(encoding="utf-8")) - 1
    if observed != len(table):
        raise IOError(
            f"{path.name}: wrote {observed} data lines for {len(table)} rows"
        )
    temporary.replace(path)


def assay_rows(
    assay: dict,
    cds: str,
    blosum: dict[tuple[str, str], float],
    pam: dict[tuple[str, str], float],
) -> tuple[list[dict], dict]:
    path = ROOT / "data" / "raw" / f"{assay['assay_id']}.scores.csv"
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    counts = Counter()
    rows: list[dict] = []
    protein_with_stop = translate_cds(cds)
    protein = protein_with_stop[:-1] if protein_with_stop.endswith("*") else protein_with_stop
    expected_accession = assay["transcript"]

    if len(cds) % 3:
        raise AssertionError(f"{assay['assay_id']}: CDS length is not divisible by 3")
    if not protein_with_stop.endswith("*"):
        raise AssertionError(f"{assay['assay_id']}: CDS does not terminate in stop")
    if "*" in protein:
        raise AssertionError(f"{assay['assay_id']}: internal stop in CDS")

    for source_index, record in table.iterrows():
        counts["csv_rows"] += 1
        parsed = parse_simple_c_hgvs(record.get("hgvs_nt", ""))
        if parsed is None:
            counts["excluded_non_simple_c_snv"] += 1
            continue
        counts["simple_c_snv"] += 1
        accession = parsed["accession"]
        if accession is not None and accession != expected_accession:
            counts["excluded_accession_mismatch"] += 1
            continue
        position = int(parsed["position"])
        if position < 1 or position > len(cds):
            counts["excluded_position_outside_cds"] += 1
            continue
        reference = str(parsed["reference"])
        alternate = str(parsed["alternate"])
        observed_reference = cds[position - 1]
        if reference != observed_reference:
            counts["excluded_reference_mismatch"] += 1
            continue
        counts["reference_valid_snv"] += 1

        score = finite_number(record.get("score"))
        if score is None:
            counts["excluded_nonfinite_score"] += 1
            continue
        counts["finite_score_snv"] += 1

        codon_zero = ((position - 1) // 3) * 3
        codon_position = ((position - 1) % 3) + 1
        reference_codon = cds[codon_zero : codon_zero + 3]
        alternate_codon_chars = list(reference_codon)
        alternate_codon_chars[codon_position - 1] = alternate
        alternate_codon = "".join(alternate_codon_chars)
        reference_aa = STANDARD_CODE[reference_codon]
        alternate_aa = STANDARD_CODE[alternate_codon]
        protein_position = ((position - 1) // 3) + 1

        if reference_aa == "*":
            consequence = "reference_stop"
        elif alternate_aa == "*":
            consequence = "nonsense"
        elif alternate_aa == reference_aa:
            consequence = "synonymous"
        elif protein_position == 1:
            consequence = "start_loss"
        else:
            consequence = "missense"
        counts[consequence] += 1

        result = {
            "assay_id": assay["assay_id"],
            "gene": assay["gene"],
            "urn": assay["urn"],
            "publication_doi": assay["publication_doi"],
            "transcript": expected_accession,
            "accession": record.get("accession", ""),
            "hgvs_nt": record.get("hgvs_nt", ""),
            "source_row": int(source_index) + 2,
            "score_raw": score,
            "coding_position": position,
            "protein_position": protein_position,
            "protein_length": len(protein),
            "normalized_protein_position": (
                (protein_position - 1) / (len(protein) - 1) if len(protein) > 1 else 0.0
            ),
            "terminal_distance": min(
                protein_position - 1, len(protein) - protein_position
            )
            / max(len(protein) - 1, 1),
            "reference_nt": reference,
            "alternate_nt": alternate,
            "directed_nt_change": f"{reference}>{alternate}",
            "transition": int(is_transition(reference, alternate)),
            "codon_position": codon_position,
            "position_weight": POSITION_WEIGHTS[codon_position - 1],
            "reference_codon": reference_codon,
            "alternate_codon": alternate_codon,
            "reference_aa": reference_aa,
            "alternate_aa": alternate_aa,
            "directed_aa_change": f"{reference_aa}>{alternate_aa}",
            "consequence": consequence,
        }
        if consequence == "missense":
            result.update(
                {
                    "codon_metric": codon_metric(reference, alternate, codon_position),
                    "grantham_exact": grantham_exact(reference_aa, alternate_aa),
                    "neg_blosum62": -blosum[(reference_aa, alternate_aa)],
                    "neg_pam250": -pam[(reference_aa, alternate_aa)],
                    "local_window_11": local_window(protein, protein_position, radius=5),
                }
            )
        rows.append(result)

    eligible_for_mismatch = (
        counts["reference_valid_snv"] + counts["excluded_reference_mismatch"]
    )
    counts["reference_mismatch_rate"] = (
        counts["excluded_reference_mismatch"] / eligible_for_mismatch
        if eligible_for_mismatch
        else math.nan
    )
    counts["protein_length"] = len(protein)
    counts["cds_length"] = len(cds)
    return rows, dict(counts)


def main() -> None:
    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    transcripts = load_fasta(FASTA)
    blosum = parse_ncbi_matrix(ROOT / "data" / "reference" / "BLOSUM62")
    pam = parse_ncbi_matrix(ROOT / "data" / "reference" / "PAM250")
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    all_rows: list[dict] = []
    qc_rows: list[dict] = []
    for assay in registry["assays"]:
        cds = transcripts[assay["transcript"]]
        rows, counts = assay_rows(assay, cds, blosum, pam)
        all_rows.extend(rows)
        qc_rows.append(
            {
                "assay_id": assay["assay_id"],
                "gene": assay["gene"],
                "transcript": assay["transcript"],
                **counts,
            }
        )

    reconstructed = pd.DataFrame(all_rows)
    qc = pd.DataFrame(qc_rows)

    control_rows = []
    normalized_parts = []
    for assay in registry["assays"]:
        assay_id = assay["assay_id"]
        subset = reconstructed[reconstructed["assay_id"] == assay_id].copy()
        syn = subset.loc[subset["consequence"] == "synonymous", "score_raw"].astype(float)
        stop = subset.loc[subset["consequence"] == "nonsense", "score_raw"].astype(float)
        syn_median = float(syn.median())
        stop_median = float(stop.median())
        mad = pooled_control_mad(
            syn.to_numpy(), stop.to_numpy(), syn_median, stop_median
        )
        separation = abs(syn_median - stop_median)
        orientation = "lower_is_deleterious" if syn_median > stop_median else "higher_is_deleterious"

        assay_qc = qc.loc[qc["assay_id"] == assay_id].iloc[0]
        failures = []
        missense_count = int((subset["consequence"] == "missense").sum())
        if missense_count < 200:
            failures.append("fewer_than_200_missense")
        if float(assay_qc["reference_mismatch_rate"]) > 0.01:
            failures.append("reference_mismatch_rate_above_1pct")
        if len(syn) < 20:
            failures.append("fewer_than_20_synonymous_controls")
        if len(stop) < 20:
            failures.append("fewer_than_20_nonsense_controls")
        if not math.isfinite(mad) or separation < 0.25 * mad:
            failures.append("control_medians_insufficiently_separated")
        if separation == 0:
            failures.append("zero_control_median_separation")

        control_rows.append(
            {
                "assay_id": assay_id,
                "gene": assay["gene"],
                "n_synonymous_controls": len(syn),
                "n_nonsense_controls": len(stop),
                "synonymous_median": syn_median,
                "nonsense_median": stop_median,
                "pooled_control_mad": mad,
                "median_separation": separation,
                "orientation": orientation,
                "n_primary_missense": missense_count,
                "qc_pass": int(not failures),
                "failure_reasons": ";".join(failures),
            }
        )
        if failures:
            continue
        missense = subset[subset["consequence"] == "missense"].copy()
        missense["outcome"] = (
            (syn_median - missense["score_raw"].astype(float))
            / (syn_median - stop_median)
        )
        normalized_parts.append(missense)

    controls = pd.DataFrame(control_rows)
    failed = controls.loc[controls["qc_pass"] == 0]
    if not failed.empty:
        failed.to_csv(RESULTS / "failed_assays.csv", index=False)
        raise AssertionError(
            "assays failed frozen QC: "
            + ", ".join(failed["assay_id"] + " [" + failed["failure_reasons"] + "]")
        )

    primary = pd.concat(normalized_parts, ignore_index=True)
    duplicated = primary.duplicated(["assay_id", "hgvs_nt"], keep=False)
    if duplicated.any():
        duplicates = primary.loc[duplicated, ["assay_id", "hgvs_nt", "accession"]]
        duplicates.to_csv(RESULTS / "duplicate_primary_variants.csv", index=False)
        raise AssertionError("duplicate primary HGVS variants within an assay")

    # Deterministic ordering is part of the data contract.
    reconstructed = reconstructed.sort_values(
        ["assay_id", "coding_position", "alternate_nt", "accession"]
    )
    primary = primary.sort_values(
        ["assay_id", "coding_position", "alternate_nt", "accession"]
    )
    qc = qc.merge(controls, on=["assay_id", "gene"], how="left")

    write_csv_verified(
        reconstructed, PROCESSED / "all_reconstructed_scored_snvs.csv"
    )
    write_csv_verified(primary, PROCESSED / "primary_missense_snvs.csv")
    write_csv_verified(qc, RESULTS / "assay_qc.csv")
    write_csv_verified(controls, RESULTS / "control_orientation.csv")

    summary = {
        "n_assays": int(primary["assay_id"].nunique()),
        "n_genes": int(primary["gene"].nunique()),
        "n_primary_missense": int(len(primary)),
        "n_unique_sites": int(
            primary[["gene", "protein_position"]].drop_duplicates().shape[0]
        ),
        "n_unique_aa_changes": int(primary["directed_aa_change"].nunique()),
        "n_unique_codon_metric_values": int(primary["codon_metric"].nunique()),
        "per_assay": {
            assay_id: int(count)
            for assay_id, count in primary.groupby("assay_id").size().items()
        },
        "per_gene": {
            gene: int(count) for gene, count in primary.groupby("gene").size().items()
        },
    }
    (RESULTS / "data_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
