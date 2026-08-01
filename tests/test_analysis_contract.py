from __future__ import annotations

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
N_VARIANTS = 23_628
MODELS = {
    "constant",
    "codon_metric",
    "position_weight",
    "transversion",
    "grantham",
    "neg_blosum62",
    "neg_pam250",
    "nucleotide_ridge",
    "protein_ridge",
    "protein_plus_codon",
    "protein_plus_saturated_nt",
}


class AnalysisContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.primary = pd.read_csv(ROOT / "data" / "processed" / "primary_missense_snvs.csv")
        cls.oof = pd.read_csv(ROOT / "results" / "out_of_fold_predictions.csv.gz")
        cls.site_oof = pd.read_csv(ROOT / "results" / "site_blocked_predictions.csv.gz")

    def test_primary_cohort_contract(self) -> None:
        frame = self.primary
        self.assertEqual(len(frame), N_VARIANTS)
        self.assertEqual(frame["assay_id"].nunique(), 7)
        self.assertEqual(frame["gene"].nunique(), 6)
        self.assertEqual(
            frame[["gene", "protein_position"]].drop_duplicates().shape[0],
            3_004,
        )
        self.assertEqual(frame.duplicated(["assay_id", "hgvs_nt"]).sum(), 0)
        self.assertEqual(set(frame["consequence"]), {"missense"})
        self.assertTrue(np.isfinite(frame["outcome"]).all())
        self.assertEqual(
            set(frame["codon_metric"]),
            {2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 20.0},
        )

    def test_grouped_prediction_completeness(self) -> None:
        frame = self.oof
        self.assertEqual(set(frame["split"]), {"leave_gene_out", "leave_assay_out"})
        self.assertEqual(set(frame["model"]), MODELS)
        self.assertEqual(len(frame), N_VARIANTS * len(MODELS) * 2)
        counts = frame.groupby(["split", "model"], observed=True).size()
        self.assertTrue((counts == N_VARIANTS).all())
        self.assertEqual(set(frame["row_id"]), set(range(N_VARIANTS)))
        self.assertTrue(np.isfinite(frame["prediction"]).all())
        self.assertTrue(np.isfinite(frame["probability"]).all())

    def test_group_labels_match_held_out_rows(self) -> None:
        row_gene = self.primary["gene"].to_numpy()
        row_assay = self.primary["assay_id"].to_numpy()
        for split, expected in (
            ("leave_gene_out", row_gene),
            ("leave_assay_out", row_assay),
        ):
            one_model = (
                self.oof[
                    (self.oof["split"] == split)
                    & (self.oof["model"] == "protein_ridge")
                ]
                .sort_values("row_id")
                .reset_index(drop=True)
            )
            np.testing.assert_array_equal(one_model["held_out_group"].to_numpy(), expected)

    def test_fixed_codon_predictions_are_not_refit(self) -> None:
        expected = self.primary["codon_metric"].to_numpy()
        for split in ("leave_gene_out", "leave_assay_out"):
            actual = (
                self.oof[
                    (self.oof["split"] == split)
                    & (self.oof["model"] == "codon_metric")
                ]
                .sort_values("row_id")["prediction"]
                .to_numpy()
            )
            np.testing.assert_array_equal(actual, expected)

    def test_site_blocked_predictions_are_complete(self) -> None:
        frame = self.site_oof
        self.assertEqual(set(frame["split"]), {"site_blocked"})
        self.assertEqual(set(frame["model"]), MODELS)
        self.assertEqual(len(frame), N_VARIANTS * len(MODELS))
        self.assertTrue((frame.groupby("model", observed=True).size() == N_VARIANTS).all())
        self.assertEqual(set(frame["row_id"]), set(range(N_VARIANTS)))

    def test_failure_gate_is_frozen_and_negative(self) -> None:
        with (ROOT / "results" / "failure_gate.json").open(encoding="utf-8") as handle:
            result = json.load(handle)
        self.assertFalse(result["claim_supported"])
        self.assertAlmostEqual(
            result["delta_macro_spearman_leave_gene_out"],
            5.055683678090173e-07,
            places=15,
        )
        self.assertAlmostEqual(
            result["delta_macro_spearman_leave_assay_out"],
            -1.686014101270894e-05,
            places=15,
        )
        self.assertEqual(result["positive_gene_count"], 3)
        self.assertEqual(
            sum(bool(value) for value in result["gates"].values()),
            1,
        )

    def test_frozen_input_hashes(self) -> None:
        with (ROOT / "data" / "frozen_input_manifest.json").open(encoding="utf-8") as handle:
            manifest = json.load(handle)
        records = manifest["assays"]
        self.assertEqual(len(records), 7)
        for record in records:
            for file_key, digest_key in (
                ("metadata_file", "metadata_sha256"),
                ("scores_file", "scores_sha256"),
                ("transcript_source_file", "transcript_source_sha256"),
            ):
                path = ROOT / record[file_key]
                with self.subTest(path=path):
                    self.assertTrue(path.is_file())
                    digest = hashlib.sha256(path.read_bytes()).hexdigest()
                    self.assertEqual(digest, record[digest_key])


if __name__ == "__main__":
    unittest.main()
