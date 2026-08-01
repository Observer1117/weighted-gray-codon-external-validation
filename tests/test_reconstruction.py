from __future__ import annotations

import hashlib
from pathlib import Path
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from biology import (  # noqa: E402
    STANDARD_CODE,
    codon_metric,
    grantham_exact,
    load_fasta,
    parse_simple_c_hgvs,
    phase_sq_exact,
    translate_cds,
)


class ReconstructionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.transcripts = load_fasta(ROOT / "data" / "reference" / "transcripts_cds.fasta")

    def test_standard_code(self) -> None:
        self.assertEqual(len(STANDARD_CODE), 64)
        self.assertEqual(STANDARD_CODE["ATG"], "M")
        self.assertEqual(STANDARD_CODE["TGG"], "W")
        self.assertEqual({c for c, aa in STANDARD_CODE.items() if aa == "*"}, {"TAA", "TAG", "TGA"})

    def test_hgvs_parser(self) -> None:
        parsed = parse_simple_c_hgvs("NM_000059.4:c.7436A>G")
        self.assertIsNotNone(parsed)
        self.assertEqual(parsed["position"], 7436)
        self.assertIsNone(parse_simple_c_hgvs("NM_000059.4:c.7436-2A>G"))
        self.assertIsNone(parse_simple_c_hgvs("c.7436_7438del"))

    def test_exact_phase_and_metric(self) -> None:
        self.assertEqual(phase_sq_exact("A", "G"), 2)
        self.assertEqual(phase_sq_exact("A", "T"), 4)
        self.assertEqual(codon_metric("A", "G", 1), 8)
        self.assertEqual(codon_metric("A", "T", 3), 5)

    def test_grantham_equation_reference_pairs(self) -> None:
        self.assertAlmostEqual(grantham_exact("I", "L"), 4.855, delta=0.01)
        self.assertAlmostEqual(grantham_exact("C", "W"), 214.36, delta=0.2)

    def test_all_cds_are_complete(self) -> None:
        for accession, cds in self.transcripts.items():
            with self.subTest(accession=accession):
                self.assertEqual(len(cds) % 3, 0)
                protein = translate_cds(cds)
                self.assertTrue(protein.endswith("*"))
                self.assertNotIn("*", protein[:-1])

    def test_brca2_namespaces_are_identical(self) -> None:
        left = self.transcripts["ENST00000380152.8"]
        right = self.transcripts["NM_000059.4"]
        self.assertEqual(left, right)
        self.assertEqual(
            hashlib.sha256(left.encode("ascii")).hexdigest(),
            "6a4585fe48cb975fe30eac1e509a8868df3e04d7fd0f7cbc8c01debe1e136d94",
        )


if __name__ == "__main__":
    unittest.main()
