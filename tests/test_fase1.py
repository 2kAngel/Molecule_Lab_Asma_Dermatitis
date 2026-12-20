"""Tests unitarios para el pipeline de Fase 1."""

from pathlib import Path
import unittest

from src.fase1_bioinformatica import (
    KEY_GENES,
    compute_differential_expression,
    get_paired_dupilumab_samples,
    load_gse157194,
    normalize_log2_cpm,
)


class TestFase1Bioinformatica(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.root = Path(__file__).resolve().parent.parent
        cls.counts, cls.meta = load_gse157194(cls.root / "data")
        cls.log_cpm = normalize_log2_cpm(cls.counts)

    def test_dataset_dimensions_and_alignment(self) -> None:
        self.assertEqual(self.counts.shape[1], 166)
        self.assertListEqual(list(self.counts.columns), list(self.meta.index))

    def test_paired_samples_non_empty(self) -> None:
        pairs = get_paired_dupilumab_samples(self.meta)
        self.assertGreaterEqual(len(pairs), 15)
        self.assertEqual(len(pairs["patient"].unique()), len(pairs))

    def test_differential_expression_outputs(self) -> None:
        results, _ = compute_differential_expression(self.log_cpm, self.meta)
        self.assertGreater(len(results), 10000)
        self.assertIn(KEY_GENES["STAT6"], results.index)
        self.assertIn(KEY_GENES["CCL17"], results.index)
        # CCL17 debe bajar tras dupilumab (control positivo biológico)
        ccl17_fc = results.loc[KEY_GENES["CCL17"], "log2FC_m3_vs_m0"]
        ccl17_pval = results.loc[KEY_GENES["CCL17"], "pval_paired"]
        self.assertLess(ccl17_fc, -0.5)
        self.assertLess(ccl17_pval, 0.05)


if __name__ == "__main__":
    unittest.main()
