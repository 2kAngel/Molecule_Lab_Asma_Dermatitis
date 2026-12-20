"""Tests unitarios para el módulo de Fase 2 (lógica de filtrado y ranking)."""

import unittest
import pandas as pd

from src.fase2_cribado_virtual import (
    TARGET_CATALOG,
    passes_lipinski_rule_of_five,
    rank_docking_results,
)


class TestFase2Cribado(unittest.TestCase):
    def test_target_catalog_has_stat6_and_jak1(self) -> None:
        self.assertIn("STAT6_SH2", TARGET_CATALOG)
        self.assertIn("JAK1_ATP", TARGET_CATALOG)

    def test_lipinski_filter(self) -> None:
        self.assertTrue(passes_lipinski_rule_of_five(mw=380.0, logp=2.5, hbd=2, hba=5))
        self.assertFalse(passes_lipinski_rule_of_five(mw=650.0, logp=6.2, hbd=6, hba=12))

    def test_rank_docking_results(self) -> None:
        df = pd.DataFrame(
            [
                {"name": "Mol_A", "lipinski_ok": True, "vina_kcal_mol": -7.2},
                {"name": "Mol_B", "lipinski_ok": False, "vina_kcal_mol": -9.5},
                {"name": "Mol_C", "lipinski_ok": True, "vina_kcal_mol": -8.4},
            ]
        )
        ranked = rank_docking_results(df)
        self.assertListEqual(list(ranked["name"]), ["Mol_C", "Mol_A"])


if __name__ == "__main__":
    unittest.main()
