"""Fase 12 (2A): ¿Qué apaga el freno ADRB2 en piel (GSE157194) y en linfocitos T de pulmón (GSE193816)?"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

TEST_GENES = [
    "HIF1A", "STAT3", "NFKB1", "RELB", "PPARD", "FABP5",
    "CCR4", "SELPLG", "OSMR", "KRT6A", "SERPINB4",
    "CTLA4", "FOXP3", "PDCD1", "TGFB1", "IL4R", "GATA3", "IL13",
]


def run_fase12(project_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    out_dir = project_root / "results"
    tcell = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_t_cell_data.h5ad")

    # 1. Correlación de ADRB2 en linfocitos T pulmonares (Ag)
    ag = tcell[tcell.obs["condition"] == "Ag"]
    present = ["ADRB2"] + [g for g in TEST_GENES if g in ag.var_names]
    sub = ag[:, present]
    mat = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    df = pd.DataFrame(mat, index=sub.obs_names, columns=present)

    adrb2 = df["ADRB2"].to_numpy()
    pos_mask = adrb2 > 0
    rows = []
    for g in present[1:]:
        v = df[g].to_numpy()
        rho, p = spearmanr(adrb2, v)
        rows.append(
            {
                "gene": g,
                "mean_en_ADRB2_neg": round(float(v[~pos_mask].mean()), 4),
                "mean_en_ADRB2_pos": round(float(v[pos_mask].mean()), 4),
                "ratio_pos_vs_neg": round(float((v[pos_mask].mean() + 1e-4) / (v[~pos_mask].mean() + 1e-4)), 2),
                "spearman_rho": round(float(rho), 4) if not np.isnan(rho) else 0.0,
                "pval": float(p) if not np.isnan(p) else 1.0,
            }
        )
    lung_df = pd.DataFrame(rows).sort_values("spearman_rho", ascending=True)
    lung_df.to_csv(out_dir / "fase12_adrb2_correlaciones_pulmon.csv", index=False)

    # 2. En piel (GSE157194): resumen de qué vías suben cuando ADRB2 baja (AL vs AN y Dupi vs AN)
    skin = pd.read_csv(out_dir / "fase1_5_cicatriz_completa.csv")
    aec = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_AEC_data.h5ad", backed="r")
    ens_to_sym = dict(zip(aec.var["gene_ids"].astype(str), aec.var_names.astype(str)))
    skin["symbol"] = skin["ensembl_id"].map(ens_to_sym)
    skin_sub = skin[skin["symbol"].isin(present)][
        ["symbol", "mean_AN_m0", "mean_AL_m0", "mean_AL_dupilumab_m3", "log2FC_disease_AL0_vs_AN0", "log2FC_residual_Dupi_vs_AN0", "fdr_residual"]
    ].sort_values("log2FC_disease_AL0_vs_AN0", ascending=True)
    skin_sub.to_csv(out_dir / "fase12_adrb2_vs_ejes_piel.csv", index=False)
    return lung_df, skin_sub


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    lung_df, skin_sub = run_fase12(root)
    print("\n=== FASE 12: CORRELACIÓN CON ADRB2 EN LINFOCITOS T DE PULMÓN (Ag) ===")
    print(lung_df.to_string(index=False))
    print("\n=== FASE 12: ADRB2 vs EJES EN PIEL (GSE157194) ===")
    print(skin_sub.round(3).to_string(index=False))
