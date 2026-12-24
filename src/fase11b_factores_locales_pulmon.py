"""Fase 11B: Comprobación en pulmón asmático (GSE193816 AEC y T-cells) de los factores locales de Fase 11."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

from src.fase11_factores_locales_AL_vs_AN import ALL_LOCAL, GENE_TO_LOCAL


def _compare_sc(adata: ad.AnnData, genes: list[str], cond: str, label: str) -> pd.DataFrame:
    present = [g for g in genes if g in adata.var_names]
    sub = adata[adata.obs["condition"] == cond, present]
    mat = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    df = pd.DataFrame(mat, index=sub.obs_names, columns=present)
    aa = (sub.obs["group"] == "AA").to_numpy()
    ac = (sub.obs["group"] == "AC").to_numpy()

    rows, pvals = [], []
    for g in present:
        v_aa = df[g].to_numpy()[aa]
        v_ac = df[g].to_numpy()[ac]
        if v_aa.std() == 0 and v_ac.std() == 0 and v_aa[0] == v_ac[0]:
            p = 1.0
        else:
            _, p = mannwhitneyu(v_aa, v_ac, alternative="two-sided")
            if np.isnan(p):
                p = 1.0
        pvals.append(p)
        rows.append(
            {
                "compartimento": label,
                "condition": cond,
                "axis": GENE_TO_LOCAL.get(g, "Otro"),
                "gene": g,
                "mean_AC": round(float(v_ac.mean()), 4),
                "mean_AA": round(float(v_aa.mean()), 4),
                "pct_AC": round(float((v_ac > 0).mean() * 100), 1),
                "pct_AA": round(float((v_aa > 0).mean() * 100), 1),
                "diff_AA_AC": round(float(v_aa.mean() - v_ac.mean()), 4),
                "pval": float(p),
            }
        )
    _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
    for r, f in zip(rows, fdrs):
        r["fdr"] = float(f)
    return pd.DataFrame(rows)


def run_fase11b(project_root: Path) -> pd.DataFrame:
    aec = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_AEC_data.h5ad")
    tcell = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_t_cell_data.h5ad")

    res = pd.concat(
        [
            _compare_sc(aec, ALL_LOCAL, "Bln", "Bronquio_AEC"),
            _compare_sc(aec, ALL_LOCAL, "Ag", "Bronquio_AEC"),
            _compare_sc(tcell, ALL_LOCAL, "Bln", "Bronquio_T"),
            _compare_sc(tcell, ALL_LOCAL, "Ag", "Bronquio_T"),
        ],
        ignore_index=True,
    )
    out_csv = project_root / "results" / "fase11b_factores_locales_pulmon.csv"
    res.to_csv(out_csv, index=False)
    return res


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_fase11b(root)
    sig = df[(df["fdr"] < 0.05) & (df["diff_AA_AC"].abs() >= 0.05)].sort_values(["compartimento", "condition", "diff_AA_AC"], ascending=[True, True, False])
    print("\n=== FACTORES LOCALES SIGNIFICATIVOS EN PULMÓN ASMÁTICO (FDR < 0.05, |diff| >= 0.05) ===")
    print(sig[["compartimento", "condition", "axis", "gene", "mean_AC", "mean_AA", "pct_AC", "pct_AA", "diff_AA_AC", "fdr"]].to_string(index=False))
