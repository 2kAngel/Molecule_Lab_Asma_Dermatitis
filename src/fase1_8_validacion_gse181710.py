"""Fase 1.8: Validación en cohorte independiente de asma pulmonar GSE181710 (27.358 células CD4+ BAL: Mild vs Severe Asthma)."""

from __future__ import annotations

import gzip
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

KEY_GENES = [
    "FABP5",
    "FABP4",
    "BCL2",
    "CD69",
    "ITGAE",
    "STAT6",
    "GATA3",
    "IL4R",
    "IL13",
    "IL5",
    "S100A8",
    "S100A9",
    "CPT1A",
    "PPARG",
]


def run_gse181710_validation(project_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    d = project_root / "data" / "asthma" / "GSE181710"
    ann = pd.read_csv(d / "GSE181710_sc_cd4resting_annotation.txt.gz", sep="\t")
    ann["cell_key"] = ann["cell_name"].str.replace("-", ".", regex=False)
    ann = ann.set_index("cell_key")

    target_set = set(KEY_GENES)
    gene_rows: dict[str, np.ndarray] = {}
    cell_cols: list[str] = []

    with gzip.open(d / "GSE181710_sc_cd4resting_umi.txt.gz", "rt", encoding="utf-8", errors="ignore") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        cell_cols = header[1:]
        for line in f:
            tab_i = line.find("\t")
            if tab_i <= 0:
                continue
            g = line[:tab_i]
            if g in target_set:
                vals = np.fromstring(line[tab_i + 1 :], dtype=np.float32, sep="\t")
                gene_rows[g] = vals
                if len(gene_rows) == len(target_set):
                    break

    expr_raw = pd.DataFrame(gene_rows, index=cell_cols)
    common = ann.index.intersection(expr_raw.index)
    ann = ann.loc[common].copy()
    expr_raw = expr_raw.loc[common].copy()

    # Normalización estándar log1p(10,000 * UMI / nCount_RNA)
    lib_size = ann["nCount_RNA"].to_numpy(dtype=np.float32)[:, None]
    expr_norm = pd.DataFrame(
        np.log1p(10000.0 * expr_raw.to_numpy(dtype=np.float32) / np.maximum(lib_size, 1.0)),
        index=common,
        columns=expr_raw.columns,
    )

    present_genes = [g for g in KEY_GENES if g in expr_norm.columns]
    merged = pd.concat([ann[["asthma", "celltype_subset", "Donor_ID"]], expr_norm[present_genes]], axis=1)

    # 1. Media por subtipo celular (TRMDP, TRMSP, TCM, Treg, etc.)
    by_sub = merged.groupby("celltype_subset")[present_genes].mean().round(3)
    by_sub.to_csv(project_root / "results" / "fase1_8_gse181710_por_subtipo.csv")

    # 2. Comparación Severe Asthma (SA) vs Mild Asthma (MA) en todas las CD4+ y en TRM (TRMDP+TRMSP)
    trm_mask = merged["celltype_subset"].isin(["TRMDP", "TRMSP"])
    comp_rows = []
    for scope_name, sub_df in [("ALL_CD4", merged), ("TRM_ONLY", merged[trm_mask])]:
        sa = sub_df[sub_df["asthma"] == "SA"]
        ma = sub_df[sub_df["asthma"] == "MA"]
        pvals = []
        tmp = []
        for g in present_genes:
            v_sa = sa[g].to_numpy()
            v_ma = ma[g].to_numpy()
            _, p = mannwhitneyu(v_sa, v_ma, alternative="two-sided")
            pvals.append(p)
            tmp.append(
                {
                    "scope": scope_name,
                    "gene": g,
                    "mean_MA": round(float(v_ma.mean()), 4),
                    "mean_SA": round(float(v_sa.mean()), 4),
                    "pct_pos_MA": round(float((v_ma > 0).mean() * 100), 1),
                    "pct_pos_SA": round(float((v_sa > 0).mean() * 100), 1),
                    "diff_SA_minus_MA": round(float(v_sa.mean() - v_ma.mean()), 4),
                    "pval": float(p),
                }
            )
        _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
        for row, fdr in zip(tmp, fdrs):
            row["fdr"] = float(fdr)
            comp_rows.append(row)

    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(project_root / "results" / "fase1_8_gse181710_SA_vs_MA.csv", index=False)

    # Heatmap por subtipo
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    sns.heatmap(by_sub, annot=True, fmt=".2f", cmap="YlGnBu", ax=ax)
    ax.set_title("GSE181710 (27.358 CD4+ BAL en Asma): Expresión por subtipo (TRMDP/TRMSP vs TCM/Treg)")
    plt.tight_layout()
    plt.savefig(project_root / "results" / "fase1_8_gse181710_subtipos.png", dpi=150)
    plt.close(fig)

    return by_sub, comp_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    by_sub, comp_df = run_gse181710_validation(root)
    print("\n=== GSE181710 POR SUBTIPO CELULAR ===")
    print(by_sub.to_string())
    print("\n=== GSE181710 SEVERE (SA) vs MILD (MA) ASTHMA ===")
    print(comp_df.to_string(index=False))
