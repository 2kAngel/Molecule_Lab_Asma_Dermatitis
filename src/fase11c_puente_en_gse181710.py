"""Fase 11C: Comprobación del puente Piel<->Pulmón (ADRB2, CCR4, SELPLG, HIF1A, PDCD1...) en GSE181710 (MA vs SA)."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

BRIDGE_T_GENES = [
    "ADRB2", "CCR4", "SELPLG", "CXCR6", "ITGA1", "HIF1A",
    "PDCD1", "TGFB1", "CTLA4", "FOXP3", "TIGIT",
    "STAT3", "PPARD", "LCN2", "OSMR", "CHRM3",
]


def run_fase11c(project_root: Path) -> pd.DataFrame:
    d = project_root / "data" / "asthma" / "GSE181710"
    ann = pd.read_csv(d / "GSE181710_sc_cd4resting_annotation.txt.gz", sep="\t")
    ann["cell_key"] = ann["cell_name"].str.replace("-", ".", regex=False)
    ann = ann.set_index("cell_key")

    target_set = set(BRIDGE_T_GENES)
    gene_rows: dict[str, np.ndarray] = {}
    with gzip.open(d / "GSE181710_sc_cd4resting_umi.txt.gz", "rt", encoding="utf-8", errors="ignore") as f:
        cell_cols = f.readline().rstrip("\r\n").split("\t")[1:]
        for line in f:
            tab_i = line.find("\t")
            if tab_i <= 0:
                continue
            g = line[:tab_i]
            if g in target_set:
                gene_rows[g] = np.fromstring(line[tab_i + 1 :], dtype=np.float32, sep="\t")
                if len(gene_rows) == len(target_set):
                    break

    expr_raw = pd.DataFrame(gene_rows, index=cell_cols)
    common = ann.index.intersection(expr_raw.index)
    ann = ann.loc[common].copy()
    expr_raw = expr_raw.loc[common].copy()

    lib_size = ann["nCount_RNA"].to_numpy(dtype=np.float32)[:, None]
    expr_norm = pd.DataFrame(
        np.log1p(10000.0 * expr_raw.to_numpy(dtype=np.float32) / np.maximum(lib_size, 1.0)),
        index=common,
        columns=expr_raw.columns,
    )

    present = [g for g in BRIDGE_T_GENES if g in expr_norm.columns]
    merged = pd.concat([ann[["asthma", "celltype_subset"]], expr_norm[present]], axis=1)
    trm_mask = merged["celltype_subset"].isin(["TRMDP", "TRMSP"])

    rows = []
    for scope, sub_df in [("ALL_CD4", merged), ("TRM_ONLY", merged[trm_mask])]:
        sa = sub_df[sub_df["asthma"] == "SA"]
        ma = sub_df[sub_df["asthma"] == "MA"]
        pvals, tmp = [], []
        for g in present:
            v_sa = sa[g].to_numpy()
            v_ma = ma[g].to_numpy()
            if v_sa.std() == 0 and v_ma.std() == 0 and v_sa[0] == v_ma[0]:
                p = 1.0
            else:
                _, p = mannwhitneyu(v_sa, v_ma, alternative="two-sided")
                if np.isnan(p):
                    p = 1.0
            pvals.append(p)
            tmp.append(
                {
                    "scope": scope,
                    "gene": g,
                    "mean_MA": round(float(v_ma.mean()), 4),
                    "mean_SA": round(float(v_sa.mean()), 4),
                    "pct_MA": round(float((v_ma > 0).mean() * 100), 1),
                    "pct_SA": round(float((v_sa > 0).mean() * 100), 1),
                    "diff_SA_MA": round(float(v_sa.mean() - v_ma.mean()), 4),
                    "pval": float(p),
                }
            )
        _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
        for r, f in zip(tmp, fdrs):
            r["fdr"] = float(f)
            rows.append(r)

    out_df = pd.DataFrame(rows)
    out_df.to_csv(project_root / "results" / "fase11c_puente_en_gse181710.csv", index=False)
    return out_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_fase11c(root)
    print("\n=== FASE 11C: PUENTE PIEL<->PULMÓN EN GSE181710 (MILD vs SEVERE ASTHMA) ===")
    print(df[df["scope"] == "ALL_CD4"].sort_values("diff_SA_MA", ascending=False).to_string(index=False))
    print("\n=== SOLO EN T_RM (TRMDP + TRMSP) ===")
    print(df[df["scope"] == "TRM_ONLY"].sort_values("diff_SA_MA", ascending=False).to_string(index=False))
