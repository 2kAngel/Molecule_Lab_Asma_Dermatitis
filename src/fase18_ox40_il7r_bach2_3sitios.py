# -*- coding: utf-8 -*-
"""
Fase 18: Comprobación del eje raíz OX40 (TNFRSF4) / OX40L (TNFSF4) / LTB / IL7R / BACH2
en los 3 contextos humanos:
  1. Piel (GSE157194): Brote (AL_m0 vs AN_m0) y Residual Dupilumab (m3 vs AN_m0).
  2. Pulmón alérgico/asma (GSE193816): T_cells (Bln y Ag) + Epitelio AEC (OX40L/TNFSF4).
  3. Pulmón asma grave (GSE181710): CD4+ en reposo (SA vs MA) y subpoblación T_RM.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
DATA_DIR = ROOT / "data" / "asthma"

AXIS_GENES = [
    "TNFRSF4", "TNFSF4", "LTB", "TNFRSF18", "TNFRSF25",
    "IL7R", "BACH2", "IL2RA", "IL4R", "CCR4", "CCR7",
    "ADRB2", "FOXP3", "CTLA4", "PDCD1", "FABP5",
]


def run_skin(ens_to_sym: dict[str, str]) -> pd.DataFrame:
    skin = pd.read_csv(RES_DIR / "fase1_5_cicatriz_completa.csv")
    skin["symbol"] = skin["ensembl_id"].map(ens_to_sym)
    sub = skin[skin["symbol"].isin(AXIS_GENES)][
        [
            "symbol", "mean_AN_m0", "mean_AL_m0", "mean_AL_dupilumab_m3",
            "log2FC_disease_AL0_vs_AN0", "fdr_disease",
            "log2FC_residual_Dupi_vs_AN0", "fdr_residual",
        ]
    ].sort_values("log2FC_disease_AL0_vs_AN0", ascending=False)
    sub.to_csv(RES_DIR / "fase18_piel_ox40_il7r.csv", index=False)
    return sub


def run_gse193816(tcell: ad.AnnData, aec: ad.AnnData) -> pd.DataFrame:
    rows = []
    for comp_name, adata_obj in [("T_cells", tcell), ("AEC_epitelio", aec)]:
        for cond in ["Bln", "Ag"]:
            sub = adata_obj[adata_obj.obs["condition"] == cond]
            present = [g for g in AXIS_GENES if g in sub.var_names]
            mat = sub[:, present].X
            mat = mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)
            aa = (sub.obs["group"] == "AA").to_numpy()
            ac = (sub.obs["group"] == "AC").to_numpy()
            pvals, tmp = [], []
            for i, g in enumerate(present):
                v_aa = mat[aa, i]
                v_ac = mat[ac, i]
                if v_aa.std() == 0 and v_ac.std() == 0 and v_aa[0] == v_ac[0]:
                    p = 1.0
                else:
                    _, p = mannwhitneyu(v_aa, v_ac, alternative="two-sided")
                    if np.isnan(p):
                        p = 1.0
                pvals.append(p)
                tmp.append({
                    "compartment": comp_name,
                    "condition": cond,
                    "gene": g,
                    "mean_AC": round(float(v_ac.mean()), 4),
                    "mean_AA": round(float(v_aa.mean()), 4),
                    "pct_AC": round(float((v_ac > 0).mean() * 100), 1),
                    "pct_AA": round(float((v_aa > 0).mean() * 100), 1),
                    "diff_AA_minus_AC": round(float(v_aa.mean() - v_ac.mean()), 4),
                    "pval": float(p),
                })
            if pvals:
                _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
                for r, f in zip(tmp, fdrs):
                    r["fdr"] = float(f)
            rows.extend(tmp)
    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "fase18_pulmon_gse193816_ox40.csv", index=False)
    return df


def run_gse181710() -> pd.DataFrame:
    d = DATA_DIR / "GSE181710"
    ann = pd.read_csv(d / "GSE181710_sc_cd4resting_annotation.txt.gz", sep="\t")
    ann["cell_key"] = ann["cell_name"].str.replace("-", ".", regex=False)
    ann = ann.set_index("cell_key")

    target_set = set(AXIS_GENES)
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
    present = [g for g in AXIS_GENES if g in expr_norm.columns]
    merged = pd.concat([ann[["asthma", "celltype_subset"]], expr_norm[present]], axis=1)

    rows = []
    subsets = {
        "All_CD4_resting": np.ones(len(merged), dtype=bool),
        "TRM_only": merged["celltype_subset"].isin(["TRMDP", "TRMSP"]).to_numpy(),
    }
    for sub_name, mask in subsets.items():
        sub = merged[mask]
        sa = (sub["asthma"] == "SA").to_numpy()
        ma = (sub["asthma"] == "MA").to_numpy()
        pvals, tmp = [], []
        for g in present:
            v_sa = sub[g].to_numpy()[sa]
            v_ma = sub[g].to_numpy()[ma]
            if v_sa.std() == 0 and v_ma.std() == 0 and v_sa[0] == v_ma[0]:
                p = 1.0
            else:
                _, p = mannwhitneyu(v_sa, v_ma, alternative="two-sided")
                if np.isnan(p):
                    p = 1.0
            pvals.append(p)
            tmp.append({
                "subset": sub_name,
                "n_MA": int(ma.sum()),
                "n_SA": int(sa.sum()),
                "gene": g,
                "mean_MA": round(float(v_ma.mean()), 4),
                "mean_SA": round(float(v_sa.mean()), 4),
                "pct_MA": round(float((v_ma > 0).mean() * 100), 1),
                "pct_SA": round(float((v_sa > 0).mean() * 100), 1),
                "diff_SA_minus_MA": round(float(v_sa.mean() - v_ma.mean()), 4),
                "pval": float(p),
            })
        if pvals:
            _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
            for r, f in zip(tmp, fdrs):
                r["fdr"] = float(f)
        rows.extend(tmp)

    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "fase18_asma_grave_gse181710_ox40.csv", index=False)
    return df


def plot_3_sites(skin_df: pd.DataFrame, gse193_df: pd.DataFrame, gse181_df: pd.DataFrame) -> None:
    genes_plot = ["TNFRSF4", "LTB", "TNFRSF18", "IL7R", "IL2RA", "IL4R", "CCR4", "BACH2", "ADRB2", "FOXP3", "CTLA4"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.5))

    # 1. Piel
    s = skin_df[skin_df["symbol"].isin(genes_plot)].set_index("symbol").reindex(genes_plot).dropna()
    y = np.arange(len(s))
    axes[0].barh(y - 0.18, s["log2FC_disease_AL0_vs_AN0"], height=0.35, color="#c0392b", label="Brote (AL_m0 vs AN_m0)")
    axes[0].barh(y + 0.18, s["log2FC_residual_Dupi_vs_AN0"], height=0.35, color="#2980b9", label="Residual Dupi (m3)")
    axes[0].axvline(0, color="black", linewidth=0.8)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(s.index)
    axes[0].set_title("1. Piel (GSE157194)")
    axes[0].set_xlabel("log2FC vs AN_m0")
    axes[0].legend(fontsize=8)
    axes[0].grid(axis="x", alpha=0.25)

    # 2. Pulmón GSE193816 T_cells Ag
    t_ag = gse193_df[(gse193_df["compartment"] == "T_cells") & (gse193_df["condition"] == "Ag")].set_index("gene").reindex(genes_plot).dropna()
    y2 = np.arange(len(t_ag))
    c2 = ["#c0392b" if x > 0 else "#2980b9" for x in t_ag["diff_AA_minus_AC"]]
    axes[1].barh(y2, t_ag["diff_AA_minus_AC"], color=c2)
    axes[1].axvline(0, color="black", linewidth=0.8)
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels(t_ag.index)
    axes[1].set_title("2. Pulmón T_cells Ag (GSE193816)")
    axes[1].set_xlabel("Diff AA (asma) - AC (sano)")
    axes[1].grid(axis="x", alpha=0.25)

    # 3. Pulmón Asma Grave GSE181710 (All CD4 resting)
    g181 = gse181_df[gse181_df["subset"] == "All_CD4_resting"].set_index("gene").reindex(genes_plot).dropna()
    y3 = np.arange(len(g181))
    c3 = ["#c0392b" if x > 0 else "#2980b9" for x in g181["diff_SA_minus_MA"]]
    axes[2].barh(y3, g181["diff_SA_minus_MA"], color=c3)
    axes[2].axvline(0, color="black", linewidth=0.8)
    axes[2].set_yticks(y3)
    axes[2].set_yticklabels(g181.index)
    axes[2].set_title("3. Asma Grave vs Moderada (GSE181710)")
    axes[2].set_xlabel("Diff SA (grave) - MA (moderada)")
    axes[2].grid(axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(RES_DIR / "fase18_ox40_il7r_3_sitios.png", dpi=180)
    plt.close(fig)


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    aec = ad.read_h5ad(DATA_DIR / "GSE193816_AEC_data.h5ad")
    ens_to_sym = dict(zip(aec.var["gene_ids"].astype(str), aec.var_names.astype(str)))
    tcell = ad.read_h5ad(DATA_DIR / "GSE193816_t_cell_data.h5ad")

    skin_df = run_skin(ens_to_sym)
    gse193_df = run_gse193816(tcell, aec)
    gse181_df = run_gse181710()
    plot_3_sites(skin_df, gse193_df, gse181_df)

    print("=== 1. PIEL (GSE157194) ===")
    print(skin_df[["symbol", "log2FC_disease_AL0_vs_AN0", "fdr_disease", "log2FC_residual_Dupi_vs_AN0", "fdr_residual"]].to_string(index=False))

    print("\n=== 2. PULMON T_CELLS Ag (GSE193816) ===")
    print(gse193_df[(gse193_df["compartment"] == "T_cells") & (gse193_df["condition"] == "Ag")][["gene", "mean_AC", "mean_AA", "pct_AC", "pct_AA", "diff_AA_minus_AC", "fdr"]].to_string(index=False))

    print("\n=== 3. ASMA GRAVE CD4 REPOSO (GSE181710: SA vs MA) ===")
    print(gse181_df[gse181_df["subset"] == "All_CD4_resting"][["gene", "mean_MA", "mean_SA", "pct_MA", "pct_SA", "diff_SA_minus_MA", "fdr"]].to_string(index=False))


if __name__ == "__main__":
    main()
