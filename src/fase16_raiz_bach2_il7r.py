# -*- coding: utf-8 -*-
"""
Fase 16 (Opción 1 de Raíz): El puente BACH2 / IL7R entre el ADN compartido
y la caída de frenos (ADRB2, CTLA4, FOXP3) en piel (GSE157194) y pulmón (GSE193816).
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
DATA_DIR = ROOT / "data" / "asthma"

TARGET_GENES = [
    # Raíz ADN compartida (Fase 15)
    "FLG", "FLG2", "IL13", "IL4R", "IL33", "IL7R", "IL6R", "BACH2", "IL2RA",
    "TLR1", "NFKB1", "ALOX15", "PDCD1", "CCR4",
    # Frenos y eje metabólico/puente
    "ADRB2", "CTLA4", "FOXP3", "TIGIT", "TGFB1", "FABP5", "PPARD", "HIF1A", "CLDN1", "SLPI", "MSMB",
]


def analyze_skin(ens_to_sym: dict[str, str]) -> pd.DataFrame:
    skin = pd.read_csv(RES_DIR / "fase1_5_cicatriz_completa.csv")
    skin["symbol"] = skin["ensembl_id"].map(ens_to_sym)
    sub = skin[skin["symbol"].isin(TARGET_GENES)].copy()
    cols = [
        "symbol", "mean_AN_m0", "mean_AL_m0", "mean_AL_dupilumab_m3",
        "log2FC_disease_AL0_vs_AN0", "fdr_disease",
        "log2FC_residual_Dupi_vs_AN0", "fdr_residual",
    ]
    sub = sub[cols].sort_values("log2FC_disease_AL0_vs_AN0", ascending=False)
    sub.to_csv(RES_DIR / "fase16_piel_adn_frenos.csv", index=False)
    return sub


def analyze_tcells_aa_vs_ac(tcell: ad.AnnData) -> pd.DataFrame:
    rows = []
    for cond in ["Bln", "Ag"]:
        sub = tcell[tcell.obs["condition"] == cond]
        present = [g for g in TARGET_GENES if g in sub.var_names]
        mat = sub[:, present].X
        mat = mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)
        df = pd.DataFrame(mat, index=sub.obs_names, columns=present)
        aa = (sub.obs["group"] == "AA").to_numpy()
        ac = (sub.obs["group"] == "AC").to_numpy()
        pvals, tmp = [], []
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
            tmp.append({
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
    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "fase16_pulmon_tcells_AA_vs_AC.csv", index=False)
    return out


def analyze_bridge_correlations(tcell: ad.AnnData) -> pd.DataFrame:
    """Evalúa cómo se asocian BACH2 e IL7R con frenos (ADRB2/CTLA4/FOXP3/PDCD1) y daño (IL13/IL4R/CCR4/FABP5)."""
    bridge_targets = [
        "ADRB2", "CTLA4", "FOXP3", "PDCD1", "TIGIT", "TGFB1",
        "IL13", "IL4R", "CCR4", "FABP5", "HIF1A", "IL2RA", "IL6R", "BACH2", "IL7R",
    ]
    rows = []
    for cond in ["Bln", "Ag"]:
        sub = tcell[tcell.obs["condition"] == cond]
        present = [g for g in bridge_targets if g in sub.var_names]
        mat = sub[:, present].X
        mat = mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)
        df = pd.DataFrame(mat, index=sub.obs_names, columns=present)

        for driver in ["BACH2", "IL7R"]:
            if driver not in df.columns:
                continue
            d_vec = df[driver].to_numpy()
            pos = d_vec > 0
            for g in present:
                if g == driver:
                    continue
                v = df[g].to_numpy()
                rho, p = spearmanr(d_vec, v)
                rows.append({
                    "condition": cond,
                    "driver": driver,
                    "gene": g,
                    "mean_driver_neg": round(float(v[~pos].mean()), 4),
                    "mean_driver_pos": round(float(v[pos].mean()), 4),
                    "ratio_pos_vs_neg": round(float((v[pos].mean() + 1e-4) / (v[~pos].mean() + 1e-4)), 2),
                    "spearman_rho": round(float(rho), 4) if not np.isnan(rho) else 0.0,
                    "pval": float(p) if not np.isnan(p) else 1.0,
                })
    out = pd.DataFrame(rows).sort_values(["condition", "driver", "spearman_rho"], ascending=[True, True, False])
    out.to_csv(RES_DIR / "fase16_puente_bach2_il7r_correlaciones.csv", index=False)
    return out


def plot_summary(skin_df: pd.DataFrame, corr_df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

    # Panel A: Piel (AL vs AN y Residual Dupilumab vs AN)
    focus_skin = ["FLG", "FLG2", "IL7R", "IL6R", "IL2RA", "BACH2", "IL13", "IL4R", "CCR4", "ADRB2", "CTLA4", "FOXP3", "FABP5"]
    s = skin_df[skin_df["symbol"].isin(focus_skin)].set_index("symbol").reindex(focus_skin).dropna()
    y = np.arange(len(s))
    axes[0].barh(y - 0.18, s["log2FC_disease_AL0_vs_AN0"], height=0.35, color="#c0392b", label="Brote (AL_m0 vs AN_m0)")
    axes[0].barh(y + 0.18, s["log2FC_residual_Dupi_vs_AN0"], height=0.35, color="#2980b9", label="Tras Dupilumab (m3 vs AN_m0)")
    axes[0].axvline(0, color="black", linewidth=0.8)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(s.index)
    axes[0].set_xlabel("log2FC frente a piel sana (AN_m0)")
    axes[0].set_title("Piel (GSE157194): Genes raíz ADN y frenos")
    axes[0].legend(fontsize=8)
    axes[0].grid(axis="x", alpha=0.25)

    # Panel B: Correlación Spearman en linfocitos T de pulmón (Ag) para BACH2 e IL7R
    ag = corr_df[corr_df["condition"] == "Ag"]
    genes_b = ["FOXP3", "CTLA4", "IL2RA", "TIGIT", "PDCD1", "ADRB2", "IL4R", "IL13", "CCR4", "FABP5", "HIF1A"]
    piv = ag[ag["gene"].isin(genes_b)].pivot(index="gene", columns="driver", values="spearman_rho").reindex(genes_b)
    y2 = np.arange(len(piv))
    if "BACH2" in piv.columns:
        axes[1].barh(y2 - 0.18, piv["BACH2"], height=0.35, color="#27ae60", label="Correlación con BACH2")
    if "IL7R" in piv.columns:
        axes[1].barh(y2 + 0.18, piv["IL7R"], height=0.35, color="#8e44ad", label="Correlación con IL7R")
    axes[1].axvline(0, color="black", linewidth=0.8)
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels(piv.index)
    axes[1].set_xlabel("Correlación Spearman en T_cells pulmón (Ag)")
    axes[1].set_title("Pulmón (GSE193816): BACH2 vs IL7R sobre frenos y daño")
    axes[1].legend(fontsize=8)
    axes[1].grid(axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(RES_DIR / "fase16_raiz_bach2_il7r.png", dpi=180)
    plt.close(fig)


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    aec = ad.read_h5ad(DATA_DIR / "GSE193816_AEC_data.h5ad", backed="r")
    ens_to_sym = dict(zip(aec.var["gene_ids"].astype(str), aec.var_names.astype(str)))

    skin_df = analyze_skin(ens_to_sym)
    tcell = ad.read_h5ad(DATA_DIR / "GSE193816_t_cell_data.h5ad")
    tcells_df = analyze_tcells_aa_vs_ac(tcell)
    corr_df = analyze_bridge_correlations(tcell)
    plot_summary(skin_df, corr_df)

    print("=== PIEL (GSE157194): GENES RAIZ ADN + FRENOS ===")
    print(skin_df[["symbol", "log2FC_disease_AL0_vs_AN0", "fdr_disease", "log2FC_residual_Dupi_vs_AN0", "fdr_residual"]].to_string(index=False))

    print("\n=== PULMON T_CELLS (GSE193816): AA vs AC (genes clave) ===")
    key = ["BACH2", "IL7R", "IL2RA", "IL6R", "ADRB2", "CTLA4", "FOXP3", "PDCD1", "IL13", "IL4R", "CCR4", "FABP5"]
    print(tcells_df[tcells_df["gene"].isin(key)].to_string(index=False))

    print("\n=== PUENTE EN T_CELLS PULMON (Ag): BACH2 vs IL7R ===")
    print(corr_df[corr_df["condition"] == "Ag"].to_string(index=False))


if __name__ == "__main__":
    main()
