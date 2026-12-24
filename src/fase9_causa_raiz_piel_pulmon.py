"""Fase 9 (Rama B): Investigación de Causa Raíz (Barrera, Alarmas, Tolerancia/Treg) y Puente Piel <-> Pulmón."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT_CAUSE_AXES = {
    "Barrera_y_Lipidos": ["FLG", "FLG2", "LOR", "IVL", "CLDN1", "CDH1", "SPINK5", "KRT1", "KRT10", "KRT16", "MUC5AC", "FABP5"],
    "Alarmas_Epiteliales": ["TSLP", "IL33", "IL25", "S100A8", "S100A9", "S100A7", "CCL26", "POSTN"],
    "Frenos_Tolerancia_Treg": ["FOXP3", "IL10", "TGFB1", "CTLA4", "TIGIT", "PDCD1", "LAG3"],
}
ALL_AXIS_GENES = [g for gs in ROOT_CAUSE_AXES.values() for g in gs]
GENE_TO_AXIS = {g: ax for ax, gs in ROOT_CAUSE_AXES.items() for g in gs}


def _sc_compare_aa_vs_ac(adata: ad.AnnData, genes: list[str], condition_val: str, label: str) -> pd.DataFrame:
    present = [g for g in genes if g in adata.var_names]
    sub = adata[adata.obs["condition"] == condition_val, present] if "condition" in adata.obs.columns else adata[:, present]
    mat = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    df = pd.DataFrame(mat, index=sub.obs_names, columns=present)
    aa_mask = (sub.obs["group"] == "AA").to_numpy()
    ac_mask = (sub.obs["group"] == "AC").to_numpy()

    rows, pvals = [], []
    for g in present:
        v_aa = df[g].to_numpy()[aa_mask]
        v_ac = df[g].to_numpy()[ac_mask]
        if v_aa.std() == 0 and v_ac.std() == 0 and v_aa[0] == v_ac[0]:
            p = 1.0
        else:
            _, p = mannwhitneyu(v_aa, v_ac, alternative="two-sided")
            if np.isnan(p):
                p = 1.0
        pvals.append(p)
        rows.append(
            {
                "dataset": label,
                "condition": condition_val,
                "axis": GENE_TO_AXIS.get(g, "Puente"),
                "gene": g,
                "mean_AC_sano": round(float(v_ac.mean()), 4),
                "mean_AA_asma": round(float(v_aa.mean()), 4),
                "pct_AC": round(float((v_ac > 0).mean() * 100), 1),
                "pct_AA": round(float((v_aa > 0).mean() * 100), 1),
                "diff_AA_minus_AC": round(float(v_aa.mean() - v_ac.mean()), 4),
                "pval": float(p),
            }
        )
    if pvals:
        _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
        for r, f in zip(rows, fdrs):
            r["fdr"] = float(f)
    return pd.DataFrame(rows)


def run_fase9_root_cause(project_root: Path) -> dict[str, pd.DataFrame]:
    out_dir = project_root / "results"
    skin_df = pd.read_csv(out_dir / "fase1_5_cicatriz_completa.csv")

    aec = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_AEC_data.h5ad")
    tcell = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_t_cell_data.h5ad")

    # Mapa Ensembl -> Símbolo usando GSE193816_AEC
    ens_to_sym = dict(zip(aec.var["gene_ids"].astype(str), aec.var_names.astype(str)))
    skin_df["symbol"] = skin_df["ensembl_id"].map(ens_to_sym)

    # 1. Ejes de Causa Raíz en Piel (AN_m0 sano vs AL_m0 dermatitis vs Dupilumab_m3)
    skin_axes = skin_df[skin_df["symbol"].isin(ALL_AXIS_GENES)].copy()
    skin_axes["axis"] = skin_axes["symbol"].map(GENE_TO_AXIS)
    skin_axes = skin_axes[
        [
            "axis",
            "symbol",
            "mean_AN_m0",
            "mean_AL_m0",
            "mean_AL_dupilumab_m3",
            "log2FC_disease_AL0_vs_AN0",
            "fdr_disease",
            "log2FC_residual_Dupi_vs_AN0",
            "fdr_residual",
        ]
    ].sort_values(["axis", "log2FC_disease_AL0_vs_AN0"], ascending=[True, False])
    skin_axes.to_csv(out_dir / "fase9_ejes_causa_raiz_piel.csv", index=False)

    # 2. Ejes en Epitelio Bronquial (AA vs AC en basal Bln y tras alérgeno Ag)
    aec_bln = _sc_compare_aa_vs_ac(aec, ALL_AXIS_GENES, "Bln", "GSE193816_AEC")
    aec_ag = _sc_compare_aa_vs_ac(aec, ALL_AXIS_GENES, "Ag", "GSE193816_AEC")
    aec_axes = pd.concat([aec_bln, aec_ag], ignore_index=True)
    aec_axes.to_csv(out_dir / "fase9_ejes_causa_raiz_pulmon_aec.csv", index=False)

    # 3. Ejes en Linfocitos T pulmonares (AA vs AC en Bln y Ag, foco en Frenos Treg)
    t_bln = _sc_compare_aa_vs_ac(tcell, ALL_AXIS_GENES, "Bln", "GSE193816_T")
    t_ag = _sc_compare_aa_vs_ac(tcell, ALL_AXIS_GENES, "Ag", "GSE193816_T")
    t_axes = pd.concat([t_bln, t_ag], ignore_index=True)
    t_axes.to_csv(out_dir / "fase9_ejes_causa_raiz_pulmon_tcells.csv", index=False)

    # 4. Puente Piel <-> Pulmón: cruzar genes fuertemente alterados en Piel (|log2FC| >= 1.0, FDR < 0.05) con AEC (AA vs AC Ag)
    skin_sig = skin_df[
        skin_df["symbol"].notna()
        & (skin_df["fdr_disease"] < 0.05)
        & (skin_df["log2FC_disease_AL0_vs_AN0"].abs() >= 1.0)
    ].copy()
    bridge_genes = [g for g in skin_sig["symbol"].unique() if g in aec.var_names]
    aec_bridge = _sc_compare_aa_vs_ac(aec, bridge_genes, "Ag", "GSE193816_AEC_Ag")
    bridge = skin_sig.merge(aec_bridge, left_on="symbol", right_on="gene", how="inner")
    bridge = bridge[bridge["fdr"] < 0.05].copy()
    bridge["misma_direccion"] = np.sign(bridge["log2FC_disease_AL0_vs_AN0"]) == np.sign(bridge["diff_AA_minus_AC"])
    bridge = bridge[bridge["misma_direccion"]].copy()
    bridge["score_puente"] = bridge["log2FC_disease_AL0_vs_AN0"].abs() * bridge["diff_AA_minus_AC"].abs()
    bridge = bridge[
        [
            "symbol",
            "mean_AN_m0",
            "mean_AL_m0",
            "mean_AL_dupilumab_m3",
            "log2FC_disease_AL0_vs_AN0",
            "log2FC_residual_Dupi_vs_AN0",
            "mean_AC_sano",
            "mean_AA_asma",
            "diff_AA_minus_AC",
            "fdr",
            "score_puente",
        ]
    ].sort_values("score_puente", ascending=False)
    bridge.to_csv(out_dir / "fase9_puente_piel_pulmon.csv", index=False)

    # Gráfica resumen de Causa Raíz (Piel vs Pulmón en los 3 ejes)
    skin_plot = skin_axes.set_index("symbol")["log2FC_disease_AL0_vs_AN0"]
    aec_plot = aec_ag.set_index("gene")["diff_AA_minus_AC"]
    t_plot = t_ag.set_index("gene")["diff_AA_minus_AC"]
    comp = pd.DataFrame(
        {
            "Piel (AL vs AN)": skin_plot,
            "Bronquio AEC (AA vs AC Ag)": aec_plot,
            "Bronquio T-cells (AA vs AC Ag)": t_plot,
        }
    ).reindex([g for g in ALL_AXIS_GENES if g in skin_plot.index])

    fig, ax = plt.subplots(figsize=(9.0, 8.2))
    sns.heatmap(comp, annot=True, fmt=".2f", cmap="coolwarm", center=0, ax=ax)
    ax.set_title("Causa Raíz: Barrera, Alarmas y Frenos (Treg) — Piel (Dermatitis) vs Pulmón (Asma)")
    plt.tight_layout()
    plt.savefig(out_dir / "fase9_causa_raiz_heatmap.png", dpi=150)
    plt.close(fig)

    return {"skin": skin_axes, "aec": aec_axes, "tcells": t_axes, "bridge": bridge}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    res = run_fase9_root_cause(root)
    print("\n=== 1. CAUSA RAÍZ EN PIEL (GSE157194) ===")
    print(res["skin"].to_string(index=False))
    print("\n=== 2. CAUSA RAÍZ EN EPITELIO BRONQUIAL (GSE193816 AEC, Ag) ===")
    print(res["aec"][res["aec"]["condition"] == "Ag"][["axis", "gene", "mean_AC_sano", "mean_AA_asma", "diff_AA_minus_AC", "fdr"]].to_string(index=False))
    print("\n=== 3. FRENOS TREG EN LINFOCITOS T PULMONARES (GSE193816 T, Bln y Ag) ===")
    t_sub = res["tcells"][res["tcells"]["axis"] == "Frenos_Tolerancia_Treg"]
    print(t_sub[["condition", "gene", "mean_AC_sano", "mean_AA_asma", "pct_AC", "pct_AA", "diff_AA_minus_AC", "fdr"]].to_string(index=False))
    print("\n=== 4. TOP 20 GENES PUENTE PIEL <-> PULMÓN (misma dirección, FDR < 0.05) ===")
    print(res["bridge"].head(20)[["symbol", "log2FC_disease_AL0_vs_AN0", "log2FC_residual_Dupi_vs_AN0", "diff_AA_minus_AC", "fdr"]].to_string(index=False))
