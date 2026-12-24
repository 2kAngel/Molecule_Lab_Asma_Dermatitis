"""Fase 11: ¿Por qué sale en zonas concretas con el MISMO ADN? Factores locales AL vs AN en GSE157194."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

LOCAL_AXES = {
    "Microbioma_y_Antimicrobianos": [
        "DEFB4A", "DEFB4B", "DEFB103A", "PI3", "SLPI", "LCN2", "CAMP",
        "TLR2", "NOD2", "PGLYRP1", "PGLYRP2", "PGLYRP3", "PGLYRP4", "CLEC7A",
    ],
    "Neuro_Inmunologia_y_Picor": [
        "NGF", "NTRK1", "BDNF", "CALCA", "TAC1", "MRGPRX2", "TRPV1", "TRPA1",
        "IL31", "IL31RA", "OSMR", "CHRM3", "ADRB2",
    ],
    "Codigo_Postal_TRM_y_Homing": [
        "ITGAE", "ITGA1", "CD69", "CXCR6", "CCR4", "CCR8", "CCR10", "SELPLG",
        "CCL18", "CCL22", "CCL20", "CXCL9", "CXCL10",
    ],
    "Estres_Mecanico_y_Sudor": [
        "KRT6A", "KRT6B", "KRT6C", "KRT16", "KRT17", "HIF1A", "VEGFA", "AQP3", "AQP5",
    ],
}
ALL_LOCAL = [g for gs in LOCAL_AXES.values() for g in gs]
GENE_TO_LOCAL = {g: ax for ax, gs in LOCAL_AXES.items() for g in gs}


def run_fase11(project_root: Path) -> pd.DataFrame:
    out_dir = project_root / "results"
    skin_df = pd.read_csv(out_dir / "fase1_5_cicatriz_completa.csv")
    aec = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_AEC_data.h5ad", backed="r")
    ens_to_sym = dict(zip(aec.var["gene_ids"].astype(str), aec.var_names.astype(str)))
    skin_df["symbol"] = skin_df["ensembl_id"].map(ens_to_sym)

    sub = skin_df[skin_df["symbol"].isin(ALL_LOCAL)].copy()
    sub["axis"] = sub["symbol"].map(GENE_TO_LOCAL)
    sub = sub[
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

    sub.to_csv(out_dir / "fase11_factores_locales_AL_vs_AN.csv", index=False)

    # Top 20 más diferenciales entre zona con brote (AL) y zona sana (AN) del mismo paciente
    top = sub.reindex(sub["log2FC_disease_AL0_vs_AN0"].abs().sort_values(ascending=False).index).head(20)
    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    y = range(len(top))
    ax.barh([i - 0.18 for i in y], top["log2FC_disease_AL0_vs_AN0"], height=0.35, label="Brote (AL_m0 vs AN_m0)", color="#ef4444")
    ax.barh([i + 0.18 for i in y], top["log2FC_residual_Dupi_vs_AN0"], height=0.35, label="Residual Dupilumab (m3 vs AN_m0)", color="#0ea5e9")
    ax.set_yticks(list(y))
    ax.set_yticklabels([f"{r['symbol']} [{r['axis'].split('_')[0]}]" for _, r in top.iterrows()], fontsize=8.5)
    ax.invert_yaxis()
    ax.axvline(0, color="#64748b", linewidth=1)
    ax.set_xlabel("log2FC frente a piel sana del mismo paciente (AN_m0)")
    ax.set_title("¿Por qué sale en zonas concretas con el MISMO ADN? (AL vs AN en GSE157194)")
    ax.legend(); ax.grid(axis="x", alpha=0.3); plt.tight_layout()
    plt.savefig(out_dir / "fase11_factores_locales_AL_vs_AN.png", dpi=150)
    plt.close(fig)

    return sub


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_fase11(root)
    for ax_name, grp in df.groupby("axis"):
        print(f"\n=== {ax_name} ===")
        print(
            grp[["symbol", "mean_AN_m0", "mean_AL_m0", "mean_AL_dupilumab_m3", "log2FC_disease_AL0_vs_AN0", "fdr_disease", "log2FC_residual_Dupi_vs_AN0", "fdr_residual"]]
            .round(3)
            .to_string(index=False)
        )
