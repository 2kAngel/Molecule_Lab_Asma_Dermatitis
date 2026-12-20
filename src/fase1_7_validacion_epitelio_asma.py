"""Fase 1.7: Validación single-cell en epitelio bronquial humano (GSE193816_AEC_data)."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests

from src.fase1_6_validacion_asma_sc import download_and_extract_h5ad


EPITHELIAL_GENES = ["S100A8", "S100A9", "FABP5", "IL4R", "STAT6", "BCL2", "CCL26", "POSTN"]


def load_aec_expr(data_dir: Path, out_dir: Path) -> pd.DataFrame:
    """Carga la expresión de genes clave en células epiteliales bronquiales (AEC)."""
    cached_csv = out_dir / "fase1_7_asthma_aec_expr.csv"
    if cached_csv.exists():
        return pd.read_csv(cached_csv, index_col=0)

    h5ad_path = download_and_extract_h5ad(data_dir, "GSE193816_AEC_data.h5ad.gz")
    adata = ad.read_h5ad(h5ad_path)
    print(f"GSE193816 AEC: {adata.n_obs} células x {adata.n_vars} genes")
    print("Columnas obs:", list(adata.obs.columns))

    present = [g for g in EPITHELIAL_GENES if g in adata.var_names]
    print("Genes presentes:", present)

    sub = adata[:, present]
    mat = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    expr_df = pd.DataFrame(mat, index=adata.obs_names, columns=present)
    combined = pd.concat([adata.obs.copy(), expr_df], axis=1)
    out_dir.mkdir(parents=True, exist_ok=True)
    combined.to_csv(cached_csv)
    return combined


def analyze_aec_validation(data_dir: Path, out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Analiza S100A8/S100A9 y FABP5 por subtipo epitelial y Asma (AA) vs Control (AC)."""
    df = load_aec_expr(data_dir, out_dir)
    genes = [g for g in EPITHELIAL_GENES if g in df.columns]

    cell_col = "annotation" if "annotation" in df.columns else df.select_dtypes(include="object").columns[-1]
    by_subtype = df.groupby(cell_col)[genes].mean().round(3)
    by_subtype.to_csv(out_dir / "fase1_7_aec_por_subtipo.csv")

    ag_df = df[df["condition"] == "Ag"] if "condition" in df.columns else df
    aa_ag = ag_df[ag_df["group"] == "AA"]
    ac_ag = ag_df[ag_df["group"] == "AC"]

    rows = []
    for g in genes:
        v_aa = aa_ag[g].to_numpy()
        v_ac = ac_ag[g].to_numpy()
        _, pval = stats.mannwhitneyu(v_aa, v_ac, alternative="two-sided")
        rows.append(
            {
                "gen": g,
                "mean_AC_Ag": round(float(v_ac.mean()), 4),
                "mean_AA_Ag": round(float(v_aa.mean()), 4),
                "pct_pos_AC_Ag": round(float((v_ac > 0).mean() * 100), 1),
                "pct_pos_AA_Ag": round(float((v_aa > 0).mean() * 100), 1),
                "diff_AA_minus_AC": round(float(v_aa.mean() - v_ac.mean()), 4),
                "pval": float(pval),
            }
        )
    diff_df = pd.DataFrame(rows)
    _, diff_df["fdr"], _, _ = multipletests(diff_df["pval"], method="fdr_bh")
    diff_df = diff_df.sort_values("fdr").reset_index(drop=True)
    diff_df.to_csv(out_dir / "fase1_7_aec_AA_vs_AC_Ag.csv", index=False)

    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(10, 5.5))
    sns.heatmap(by_subtype, annot=True, fmt=".2f", cmap="YlOrRd", ax=ax)
    ax.set_title(f"Epitelio Bronquial Humano (GSE193816 AEC, n={len(df)} células): Media por subtipo")
    fig.tight_layout()
    fig.savefig(out_dir / "fase1_7_aec_heatmap_subtipos.png", dpi=150)
    plt.close(fig)

    melt_genes = [g for g in ("S100A8", "S100A9", "FABP5", "STAT6", "IL4R") if g in genes]
    melted = ag_df.melt(id_vars="group", value_vars=melt_genes, var_name="Gen", value_name="Expresión")
    fig, ax = plt.subplots(figsize=(9, 5))
    sns.barplot(data=melted, x="Gen", y="Expresión", hue="group", palette={"AC": "#4daf4a", "AA": "#e41a1c"}, ax=ax)
    ax.set_title("Epitelio Bronquial tras Alérgeno (Ag): Asma (AA) vs Control (AC)")
    fig.tight_layout()
    fig.savefig(out_dir / "fase1_7_aec_AA_vs_AC_Ag.png", dpi=150)
    plt.close(fig)

    return by_subtype, diff_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    sub_df, aa_ac_df = analyze_aec_validation(root / "data" / "asthma", root / "results")
    print("\n=== Media por subtipo epitelial (GSE193816 AEC) ===")
    print(sub_df.to_string())
    print("\n=== Comparación Epitelio Asma (AA) vs Control (AC) tras alérgeno (Ag) ===")
    print(aa_ac_df.to_string(index=False))
