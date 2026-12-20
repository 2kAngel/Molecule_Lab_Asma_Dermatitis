"""Fase 1.6: Validación single-cell en ASMA humana (GSE193816 - mucosa respiratoria)."""

from __future__ import annotations

import gzip
from pathlib import Path
import shutil

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests


TARGET_GENES = ["FABP5", "S100A8", "S100A9", "STAT6", "GATA3", "IL4R", "IL13", "CD69", "BCL2"]


def download_and_extract_h5ad(data_dir: Path, filename: str = "GSE193816_t_cell_data.h5ad.gz") -> Path:
    """Descarga y descomprime un archivo .h5ad.gz de GSE193816."""
    data_dir.mkdir(parents=True, exist_ok=True)
    gz_path = data_dir / filename
    h5ad_path = data_dir / filename.removesuffix(".gz")

    if not h5ad_path.exists():
        if not gz_path.exists():
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193816/suppl/{filename}"
            with requests.get(url, stream=True, timeout=120) as resp:
                resp.raise_for_status()
                with open(gz_path, "wb") as f:
                    shutil.copyfileobj(resp.raw, f)
        with gzip.open(gz_path, "rb") as f_in, open(h5ad_path, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
    return h5ad_path


def load_asthma_tcells_expr(data_dir: Path, out_dir: Path) -> pd.DataFrame:
    """Carga la expresión de genes clave en las 18.714 células T de GSE193816."""
    cached_csv = out_dir / "fase1_6_asthma_tcells_expr.csv"
    if cached_csv.exists():
        return pd.read_csv(cached_csv, index_col=0)

    h5ad_path = download_and_extract_h5ad(data_dir, "GSE193816_t_cell_data.h5ad.gz")
    adata = ad.read_h5ad(h5ad_path)
    present = [g for g in TARGET_GENES if g in adata.var_names]
    sub = adata[:, present]
    mat = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    expr_df = pd.DataFrame(mat, index=adata.obs_names, columns=present)
    combined = pd.concat([adata.obs.copy(), expr_df], axis=1)
    out_dir.mkdir(parents=True, exist_ok=True)
    combined.to_csv(cached_csv)
    return combined


def analyze_asthma_validation(data_dir: Path, out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Analiza expresión por subtipo T y compara Asma (AA) vs Control (AC) tras alérgeno (Ag)."""
    df = load_asthma_tcells_expr(data_dir, out_dir)
    genes = [g for g in TARGET_GENES if g in df.columns]

    # 1. Media por subtipo celular (annotation)
    by_subtype = df.groupby("annotation")[genes].mean().round(3)
    by_subtype.to_csv(out_dir / "fase1_6_asma_por_subtipo.csv")

    # 2. Comparación AA (Asma Alérgica) vs AC (Control Alérgico) tras provocación con alérgeno (Ag)
    ag_df = df[df["condition"] == "Ag"]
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
    diff_df.to_csv(out_dir / "fase1_6_asma_AA_vs_AC_Ag.csv", index=False)

    # 3. Gráficas
    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(10, 5.5))
    sns.heatmap(by_subtype, annot=True, fmt=".2f", cmap="YlOrRd", ax=ax)
    ax.set_title("Asma Humana (GSE193816, 18.714 células T de mucosa): Media por subtipo")
    fig.tight_layout()
    fig.savefig(out_dir / "fase1_6_asma_fabp5_subtipos.png", dpi=150)
    plt.close(fig)

    # Comparación AA vs AC en Th2 y Th17 + total tras alérgeno (Ag)
    focus_sub = ag_df[ag_df["annotation"].isin(["CD4 Th2 (GATA3)", "CD4 Th17 (RORA)", "CD4 T (CD40LG)", "CD4 Treg (FOXP3)"])].copy()
    fig, ax = plt.subplots(figsize=(9, 5))
    sns.barplot(data=focus_sub, x="annotation", y="FABP5", hue="group", palette={"AC": "#4daf4a", "AA": "#e41a1c"}, ax=ax)
    ax.set_title("Expresión de FABP5 tras provocación con alérgeno (Ag): Asma (AA) vs Control (AC)")
    ax.set_ylabel("Expresión normalizada de FABP5")
    ax.set_xlabel("Subtipo de linfocito T en mucosa respiratoria")
    plt.xticks(rotation=15)
    fig.tight_layout()
    fig.savefig(out_dir / "fase1_6_asma_AA_vs_AC_challenge.png", dpi=150)
    plt.close(fig)

    return by_subtype, diff_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    sub_df, aa_ac_df = analyze_asthma_validation(root / "data" / "asthma", root / "results")
    print("=== Media de expresión por subtipo T en mucosa respiratoria (GSE193816) ===")
    print(sub_df.to_string())
    print("\n=== Comparación Asma (AA) vs Control (AC) tras alérgeno (Ag) ===")
    print(aa_ac_df.to_string(index=False))
