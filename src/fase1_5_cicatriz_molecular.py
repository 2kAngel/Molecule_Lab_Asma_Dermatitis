"""Fase 1.5: Descubrimiento de la 'cicatriz molecular' (genes enfermos que Dupilumab NO apaga)."""

from __future__ import annotations

from pathlib import Path
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests

from src.fase1_bioinformatica import load_gse157194, normalize_log2_cpm


def find_residual_disease_scar(data_dir: Path, out_dir: Path) -> pd.DataFrame:
    """Identifica genes sobreexpresados en lesión (AL_m0 vs AN_m0) que persisten tras Dupilumab (AL_m3)."""
    counts, meta = load_gse157194(data_dir)
    log_cpm = normalize_log2_cpm(counts)

    al_m0 = meta[(meta["lesion"] == "AL") & (meta["timepoint"] == "baseline (m0)")].index
    an_m0 = meta[(meta["lesion"] == "AN") & (meta["timepoint"] == "baseline (m0)")].index
    al_dupi = meta[(meta["lesion"] == "AL") & (meta["therapy"] == "dupilumab")].index
    al_cyclo = meta[(meta["lesion"] == "AL") & (meta["therapy"] == "cyclosporine")].index

    mat_al0 = log_cpm[al_m0].to_numpy()
    mat_an0 = log_cpm[an_m0].to_numpy()
    mat_dupi = log_cpm[al_dupi].to_numpy()
    mat_cyclo = log_cpm[al_cyclo].to_numpy()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, p_dis = stats.ttest_ind(mat_al0, mat_an0, axis=1, equal_var=False)
        _, p_res = stats.ttest_ind(mat_dupi, mat_an0, axis=1, equal_var=False)
        _, p_dupi_vs_al0 = stats.ttest_ind(mat_dupi, mat_al0, axis=1, equal_var=False)

    p_dis = np.where(np.isnan(p_dis), 1.0, p_dis)
    p_res = np.where(np.isnan(p_res), 1.0, p_res)
    p_dupi_vs_al0 = np.where(np.isnan(p_dupi_vs_al0), 1.0, p_dupi_vs_al0)

    _, fdr_dis, _, _ = multipletests(p_dis, method="fdr_bh")
    _, fdr_res, _, _ = multipletests(p_res, method="fdr_bh")
    _, fdr_dupi_vs_al0, _, _ = multipletests(p_dupi_vs_al0, method="fdr_bh")

    df = pd.DataFrame(
        {
            "ensembl_id": log_cpm.index,
            "mean_AN_m0": mat_an0.mean(axis=1),
            "mean_AL_m0": mat_al0.mean(axis=1),
            "mean_AL_dupilumab_m3": mat_dupi.mean(axis=1),
            "mean_AL_cyclosporine_m3": mat_cyclo.mean(axis=1),
            "log2FC_disease_AL0_vs_AN0": mat_al0.mean(axis=1) - mat_an0.mean(axis=1),
            "fdr_disease": fdr_dis,
            "log2FC_residual_Dupi_vs_AN0": mat_dupi.mean(axis=1) - mat_an0.mean(axis=1),
            "fdr_residual": fdr_res,
            "log2FC_dupi_effect_Dupi_vs_AL0": mat_dupi.mean(axis=1) - mat_al0.mean(axis=1),
            "fdr_dupi_effect": fdr_dupi_vs_al0,
        }
    ).set_index("ensembl_id")

    # Clasificación:
    # 1. Resuelto por Dupilumab: alto en enfermedad (log2FC > 0.75, FDR < 0.01) y vuelve cerca de AN_m0 (log2FC_res < 0.4)
    # 2. Cicatriz Persistente ("Molécula Malvada"): alto en enfermedad Y sigue alto tras Dupilumab (log2FC_res > 0.5, FDR_res < 0.05)
    is_disease_up = (df["log2FC_disease_AL0_vs_AN0"] > 0.75) & (df["fdr_disease"] < 0.01)
    is_residual = is_disease_up & (df["log2FC_residual_Dupi_vs_AN0"] > 0.5) & (df["fdr_residual"] < 0.05)
    is_resolved = is_disease_up & (df["log2FC_residual_Dupi_vs_AN0"] <= 0.35) & (df["fdr_dupi_effect"] < 0.05)

    df["categoria"] = "Otros"
    df.loc[is_resolved, "categoria"] = "Resuelto por Dupilumab"
    df.loc[is_residual, "categoria"] = "Cicatriz Persistente (No resuelto)"

    out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_dir / "fase1_5_cicatriz_completa.csv")

    scar_df = df[df["categoria"] == "Cicatriz Persistente (No resuelto)"].sort_values(
        "log2FC_residual_Dupi_vs_AN0", ascending=False
    )
    scar_df.to_csv(out_dir / "fase1_5_cicatriz_residual.csv")

    # Plot 2D: Eje X = Enfermedad basal (AL_m0 - AN_m0), Eje Y = Cicatriz tras Dupilumab (Dupi_m3 - AN_m0)
    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(9, 7))
    colors = {
        "Otros": "lightgrey",
        "Resuelto por Dupilumab": "#2b8cbe",
        "Cicatriz Persistente (No resuelto)": "#d7301f",
    }
    for cat in ["Otros", "Resuelto por Dupilumab", "Cicatriz Persistente (No resuelto)"]:
        sub = df[df["categoria"] == cat]
        ax.scatter(
            sub["log2FC_disease_AL0_vs_AN0"],
            sub["log2FC_residual_Dupi_vs_AN0"],
            c=colors[cat],
            alpha=0.6 if cat != "Otros" else 0.35,
            s=18 if cat != "Otros" else 10,
            label=f"{cat} (n={len(sub)})",
        )

    ax.axhline(0, color="black", linestyle="--", linewidth=0.8)
    ax.axvline(0, color="black", linestyle="--", linewidth=0.8)
    ax.plot([-2, 6], [-2, 6], color="grey", linestyle=":", linewidth=1, label="Sin efecto del fármaco (y=x)")
    ax.set_xlabel("Actividad en Enfermedad Basal: log2FC (AL_m0 vs AN_m0)")
    ax.set_ylabel("Cicatriz Residual tras Dupilumab: log2FC (Dupi_m3 vs AN_m0)")
    ax.set_title("Descubrimiento Genome-Wide: ¿Qué genes NO logra apagar Dupilumab?")
    ax.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(out_dir / "scatter_enfermedad_vs_cicatriz_dupilumab.png", dpi=150)
    plt.close(fig)

    return scar_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    scar = find_residual_disease_scar(root / "data", root / "results")
    print(f"Total genes en 'Cicatriz Persistente': {len(scar)}")
    print("\nTop 20 Ensembl IDs con mayor cicatriz residual tras Dupilumab:")
    cols = [
        "mean_AN_m0",
        "mean_AL_m0",
        "mean_AL_dupilumab_m3",
        "mean_AL_cyclosporine_m3",
        "log2FC_disease_AL0_vs_AN0",
        "log2FC_residual_Dupi_vs_AN0",
        "fdr_residual",
    ]
    print(scar[cols].head(20).to_string())
