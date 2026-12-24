"""Fase 10: Célula origen del Puente Piel<->Pulmón y Reguladores Maestros (Factores de Transcripción) compartidos."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests

BRIDGE_GENES = ["SERPINB4", "SERPINB3", "KRT6A", "KRT17", "ALOX15", "CH25H", "TNC", "HAS3", "MMP1", "MSMB", "CLDN1", "FABP5"]

MASTER_TFS = [
    # Barrera / identidad epitelial / moco
    "TP63", "GRHL1", "GRHL2", "GRHL3", "KLF4", "KLF5", "OVOL1", "OVOL2", "SPDEF", "FOXA3", "FOXA2",
    # Estrés / inflamación / xenobióticos
    "STAT3", "STAT1", "STAT6", "NFKB1", "RELA", "RELB", "AHR", "NFE2L2", "CEBPB", "CEBPD",
    "JUN", "FOS", "ATF3", "IRF1", "IRF7", "IRF9", "HIF1A",
    # Metabolismo lipídico
    "PPARG", "PPARD", "PPARA", "SREBF1", "RXRA",
]


def run_fase10(project_root: Path) -> dict[str, pd.DataFrame]:
    out_dir = project_root / "results"
    skin_df = pd.read_csv(out_dir / "fase1_5_cicatriz_completa.csv")
    aec = ad.read_h5ad(project_root / "data" / "asthma" / "GSE193816_AEC_data.h5ad")

    ens_to_sym = dict(zip(aec.var["gene_ids"].astype(str), aec.var_names.astype(str)))
    skin_df["symbol"] = skin_df["ensembl_id"].map(ens_to_sym)

    # 1. CÉLULA ORIGEN DEL PUENTE EN EPITELIO BRONQUIAL (GSE193816_AEC)
    b_present = [g for g in BRIDGE_GENES if g in aec.var_names]
    sub_b = aec[:, b_present]
    mat_b = sub_b.X.toarray() if hasattr(sub_b.X, "toarray") else np.asarray(sub_b.X)
    df_b = pd.DataFrame(mat_b, index=aec.obs_names, columns=b_present)
    df_b["annotation"] = aec.obs["annotation"].astype(str).values
    df_b["group"] = aec.obs["group"].astype(str).values
    df_b["condition"] = aec.obs["condition"].astype(str).values

    # Media por subtipo celular (en asma AA tras alérgeno Ag, donde explota el puente)
    aa_ag = df_b[(df_b["group"] == "AA") & (df_b["condition"] == "Ag")]
    origin_by_cell = aa_ag.groupby("annotation")[b_present].mean().round(3)
    # Score compuesto del puente = media(suben) - MSMB
    up_cols = [c for c in ["SERPINB4", "SERPINB3", "KRT6A", "KRT17", "CH25H"] if c in origin_by_cell.columns]
    origin_by_cell["BRIDGE_SCORE"] = (origin_by_cell[up_cols].mean(axis=1) - origin_by_cell["MSMB"]).round(3)
    origin_by_cell = origin_by_cell.sort_values("BRIDGE_SCORE", ascending=False)
    origin_by_cell.to_csv(out_dir / "fase10_celula_origen_puente.csv")

    # 2. REGULADORES MAESTROS (TFs) EN PIEL vs PULMÓN
    tfs_present = [g for g in MASTER_TFS if g in aec.var_names]
    skin_tfs = skin_df[skin_df["symbol"].isin(tfs_present)].set_index("symbol")

    sub_tf = aec[aec.obs["condition"] == "Ag", tfs_present]
    mat_tf = sub_tf.X.toarray() if hasattr(sub_tf.X, "toarray") else np.asarray(sub_tf.X)
    df_tf = pd.DataFrame(mat_tf, index=sub_tf.obs_names, columns=tfs_present)
    aa_mask = (sub_tf.obs["group"] == "AA").to_numpy()
    ac_mask = (sub_tf.obs["group"] == "AC").to_numpy()

    # Score del puente célula a célula en Ag para correlación Spearman
    b_ag = df_b.loc[sub_tf.obs_names]
    cell_bridge_score = b_ag[up_cols].mean(axis=1).to_numpy() - b_ag["MSMB"].to_numpy()

    tf_rows, pvals = [], []
    for tf in tfs_present:
        v_aa = df_tf[tf].to_numpy()[aa_mask]
        v_ac = df_tf[tf].to_numpy()[ac_mask]
        if v_aa.std() == 0 and v_ac.std() == 0:
            p = 1.0
        else:
            _, p = mannwhitneyu(v_aa, v_ac, alternative="two-sided")
            if np.isnan(p):
                p = 1.0
        pvals.append(p)
        rho, _ = spearmanr(df_tf[tf].to_numpy(), cell_bridge_score)
        s_row = skin_tfs.loc[tf] if tf in skin_tfs.index else None
        tf_rows.append(
            {
                "TF": tf,
                "skin_log2FC_dis": round(float(s_row["log2FC_disease_AL0_vs_AN0"]), 3) if s_row is not None else np.nan,
                "skin_fdr_dis": float(s_row["fdr_disease"]) if s_row is not None else np.nan,
                "skin_log2FC_dupi_res": round(float(s_row["log2FC_residual_Dupi_vs_AN0"]), 3) if s_row is not None else np.nan,
                "lung_AC": round(float(v_ac.mean()), 3),
                "lung_AA": round(float(v_aa.mean()), 3),
                "lung_diff_AA_AC": round(float(v_aa.mean() - v_ac.mean()), 3),
                "lung_pval": float(p),
                "corr_con_puente_rho": round(float(rho), 3) if not np.isnan(rho) else 0.0,
            }
        )
    _, fdrs, _, _ = multipletests(pvals, method="fdr_bh")
    for r, f in zip(tf_rows, fdrs):
        r["lung_fdr"] = float(f)

    tf_df = pd.DataFrame(tf_rows)
    tf_df["misma_direccion"] = np.sign(tf_df["skin_log2FC_dis"]) == np.sign(tf_df["lung_diff_AA_AC"])
    tf_df["ambos_sig"] = (tf_df["skin_fdr_dis"] < 0.05) & (tf_df["lung_fdr"] < 0.05) & tf_df["misma_direccion"]
    tf_df["master_score"] = (tf_df["skin_log2FC_dis"].abs().fillna(0) * tf_df["lung_diff_AA_AC"].abs() * (1 + tf_df["corr_con_puente_rho"].abs())).round(3)
    tf_df = tf_df.sort_values(["ambos_sig", "master_score"], ascending=[False, False]).reset_index(drop=True)
    tf_df.to_csv(out_dir / "fase10_reguladores_maestros.csv", index=False)

    # Heatmap célula origen
    fig, ax = plt.subplots(figsize=(10.5, 5.8))
    sns.heatmap(origin_by_cell, annot=True, fmt=".2f", cmap="YlOrRd", ax=ax)
    ax.set_title("Fase 10: Célula origen del Puente Piel <-> Pulmón en Epitelio Bronquial (AA tras Ag)")
    plt.tight_layout()
    plt.savefig(out_dir / "fase10_celula_origen_puente.png", dpi=150)
    plt.close(fig)

    return {"origin": origin_by_cell, "tfs": tf_df}


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    res = run_fase10(root)
    print("\n=== 1. CÉLULA ORIGEN DEL PUENTE EN ASMA (AA tras Ag, ordenado por BRIDGE_SCORE) ===")
    print(res["origin"].to_string())
    print("\n=== 2. REGULADORES MAESTROS COMPARTIDOS PIEL <-> PULMÓN (ambos_sig=True primero) ===")
    cols = ["TF", "skin_log2FC_dis", "skin_log2FC_dupi_res", "lung_diff_AA_AC", "lung_fdr", "corr_con_puente_rho", "ambos_sig"]
    print(res["tfs"][cols].head(18).to_string(index=False))
