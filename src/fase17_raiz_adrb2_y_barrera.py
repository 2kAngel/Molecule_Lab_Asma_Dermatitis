# -*- coding: utf-8 -*-
"""
Fase 17 (Opciones 2 y 3 de Raíz):
  - Opción 2: Barrido global en linfocitos T de pulmón (GSE193816 Ag) para ver qué
    genes apagan/acompañan a ADRB2, más fármacos aprobados en OpenTargets sobre
    los interruptores raíz (ADRB2, IL7R, IL6R, IL4R).
  - Opción 3: Análisis de células madre basales del epitelio bronquial (GSE193816 AEC)
    comparando AA vs AC en barrera (FLG, CLDN1, SPINK5, SLPI, MSMB) y estrés (HIF1A,
    STAT3, SERPINB3/B4, KRT6A/16, FABP5, PPARD, ALOX15).
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
DATA_DIR = ROOT / "data" / "asthma"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"


def run_option2_adrb2_genomewide(tcell: ad.AnnData) -> pd.DataFrame:
    """Compara ADRB2+ vs ADRB2- en todo el transcriptoma de T_cells (Ag)."""
    ag = tcell[tcell.obs["condition"] == "Ag"]
    mat = ag.X.toarray() if hasattr(ag.X, "toarray") else np.asarray(ag.X)
    adrb2_idx = list(ag.var_names).index("ADRB2")
    adrb2 = mat[:, adrb2_idx]
    pos = adrb2 > 0
    neg = ~pos

    # Filtrar genes expresados en >= 5% de las células
    pct_expr = (mat > 0).mean(axis=0)
    keep_idx = np.where(pct_expr >= 0.05)[0]

    mean_pos = mat[:, keep_idx].mean(axis=0)  # placeholder replaced below
    m_pos = mat[pos][:, keep_idx].mean(axis=0)
    m_neg = mat[neg][:, keep_idx].mean(axis=0)
    diff = m_pos - m_neg
    ratio = (m_pos + 1e-4) / (m_neg + 1e-4)

    # Seleccionar top 60 más enriquecidos arriba y abajo para calcular Mann-Whitney exacto
    order = np.argsort(diff)
    sel = np.unique(np.concatenate([order[:40], order[-40:]]))
    rows = []
    for k in sel:
        g_idx = keep_idx[k]
        g = str(ag.var_names[g_idx])
        if g == "ADRB2":
            continue
        v_p = mat[pos, g_idx]
        v_n = mat[neg, g_idx]
        _, p = mannwhitneyu(v_p, v_n, alternative="two-sided")
        rows.append({
            "gene": g,
            "mean_ADRB2_neg": round(float(m_neg[k]), 4),
            "mean_ADRB2_pos": round(float(m_pos[k]), 4),
            "diff_pos_minus_neg": round(float(diff[k]), 4),
            "ratio_pos_vs_neg": round(float(ratio[k]), 3),
            "pval": float(p),
        })
    df = pd.DataFrame(rows)
    if not df.empty:
        _, df["fdr"], _, _ = multipletests(df["pval"], method="fdr_bh")
        df = df.sort_values("diff_pos_minus_neg", ascending=True)
    df.to_csv(RES_DIR / "fase17_adrb2_global_tcells.csv", index=False)
    return df


def fetch_opentargets_drugs_for_roots() -> pd.DataFrame:
    """Consulta fármacos aprobados/clínicos en OpenTargets para nodos raíz."""
    targets = {
        "ADRB2": "ENSG00000169252",
        "IL7R": "ENSG00000168685",
        "IL6R": "ENSG00000160712",
        "IL4R": "ENSG00000077238",
        "PPARD": "ENSG00000112033",
        "ALOX15": "ENSG00000161905",
    }
    query = """
    query($id: String!) {
      target(ensemblId: $id) {
        approvedSymbol
        knownDrugs(size: 15) {
          rows {
            phase
            status
            mechanismOfAction
            drug { id name maximumClinicalTrialPhase }
            disease { name }
          }
        }
      }
    }
    """
    rows = []
    for sym, ens in targets.items():
        try:
            resp = requests.post(OT_URL, json={"query": query, "variables": {"id": ens}}, timeout=20)
            data = resp.json().get("data", {}).get("target", {})
            kd = (data or {}).get("knownDrugs") or {}
            seen = set()
            for r in kd.get("rows", []):
                drug = r.get("drug") or {}
                dname = drug.get("name")
                if not dname or dname in seen:
                    continue
                seen.add(dname)
                rows.append({
                    "target": sym,
                    "drug": dname,
                    "max_phase": drug.get("maximumClinicalTrialPhase"),
                    "mechanism": r.get("mechanismOfAction"),
                    "disease_sample": (r.get("disease") or {}).get("name"),
                })
        except Exception:
            continue
    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "fase17_opentargets_farmacos_raiz.csv", index=False)
    return df


def run_option3_basal_barrier(aec: ad.AnnData) -> pd.DataFrame:
    """Analiza células basales del bronquio (AA vs AC en Bln y Ag)."""
    basal_types = [t for t in aec.obs["annotation"].unique() if "basal" in str(t).lower()]
    sub_all = aec[aec.obs["annotation"].isin(basal_types)]

    genes = [
        "FLG", "CLDN1", "SPINK5", "SLPI", "MSMB", "CDH1",
        "KRT6A", "KRT16", "KRT17", "SERPINB3", "SERPINB4",
        "HIF1A", "STAT3", "NFKB1", "RELB", "PPARD", "FABP5", "ALOX15", "IL33", "TSLP",
    ]
    present = [g for g in genes if g in sub_all.var_names]
    rows = []
    for cond in ["Bln", "Ag"]:
        sub = sub_all[sub_all.obs["condition"] == cond, present]
        mat = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
        aa = (sub.obs["group"] == "AA").to_numpy()
        ac = (sub.obs["group"] == "AC").to_numpy()
        pvals, tmp = [], []
        for idx, g in enumerate(present):
            v_aa = mat[aa, idx]
            v_ac = mat[ac, idx]
            if v_aa.std() == 0 and v_ac.std() == 0 and v_aa[0] == v_ac[0]:
                p = 1.0
            else:
                _, p = mannwhitneyu(v_aa, v_ac, alternative="two-sided")
                if np.isnan(p):
                    p = 1.0
            pvals.append(p)
            tmp.append({
                "condition": cond,
                "n_AC": int(ac.sum()),
                "n_AA": int(aa.sum()),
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
    df.to_csv(RES_DIR / "fase17_basal_barrera_pulmon.csv", index=False)
    return df


def plot_option3(basal_df: pd.DataFrame) -> None:
    ag = basal_df[basal_df["condition"] == "Ag"].sort_values("diff_AA_minus_AC")
    if ag.empty:
        return
    fig, ax = plt.subplots(figsize=(9, 6))
    colors = ["#2980b9" if x < 0 else "#c0392b" for x in ag["diff_AA_minus_AC"]]
    ax.barh(ag["gene"], ag["diff_AA_minus_AC"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Diferencia en células basales (AA asma - AC sano, Ag)")
    ax.set_title("Fase 17 (Opción 3): Barrera perdida (azul) vs estrés/alarma (rojo) en células basales")
    ax.grid(axis="x", alpha=0.25)
    plt.tight_layout()
    fig.savefig(RES_DIR / "fase17_basal_barrera.png", dpi=180)
    plt.close(fig)


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    tcell = ad.read_h5ad(DATA_DIR / "GSE193816_t_cell_data.h5ad")
    df_adrb2 = run_option2_adrb2_genomewide(tcell)

    aec = ad.read_h5ad(DATA_DIR / "GSE193816_AEC_data.h5ad")
    df_basal = run_option3_basal_barrier(aec)
    plot_option3(df_basal)

    df_drugs = fetch_opentargets_drugs_for_roots()

    print("=== OPCION 2: TOP GENES QUE SUBEN CUANDO FALTA ADRB2 (ADRB2- > ADRB2+ en T_cells Ag) ===")
    print(df_adrb2.head(15).to_string(index=False))

    print("\n=== OPCION 2: TOP GENES QUE SUBEN CON ADRB2 (ADRB2+ > ADRB2- en T_cells Ag) ===")
    print(df_adrb2.tail(15).to_string(index=False))

    print("\n=== OPCION 3: CELULAS BASALES BRONQUIALES (AA vs AC, Ag) ===")
    print(df_basal[df_basal["condition"] == "Ag"][["gene", "mean_AC", "mean_AA", "diff_AA_minus_AC", "fdr"]].sort_values("diff_AA_minus_AC").to_string(index=False))

    print(f"\n=== OPENTARGETS FARMACOS RAIZ: {len(df_drugs)} registros ===")
    if not df_drugs.empty:
        print(df_drugs[df_drugs["max_phase"] >= 3].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
