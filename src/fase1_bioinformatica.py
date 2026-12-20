"""Pipeline de Fase 1: Análisis bioinformático de GSE157194 (Dupilumab vs Baseline)."""

from __future__ import annotations

from pathlib import Path
import warnings

import GEOparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests


KEY_GENES: dict[str, str] = {
    "IL4R": "ENSG00000077238",
    "STAT6": "ENSG00000166888",
    "GATA3": "ENSG00000107485",
    "CCL17": "ENSG00000102970",
    "IL13": "ENSG00000169194",
    "BCL2": "ENSG00000171791",
    "CD69": "ENSG00000110848",
}


def load_gse157194(data_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Carga la matriz de conteos crudos y extrae metadatos clínicos alineados."""
    counts_path = data_dir / "GSE157194_Raw_gene_counts_matrix.txt.gz"
    soft_path = data_dir / "GSE157194_family.soft.gz"

    counts = pd.read_csv(counts_path, sep="\t", index_col=0)
    gse = GEOparse.get_GEO(filepath=str(soft_path), silent=True)

    rows = []
    for gsm_id, gsm in gse.gsms.items():
        title = gsm.metadata.get("title", [""])[0]
        chars = {
            c.split(": ", 1)[0]: c.split(": ", 1)[1]
            for c in gsm.metadata.get("characteristics_ch1", [])
            if ": " in c
        }
        lesion = "AL" if "_AL_" in title else ("AN" if "_AN_" in title else "OTHER")
        rows.append(
            {
                "sample_id": title,
                "gsm": gsm_id,
                "patient": chars.get("patient id", ""),
                "lesion": lesion,
                "timepoint": chars.get("timepoint", ""),
                "therapy": chars.get("therapy", "baseline/none"),
            }
        )

    meta = pd.DataFrame(rows).set_index("sample_id").loc[counts.columns]
    return counts, meta


def normalize_log2_cpm(counts: pd.DataFrame, min_cpm: float = 1.0, min_samples: int = 10) -> pd.DataFrame:
    """Filtra genes de muy baja expresión y normaliza a log2(CPM + 1)."""
    lib_size = counts.sum(axis=0)
    cpm = counts.div(lib_size, axis=1) * 1e6
    keep = (cpm >= min_cpm).sum(axis=1) >= min_samples
    return np.log2(cpm.loc[keep] + 1.0)


def get_paired_dupilumab_samples(meta: pd.DataFrame) -> pd.DataFrame:
    """Devuelve tabla de pacientes con muestras lesionales (AL) en m0 y tras dupilumab (m3)."""
    al_m0 = meta[(meta["lesion"] == "AL") & (meta["timepoint"] == "baseline (m0)")]
    al_m3 = meta[(meta["lesion"] == "AL") & (meta["therapy"] == "dupilumab")]

    common_patients = sorted(set(al_m0["patient"]).intersection(set(al_m3["patient"])))
    m0_map = al_m0.reset_index().drop_duplicates("patient").set_index("patient")["sample_id"]
    m3_map = al_m3.reset_index().drop_duplicates("patient").set_index("patient")["sample_id"]

    return pd.DataFrame(
        {
            "patient": common_patients,
            "sample_m0": [m0_map[p] for p in common_patients],
            "sample_m3": [m3_map[p] for p in common_patients],
        }
    )


def compute_differential_expression(log_cpm: pd.DataFrame, meta: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calcula análisis pareado m3 vs m0 (dupilumab) y comparación residual m3 vs AN_m0."""
    pairs = get_paired_dupilumab_samples(meta)
    mat_m0 = log_cpm[pairs["sample_m0"]].to_numpy()
    mat_m3 = log_cpm[pairs["sample_m3"]].to_numpy()

    diffs = mat_m3 - mat_m0
    log2_fc = diffs.mean(axis=1)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, pvals_paired = stats.ttest_rel(mat_m3, mat_m0, axis=1, nan_policy="omit")
        pvals_paired = np.where(np.isnan(pvals_paired), 1.0, pvals_paired)

    _, fdr_paired, _, _ = multipletests(pvals_paired, method="fdr_bh")

    # Comparación frente a piel no-lesional basal (AN_m0) para ver si vuelve a nivel basal
    an_m0_ids = meta[(meta["lesion"] == "AN") & (meta["timepoint"] == "baseline (m0)")].index
    mat_an = log_cpm[an_m0_ids].to_numpy()
    residual_fc = mat_m3.mean(axis=1) - mat_an.mean(axis=1)
    _, pvals_res = stats.ttest_ind(mat_m3, mat_an, axis=1, equal_var=False)
    pvals_res = np.where(np.isnan(pvals_res), 1.0, pvals_res)
    _, fdr_res, _, _ = multipletests(pvals_res, method="fdr_bh")

    ens_to_symbol = {v: k for k, v in KEY_GENES.items()}
    results = pd.DataFrame(
        {
            "ensembl_id": log_cpm.index,
            "symbol": [ens_to_symbol.get(g, "") for g in log_cpm.index],
            "mean_AL_m0": mat_m0.mean(axis=1),
            "mean_AL_m3_dupilumab": mat_m3.mean(axis=1),
            "mean_AN_m0": mat_an.mean(axis=1),
            "log2FC_m3_vs_m0": log2_fc,
            "pval_paired": pvals_paired,
            "fdr_paired": fdr_paired,
            "log2FC_m3_vs_AN_m0": residual_fc,
            "fdr_m3_vs_AN_m0": fdr_res,
        }
    ).set_index("ensembl_id")

    return results.sort_values("fdr_paired"), pairs


def generate_plots(
    results: pd.DataFrame,
    log_cpm: pd.DataFrame,
    meta: pd.DataFrame,
    pairs: pd.DataFrame,
    out_dir: Path,
) -> None:
    """Genera Volcano plot, trayectorias pareadas y heatmap de dianas clave."""
    sns.set_theme(style="whitegrid")

    # 1. Volcano plot: Dupilumab m3 vs Baseline m0
    fig, ax = plt.subplots(figsize=(9, 6))
    neg_log_fdr = -np.log10(np.clip(results["fdr_paired"], 1e-300, 1.0))
    sig_down = (results["fdr_paired"] < 0.05) & (results["log2FC_m3_vs_m0"] < -0.5)
    sig_up = (results["fdr_paired"] < 0.05) & (results["log2FC_m3_vs_m0"] > 0.5)

    ax.scatter(results["log2FC_m3_vs_m0"], neg_log_fdr, c="lightgrey", alpha=0.5, s=10, label="Sin cambio significativo")
    ax.scatter(results.loc[sig_down, "log2FC_m3_vs_m0"], neg_log_fdr[sig_down], c="#2b8cbe", alpha=0.75, s=14, label="Apagados por Dupilumab")
    ax.scatter(results.loc[sig_up, "log2FC_m3_vs_m0"], neg_log_fdr[sig_up], c="#e34a33", alpha=0.75, s=14, label="Suben tras Dupilumab")

    for symbol, ens_id in KEY_GENES.items():
        if ens_id in results.index:
            x = results.loc[ens_id, "log2FC_m3_vs_m0"]
            y = -np.log10(max(results.loc[ens_id, "fdr_paired"], 1e-300))
            ax.scatter([x], [y], c="black", s=45, zorder=5)
            ax.annotate(symbol, (x, y), xytext=(5, 5), textcoords="offset points", fontsize=9, fontweight="bold")

    ax.axhline(-np.log10(0.05), color="grey", linestyle="--", linewidth=1)
    ax.axvline(-0.5, color="grey", linestyle=":", linewidth=1)
    ax.axvline(0.5, color="grey", linestyle=":", linewidth=1)
    ax.set_title(f"Volcano Plot Pareado (n={len(pairs)} pacientes): Dupilumab m3 vs Baseline m0")
    ax.set_xlabel("log2 Fold Change (m3 - m0)")
    ax.set_ylabel("-log10(FDR)")
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(out_dir / "volcano_dupilumab_m3_vs_m0.png", dpi=150)
    plt.close(fig)

    # 2. Trayectorias pareadas de genes clave
    present_genes = {s: e for s, e in KEY_GENES.items() if e in log_cpm.index}
    records = []
    for symbol, ens_id in present_genes.items():
        for _, row in pairs.iterrows():
            records.append({"Gen": symbol, "Paciente": row["patient"], "Momento": "Baseline (m0)", "log2CPM": log_cpm.loc[ens_id, row["sample_m0"]]})
            records.append({"Gen": symbol, "Paciente": row["patient"], "Momento": "Dupilumab (m3)", "log2CPM": log_cpm.loc[ens_id, row["sample_m3"]]})
    traj_df = pd.DataFrame(records)

    g = sns.catplot(
        data=traj_df,
        x="Momento",
        y="log2CPM",
        hue="Momento",
        col="Gen",
        col_wrap=4,
        kind="box",
        palette="Set2",
        legend=False,
        height=3.2,
        aspect=0.95,
        sharey=False,
    )
    g.fig.suptitle("Genes T2 y de Memoria/Supervivencia antes vs después de Dupilumab", y=1.03)
    g.savefig(out_dir / "paired_trajectories_key_genes.png", dpi=150)
    plt.close(g.fig)

    # 3. Heatmap de medias por grupo clínico
    groups = {
        "AL_Baseline_m0": meta[(meta["lesion"] == "AL") & (meta["timepoint"] == "baseline (m0)")].index,
        "AL_Dupilumab_m3": meta[(meta["lesion"] == "AL") & (meta["therapy"] == "dupilumab")].index,
        "AL_Cyclosporine_m3": meta[(meta["lesion"] == "AL") & (meta["therapy"] == "cyclosporine")].index,
        "AN_Baseline_m0": meta[(meta["lesion"] == "AN") & (meta["timepoint"] == "baseline (m0)")].index,
    }
    heat_data = pd.DataFrame(
        {name: log_cpm.loc[list(present_genes.values()), ids].mean(axis=1) for name, ids in groups.items()}
    )
    heat_data.index = list(present_genes.keys())
    heat_z = heat_data.sub(heat_data.mean(axis=1), axis=0).div(heat_data.std(axis=1) + 1e-8, axis=0)

    fig, ax = plt.subplots(figsize=(8, 5))
    sns.heatmap(heat_z, annot=heat_data.round(2), fmt="", cmap="RdBu_r", center=0, ax=ax)
    ax.set_title("Expresión media log2(CPM+1) y Z-score por grupo (GSE157194)")
    fig.tight_layout()
    fig.savefig(out_dir / "heatmap_dianas_memoria_T2.png", dpi=150)
    plt.close(fig)


def run_phase1(project_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Ejecuta el pipeline completo de Fase 1 y guarda tablas y gráficas."""
    data_dir = project_root / "data"
    out_dir = project_root / "results"
    out_dir.mkdir(parents=True, exist_ok=True)

    counts, meta = load_gse157194(data_dir)
    log_cpm = normalize_log2_cpm(counts)
    results, pairs = compute_differential_expression(log_cpm, meta)

    results.to_csv(out_dir / "fase1_diferencial_dupilumab.csv")
    key_df = results[results["ensembl_id"].isin(KEY_GENES.values()) if "ensembl_id" in results.columns else results.index.isin(KEY_GENES.values())].copy()
    key_df.to_csv(out_dir / "fase1_dianas_clave.csv")

    generate_plots(results, log_cpm, meta, pairs, out_dir)
    return results, key_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    all_res, key_res = run_phase1(root)
    print(f"Análisis completado sobre {len(all_res)} genes filtrados.")
    print("\nResumen de genes clave (m3 Dupilumab vs m0 Baseline):")
    cols = ["symbol", "mean_AL_m0", "mean_AL_m3_dupilumab", "mean_AN_m0", "log2FC_m3_vs_m0", "fdr_paired", "fdr_m3_vs_AN_m0"]
    print(key_res[cols].to_string())
