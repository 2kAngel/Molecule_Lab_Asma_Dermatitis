# -*- coding: utf-8 -*-
"""
Fase 25 (Preparación local para CellGemma):
Convierte células reales de nuestras cohortes humanas (GSE193816 y GSE181710)
en 'cell sentences' (top 1.000 genes ordenados por expresión) + 'Mean Global prediction',
listas para alimentar a `google/cellgemma-e4b` en Google Colab (notebook 14).
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data" / "asthma"
RES_DIR = ROOT / "results"


def top_genes_from_vector(vec: np.ndarray, gene_names: np.ndarray, top_k: int = 1000) -> str:
    nz = np.where(vec > 0)[0]
    if len(nz) == 0:
        return ""
    order = nz[np.argsort(-vec[nz])][:top_k]
    return " ".join(str(gene_names[i]) for i in order)


def extract_gse193816_samples() -> list[dict]:
    samples = []

    # 1. Linfocitos T pulmonares asmáticos tras alérgeno (AA, Ag)
    tcell = ad.read_h5ad(DATA_DIR / "GSE193816_t_cell_data.h5ad")
    ag_aa = tcell[(tcell.obs["condition"] == "Ag") & (tcell.obs["group"] == "AA")]
    mat = ag_aa.X.toarray() if hasattr(ag_aa.X, "toarray") else np.asarray(ag_aa.X)
    genes = ag_aa.var_names.to_numpy()
    mean_vec = mat.mean(axis=0)
    mean_str = top_genes_from_vector(mean_vec, genes, 1000)

    # Elegir 3 células reales representativas ricas en genes y positivas en IL7R / TNFRSF4
    il7r_idx = list(genes).index("IL7R")
    ox40_idx = list(genes).index("TNFRSF4")
    score = (mat[:, il7r_idx] > 0).astype(int) + (mat[:, ox40_idx] > 0).astype(int) + (mat > 0).sum(axis=1) / 5000.0
    top_cells = np.argsort(-score)[:3]
    for k, ci in enumerate(top_cells, 1):
        samples.append({
            "sample_id": f"GSE193816_Tcell_AA_Ag_{k}",
            "cohort": "GSE193816_T_cells_AA_Ag",
            "n_expressed": int((mat[ci] > 0).sum()),
            "source_genes": top_genes_from_vector(mat[ci], genes, 1000),
            "mean_global_genes": mean_str,
        })

    # 2. Células madre basales bronquiales asmáticas tras alérgeno (Basal/Cycling basal, AA, Ag)
    aec = ad.read_h5ad(DATA_DIR / "GSE193816_AEC_data.h5ad")
    basal_mask = aec.obs["annotation"].astype(str).str.lower().str.contains("basal")
    b_aa = aec[basal_mask & (aec.obs["condition"] == "Ag") & (aec.obs["group"] == "AA")]
    mat_b = b_aa.X.toarray() if hasattr(b_aa.X, "toarray") else np.asarray(b_aa.X)
    genes_b = b_aa.var_names.to_numpy()
    mean_b_str = top_genes_from_vector(mat_b.mean(axis=0), genes_b, 1000)

    fabp5_idx = list(genes_b).index("FABP5")
    serp_idx = list(genes_b).index("SERPINB4")
    score_b = (mat_b[:, fabp5_idx] > 0).astype(int) + (mat_b[:, serp_idx] > 0).astype(int) + (mat_b > 0).sum(axis=1) / 5000.0
    top_b = np.argsort(-score_b)[:3]
    for k, ci in enumerate(top_b, 1):
        samples.append({
            "sample_id": f"GSE193816_Basal_AA_Ag_{k}",
            "cohort": "GSE193816_Basal_AA_Ag",
            "n_expressed": int((mat_b[ci] > 0).sum()),
            "source_genes": top_genes_from_vector(mat_b[ci], genes_b, 1000),
            "mean_global_genes": mean_b_str,
        })

    return samples


def extract_gse181710_trm_samples() -> list[dict]:
    d = DATA_DIR / "GSE181710"
    ann = pd.read_csv(d / "GSE181710_sc_cd4resting_annotation.txt.gz", sep="\t")
    ann["cell_key"] = ann["cell_name"].str.replace("-", ".", regex=False)
    ann = ann.set_index("cell_key")

    sa_trm = ann[(ann["asthma"] == "SA") & (ann["celltype_subset"].isin(["TRMDP", "TRMSP"]))]
    # Seleccionar 3 células TRM de asma grave con mayor número de genes detectados
    top_keys = sa_trm.sort_values("nFeature_RNA", ascending=False).head(3).index.tolist()

    with gzip.open(d / "GSE181710_sc_cd4resting_umi.txt.gz", "rt", encoding="utf-8", errors="ignore") as f:
        header = f.readline().rstrip("\r\n").split("\t")[1:]
        col_idx = {c: i for i, c in enumerate(header)}
        sa_cols = [col_idx[k] for k in sa_trm.index if k in col_idx]
        sel_cols = [col_idx[k] for k in top_keys if k in col_idx]

        gene_names = []
        mean_acc = np.zeros(1, dtype=np.float64)
        mean_vals = []
        cell_vecs = [[] for _ in sel_cols]

        for line in f:
            tab_i = line.find("\t")
            if tab_i <= 0:
                continue
            g = line[:tab_i]
            arr = np.fromstring(line[tab_i + 1 :], dtype=np.float32, sep="\t")
            gene_names.append(g)
            mean_vals.append(float(arr[sa_cols].mean()))
            for idx_c, c_pos in enumerate(sel_cols):
                cell_vecs[idx_c].append(float(arr[c_pos]))

    genes_arr = np.array(gene_names)
    mean_arr = np.array(mean_vals, dtype=np.float32)
    mean_str = top_genes_from_vector(mean_arr, genes_arr, 1000)

    samples = []
    for k, vec_list in enumerate(cell_vecs, 1):
        v = np.array(vec_list, dtype=np.float32)
        samples.append({
            "sample_id": f"GSE181710_TRM_SA_{k}",
            "cohort": "GSE181710_TRM_SA",
            "n_expressed": int((v > 0).sum()),
            "source_genes": top_genes_from_vector(v, genes_arr, 1000),
            "mean_global_genes": mean_str,
        })
    return samples


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    samples = extract_gse193816_samples() + extract_gse181710_trm_samples()

    perturbations = [
        {"id": "KD_FABP5", "description": "Gene knockdown: Gene knockdown of FABP5 via targeted CRISPR interference."},
        {"id": "KD_TNFRSF4", "description": "Gene knockdown: Gene knockdown of TNFRSF4 via targeted CRISPR interference."},
        {"id": "KD_IL7R", "description": "Gene knockdown: Gene knockdown of IL7R via targeted CRISPR interference."},
        {"id": "Drug_Mometasone", "description": "Small molecule drug perturbation: Mometasone furoate (CC1CC2C3CCC4=CC(=O)C=CC4(C)C3(Cl)C(O)CC2(C)C1(OC(=O)c1ccco1)C(=O)CCl)."},
        {"id": "Drug_NL_0034", "description": "Small molecule drug perturbation: NL_0034 (O=C(O)c1ccc(N2CCC3(CCCCC3)C(c3cccc4ccccc34)C2)cc1)."},
        {"id": "Drug_NL_0108", "description": "Small molecule drug perturbation: NL_0108 (CC(C)(C)c1ccc(C2(c3ccc(C(=O)O)cc3)NC(=O)c3ccccc32)cc1)."},
        {"id": "Drug_NL_1675", "description": "Small molecule drug perturbation: NL_1675 (O=C(C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3)N1CCOCC1)."},
    ]

    payload = {"samples": samples, "perturbations": perturbations}
    out_json = RES_DIR / "fase25_cellgemma_inputs.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Generadas {len(samples)} cell sentences y {len(perturbations)} perturbaciones en {out_json}")
    for s in samples:
        print(f"  - {s['sample_id']}: {s['n_expressed']} genes activos | top5: {' '.join(s['source_genes'].split()[:5])}")


if __name__ == "__main__":
    main()
