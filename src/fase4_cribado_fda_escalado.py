"""Fase 4: Cribado virtual escalado sobre fármacos aprobados (ChEMBL max_phase=4) en FABP5 (5UR9)."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import time

import matplotlib.pyplot as plt
import pandas as pd
import requests
import seaborn as sns
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Lipinski, QED, rdMolAlign, rdShapeHelpers

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, run_vina_single, smiles_to_ligand_pdbqt

RDLogger.DisableLog("rdApp.*")


def fetch_chembl_approved_drugs(cache_csv: Path, max_records: int = 1000) -> pd.DataFrame:
    """Descarga fármacos aprobados (max_phase=4, Small molecule) desde la API pública de ChEMBL."""
    if cache_csv.exists():
        return pd.read_csv(cache_csv)

    cache_csv.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    offset = 0
    limit = 250
    while len(rows) < max_records:
        url = (
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
            f"?max_phase=4&molecule_type=Small%20molecule&limit={limit}&offset={offset}"
        )
        resp = requests.get(url, timeout=45)
        resp.raise_for_status()
        mols = resp.json().get("molecules", [])
        if not mols:
            break
        for m in mols:
            structs = m.get("molecule_structures") or {}
            smiles = structs.get("canonical_smiles")
            name = m.get("pref_name")
            if smiles and name:
                rows.append(
                    {
                        "chembl_id": m.get("molecule_chembl_id"),
                        "name": name,
                        "smiles": smiles,
                    }
                )
        offset += limit
        if len(mols) < limit:
            break

    df = pd.DataFrame(rows).drop_duplicates(subset=["chembl_id"]).reset_index(drop=True)
    df.to_csv(cache_csv, index=False)
    return df


def prefilter_and_shape_rank(
    fda_df: pd.DataFrame,
    pdb_5ur9: Path,
    top_n: int = 50,
) -> pd.DataFrame:
    """Embudo rápido RDKit: Lipinski estricto + QED >= 0.55 + similitud 3D al ligando de 5UR9."""
    pocket = parse_pdb_pocket(pdb_5ur9)
    ref_mol = Chem.MolFromPDBBlock(pocket["ligand_pdb_block"], sanitize=False, removeHs=True)
    try:
        Chem.SanitizeMol(ref_mol)
    except Exception:
        pass

    candidates = []
    for _, row in fda_df.iterrows():
        mol = Chem.MolFromSmiles(str(row["smiles"]))
        if mol is None or "." in str(row["smiles"]):
            continue
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        rot = Lipinski.NumRotatableBonds(mol)
        if not (180.0 <= mw <= 500.0 and -1.0 <= logp <= 5.0 and hbd <= 5 and hba <= 10 and rot <= 8):
            continue
        qed_val = QED.qed(mol)
        if qed_val < 0.55:
            continue

        mol_3d = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mol_3d, AllChem.ETKDGv3()) != 0:
            continue
        AllChem.MMFFOptimizeMolecule(mol_3d, maxIters=100)
        mol_no_h = Chem.RemoveHs(mol_3d)

        shape_sim = 0.0
        try:
            o3a = rdMolAlign.GetO3A(mol_no_h, ref_mol)
            o3a.Align()
            shape_sim = 1.0 - float(rdShapeHelpers.ShapeTanimotoDist(mol_no_h, ref_mol))
        except Exception:
            continue

        candidates.append(
            {
                "chembl_id": row["chembl_id"],
                "name": row["name"],
                "smiles": row["smiles"],
                "mw": round(mw, 2),
                "logp": round(logp, 2),
                "rot_bonds": int(rot),
                "qed": round(qed_val, 3),
                "shape_sim_5UR9": round(shape_sim, 3),
                "pre_score": round(0.5 * qed_val + 0.5 * shape_sim, 3),
            }
        )

    ranked = pd.DataFrame(candidates).sort_values("pre_score", ascending=False).reset_index(drop=True)
    return ranked.head(top_n).copy()


def _dock_one(
    idx: int,
    row: dict,
    vina_exe: Path,
    rec_pdbqt: Path,
    work_dir: Path,
    center: tuple[float, float, float],
) -> dict | None:
    lig_pdbqt = work_dir / f"fda_lig_{idx}.pdbqt"
    if not smiles_to_ligand_pdbqt(row["smiles"], lig_pdbqt):
        return None
    affinity = run_vina_single(vina_exe, rec_pdbqt, lig_pdbqt, center=center, exhaustiveness=4)
    return {
        "chembl_id": row["chembl_id"],
        "name": row["name"],
        "mw": row["mw"],
        "logp": row["logp"],
        "qed": row["qed"],
        "shape_sim_5UR9": row["shape_sim_5UR9"],
        "vina_kcal_mol": affinity,
    }


def run_scaled_fda_vina(project_root: Path, top_n: int = 50, max_workers: int = 4) -> pd.DataFrame:
    """Ejecuta el embudo completo ChEMBL FDA -> RDKit 3D -> AutoDock Vina paralelo en FABP5 (5UR9)."""
    t0 = time.time()
    fda_df = fetch_chembl_approved_drugs(project_root / "data" / "chembl_fda_approved.csv", max_records=1000)
    print(f"Fármacos aprobados descargados de ChEMBL: {len(fda_df)}")

    pdb_5ur9 = project_root / "data" / "pdb" / "5UR9.pdb"
    top_df = prefilter_and_shape_rank(fda_df, pdb_5ur9, top_n=top_n)
    top_df.to_csv(project_root / "results" / "fase4_chembl_fda_filtrados.csv", index=False)
    print(f"Pre-filtrados RDKit (QED>=0.55, Lipinski, 3D shape): Top {len(top_df)} seleccionados en {time.time()-t0:.1f}s")

    # Añadir control positivo (S)-SBFI-26
    records = top_df.to_dict(orient="records")
    records.insert(
        0,
        {
            "chembl_id": "CONTROL_SBFI26",
            "name": "(S)-SBFI-26 [Control Positivo FABP5]",
            "smiles": "O=C(O)[C@@H]1[C@H](c2ccc(OC)cc2)[C@H](C(=O)Nc2ccccc2)[C@H]1c1ccccc1",
            "mw": 401.46,
            "logp": 3.9,
            "qed": 0.65,
            "shape_sim_5UR9": 1.0,
        },
    )

    vina_exe = project_root / "bin" / "vina.exe"
    work_dir = project_root / "data" / "docking_fda"
    rec_pdbqt = pdb_to_receptor_pdbqt(pdb_5ur9, work_dir / "5UR9_receptor.pdbqt", chain_id="A")
    center = tuple(float(x) for x in parse_pdb_pocket(pdb_5ur9)["pocket_center"])

    docked = []
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futures = [ex.submit(_dock_one, i, rec, vina_exe, rec_pdbqt, work_dir, center) for i, rec in enumerate(records)]
        for fut in as_completed(futures):
            res = fut.result()
            if res is not None:
                docked.append(res)

    out_df = pd.DataFrame(docked).sort_values("vina_kcal_mol", ascending=True).reset_index(drop=True)
    out_df.to_csv(project_root / "results" / "fase4_vina_fda_FABP5_5UR9.csv", index=False)

    # Gráfica Top 20
    top20 = out_df.head(20).copy()
    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(10, 7))
    colors = ["#e41a1c" if "SBFI-26" in n else "#2b8cbe" for n in top20["name"]]
    sns.barplot(data=top20, y="name", x="vina_kcal_mol", palette=colors, hue="name", legend=False, ax=ax)
    ax.set_title(f"Fase 4: Top 20 Fármacos Aprobados (ChEMBL FDA) en FABP5 (5UR9) — AutoDock Vina")
    ax.set_xlabel("Energía de unión Vina (kcal/mol, más negativo = mejor)")
    ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(project_root / "results" / "fase4_top20_fda_FABP5.png", dpi=150)
    plt.close(fig)

    print(f"Docking paralelo completado ({len(out_df)} moléculas) en {time.time()-t0:.1f}s totales.")
    return out_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    res_df = run_scaled_fda_vina(root, top_n=50, max_workers=4)
    print("\n=== TOP 20 FÁRMACOS FDA EN FABP5 (5UR9) ===")
    print(res_df.head(20).to_string(index=False))
