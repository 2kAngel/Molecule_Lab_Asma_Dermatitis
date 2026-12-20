"""Fase 2.5: Descarga de estructuras 3D (PDB) y alineamiento 3D en bolsillo (RDKit O3A + choques estéricos)."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign, rdShapeHelpers

RDLogger.DisableLog("rdApp.*")

from src.fase2_cribado_virtual import get_sample_repurposing_panel, passes_lipinski_rule_of_five
from rdkit.Chem import Descriptors, Lipinski


PDB_TARGETS: dict[str, str] = {
    "FABP5": "5UR9",
    "STAT6": "4Y5W",
    "JAK1": "3EYG",
}

IGNORE_HETATM = {"HOH", "SO4", "PO4", "CL", "NA", "MG", "ZN", "NH4", "EDO", "GOL", "PEG", "DMS", "ACT", "ACE"}


def download_pdbs(pdb_dir: Path) -> dict[str, Path]:
    """Descarga los archivos .pdb desde RCSB PDB si no existen localmente."""
    pdb_dir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    for name, pdb_id in PDB_TARGETS.items():
        out_path = pdb_dir / f"{pdb_id}.pdb"
        if not out_path.exists() or out_path.stat().st_size < 1000:
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            resp = requests.get(url, timeout=30)
            resp.raise_for_status()
            out_path.write_bytes(resp.content)
        paths[name] = out_path
    return paths


def parse_pdb_pocket(pdb_path: Path) -> dict:
    """Extrae coordenadas de átomos proteicos y el ligando co-cristalizado principal."""
    protein_coords = []
    het_groups: dict[tuple[str, str, str], list[list[float]]] = {}
    het_lines: dict[tuple[str, str, str], list[str]] = {}
    title_lines = []

    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("TITLE"):
            title_lines.append(line[10:].strip())
        elif line.startswith("ATOM  "):
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            protein_coords.append([x, y, z])
        elif line.startswith("HETATM"):
            resn = line[17:20].strip()
            if resn in IGNORE_HETATM:
                continue
            chain = line[21].strip()
            resi = line[22:26].strip()
            key = (resn, chain, resi)
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            het_groups.setdefault(key, []).append([x, y, z])
            het_lines.setdefault(key, []).append(line)

    prot_arr = np.array(protein_coords, dtype=float)
    best_lig_key = max(het_groups.keys(), key=lambda k: len(het_groups[k])) if het_groups else None
    lig_center = np.mean(het_groups[best_lig_key], axis=0) if best_lig_key else prot_arr.mean(axis=0)
    lig_pdb_block = "\n".join(het_lines[best_lig_key]) if best_lig_key else ""

    return {
        "title": " ".join(title_lines)[:120],
        "n_protein_atoms": len(prot_arr),
        "protein_coords": prot_arr,
        "ligand_id": best_lig_key[0] if best_lig_key else "NONE",
        "ligand_atoms": len(het_groups[best_lig_key]) if best_lig_key else 0,
        "pocket_center": lig_center,
        "ligand_pdb_block": lig_pdb_block,
    }


def score_3d_pocket_fit(pdb_path: Path, results_csv: Path) -> pd.DataFrame:
    """Alinea confórmeros 3D (O3A) al ligando co-cristalizado del PDB y mide ajuste y choques estéricos."""
    pocket = parse_pdb_pocket(pdb_path)
    prot_coords = pocket["protein_coords"]
    center = pocket["pocket_center"]

    # Filtrar átomos del bolsillo (radio 12 Å alrededor del ligando cristalográfico) para cálculo rápido de choques
    dists_to_center = np.linalg.norm(prot_coords - center, axis=1)
    pocket_atoms = prot_coords[dists_to_center <= 12.0]

    ref_mol = Chem.MolFromPDBBlock(pocket["ligand_pdb_block"], sanitize=False, removeHs=True)
    if ref_mol is not None:
        try:
            Chem.SanitizeMol(ref_mol)
        except Exception:
            pass

    rows = []
    for item in get_sample_repurposing_panel():
        mol = Chem.MolFromSmiles(item["smiles"])
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        if not passes_lipinski_rule_of_five(mw, logp, hbd, hba):
            continue

        mol_3d = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mol_3d, AllChem.ETKDGv3()) != 0:
            continue
        AllChem.MMFFOptimizeMolecule(mol_3d, maxIters=200)
        mol_no_h = Chem.RemoveHs(mol_3d)

        o3a_score = float("nan")
        shape_sim = float("nan")
        clashes = -1

        if ref_mol is not None and ref_mol.GetNumConformers() > 0:
            try:
                try:
                    o3a = rdMolAlign.GetO3A(mol_no_h, ref_mol)
                except Exception:
                    o3a = rdMolAlign.GetCrippenO3A(mol_no_h, ref_mol)
                o3a_score = float(o3a.Align())
                shape_dist = rdShapeHelpers.ShapeTanimotoDist(mol_no_h, ref_mol)
                shape_sim = 1.0 - float(shape_dist)

                conf = mol_no_h.GetConformer()
                lig_coords = np.array([list(conf.GetAtomPosition(i)) for i in range(mol_no_h.GetNumAtoms())])
                # Contar átomos del ligando que chocan (< 2.0 Å) con átomos de la proteína
                pairwise = np.linalg.norm(lig_coords[:, None, :] - pocket_atoms[None, :, :], axis=2)
                clashes = int((pairwise.min(axis=1) < 2.0).sum())
            except Exception:
                pass

        rows.append(
            {
                "name": item["name"],
                "clase": item["clase"],
                "mw": round(mw, 2),
                "o3a_score": round(o3a_score, 2) if pd.notna(o3a_score) else float("nan"),
                "shape_sim_3d": round(shape_sim, 3) if pd.notna(shape_sim) else float("nan"),
                "steric_clashes": clashes,
            }
        )

    df = pd.DataFrame(rows).sort_values(["shape_sim_3d", "o3a_score"], ascending=[False, False]).reset_index(drop=True)
    df.to_csv(results_csv, index=False)
    return df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    pdb_paths = download_pdbs(root / "data" / "pdb")
    for target_name, path in pdb_paths.items():
        info = parse_pdb_pocket(path)
        print(
            f"{target_name} ({path.name}): atoms={info['n_protein_atoms']}, "
            f"lig={info['ligand_id']} ({info['ligand_atoms']} atoms), "
            f"center=({info['pocket_center'][0]:.1f}, {info['pocket_center'][1]:.1f}, {info['pocket_center'][2]:.1f})"
        )

    print("\n--- Alineamiento 3D en bolsillo de FABP5 (5UR9, ligando SBFI-26) ---")
    df_fabp5 = score_3d_pocket_fit(pdb_paths["FABP5"], root / "results" / "fase2_5_docking_FABP5_5UR9.csv")
    print(df_fabp5.to_string(index=False))

    print("\n--- Alineamiento 3D en bolsillo SH2 de STAT6 (4Y5W, ligando PTR) ---")
    df_stat6 = score_3d_pocket_fit(pdb_paths["STAT6"], root / "results" / "fase2_5_docking_STAT6_4Y5W.csv")
    print(df_stat6.to_string(index=False))

    print("\n--- Control positivo: Alineamiento 3D en bolsillo ATP de JAK1 (3EYG, ligando MI1) ---")
    df_jak1 = score_3d_pocket_fit(pdb_paths["JAK1"], root / "results" / "fase2_5_docking_JAK1_3EYG.csv")
    print(df_jak1.to_string(index=False))
