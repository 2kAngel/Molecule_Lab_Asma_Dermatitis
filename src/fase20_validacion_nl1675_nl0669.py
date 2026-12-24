# -*- coding: utf-8 -*-
"""
Fase 20 (Opción 3): Validación avanzada de NL_1675 y NL_0669 (y top candidatos NL)
  1. Filtros ADMET / Seguridad medicinal (RDKit: Lipinski, Veber, QED, Fsp3, PAINS, Brenk).
  2. Estabilidad conformacional multi-semilla con AutoDock Vina 1.2.7
     (exhaustiveness=16, 5 semillas independientes) en FABP5, PPARD, ALOX15 y ABL1.
"""

from __future__ import annotations

import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, QED, rdMolDescriptors

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt

VINA_EXE = ROOT / "bin" / "vina.exe"
PDB_DIR = ROOT / "data" / "pdb"
WORK_DIR = ROOT / "data" / "docking_2000_clean"
RES_DIR = ROOT / "results"

TARGETS = {
    "FABP5_5UR9": PDB_DIR / "5UR9.pdb",
    "PPARD_3TKM": PDB_DIR / "3TKM.pdb",
    "ALOX15_4NRE": PDB_DIR / "4NRE.pdb",
    "ABL1_2HYY": PDB_DIR / "2HYY.pdb",
}
SEEDS = [101, 202, 303, 404, 505]


def run_admet_filters(candidates_df: pd.DataFrame) -> pd.DataFrame:
    params_pains = FilterCatalog.FilterCatalogParams()
    params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    cat_pains = FilterCatalog.FilterCatalog(params_pains)

    params_brenk = FilterCatalog.FilterCatalogParams()
    params_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    cat_brenk = FilterCatalog.FilterCatalog(params_brenk)

    rows = []
    for _, r in candidates_df.iterrows():
        mol = Chem.MolFromSmiles(r["smiles"])
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
        qed_val = QED.qed(mol)

        lipinski_viol = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
        veber_ok = (tpsa <= 140.0) and (rot <= 10)
        pains_hits = [m.GetDescription() for m in cat_pains.GetMatches(mol)]
        brenk_hits = [m.GetDescription() for m in cat_brenk.GetMatches(mol)]

        rows.append({
            "id": r["id"],
            "mw": round(mw, 2),
            "logp": round(logp, 2),
            "hbd": int(hbd),
            "hba": int(hba),
            "tpsa": round(tpsa, 2),
            "rot_bonds": int(rot),
            "fsp3": round(fsp3, 3),
            "qed": round(qed_val, 3),
            "lipinski_violations": lipinski_viol,
            "veber_oral_ok": veber_ok,
            "pains_count": len(pains_hits),
            "brenk_count": len(brenk_hits),
            "brenk_alerts": "; ".join(brenk_hits) if brenk_hits else "None",
        })
    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "fase20_admet_candidatos.csv", index=False)
    return df


def dock_seed(task: tuple) -> dict:
    mol_id, smiles, tname, rec_pdbqt, cx, cy, cz, seed = task
    lig_pdbqt = WORK_DIR / "ligands" / f"{mol_id}.pdbqt"
    if not lig_pdbqt.exists():
        smiles_to_ligand_pdbqt(smiles, lig_pdbqt)
    out_pdbqt = WORK_DIR / f"val_{mol_id}_{tname}_s{seed}.pdbqt"
    cmd = [
        str(VINA_EXE),
        "--receptor", str(rec_pdbqt),
        "--ligand", str(lig_pdbqt),
        "--center_x", f"{cx:.3f}",
        "--center_y", f"{cy:.3f}",
        "--center_z", f"{cz:.3f}",
        "--size_x", "22.0",
        "--size_y", "22.0",
        "--size_z", "22.0",
        "--exhaustiveness", "16",
        "--num_modes", "1",
        "--seed", str(seed),
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=240)
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", proc.stdout, re.MULTILINE)
    aff = float(m.group(1)) if m else None
    if out_pdbqt.exists():
        out_pdbqt.unlink(missing_ok=True)
    return {"id": mol_id, "target": tname, "seed": seed, "affinity": aff}


def main() -> None:
    top_df = pd.read_csv(RES_DIR / "fase14b_top80_vs_ABL1.csv")
    focus_ids = ["NL_1675", "NL_0669", "NL_0034", "NL_1503", "NL_0108"]
    cands = top_df[top_df["id"].isin(focus_ids)].copy()

    admet_df = run_admet_filters(cands)
    print("=== FILTROS ADMET / SEGURIDAD MEDICINAL (RDKit) ===")
    print(admet_df.to_string(index=False))

    # Multi-seed exhaustiveness=16 para los 2 líderes (NL_1675 y NL_0669)
    leaders = cands[cands["id"].isin(["NL_1675", "NL_0669"])]
    receptors = {}
    for name, pdb_path in TARGETS.items():
        info = parse_pdb_pocket(pdb_path)
        cx, cy, cz = info["pocket_center"]
        rec_pdbqt = WORK_DIR / f"{name}_rec.pdbqt"
        if not rec_pdbqt.exists():
            pdb_to_receptor_pdbqt(pdb_path, rec_pdbqt)
        receptors[name] = (str(rec_pdbqt), float(cx), float(cy), float(cz))

    tasks = []
    for _, r in leaders.iterrows():
        for tname, (rec_pdbqt, cx, cy, cz) in receptors.items():
            for s in SEEDS:
                tasks.append((r["id"], r["smiles"], tname, rec_pdbqt, cx, cy, cz, s))

    print(f"\n[Vina exh=16] Ejecutando {len(tasks)} simulaciones (2 líderes x 4 dianas x 5 semillas)...", flush=True)
    raw_rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(dock_seed, t) for t in tasks]
        for fut in as_completed(futs):
            raw_rows.append(fut.result())

    raw_df = pd.DataFrame(raw_rows)
    raw_df.to_csv(RES_DIR / "fase20_multiseed_exh16_raw.csv", index=False)

    summary = raw_df.groupby(["id", "target"])["affinity"].agg(["mean", "std", "min", "max"]).reset_index()
    summary["mean"] = summary["mean"].round(3)
    summary["std"] = summary["std"].round(3)
    summary.to_csv(RES_DIR / "fase20_multiseed_exh16_resumen.csv", index=False)
    print("\n=== ESTABILIDAD MULTI-SEMILLA (exhaustiveness=16, 5 semillas) ===")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
