# -*- coding: utf-8 -*-
"""
Fase 24: Optimización de NL_1675 cambiando la morfolina neutra por cabezas ácidas
(-COOH, tetrazol, acilsulfonamida, isonipecótico) + candidatos ácidos de Fase 14B
(NL_0034, NL_0108, NL_1732) frente a:
  - 3 dianas lipídicas: FABP5 (5UR9), PPARD (3TKM), ALOX15 (4NRE)
  - Cristal ABL1 DFG-out (2HYY)
  - 6 quinasas críticas de AlphaFold DB DFG-in: CSF1R, LCK, BTK, ABL1_AF, JAK1, MAPK14
"""

from __future__ import annotations

import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
WORK_2K = ROOT / "data" / "docking_2000_clean"
WORK_KIN = ROOT / "data" / "docking_kinome"
RES_DIR = ROOT / "results"

CANDIDATES = {
    "NL_1675_REF": "O=C(C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3)N1CCOCC1",
    "NL1675_COOH": "O=C(O)C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3",
    "NL1675_Gly": "O=C(O)CNC(=O)C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3",
    "NL1675_BetaAla": "O=C(O)CCNC(=O)C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3",
    "NL1675_Tetrazol": "O=C(Nc1nnn[nH]1)C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3",
    "NL1675_AcSulf": "CS(=O)(=O)NC(=O)C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3",
    "NL1675_Benzoico": "O=C(O)c1ccc(NC(=O)C2C3CC4CC(C3)CC2(Cc2ccc(C(F)(F)F)cc2)C4)cc1",
    "NL1675_Isonipec": "O=C(O)C1CCN(C(=O)C2C3CC4CC(C3)CC2(Cc2ccc(C(F)(F)F)cc2)C4)CC1",
    "NL_0034": "O=C(O)c1ccc(N2CCC3(CCCCC3)C(c3cccc4ccccc34)C2)cc1",
    "NL_0108": "CC(C)(C)c1ccc(C2(c3ccc(C(=O)O)cc3)NC(=O)c3ccccc32)cc1",
    "NL_1732": "O=C(O)c1ccc(-c2cc3c(c(Oc4cccc(C(F)(F)F)c4)c2)OCCO3)cc1",
}


def compute_pocket_from_af_csv_or_dom() -> dict[str, tuple[str, float, float, float]]:
    targets = {}
    for name, pdb_file in [
        ("FABP5_5UR9", PDB_DIR / "5UR9.pdb"),
        ("PPARD_3TKM", PDB_DIR / "3TKM.pdb"),
        ("ALOX15_4NRE", PDB_DIR / "4NRE.pdb"),
        ("ABL1_2HYY", PDB_DIR / "2HYY.pdb"),
    ]:
        info = parse_pdb_pocket(pdb_file)
        cx, cy, cz = info["pocket_center"]
        rec_pdbqt = WORK_2K / f"{name}_rec.pdbqt"
        if not rec_pdbqt.exists():
            pdb_to_receptor_pdbqt(pdb_file, rec_pdbqt)
        targets[name] = (str(rec_pdbqt), float(cx), float(cy), float(cz))

    # Centros exactos ya calculados en Fase 23 para los dominios recortados de AlphaFold
    af_centers = {
        "AF_CSF1R": (-32.605, 16.986, -11.152),
        "AF_LCK": (14.200, 10.500, -4.100),
        "AF_BTK": (-3.400, 18.300, -15.600),
        "AF_ABL1": (-2.900, 11.900, -16.700),
        "AF_JAK1": (34.400, 6.400, -29.200),
        "AF_MAPK14": (7.200, -6.400, -8.200),
    }
    for kname, (cx, cy, cz) in af_centers.items():
        gene = kname.replace("AF_", "")
        rec_pdbqt = WORK_KIN / f"AF_{gene}_dom_rec.pdbqt"
        targets[kname] = (str(rec_pdbqt), cx, cy, cz)
    return targets


def check_admet() -> pd.DataFrame:
    pains_p = FilterCatalog.FilterCatalogParams()
    pains_p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    cat_pains = FilterCatalog.FilterCatalog(pains_p)
    brenk_p = FilterCatalog.FilterCatalogParams()
    brenk_p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    cat_brenk = FilterCatalog.FilterCatalog(brenk_p)

    rows = []
    for cid, smi in CANDIDATES.items():
        mol = Chem.MolFromSmiles(smi)
        if not mol:
            continue
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        rows.append({
            "id": cid,
            "mw": round(mw, 2),
            "logp": round(logp, 2),
            "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
            "qed": round(QED.qed(mol), 3),
            "pains": len(cat_pains.GetMatches(mol)),
            "brenk": len(cat_brenk.GetMatches(mol)),
            "smiles": smi,
        })
    return pd.DataFrame(rows)


def dock_job(task: tuple) -> dict:
    cid, lig_pdbqt, tname, rec_pdbqt, cx, cy, cz = task
    out_pdbqt = WORK_KIN / f"f24_{cid}_{tname}.pdbqt"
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
        "--exhaustiveness", "4",
        "--num_modes", "1",
        "--seed", "101",
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=240)
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", proc.stdout, re.MULTILINE)
    aff = float(m.group(1)) if m else None
    if out_pdbqt.exists():
        out_pdbqt.unlink(missing_ok=True)
    return {"id": cid, "target": tname, "affinity": aff}


def main() -> None:
    WORK_KIN.mkdir(parents=True, exist_ok=True)
    RES_DIR.mkdir(parents=True, exist_ok=True)

    admet_df = check_admet()
    targets = compute_pocket_from_af_csv_or_dom()

    ligs = {}
    for cid, smi in CANDIDATES.items():
        lp = WORK_KIN / f"f24_{cid}.pdbqt"
        if not lp.exists():
            smiles_to_ligand_pdbqt(smi, lp)
        ligs[cid] = str(lp)

    tasks = []
    for cid, lp in ligs.items():
        for tname, (rec_pdbqt, cx, cy, cz) in targets.items():
            tasks.append((cid, lp, tname, rec_pdbqt, cx, cy, cz))

    print(f"[Fase 24] Lanzando {len(tasks)} dockings (11 moléculas x 10 dianas)...", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(dock_job, t) for t in tasks]
        for fut in as_completed(futs):
            rows.append(fut.result())

    piv = pd.DataFrame(rows).pivot(index="id", columns="target", values="affinity").reset_index()
    merged = admet_df.merge(piv, on="id")
    merged["media_3_lip"] = merged[["FABP5_5UR9", "PPARD_3TKM", "ALOX15_4NRE"]].mean(axis=1).round(3)
    af_cols = ["AF_CSF1R", "AF_LCK", "AF_BTK", "AF_ABL1", "AF_JAK1", "AF_MAPK14"]
    merged["media_6_kin_AF"] = merged[af_cols].mean(axis=1).round(3)
    merged["peor_kin_AF"] = merged[af_cols].min(axis=1).round(3)
    merged["ventaja_vs_media_kin_AF"] = (merged["media_3_lip"] - merged["media_6_kin_AF"]).round(3)
    merged["ventaja_vs_ABL1_2HYY"] = (merged["media_3_lip"] - merged["ABL1_2HYY"]).round(3)
    merged = merged.sort_values("ventaja_vs_media_kin_AF", ascending=True)
    merged.to_csv(RES_DIR / "fase24_acidos_anti_kinome.csv", index=False)

    show_cols = [
        "id", "qed", "pains", "brenk", "media_3_lip", "ABL1_2HYY",
        "AF_CSF1R", "AF_LCK", "AF_BTK", "media_6_kin_AF", "ventaja_vs_media_kin_AF",
    ]
    print("\n=== FASE 24: CABEZAS ACIDAS VS MORFOLINA EN DIANAS LIPIDICAS Y KINOMA ALPHAFOLD ===")
    print(merged[show_cols].to_string(index=False))

    # Gráfico
    fig, ax = plt.subplots(figsize=(10.5, 5.5))
    x = np.arange(len(merged))
    w = 0.27
    ax.bar(x - w, merged["media_3_lip"], width=w, color="#27ae60", label="Media 3 lipídicas (FABP5/PPARD/ALOX15)")
    ax.bar(x, merged["media_6_kin_AF"], width=w, color="#e67e22", label="Media 6 quinasas AlphaFold (DFG-in)")
    ax.bar(x + w, merged["ABL1_2HYY"], width=w, color="#c0392b", label="ABL1 cristal (DFG-out)")
    ax.axhline(-8.0, color="gray", linestyle="--", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(merged["id"], rotation=30, ha="right", fontsize=8.5)
    ax.set_ylabel("Afinidad Vina (kcal/mol)")
    ax.set_title("Fase 24: ¿Las cabezas ácidas limpian las quinasas manteniendo FABP5/PPARD/ALOX15?")
    ax.invert_yaxis()
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    fig.savefig(RES_DIR / "fase24_acidos_anti_kinome.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
