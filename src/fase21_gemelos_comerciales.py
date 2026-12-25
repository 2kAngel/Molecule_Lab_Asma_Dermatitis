# -*- coding: utf-8 -*-
"""
Fase 21: Búsqueda de 'gemelos comerciales/catalogables' de NL_1675 y NL_0669
en ChEMBL y PubChem por similitud 2D, seguida de evaluación ADMET y docking 3D
(AutoDock Vina 1.2.7, exh=8) frente a FABP5, PPARD, ALOX15 y ABL1.
"""

from __future__ import annotations

import re
import subprocess
import sys
import urllib.parse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors, FilterCatalog, QED, rdMolDescriptors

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


def tanimoto(smi1: str, smi2: str) -> float:
    m1, m2 = Chem.MolFromSmiles(smi1), Chem.MolFromSmiles(smi2)
    if not (m1 and m2):
        return 0.0
    fp1 = AllChem.GetMorganFingerprintAsBitVect(m1, 2, nBits=2048)
    fp2 = AllChem.GetMorganFingerprintAsBitVect(m2, 2, nBits=2048)
    return float(DataStructs.TanimotoSimilarity(fp1, fp2))


def query_chembl_similar(smiles: str, threshold: int = 60) -> list[dict]:
    enc = urllib.parse.quote(smiles, safe="")
    url = f"https://www.ebi.ac.uk/chembl/api/data/similarity/{enc}/{threshold}.json"
    try:
        r = requests.get(url, params={"limit": 30}, timeout=25)
        if r.status_code != 200:
            return []
        hits = []
        for m in r.json().get("molecules", []):
            st = (m.get("molecule_structures") or {}).get("canonical_smiles")
            if not st:
                continue
            hits.append({
                "source": "ChEMBL",
                "ext_id": m.get("molecule_chembl_id"),
                "name": m.get("pref_name") or m.get("molecule_chembl_id"),
                "max_phase": m.get("max_phase"),
                "smiles": st,
            })
        return hits
    except Exception:
        return []


def query_pubchem_similar(smiles: str, threshold: int = 75) -> list[dict]:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastsimilarity_2d/smiles/{urllib.parse.quote(smiles, safe='')}/property/CanonicalSMILES,Title/JSON"
    try:
        r = requests.get(url, params={"Threshold": threshold, "MaxRecords": 25}, timeout=25)
        if r.status_code != 200:
            return []
        props = r.json().get("PropertyTable", {}).get("Properties", [])
        hits = []
        for p in props:
            st = p.get("CanonicalSMILES") or p.get("ConnectivitySMILES")
            if not st:
                continue
            cid = p.get("CID")
            hits.append({
                "source": "PubChem",
                "ext_id": f"CID_{cid}",
                "name": p.get("Title") or f"CID_{cid}",
                "max_phase": None,
                "smiles": st,
            })
        return hits
    except Exception:
        return []


def dock_job(task: tuple) -> dict:
    ext_id, smiles, tname, rec_pdbqt, cx, cy, cz = task
    lig_pdbqt = WORK_DIR / "ligands" / f"twin_{ext_id}.pdbqt"
    if not lig_pdbqt.exists():
        ok = smiles_to_ligand_pdbqt(smiles, lig_pdbqt)
        if not ok or not lig_pdbqt.exists():
            return {"ext_id": ext_id, "target": tname, "affinity": None}
    out_pdbqt = WORK_DIR / f"twin_{ext_id}_{tname}.pdbqt"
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
        "--exhaustiveness", "8",
        "--num_modes", "1",
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", proc.stdout, re.MULTILINE)
    aff = float(m.group(1)) if m else None
    if out_pdbqt.exists():
        out_pdbqt.unlink(missing_ok=True)
    return {"ext_id": ext_id, "target": tname, "affinity": aff}


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    (WORK_DIR / "ligands").mkdir(parents=True, exist_ok=True)

    top_df = pd.read_csv(RES_DIR / "fase14b_top80_vs_ABL1.csv")
    queries = top_df[top_df["id"].isin(["NL_1675", "NL_0669"])].to_dict("records")

    params_pains = FilterCatalog.FilterCatalogParams()
    params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    cat_pains = FilterCatalog.FilterCatalog(params_pains)

    all_twins: dict[str, dict] = {}
    for q in queries:
        qid, qsmi = q["id"], q["smiles"]
        hits = query_chembl_similar(qsmi, threshold=55) + query_pubchem_similar(qsmi, threshold=70)
        for h in hits:
            mol = Chem.MolFromSmiles(h["smiles"])
            if not mol:
                continue
            can = Chem.MolToSmiles(mol, isomericSmiles=False)
            sim = tanimoto(qsmi, can)
            mw = Descriptors.MolWt(mol)
            if sim < 0.45 or not (240 <= mw <= 480):
                continue
            key = f"{qid}__{can}"
            if key not in all_twins or sim > all_twins[key]["tanimoto"]:
                pains_n = len(cat_pains.GetMatches(mol))
                all_twins[key] = {
                    "query_parent": qid,
                    "ext_id": h["ext_id"],
                    "source": h["source"],
                    "name": h["name"],
                    "max_phase": h["max_phase"],
                    "tanimoto": round(sim, 3),
                    "mw": round(mw, 2),
                    "logp": round(Descriptors.MolLogP(mol), 2),
                    "qed": round(QED.qed(mol), 3),
                    "pains": pains_n,
                    "smiles": can,
                }

    twins_df = pd.DataFrame(list(all_twins.values()))
    if twins_df.empty:
        print("No se encontraron gemelos comerciales por encima del umbral.")
        return

    # Tomar top 12 por cada padre (máx 24) ordenados por Tanimoto
    twins_top = (
        twins_df.sort_values(["query_parent", "tanimoto"], ascending=[True, False])
        .groupby("query_parent")
        .head(12)
        .reset_index(drop=True)
    )
    print(f"Gemelos encontrados: {len(twins_df)} totales; evaluando Top {len(twins_top)} en 4 dianas (exh=8)...", flush=True)

    receptors = {}
    for name, pdb_path in TARGETS.items():
        info = parse_pdb_pocket(pdb_path)
        cx, cy, cz = info["pocket_center"]
        rec_pdbqt = WORK_DIR / f"{name}_rec.pdbqt"
        if not rec_pdbqt.exists():
            pdb_to_receptor_pdbqt(pdb_path, rec_pdbqt)
        receptors[name] = (str(rec_pdbqt), float(cx), float(cy), float(cz))

    tasks = []
    for _, r in twins_top.iterrows():
        for tname, (rec_pdbqt, cx, cy, cz) in receptors.items():
            tasks.append((r["ext_id"], r["smiles"], tname, rec_pdbqt, cx, cy, cz))

    scores: dict[str, dict[str, float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(dock_job, t) for t in tasks]
        for fut in as_completed(futs):
            res = fut.result()
            if res["affinity"] is not None:
                scores.setdefault(res["ext_id"], {})[res["target"]] = res["affinity"]

    out_rows = []
    for _, r in twins_top.iterrows():
        sc = scores.get(r["ext_id"], {})
        f5, pp, al, ab = sc.get("FABP5_5UR9"), sc.get("PPARD_3TKM"), sc.get("ALOX15_4NRE"), sc.get("ABL1_2HYY")
        lip = [v for v in (f5, pp, al) if v is not None]
        med = sum(lip) / len(lip) if len(lip) == 3 else None
        gain = (med - ab) if (med is not None and ab is not None) else None
        out_rows.append({
            **r.to_dict(),
            "FABP5_5UR9": f5,
            "PPARD_3TKM": pp,
            "ALOX15_4NRE": al,
            "ABL1_2HYY": ab,
            "media_3_lip": round(med, 3) if med is not None else None,
            "gain_media_vs_ABL1": round(gain, 3) if gain is not None else None,
        })

    res_df = pd.DataFrame(out_rows).sort_values("gain_media_vs_ABL1", ascending=True, na_position="last")
    out_csv = RES_DIR / "fase21_gemelos_comerciales.csv"
    res_df.to_csv(out_csv, index=False)
    print("\n=== TOP GEMELOS COMERCIALES (SIMILITUD + VINA EXH=8) ===")
    cols = ["query_parent", "ext_id", "source", "tanimoto", "qed", "FABP5_5UR9", "PPARD_3TKM", "ALOX15_4NRE", "ABL1_2HYY", "media_3_lip", "gain_media_vs_ABL1"]
    print(res_df[cols].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
