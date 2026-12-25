# -*- coding: utf-8 -*-
"""
Fase 23: Perfilado de seguridad 'Off-Target' en el Kinoma Humano (AlphaFold DB + Vina 1.2.7).

Objetivo:
  Comprobar si NL_1675 y NL_0669 (que ya soltaron ABL1 frente a FABP5/PPARD/ALOX15)
  también evitan un panel representativo de 10 quinasas humanas esenciales y dianas
  clásicas de Imatinib, usando estructuras de AlphaFold DB y localizando su bolsillo
  ATP mediante los residuos anotados en UniProt.
  Control positivo de quinasa: Imatinib.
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
import requests

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt

VINA_EXE = ROOT / "bin" / "vina.exe"
AF_DIR = ROOT / "data" / "alphafold_kinome"
WORK_DIR = ROOT / "data" / "docking_kinome"
RES_DIR = ROOT / "results"

KINASE_PANEL = {
    "ABL1": "P00519",
    "KIT": "P10721",
    "PDGFRA": "P16234",
    "CSF1R": "P07333",
    "LCK": "P06239",
    "SRC": "P12931",
    "JAK1": "P23458",
    "BTK": "Q06187",
    "EGFR": "P00533",
    "MAPK14": "Q16539",
}

LIGANDS = {
    "Imatinib_CTRL": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "NL_1675": "O=C(C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3)N1CCOCC1",
    "NL_0669": "O=C(c1cn(C23CC4CC(CC(C4)C2)C3)c2ccccc12)N1CCOCC1",
}


def fetch_alphafold_pdb(gene: str, uniprot_id: str) -> Path:
    pdb_path = AF_DIR / f"AF_{gene}_{uniprot_id}.pdb"
    if pdb_path.exists() and pdb_path.stat().st_size > 10000:
        return pdb_path
    # Consultar API oficial de AlphaFold DB para obtener la URL exacta del PDB más reciente
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    r = requests.get(api_url, timeout=30)
    r.raise_for_status()
    entries = r.json()
    pdb_url = entries[0]["pdbUrl"]
    r_pdb = requests.get(pdb_url, timeout=60)
    r_pdb.raise_for_status()
    pdb_path.write_text(r_pdb.text, encoding="utf-8")
    return pdb_path


def get_uniprot_atp_and_domain(uniprot_id: str) -> tuple[list[int], tuple[int, int] | None]:
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    r = requests.get(url, timeout=25)
    r.raise_for_status()
    data = r.json()
    res_nums = set()
    kinase_dom = None
    for feat in data.get("features", []):
        ftype = feat.get("type", "")
        desc = str(feat.get("description", "")).lower()
        loc = feat.get("location") or {}
        st = (loc.get("start") or {}).get("value")
        en = (loc.get("end") or {}).get("value")
        if ftype == "Domain" and "protein kinase" in desc and st and en:
            kinase_dom = (int(st), int(en))
        if ftype == "Binding site":
            lig = str((feat.get("ligand") or {}).get("name", "")).upper()
            if "ATP" in lig and st and en:
                for x in range(int(st), int(en) + 1):
                    res_nums.add(x)
    if kinase_dom and res_nums:
        in_dom = [x for x in res_nums if kinase_dom[0] <= x <= kinase_dom[1]]
        if in_dom:
            return sorted(in_dom), kinase_dom
    return sorted(res_nums), kinase_dom


def crop_pdb_to_domain(pdb_path: Path, dom_pdb_path: Path, dom_range: tuple[int, int] | None) -> Path:
    if not dom_range:
        return pdb_path
    lo, hi = max(1, dom_range[0] - 15), dom_range[1] + 15
    lines = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  "):
            res_seq = int(line[22:26].strip())
            if lo <= res_seq <= hi:
                lines.append(line)
    lines.append("END")
    dom_pdb_path.write_text("\n".join(lines), encoding="utf-8")
    return dom_pdb_path


def compute_pocket_center(pdb_path: Path, res_nums: list[int]) -> tuple[float, float, float]:
    coords = []
    res_set = set(res_nums)
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        res_seq = int(line[22:26].strip())
        if res_seq in res_set:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            coords.append((x, y, z))
    arr = np.array(coords, dtype=float)
    center = arr.mean(axis=0)
    return float(center[0]), float(center[1]), float(center[2])


def dock_job(task: tuple) -> dict:
    mol_id, lig_pdbqt, gene, rec_pdbqt, cx, cy, cz = task
    out_pdbqt = WORK_DIR / f"{mol_id}_{gene}_out.pdbqt"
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
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", proc.stdout, re.MULTILINE)
    aff = float(m.group(1)) if m else None
    if out_pdbqt.exists():
        out_pdbqt.unlink(missing_ok=True)
    return {"molecule": mol_id, "kinase": gene, "affinity": aff}


def main() -> None:
    AF_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    RES_DIR.mkdir(parents=True, exist_ok=True)

    # Preparar ligandos
    lig_paths = {}
    for mid, smi in LIGANDS.items():
        lp = WORK_DIR / f"{mid}.pdbqt"
        if not lp.exists():
            smiles_to_ligand_pdbqt(smi, lp)
        lig_paths[mid] = str(lp)

    # Descargar y preparar receptores AlphaFold recortados al dominio quinasa
    receptors = {}
    for gene, uid in KINASE_PANEL.items():
        pdb_path = fetch_alphafold_pdb(gene, uid)
        atp_res, dom_range = get_uniprot_atp_and_domain(uid)
        dom_pdb = crop_pdb_to_domain(pdb_path, WORK_DIR / f"AF_{gene}_dom.pdb", dom_range)
        cx, cy, cz = compute_pocket_center(dom_pdb, atp_res)
        rec_pdbqt = WORK_DIR / f"AF_{gene}_dom_rec.pdbqt"
        if not rec_pdbqt.exists():
            pdb_to_receptor_pdbqt(dom_pdb, rec_pdbqt)
        receptors[gene] = (str(rec_pdbqt), cx, cy, cz)
        print(f"[AlphaFold] {gene} ({uid}): dom {dom_range}, {len(atp_res)} residuos ATP -> centro ({cx:.1f}, {cy:.1f}, {cz:.1f})", flush=True)

    tasks = []
    for mid, lp in lig_paths.items():
        for gene, (rec_pdbqt, cx, cy, cz) in receptors.items():
            tasks.append((mid, lp, gene, rec_pdbqt, cx, cy, cz))

    print(f"[Vina exh=8] Lanzando {len(tasks)} dockings sobre el panel de 10 quinasas...", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(dock_job, t) for t in tasks]
        for fut in as_completed(futs):
            rows.append(fut.result())

    df_raw = pd.DataFrame(rows)
    piv = df_raw.pivot(index="kinase", columns="molecule", values="affinity").reindex(list(KINASE_PANEL.keys()))
    piv["diff_NL1675_vs_Imatinib"] = (piv["NL_1675"] - piv["Imatinib_CTRL"]).round(3)
    piv["diff_NL0669_vs_Imatinib"] = (piv["NL_0669"] - piv["Imatinib_CTRL"]).round(3)
    piv_out = piv.reset_index()
    piv_out.to_csv(RES_DIR / "fase23_alphafold_kinome_offtarget.csv", index=False)

    print("\n=== PANEL KINOMA HUMANO (ALPHAFOLD DB, kcal/mol; menos negativo = menos riesgo) ===")
    print(piv_out.to_string(index=False))

    # Gráfico comparativo
    fig, ax = plt.subplots(figsize=(10, 5.5))
    x = np.arange(len(piv_out))
    w = 0.26
    ax.bar(x - w, piv_out["Imatinib_CTRL"], width=w, color="#c0392b", label="Imatinib (Control quinasa)")
    ax.bar(x, piv_out["NL_1675"], width=w, color="#2980b9", label="NL_1675")
    ax.bar(x + w, piv_out["NL_0669"], width=w, color="#27ae60", label="NL_0669")
    ax.axhline(-8.0, color="gray", linestyle="--", linewidth=1.0, label="Umbral riesgo fuerte (-8,0 kcal/mol)")
    ax.set_xticks(x)
    ax.set_xticklabels(piv_out["kinase"], rotation=25)
    ax.set_ylabel("Afinidad Vina (kcal/mol)")
    ax.set_title("Fase 23: Perfilado Off-Target en 10 Quinasas Humanas (AlphaFold DB)")
    ax.invert_yaxis()
    ax.legend(fontsize=8.5)
    ax.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    fig.savefig(RES_DIR / "fase23_alphafold_kinome_offtarget.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
