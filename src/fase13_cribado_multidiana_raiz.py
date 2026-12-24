"""Fase 13: Cribado virtual 3D multidiana sobre PPARD (3TKM, jefe de FABP5) y ALOX15 (4NRE, puente Piel<->Pulmón)."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import re
import subprocess
import time

import matplotlib.pyplot as plt
import pandas as pd

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt


def _dock_multi_worker(task: tuple) -> dict | None:
    target_name, drug_name, qed, lig_pdbqt_str, vina_exe_str, rec_str, out_dir_str, center = task
    safe = re.sub(r"[^A-Za-z0-9_-]+", "_", drug_name)
    out_pdbqt = Path(out_dir_str) / f"{target_name}_{safe}_out.pdbqt"
    cmd = [
        vina_exe_str,
        "--receptor", rec_str,
        "--ligand", lig_pdbqt_str,
        "--center_x", f"{center[0]:.2f}",
        "--center_y", f"{center[1]:.2f}",
        "--center_z", f"{center[2]:.2f}",
        "--size_x", "22.0",
        "--size_y", "22.0",
        "--size_z", "22.0",
        "--exhaustiveness", "4",
        "--num_modes", "3",
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    m = re.search(r"^\s*1\s+([-0-9.]+)\s+", res.stdout, flags=re.MULTILINE)
    if not m:
        return None
    return {"target": target_name, "name": drug_name, "qed": qed, "kcal": float(m.group(1))}


def run_fase13(project_root: Path, max_workers: int = 6) -> pd.DataFrame:
    t0 = time.perf_counter()
    vina_exe = project_root / "bin" / "vina.exe"
    work_dir = project_root / "data" / "docking_multidiana"
    work_dir.mkdir(parents=True, exist_ok=True)

    # Preparar receptores PPARD (3TKM) y ALOX15 (4NRE)
    targets = {}
    for tname, pdb_code in [("PPARD_3TKM", "3TKM"), ("ALOX15_4NRE", "4NRE")]:
        pdb_p = project_root / "data" / "pdb" / f"{pdb_code}.pdb"
        rec_p = pdb_to_receptor_pdbqt(pdb_p, work_dir / f"{tname}_rec.pdbqt", chain_id="A")
        center = tuple(float(x) for x in parse_pdb_pocket(pdb_p)["pocket_center"])
        targets[tname] = (rec_p, center)
        print(f"[{tname}] Centro: {tuple(round(x, 2) for x in center)}", flush=True)

    # Construir lista curada (~65 fármacos: Top 50 QED + Corticoides + Top Paso B)
    chembl = pd.read_csv(project_root / "data" / "chembl_fda_approved.csv").set_index("name")
    fda50 = pd.read_csv(project_root / "results" / "fase4_vina_fda_FABP5_5UR9.csv")
    cort = pd.read_csv(project_root / "results" / "fase4_corticoides_FABP5_5UR9.csv")
    pasob = pd.read_csv(project_root / "results" / "fase4b_vina_fda_completo.csv")

    fabp5_map = {}
    qed_map = {}
    for df_src in (fda50, cort, pasob):
        for _, r in df_src.iterrows():
            nm = r["name"]
            if nm not in fabp5_map and nm in chembl.index:
                fabp5_map[nm] = float(r["vina_kcal_mol"])
                qed_map[nm] = float(r["qed"])

    extra_names = [
        "FLUOCINONIDE", "TRIAMCINOLONE ACETONIDE", "MIZOLASTINE", "IMATINIB",
        "TADALAFIL", "DROSPIRENONE", "LOMITAPIDE", "MOMETASONE FUROATE",
        "FLUTICASONE PROPIONATE", "DEXAMETHASONE", "BUDESONIDE",
    ]
    selected = list(dict.fromkeys(list(fda50["name"]) + extra_names))
    selected = [n for n in selected if n in chembl.index and n in fabp5_map]

    # Preparar PDBQT de ligandos una sola vez
    lig_files = {}
    for nm in selected:
        safe = re.sub(r"[^A-Za-z0-9_-]+", "_", nm)
        lp = work_dir / f"{safe}.pdbqt"
        if not lp.exists():
            if not smiles_to_ligand_pdbqt(str(chembl.loc[nm, "smiles"]), lp):
                continue
        lig_files[nm] = lp

    tasks = []
    for tname, (rec_p, center) in targets.items():
        for nm, lp in lig_files.items():
            tasks.append((tname, nm, qed_map[nm], str(lp), str(vina_exe), str(rec_p), str(work_dir), center))

    print(f"[Fase 13] Ejecutando {len(tasks)} dockings ({len(lig_files)} fármacos x 2 dianas)...", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_dock_multi_worker, tasks):
            if res is not None:
                rows.append(res)

    raw_df = pd.DataFrame(rows)
    piv = raw_df.pivot(index="name", columns="target", values="kcal").reset_index()
    piv["FABP5_5UR9"] = piv["name"].map(fabp5_map)
    piv["qed"] = piv["name"].map(qed_map)
    piv["media_3_dianas"] = piv[["PPARD_3TKM", "ALOX15_4NRE", "FABP5_5UR9"]].mean(axis=1).round(3)
    piv = piv.sort_values("media_3_dianas", ascending=True).reset_index(drop=True)
    piv.to_csv(project_root / "results" / "fase13_multidiana_PPARD_ALOX15_FABP5.csv", index=False)

    top15 = piv.head(15)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    y = range(len(top15))
    ax.barh([i - 0.25 for i in y], top15["PPARD_3TKM"], height=0.25, label="PPARD (3TKM - Jefe FABP5)", color="#8b5cf6")
    ax.barh([i for i in y], top15["ALOX15_4NRE"], height=0.25, label="ALOX15 (4NRE - Puente)", color="#ef4444")
    ax.barh([i + 0.25 for i in y], top15["FABP5_5UR9"], height=0.25, label="FABP5 (5UR9 - Okupas)", color="#0ea5e9")
    ax.set_yticks(list(y))
    ax.set_yticklabels(top15["name"], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Afinidad Vina (kcal/mol)")
    ax.set_title(f"Top 15 Fármacos FDA Multidiana (PPARD + ALOX15 + FABP5) | {time.perf_counter()-t0:.0f}s")
    ax.legend(); ax.grid(axis="x", alpha=0.3); plt.tight_layout()
    plt.savefig(project_root / "results" / "fase13_multidiana_top15.png", dpi=150)
    plt.close(fig)
    return piv


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_fase13(root, max_workers=6)
    print("\n=== TOP 15 FÁRMACOS MULTIDIANA (PPARD + ALOX15 + FABP5) ===")
    print(df.head(15)[["name", "qed", "PPARD_3TKM", "ALOX15_4NRE", "FABP5_5UR9", "media_3_dianas"]].to_string(index=False))
