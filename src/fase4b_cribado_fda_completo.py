"""Fase 4B (Paso B): Cribado AutoDock Vina completo sobre todo el catálogo ChEMBL FDA (1.242 fármacos) sin filtro QED."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import re
import subprocess
import time

import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import smiles_to_ligand_pdbqt


def _dock_fda_worker(task: tuple) -> dict | None:
    idx, row_dict, vina_exe_str, rec_str, work_dir_str, center = task
    work_dir = Path(work_dir_str)
    lig_pdbqt = work_dir / f"all_fda_{idx:04d}.pdbqt"
    out_pdbqt = work_dir / f"all_fda_{idx:04d}_out.pdbqt"

    # Reanudar sin repetir: si ya existe *_out.pdbqt, leer su afinidad directamente
    if out_pdbqt.exists() and out_pdbqt.stat().st_size > 100:
        txt = out_pdbqt.read_text(encoding="utf-8", errors="ignore")
        m_res = re.search(r"REMARK VINA RESULT:\s*([-0-9.]+)", txt)
        if m_res:
            return {
                "chembl_id": row_dict["chembl_id"],
                "name": row_dict["name"],
                "mw": row_dict["mw"],
                "logp": row_dict["logp"],
                "qed": row_dict["qed"],
                "vina_kcal_mol": float(m_res.group(1)),
            }

    if not lig_pdbqt.exists():
        if not smiles_to_ligand_pdbqt(row_dict["smiles"], lig_pdbqt):
            return None

    cmd = [
        vina_exe_str,
        "--receptor", rec_str,
        "--ligand", str(lig_pdbqt),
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
    return {
        "chembl_id": row_dict["chembl_id"],
        "name": row_dict["name"],
        "mw": row_dict["mw"],
        "logp": row_dict["logp"],
        "qed": row_dict["qed"],
        "vina_kcal_mol": float(m.group(1)),
    }


def run_full_fda_screen(project_root: Path, max_workers: int = 6) -> pd.DataFrame:
    t0 = time.perf_counter()
    raw = pd.read_csv(project_root / "data" / "chembl_fda_approved.csv")

    valid_rows = []
    for _, r in raw.iterrows():
        smi = str(r.get("smiles", ""))
        if not smi or smi == "nan" or "." in smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        if mw < 120 or mw > 800:
            continue
        valid_rows.append(
            {
                "chembl_id": r["chembl_id"],
                "name": r["name"],
                "smiles": smi,
                "mw": round(mw, 2),
                "logp": round(Descriptors.MolLogP(mol), 2),
                "qed": round(QED.qed(mol), 3),
            }
        )

    print(f"[Paso B] Fármacos FDA válidos (120-800 Da, sin sales): {len(valid_rows)} / {len(raw)}", flush=True)

    vina_exe = project_root / "bin" / "vina.exe"
    pdb_5ur9 = project_root / "data" / "pdb" / "5UR9.pdb"
    rec_pdbqt = project_root / "data" / "docking_fda" / "5UR9_receptor.pdbqt"
    pocket = parse_pdb_pocket(pdb_5ur9)
    center = tuple(float(x) for x in pocket["pocket_center"])

    work_dir = project_root / "data" / "docking_fda_all"
    work_dir.mkdir(parents=True, exist_ok=True)

    tasks = [
        (i, row, str(vina_exe), str(rec_pdbqt), str(work_dir), center)
        for i, row in enumerate(valid_rows)
    ]

    results = []
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_dock_fda_worker, t) for t in tasks]
        for done_i, fut in enumerate(as_completed(futs), start=1):
            res = fut.result()
            if res is not None:
                results.append(res)
            if done_i % 100 == 0 or done_i == len(tasks):
                elapsed = time.perf_counter() - t0
                print(f"  Progreso Paso B: {done_i}/{len(tasks)} ({len(results)} OK) | {elapsed:.1f}s", flush=True)

    out_df = pd.DataFrame(results).sort_values("vina_kcal_mol", ascending=True).reset_index(drop=True)
    out_df.to_csv(project_root / "results" / "fase4b_vina_fda_completo.csv", index=False)

    top20 = out_df.head(20)
    fig, ax = plt.subplots(figsize=(9.5, 6.0))
    ax.barh(range(len(top20)), top20["vina_kcal_mol"], color="#0ea5e9")
    ax.set_yticks(range(len(top20)))
    ax.set_yticklabels([f"{r['name']} (QED {r['qed']})" for _, r in top20.iterrows()], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Afinidad AutoDock Vina en FABP5 (kcal/mol)")
    ax.set_title(f"Top 20 Fármacos FDA Completos sin filtro QED ({len(out_df)} evaluados) en FABP5 (5UR9)")
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(project_root / "results" / "fase4b_top20_fda_completo.png", dpi=150)
    plt.close(fig)
    return out_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_full_fda_screen(root, max_workers=6)
    print("\n=== TOP 20 FDA COMPLETO (SIN FILTRO QED) ===")
    print(df.head(20).to_string(index=False))
