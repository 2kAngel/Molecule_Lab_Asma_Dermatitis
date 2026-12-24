"""Fase 7B: Selectividad cruzada FABP5 vs FABP4 + paquete Colab Gnina para el Top 20 FDA completo (Paso B)."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import re
import subprocess
import zipfile

import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import smiles_to_ligand_pdbqt


def _dock_fabp4_b_worker(task: tuple) -> dict | None:
    name, qed, mw, smiles, fabp5_kcal, vina_exe_str, rec4_str, work_dir_str, center4 = task
    work_dir = Path(work_dir_str)
    safe = re.sub(r"[^A-Za-z0-9_-]+", "_", name)
    lig_pdbqt = work_dir / f"{safe}.pdbqt"
    out_pdbqt = work_dir / f"{safe}_out.pdbqt"

    if not lig_pdbqt.exists():
        if not smiles_to_ligand_pdbqt(smiles, lig_pdbqt):
            return None

    cmd = [
        vina_exe_str,
        "--receptor", rec4_str,
        "--ligand", str(lig_pdbqt),
        "--center_x", f"{center4[0]:.2f}",
        "--center_y", f"{center4[1]:.2f}",
        "--center_z", f"{center4[2]:.2f}",
        "--size_x", "22.0",
        "--size_y", "22.0",
        "--size_z", "22.0",
        "--exhaustiveness", "8",
        "--num_modes", "3",
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    m = re.search(r"^\s*1\s+([-0-9.]+)\s+", res.stdout, flags=re.MULTILINE)
    if not m:
        return None
    fabp4_kcal = float(m.group(1))
    delta = round(fabp5_kcal - fabp4_kcal, 3)
    return {
        "name": name,
        "mw": mw,
        "qed": qed,
        "fabp5_5UR9_kcal": round(fabp5_kcal, 3),
        "fabp4_2NNQ_kcal": round(fabp4_kcal, 3),
        "selectividad_delta": delta,
        "preferencia": "FABP5" if delta < -0.2 else ("FABP4 (off-target)" if delta > 0.2 else "Dual / Neutral"),
    }


def run_pasob_followup(project_root: Path) -> pd.DataFrame:
    vina_exe = project_root / "bin" / "vina.exe"
    rec4 = project_root / "data" / "docking_fabp4" / "2NNQ_receptor.pdbqt"
    pocket4 = parse_pdb_pocket(project_root / "data" / "pdb" / "2NNQ.pdb")
    center4 = tuple(float(x) for x in pocket4["pocket_center"])

    top20 = pd.read_csv(project_root / "results" / "fase4b_vina_fda_completo.csv").head(20)
    raw = pd.read_csv(project_root / "data" / "chembl_fda_approved.csv")

    # Reconstruir mapa name -> idx en docking_fda_all
    valid_map = {}
    valid_idx = 0
    for _, r in raw.iterrows():
        smi = str(r.get("smiles", ""))
        if not smi or smi == "nan" or "." in smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        if 120 <= mw <= 800:
            valid_map[r["name"]] = (valid_idx, smi)
            valid_idx += 1

    # Empaquetar Top 20 poses para Gnina en Colab
    zip_path = project_root / "results" / "fabp5_top20_pasob_colab.zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.write(project_root / "data" / "docking_fda" / "5UR9_receptor.pdbqt", "5UR9_receptor.pdbqt")
        zf.write(project_root / "results" / "fase4b_vina_fda_completo.csv", "fase4b_vina_fda_completo.csv")
        for _, r in top20.iterrows():
            idx, _ = valid_map[r["name"]]
            pose_p = project_root / "data" / "docking_fda_all" / f"all_fda_{idx:04d}_out.pdbqt"
            if pose_p.exists():
                safe = re.sub(r"[^A-Za-z0-9_-]+", "_", r["name"])
                zf.write(pose_p, f"poses/{safe}_out.pdbqt")
    print(f"[Zip Colab] Creado {zip_path.name} ({zip_path.stat().st_size / 1024:.1f} KB)")

    # Correr selectividad FABP4 sobre los candidatos clave del Top 20
    focus_names = [
        "LOMITAPIDE",
        "DROSPIRENONE",
        "TADALAFIL",
        "FLUOCINONIDE",
        "MIZOLASTINE",
        "IMATINIB",
        "TRIAMCINOLONE ACETONIDE",
        "APREPITANT",
        "RISPERIDONE",
        "CANDESARTAN CILEXETIL",
    ]
    sub = top20[top20["name"].isin(focus_names)]
    work_dir = project_root / "data" / "docking_fabp4"
    tasks = [
        (r["name"], float(r["qed"]), float(r["mw"]), valid_map[r["name"]][1], float(r["vina_kcal_mol"]), str(vina_exe), str(rec4), str(work_dir), center4)
        for _, r in sub.iterrows()
    ]

    rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        for res in ex.map(_dock_fabp4_b_worker, tasks):
            if res is not None:
                rows.append(res)

    df = pd.DataFrame(rows).sort_values("selectividad_delta", ascending=True).reset_index(drop=True)
    df.to_csv(project_root / "results" / "fase7b_selectividad_top20_fda.csv", index=False)

    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    y = range(len(df))
    ax.barh([i - 0.18 for i in y], df["fabp5_5UR9_kcal"], height=0.35, label="FABP5 (5UR9)", color="#0ea5e9")
    ax.barh([i + 0.18 for i in y], df["fabp4_2NNQ_kcal"], height=0.35, label="FABP4 (2NNQ)", color="#f97316")
    ax.set_yticks(list(y))
    ax.set_yticklabels(df["name"], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Afinidad AutoDock Vina (kcal/mol)")
    ax.set_title("Selectividad FABP5 vs FABP4 — Nuevas joyas del cribado FDA completo (Paso B)")
    ax.legend(); ax.grid(axis="x", alpha=0.3); plt.tight_layout()
    plt.savefig(project_root / "results" / "fase7b_selectividad_top20_fda.png", dpi=150)
    plt.close(fig)
    return df


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_pasob_followup(root)
    print("\n=== SELECTIVIDAD NUEVOS CANDIDATOS FDA (FABP5 vs FABP4) ===")
    print(df.to_string(index=False))
