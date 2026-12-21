"""Fase 7 (Paso A): Test de selectividad cruzada FABP5 (5UR9) vs FABP4 (2NNQ)."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import re
import subprocess

import matplotlib.pyplot as plt
import pandas as pd

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt


def _dock_fabp4_worker(task: tuple) -> dict | None:
    name, group, smiles, fabp5_kcal, vina_exe_str, rec_str, work_dir_str, center = task
    vina_exe = Path(vina_exe_str)
    work_dir = Path(work_dir_str)
    safe = re.sub(r"[^A-Za-z0-9_-]+", "_", name)
    lig_pdbqt = work_dir / f"{safe}.pdbqt"
    out_pdbqt = work_dir / f"{safe}_out.pdbqt"

    if not lig_pdbqt.exists():
        if not smiles_to_ligand_pdbqt(smiles, lig_pdbqt):
            return None

    cmd = [
        str(vina_exe),
        "--receptor", rec_str,
        "--ligand", str(lig_pdbqt),
        "--center_x", f"{center[0]:.2f}",
        "--center_y", f"{center[1]:.2f}",
        "--center_z", f"{center[2]:.2f}",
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
    delta = round(fabp5_kcal - fabp4_kcal, 3)  # < 0 favorece FABP5
    return {
        "name": name,
        "group": group,
        "fabp5_5UR9_kcal": round(fabp5_kcal, 3),
        "fabp4_2NNQ_kcal": round(fabp4_kcal, 3),
        "selectividad_delta": delta,
        "preferencia": "FABP5" if delta < -0.2 else ("FABP4 (off-target)" if delta > 0.2 else "Dual / Neutral"),
    }


def run_selectivity_panel(project_root: Path) -> pd.DataFrame:
    vina_exe = project_root / "bin" / "vina.exe"
    pdb_2nnq = project_root / "data" / "pdb" / "2NNQ.pdb"
    work_dir = project_root / "data" / "docking_fabp4"
    work_dir.mkdir(parents=True, exist_ok=True)

    rec_fabp4 = pdb_to_receptor_pdbqt(pdb_2nnq, work_dir / "2NNQ_receptor.pdbqt", chain_id="A")
    pocket4 = parse_pdb_pocket(pdb_2nnq)
    center4 = tuple(float(x) for x in pocket4["pocket_center"])
    print(f"[FABP4 2NNQ] Centro bolsillo: {center4}")

    # Cargar SMILES y energías FABP5 (5UR9) reales
    hyb5 = pd.read_csv(project_root / "results" / "fase6_hibridos_top5_FABP5.csv")
    chembl = pd.read_csv(project_root / "data" / "chembl_fda_approved.csv").set_index("name")
    cort = pd.read_csv(project_root / "results" / "fase4_corticoides_FABP5_5UR9.csv").set_index("name")
    fda_v = pd.read_csv(project_root / "results" / "fase4_vina_fda_FABP5_5UR9.csv").set_index("name")

    candidates = []
    for _, r in hyb5.iterrows():
        candidates.append((r["hybrid_id"], "Hibrido_de_novo", r["smiles"], float(r["vina_ex8_kcal_mol"])))

    fda_list = [
        ("FLURBIPROFEN", "FDA_Gnina_Top1"),
        ("PAROXETINE", "FDA_Vina_Top1"),
        ("TOFACITINIB", "FDA_JAK"),
        ("FLUTICASONE PROPIONATE", "Corticoide"),
        ("DEXAMETHASONE", "Corticoide"),
        ("MOMETASONE FUROATE", "Corticoide"),
    ]
    for dname, grp in fda_list:
        smi = str(chembl.loc[dname, "smiles"])
        if dname in cort.index:
            f5 = float(cort.loc[dname, "vina_kcal_mol"])
        elif dname in fda_v.index:
            f5 = float(fda_v.loc[dname, "vina_kcal_mol"])
        else:
            continue
        candidates.append((dname, grp, smi, f5))

    # Control (S)-SBFI-26
    sbfi_smi = "COc1ccc([C@H]2[C@@H](C(=O)O)[C@H](c3ccccc3)[C@H]2C(=O)Nc2ccccc2)cc1"
    candidates.append(("(S)-SBFI-26", "Control", sbfi_smi, -8.077))

    tasks = [
        (name, grp, smi, f5, str(vina_exe), str(rec_fabp4), str(work_dir), center4)
        for name, grp, smi, f5 in candidates
    ]

    rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        for res in ex.map(_dock_fabp4_worker, tasks):
            if res is not None:
                rows.append(res)

    df = pd.DataFrame(rows).sort_values("selectividad_delta", ascending=True).reset_index(drop=True)
    df.to_csv(project_root / "results" / "fase7_selectividad_FABP5_vs_FABP4.csv", index=False)

    # Gráfica comparativa
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    y = range(len(df))
    ax.barh([i - 0.18 for i in y], df["fabp5_5UR9_kcal"], height=0.35, label="FABP5 (5UR9 - Diana)", color="#0ea5e9")
    ax.barh([i + 0.18 for i in y], df["fabp4_2NNQ_kcal"], height=0.35, label="FABP4 (2NNQ - Off-target)", color="#f97316")
    ax.set_yticks(list(y))
    ax.set_yticklabels(df["name"], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Afinidad AutoDock Vina (kcal/mol, más negativo = unión más fuerte)")
    ax.set_title("Selectividad Cruzada: FABP5 (Diana T_RM/Epitelio) vs FABP4 (Adipocitos/Macrófagos)")
    ax.legend()
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(project_root / "results" / "fase7_selectividad_FABP5_vs_FABP4.png", dpi=150)
    plt.close(fig)
    return df


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_selectivity_panel(root)
    print("\n=== SELECTIVIDAD FABP5 vs FABP4 (ordenado por preferencia FABP5) ===")
    print(df.to_string(index=False))
