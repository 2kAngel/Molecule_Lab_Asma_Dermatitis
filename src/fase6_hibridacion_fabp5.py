"""Fase 6: Hibridación molecular combinatoria (500 híbridos de novo) + Docking paralelo en FABP5 (5UR9)."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import re
import subprocess
import time

import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdMolDescriptors

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import smiles_to_ligand_pdbqt
from src.fase5_interacciones_3d_FABP5 import (
    compute_residue_contacts,
    parse_native_ligand_atoms,
    parse_pdb_chain_atoms,
    parse_pdbqt_model1_atoms,
)

# Fragmentos inspirados en Mometasona, Paroxetina, (S)-SBFI-26 y Tofacitinib
# Usamos marcadores [*:1] y [*:2] para unir con Chem.molzip de RDKit (química 100% válida).
HYDRO_CAPS = [
    ("Furoil", "O=C([*:1])c1ccoc1"),                     # Mometasona furoato
    ("Benzodioxol", "c1cc([*:1])ccc12OCO2"),             # Paroxetina
    ("DiFPh", "Fc1ccc([*:1])c(F)c1"),                    # Difluorofenilo
    ("FPh", "Fc1ccc([*:1])cc1"),                         # Paroxetina fluorofenilo
    ("ClPh", "Clc1ccc([*:1])cc1"),                       # Clorofenilo
    ("CF3Ph", "FC(F)(F)c1ccc([*:1])cc1"),                # Trifluorometilfenilo
    ("MeOPh", "COc1ccc([*:1])cc1"),                      # SBFI-26 metoxifenilo
    ("tBuPh", "CC(C)(C)c1ccc([*:1])cc1"),                # Terbutilfenilo
    ("Cyclohexyl", "C1CCC([*:1])CC1"),                   # Ciclohexilo
    ("Naphthyl", "c1ccc2c([*:1])cccc2c1"),               # Naftilo
    ("MePiperidin", "CN1CCC([*:1])CC1"),                 # Tofacitinib-like
    ("Indanyl", "c1ccc2c(c1)CC([*:1])C2"),               # Indanilo hidrofóbico
]

CORES = [
    ("Ph_14", "[*:1]c1ccc([*:2])cc1"),
    ("Ph_13", "[*:1]c1cccc([*:2])c1"),
    ("Biph", "[*:1]c1ccc(-c2ccc([*:2])cc2)cc1"),
    ("Naph_26", "[*:1]c1ccc2cc([*:2])ccc2c1"),
    ("PiperidPh", "[*:1]N1CCC(c2ccc([*:2])cc2)CC1"),
    ("AmidePh", "[*:1]NC(=O)c1ccc([*:2])cc1"),
    ("RevAmidePh", "[*:1]C(=O)Nc1ccc([*:2])cc1"),
    ("EtherPh", "[*:1]Oc1ccc([*:2])cc1"),
    ("CH2Ph", "[*:1]Cc1ccc([*:2])cc1"),
    ("Indole", "[*:1]c1ccc2[nH]cc([*:2])c2c1"),
    ("Benzofur", "[*:1]c1ccc2oc([*:2])cc2c1"),
    ("Pyridine", "[*:1]c1ccc([*:2])nc1"),
]

POLAR_HEADS = [
    ("COOH", "[*:2]C(=O)O"),
    ("CH2COOH", "[*:2]CC(=O)O"),
    ("OCH2COOH", "[*:2]OCC(=O)O"),
    ("AcylSulf", "[*:2]C(=O)NS(=O)(=O)C"),
    ("Sulfonam", "[*:2]S(=O)(=O)N"),
    ("Tetrazol", "[*:2]c1nnn[nH]1"),
    ("Hydroxam", "[*:2]C(=O)NO"),
    ("Amide", "[*:2]C(=O)N"),
    ("CONHTet", "[*:2]C(=O)Nc1nnn[nH]1"),
    ("Nitrile", "[*:2]CC#N"),
]


def _zip_fragments(cap_smi: str, core_smi: str, polar_smi: str) -> str | None:
    """Une CAP-[*:1]-CORE-[*:2]-POLAR de forma químicamente válida usando RDKit."""
    try:
        m_cap = Chem.MolFromSmiles(cap_smi)
        m_core = Chem.MolFromSmiles(core_smi)
        m_pol = Chem.MolFromSmiles(polar_smi)
        if not (m_cap and m_core and m_pol):
            return None
        # Etiquetar isotope=1 en [*:1] y isotope=2 en [*:2] para molzip
        combo1 = Chem.CombineMols(m_cap, m_core)
        for a in combo1.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetIsotope(1 if a.GetAtomMapNum() == 1 else 2)
                a.SetAtomMapNum(0)
        # molzip une átomos dummy con el mismo mapNum; usamos atomMapNum=1 primero
        m_cap_c = Chem.Mol(m_cap)
        m_core_c = Chem.Mol(m_core)
        for a in m_cap_c.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetAtomMapNum(1)
        for a in m_core_c.GetAtoms():
            if a.GetAtomicNum() == 0 and a.GetAtomMapNum() == 2:
                a.SetAtomMapNum(99)  # proteger [*:2] temporalmente
        step1 = Chem.molzip(Chem.CombineMols(m_cap_c, m_core_c))
        if step1 is None:
            return None
        # Ahora unir [*:99] con [*:2] de polar
        m_pol_c = Chem.Mol(m_pol)
        for a in step1.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetAtomMapNum(2)
        for a in m_pol_c.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetAtomMapNum(2)
        step2 = Chem.molzip(Chem.CombineMols(step1, m_pol_c))
        if step2 is None:
            return None
        Chem.SanitizeMol(step2)
        return Chem.MolToSmiles(step2, isomericSmiles=False, canonical=True)
    except Exception:
        return None


def generate_500_hybrids(target_count: int = 500) -> pd.DataFrame:
    """Genera 500 moléculas híbridas únicas, válidas y drug-like para FABP5."""
    seen = set()
    rows = []
    for cap_name, cap_smi in HYDRO_CAPS:
        for core_name, core_smi in CORES:
            for pol_name, pol_smi in POLAR_HEADS:
                smi = _zip_fragments(cap_smi, core_smi, pol_smi)
                if not smi or smi in seen:
                    continue
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    continue
                mw = Descriptors.MolWt(mol)
                logp = Descriptors.MolLogP(mol)
                qed = QED.qed(mol)
                rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
                if not (250 <= mw <= 580 and 1.0 <= logp <= 5.5 and qed >= 0.40 and rot <= 9):
                    continue
                seen.add(smi)
                idx = len(rows) + 1
                rows.append(
                    {
                        "hybrid_id": f"HYB_{idx:03d}",
                        "design": f"{cap_name}+{core_name}+{pol_name}",
                        "smiles": smi,
                        "mw": round(mw, 2),
                        "logp": round(logp, 2),
                        "qed": round(qed, 3),
                        "rot_bonds": int(rot),
                    }
                )
                if len(rows) >= target_count:
                    return pd.DataFrame(rows)
    return pd.DataFrame(rows)


def _dock_one_worker(task: tuple) -> dict | None:
    """Worker aislado para docking paralelo (1 CPU por instancia de Vina)."""
    idx, row_dict, vina_exe_str, rec_str, work_dir_str, center, exhaustiveness = task
    vina_exe = Path(vina_exe_str)
    rec_pdbqt = Path(rec_str)
    work_dir = Path(work_dir_str)
    lig_pdbqt = work_dir / f"{row_dict['hybrid_id']}.pdbqt"
    out_pdbqt = work_dir / f"{row_dict['hybrid_id']}_out.pdbqt"

    if not lig_pdbqt.exists():
        if not smiles_to_ligand_pdbqt(row_dict["smiles"], lig_pdbqt):
            return None

    cmd = [
        str(vina_exe),
        "--receptor", str(rec_pdbqt),
        "--ligand", str(lig_pdbqt),
        "--center_x", f"{center[0]:.2f}",
        "--center_y", f"{center[1]:.2f}",
        "--center_z", f"{center[2]:.2f}",
        "--size_x", "22.0",
        "--size_y", "22.0",
        "--size_z", "22.0",
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", "3",
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    m = re.search(r"^\s*1\s+([-0-9.]+)\s+", res.stdout, flags=re.MULTILINE)
    if not m:
        return None
    return {**row_dict, "vina_kcal_mol": float(m.group(1)), "pose_file": str(out_pdbqt)}


def run_hybrid_campaign(project_root: Path, n_hybrids: int = 500, max_workers: int = 6) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Genera 500 híbridos, los dockea en paralelo en FABP5 (5UR9) y analiza el Top 5."""
    t0 = time.perf_counter()
    hyb_df = generate_500_hybrids(target_count=n_hybrids)
    print(f"[Fase 6] Híbridos válidos generados: {len(hyb_df)}")

    vina_exe = project_root / "bin" / "vina.exe"
    pdb_5ur9 = project_root / "data" / "pdb" / "5UR9.pdb"
    rec_pdbqt = project_root / "data" / "docking_fda" / "5UR9_receptor.pdbqt"
    pocket = parse_pdb_pocket(pdb_5ur9)
    center = tuple(float(x) for x in pocket["pocket_center"])

    work_dir = project_root / "data" / "docking_hibridos"
    work_dir.mkdir(parents=True, exist_ok=True)

    tasks = [
        (i, r.to_dict(), str(vina_exe), str(rec_pdbqt), str(work_dir), center, 4)
        for i, (_, r) in enumerate(hyb_df.iterrows())
    ]

    results = []
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_dock_one_worker, t) for t in tasks]
        for done_i, fut in enumerate(as_completed(futs), start=1):
            res = fut.result()
            if res is not None:
                results.append(res)
            if done_i % 50 == 0 or done_i == len(tasks):
                elapsed = time.perf_counter() - t0
                print(f"  Progreso: {done_i}/{len(tasks)} ({len(results)} OK) | {elapsed:.1f}s")

    all_df = pd.DataFrame(results).sort_values("vina_kcal_mol", ascending=True).reset_index(drop=True)
    all_csv = project_root / "results" / "fase6_hibridos_500_FABP5.csv"
    all_df.to_csv(all_csv, index=False)

    # Re-docking de alta precisión (exhaustiveness=8) y análisis de contactos 3D en el Top 5
    top5_raw = all_df.head(5).copy()
    prot_df = parse_pdb_chain_atoms(pdb_5ur9, chain_id="A")
    nat_df = parse_native_ligand_atoms(pocket["ligand_pdb_block"])
    nat_min, _ = compute_residue_contacts(prot_df, nat_df)
    nat_pocket = set(nat_min[nat_min <= 4.2].index)

    top5_rows = []
    for _, r in top5_raw.iterrows():
        refined = _dock_one_worker((0, r.to_dict(), str(vina_exe), str(rec_pdbqt), str(work_dir), center, 8))
        pose_path = Path(refined["pose_file"])
        lig_df = parse_pdbqt_model1_atoms(pose_path)
        min_res, polar_res = compute_residue_contacts(prot_df, lig_df)
        pocket_res = set(min_res[min_res <= 4.2].index)
        overlap = 100.0 * len(pocket_res & nat_pocket) / max(1, len(nat_pocket))
        dyad_hit = "ARG129" in polar_res or "TYR131" in polar_res
        top5_rows.append(
            {
                "hybrid_id": refined["hybrid_id"],
                "design": refined["design"],
                "smiles": refined["smiles"],
                "mw": refined["mw"],
                "logp": refined["logp"],
                "qed": refined["qed"],
                "vina_ex8_kcal_mol": refined["vina_kcal_mol"],
                "pocket_overlap_pct": round(overlap, 1),
                "polar_contacts": ", ".join(polar_res) if polar_res else "Ninguno",
                "hits_ARG129_TYR131": dyad_hit,
            }
        )

    top5_df = pd.DataFrame(top5_rows).sort_values("vina_ex8_kcal_mol", ascending=True).reset_index(drop=True)
    top5_csv = project_root / "results" / "fase6_hibridos_top5_FABP5.csv"
    top5_df.to_csv(top5_csv, index=False)

    # Gráfica comparativa Top 5 vs Mometasona y Control
    fig, ax = plt.subplots(figsize=(9, 4.8))
    labels = [f"{r['hybrid_id']} ({r['design']})" for _, r in top5_df.iterrows()] + [
        "MOMETASONE FUROATE [FDA #1]",
        "(S)-SBFI-26 [Control]",
    ]
    vals = list(top5_df["vina_ex8_kcal_mol"]) + [-8.898, -8.077]
    colors = ["#0ea5e9"] * len(top5_df) + ["#22c55e", "#f59e0b"]
    y = range(len(labels))
    ax.barh(y, vals, color=colors)
    ax.set_yticks(list(y))
    ax.set_yticklabels(labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Afinidad AutoDock Vina (kcal/mol, más negativo = mejor)")
    ax.set_title("Top 5 Híbridos de novo (de 500 evaluados) vs Mometasona y Control en FABP5 (5UR9)")
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(project_root / "results" / "fase6_top5_hibridos.png", dpi=150)
    plt.close(fig)

    return all_df, top5_df


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    all_df, top5_df = run_hybrid_campaign(root, n_hybrids=500, max_workers=6)
    print("\n=== TOP 5 HÍBRIDOS FINAL (exhaustiveness=8) ===")
    print(top5_df[["hybrid_id", "design", "vina_ex8_kcal_mol", "pocket_overlap_pct", "polar_contacts"]].to_string(index=False))
