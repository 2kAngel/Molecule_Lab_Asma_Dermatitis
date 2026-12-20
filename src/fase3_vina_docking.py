"""Fase 3: Docking flexible real con AutoDock Vina 1.2.7 + Meeko sobre FABP5 (5UR9) y JAK1 (3EYG)."""

from __future__ import annotations

from pathlib import Path
import re
import subprocess

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase2_cribado_virtual import get_sample_repurposing_panel, passes_lipinski_rule_of_five
from rdkit.Chem import Descriptors, Lipinski


def pdb_to_receptor_pdbqt(pdb_path: Path, out_pdbqt: Path, chain_id: str = "A") -> Path:
    """Convierte átomos proteicos (ATOM) de una cadena del PDB a formato PDBQT para Vina."""
    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        if chain_id and line[21] != chain_id:
            continue
        altloc = line[16]
        if altloc not in (" ", "A"):
            continue
        elem = line[76:78].strip() or line[12:16].strip()[0]
        if elem == "H":
            continue
        ad_type = {"C": "C ", "N": "N ", "O": "OA", "S": "SA"}.get(elem, f"{elem:<2}")
        base = line[:54].ljust(54) + "  1.00  0.00"
        lines.append(f"{base}     0.000 {ad_type}")
    lines.append("END")
    out_pdbqt.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_pdbqt


def smiles_to_ligand_pdbqt(smiles: str, out_pdbqt: Path) -> bool:
    """Prepara un ligando 3D con RDKit + Meeko en formato PDBQT."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, AllChem.ETKDGv3()) != 0:
        return False
    AllChem.MMFFOptimizeMolecule(mol, maxIters=200)

    prep = MoleculePreparation()
    mol_setups = prep.prepare(mol)
    for setup in mol_setups:
        pdbqt_str, is_ok, _ = PDBQTWriterLegacy.write_string(setup)
        if is_ok:
            out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
            out_pdbqt.write_text(pdbqt_str, encoding="utf-8")
            return True
    return False


def run_vina_single(
    vina_exe: Path,
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    center: tuple[float, float, float],
    box_size: tuple[float, float, float] = (22.0, 22.0, 22.0),
    exhaustiveness: int = 8,
) -> float:
    """Ejecuta vina.exe y devuelve la mejor energía libre de unión (kcal/mol)."""
    cmd = [
        str(vina_exe),
        "--receptor",
        str(receptor_pdbqt),
        "--ligand",
        str(ligand_pdbqt),
        "--center_x",
        f"{center[0]:.2f}",
        "--center_y",
        f"{center[1]:.2f}",
        "--center_z",
        f"{center[2]:.2f}",
        "--size_x",
        f"{box_size[0]:.1f}",
        "--size_y",
        f"{box_size[1]:.1f}",
        "--size_z",
        f"{box_size[2]:.1f}",
        "--exhaustiveness",
        str(exhaustiveness),
        "--num_modes",
        "3",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in res.stdout.splitlines():
        m = re.match(r"^\s*1\s+(-?\d+\.\d+)\s+", line)
        if m:
            return float(m.group(1))
    return float("nan")


def run_vina_screen(
    project_root: Path,
    target_name: str,
    pdb_id: str,
    extra_controls: list[dict[str, str]] | None = None,
    exhaustiveness: int = 8,
) -> pd.DataFrame:
    """Ejecuta docking flexible con Vina sobre todo el panel de fármacos."""
    vina_exe = project_root / "bin" / "vina.exe"
    pdb_path = project_root / "data" / "pdb" / f"{pdb_id}.pdb"
    work_dir = project_root / "data" / "docking"
    rec_pdbqt = pdb_to_receptor_pdbqt(pdb_path, work_dir / f"{pdb_id}_receptor.pdbqt", chain_id="A")

    pocket = parse_pdb_pocket(pdb_path)
    center = tuple(float(x) for x in pocket["pocket_center"])

    panel = list(get_sample_repurposing_panel())
    if extra_controls:
        panel = extra_controls + panel

    rows = []
    for idx, item in enumerate(panel):
        mol = Chem.MolFromSmiles(item["smiles"])
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        if not passes_lipinski_rule_of_five(mw, logp, hbd, hba):
            continue

        lig_pdbqt = work_dir / f"lig_{idx}.pdbqt"
        if not smiles_to_ligand_pdbqt(item["smiles"], lig_pdbqt):
            continue

        affinity = run_vina_single(vina_exe, rec_pdbqt, lig_pdbqt, center=center, exhaustiveness=exhaustiveness)
        rows.append(
            {
                "name": item["name"],
                "clase": item["clase"],
                "mw": round(mw, 2),
                "vina_kcal_mol": affinity,
            }
        )

    df = pd.DataFrame(rows).sort_values("vina_kcal_mol", ascending=True).reset_index(drop=True)
    out_csv = project_root / "results" / f"fase3_vina_{target_name}_{pdb_id}.csv"
    df.to_csv(out_csv, index=False)
    return df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    sbfi26 = [{"name": "(S)-SBFI-26 (control positivo FABP5)", "clase": "Inhibidor conocido FABP5", "smiles": "O=C(O)[C@@H]1[C@H](c2ccc(OC)cc2)[C@H](C(=O)Nc2ccccc2)[C@H]1c1ccccc1"}]

    print("=== AutoDock Vina en FABP5 (5UR9) ===")
    df_fabp5 = run_vina_screen(root, "FABP5", "5UR9", extra_controls=sbfi26, exhaustiveness=4)
    print(df_fabp5.to_string(index=False))

    print("\n=== AutoDock Vina en STAT6 (4Y5W) ===")
    df_stat6 = run_vina_screen(root, "STAT6", "4Y5W", exhaustiveness=4)
    print(df_stat6.to_string(index=False))

    # Gráfica comparativa
    merged = pd.merge(
        df_fabp5[["name", "vina_kcal_mol"]].rename(columns={"vina_kcal_mol": "FABP5_5UR9"}),
        df_stat6[["name", "vina_kcal_mol"]].rename(columns={"vina_kcal_mol": "STAT6_4Y5W"}),
        on="name",
        how="inner",
    )
    melted = merged.melt(id_vars="name", var_name="Diana", value_name="Afinidad Vina (kcal/mol)")
    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(10, 5.5))
    sns.barplot(data=melted, y="name", x="Afinidad Vina (kcal/mol)", hue="Diana", palette="Set1", ax=ax)
    ax.set_title("Fase 3 (AutoDock Vina 1.2.7): Energía de unión (más negativo = mejor)")
    fig.tight_layout()
    fig.savefig(root / "results" / "fase3_vina_affinities.png", dpi=150)
    plt.close(fig)
