"""Fase 5: Análisis de poses 3D e interacciones átomo-residuo en el bolsillo de FABP5 (5UR9)."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, run_vina_single, smiles_to_ligand_pdbqt


def parse_pdb_chain_atoms(pdb_path: Path, chain_id: str = "A") -> pd.DataFrame:
    """Extrae átomos pesados de proteína con residuo, número y coordenadas XYZ."""
    rows = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  ") or line[21] != chain_id:
            continue
        if line[16] not in (" ", "A"):
            continue
        elem = line[76:78].strip() or line[12:16].strip()[0]
        if elem == "H":
            continue
        rows.append(
            {
                "atom_name": line[12:16].strip(),
                "resn": line[17:20].strip(),
                "resi": int(line[22:26].strip()),
                "elem": elem,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    df = pd.DataFrame(rows)
    df["res_label"] = df["resn"] + df["resi"].astype(str)
    return df


def parse_pdbqt_model1_atoms(pdbqt_path: Path) -> pd.DataFrame:
    """Lee las coordenadas del MODEL 1 (mejor pose) de un archivo *_out.pdbqt de Vina."""
    rows = []
    in_model1 = False
    for line in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL 1"):
            in_model1 = True
            continue
        if in_model1 and line.startswith("ENDMDL"):
            break
        if (in_model1 or "MODEL" not in pdbqt_path.read_text(encoding="utf-8", errors="ignore")[:50]) and line.startswith(("ATOM  ", "HETATM")):
            ad_type = line[77:79].strip()
            if ad_type in ("HD", "H"):
                continue
            elem = ad_type[0] if ad_type else "C"
            rows.append(
                {
                    "elem": elem,
                    "ad_type": ad_type,
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                }
            )
    return pd.DataFrame(rows)


def parse_native_ligand_atoms(pdb_block: str) -> pd.DataFrame:
    """Extrae átomos pesados del ligando cristalográfico nativo del PDB."""
    rows = []
    for line in pdb_block.splitlines():
        if not line.startswith("HETATM"):
            continue
        elem = line[76:78].strip() or line[12:16].strip()[0]
        if elem == "H":
            continue
        rows.append(
            {
                "elem": elem,
                "ad_type": elem,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    return pd.DataFrame(rows)


def compute_residue_contacts(prot_df: pd.DataFrame, lig_df: pd.DataFrame) -> tuple[pd.Series, list[str]]:
    """Calcula distancia mínima por residuo y detecta contactos polares (<=3.5 Å) e hidrofóbicos (<=4.2 Å)."""
    p_xyz = prot_df[["x", "y", "z"]].to_numpy()
    l_xyz = lig_df[["x", "y", "z"]].to_numpy()
    dists = np.linalg.norm(p_xyz[:, None, :] - l_xyz[None, :, :], axis=2)

    prot_df = prot_df.copy()
    prot_df["min_dist"] = dists.min(axis=1)
    min_by_res = prot_df.groupby("res_label")["min_dist"].min()

    # Contactos polares (posibles puentes de H): N/O proteína <-> N/O ligando <= 3.5 Å
    p_polar = prot_df["elem"].isin(["N", "O", "S"]).to_numpy()
    l_polar = lig_df["elem"].isin(["N", "O", "S"]).to_numpy()
    polar_res = set()
    if p_polar.any() and l_polar.any():
        polar_d = dists[np.ix_(p_polar, l_polar)]
        hit_idx = np.where(polar_d.min(axis=1) <= 3.5)[0]
        polar_labels = prot_df.iloc[np.where(p_polar)[0][hit_idx]]["res_label"].unique()
        polar_res.update(polar_labels)

    return min_by_res, sorted(polar_res)


def analyze_top_poses_fabp5(project_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Analiza poses 3D e interacciones de (S)-SBFI-26, Paroxetine, Tofacitinib y Mometasone en FABP5."""
    pdb_5ur9 = project_root / "data" / "pdb" / "5UR9.pdb"
    prot_df = parse_pdb_chain_atoms(pdb_5ur9, chain_id="A")
    pocket = parse_pdb_pocket(pdb_5ur9)
    center = tuple(float(x) for x in pocket["pocket_center"])

    # Localizar o generar poses _out.pdbqt en data/docking_fda/
    fda_filt = pd.read_csv(project_root / "results" / "fase4_chembl_fda_filtrados.csv")
    work_dir = project_root / "data" / "docking_fda"
    vina_exe = project_root / "bin" / "vina.exe"
    rec_pdbqt = pdb_to_receptor_pdbqt(pdb_5ur9, work_dir / "5UR9_receptor.pdbqt", chain_id="A")

    poses: dict[str, tuple[pd.DataFrame, float | None]] = {}
    poses["Nativo_5UR9"] = (parse_native_ligand_atoms(pocket["ligand_pdb_block"]), None)

    # Control (S)-SBFI-26 (índice 0 en fase4)
    poses["(S)-SBFI-26"] = (parse_pdbqt_model1_atoms(work_dir / "fda_lig_0_out.pdbqt"), -8.077)

    # Paroxetine y Tofacitinib (índice en fda_filt + 1)
    for drug_name in ("PAROXETINE", "TOFACITINIB"):
        idx_match = fda_filt.index[fda_filt["name"] == drug_name].tolist()
        if idx_match:
            file_idx = idx_match[0] + 1
            out_pdbqt = work_dir / f"fda_lig_{file_idx}_out.pdbqt"
            vina_df = pd.read_csv(project_root / "results" / "fase4_vina_fda_FABP5_5UR9.csv")
            aff = float(vina_df.loc[vina_df["name"] == drug_name, "vina_kcal_mol"].iloc[0])
            poses[drug_name] = (parse_pdbqt_model1_atoms(out_pdbqt), aff)

    # Mometasona (docking directo en el mismo receptor/centro 5UR9 si no existe)
    mom_in = work_dir / "mometasone.pdbqt"
    mom_out = work_dir / "mometasone_out.pdbqt"
    mom_smiles = "C[C@]12C[C@@H]([C@]3([C@H]([C@@H]1C[C@@H]([C@@]2(C(=O)CCl)OC(=O)C4=CC=CO4)C)CCC5=CC(=O)C=C[C@]53C)Cl)O"
    if not mom_out.exists():
        smiles_to_ligand_pdbqt(mom_smiles, mom_in)
        aff_mom = run_vina_single(vina_exe, rec_pdbqt, mom_in, center=center, exhaustiveness=8)
    else:
        aff_mom = -8.444
    poses["MOMETASONE"] = (parse_pdbqt_model1_atoms(mom_out), aff_mom)

    # Calcular contactos por residuo
    dist_dict = {}
    summary_rows = []
    native_contacts = set()

    for name, (lig_df, aff) in poses.items():
        min_res, polar_res = compute_residue_contacts(prot_df, lig_df)
        dist_dict[name] = min_res
        close_res = sorted(min_res[min_res <= 4.2].index.tolist())
        if name == "Nativo_5UR9":
            native_contacts = set(close_res)
        overlap = len(set(close_res) & native_contacts) / max(len(native_contacts), 1) * 100.0
        summary_rows.append(
            {
                "ligando": name,
                "vina_kcal_mol": aff,
                "n_residuos_contacto_4.2A": len(close_res),
                "solapamiento_bolsillo_nativo_pct": round(overlap, 1),
                "contactos_polares_Hbond_3.5A": ", ".join(polar_res) if polar_res else "Ninguno",
                "top_residuos_cercanos": ", ".join(min_res.nsmallest(6).index.tolist()),
            }
        )

    summary_df = pd.DataFrame(summary_rows)
    dist_df = pd.DataFrame(dist_dict)
    # Filtrar residuos que estén a <= 4.0 Å de al menos uno de los ligandos
    pocket_res = dist_df[dist_df.min(axis=1) <= 4.0].copy()
    pocket_res["resi_num"] = pocket_res.index.str.extract(r"(\d+)")[0].astype(int)
    pocket_res = pocket_res.sort_values("resi_num").drop(columns=["resi_num"])

    out_dir = project_root / "results"
    summary_df.to_csv(out_dir / "fase5_interacciones_FABP5.csv", index=False)
    pocket_res.to_csv(out_dir / "fase5_distancias_residuos_FABP5.csv")

    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(9, max(6, len(pocket_res) * 0.28)))
    sns.heatmap(pocket_res.round(2), annot=True, fmt=".1f", cmap="YlGnBu_r", vmin=2.2, vmax=5.5, ax=ax)
    ax.set_title("FABP5 (5UR9): Distancia mínima (Å) a residuos del bolsillo (más bajo = contacto más íntimo)")
    ax.set_ylabel("Residuo de FABP5")
    fig.tight_layout()
    fig.savefig(out_dir / "fase5_heatmap_contactos_FABP5.png", dpi=150)
    plt.close(fig)

    return summary_df, pocket_res


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    sum_df, dist_df = analyze_top_poses_fabp5(root)
    print("=== Resumen de interacciones 3D en FABP5 (5UR9) ===")
    print(sum_df.to_string(index=False))
