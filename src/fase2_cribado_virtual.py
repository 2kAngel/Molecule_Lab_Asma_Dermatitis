"""Pipeline de Fase 2: Cribado virtual 2D/3D, QED/ADMET y similitud Tanimoto con RDKit."""

from __future__ import annotations

from pathlib import Path
import importlib.util

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


TARGET_CATALOG: dict[str, dict[str, str]] = {
    "FABP5_POCKET": {
        "protein": "FABP5",
        "domain": "Intracellular lipid-binding pocket (supervivencia de células T_RM e inflamación)",
        "pdb_id": "5UR9",
        "rationale": "Top cicatriz residual en GSE157194 (AL_m0=9.08 -> Dupilumab_m3=9.38, FDR=1.3e-4); diana altamente druggable.",
    },
    "STAT6_SH2": {
        "protein": "STAT6",
        "domain": "SH2 domain (dimerización y translocación nuclear)",
        "pdb_id": "4Y5W",
        "rationale": "Expresión basal alta y persistente tras dupilumab en GSE157194 (mean log2CPM ~7.88).",
    },
    "JAK1_ATP": {
        "protein": "JAK1",
        "domain": "Kinase ATP-binding pocket (control positivo)",
        "pdb_id": "3EYG",
        "rationale": "Control positivo con inhibidores aprobados (upadacitinib/abrocitinib) para calibrar el docking.",
    },
}


def rdkit_available() -> bool:
    """Comprueba si RDKit está instalado en el entorno actual."""
    return importlib.util.find_spec("rdkit") is not None


def passes_lipinski_rule_of_five(mw: float, logp: float, hbd: int, hba: int) -> bool:
    """Evalúa la Regla de los 5 de Lipinski (permite máximo 1 violación)."""
    violations = sum([mw > 500.0, logp > 5.0, hbd > 5, hba > 10])
    return violations <= 1


def get_sample_repurposing_panel() -> list[dict[str, str]]:
    """Librería curada de fármacos aprobados y sondas experimentales para reposicionamiento."""
    return [
        {"name": "AS1517499 (sonda STAT6)", "clase": "Inhibidor STAT6", "smiles": "CC(C)OC1=CC=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C"},
        {"name": "Fenofibrato (FDA, PPAR/lípidos)", "clase": "Modulador lipídico", "smiles": "CC(C)OC(=O)C(C)(C)OC1=CC=C(C=C1)C(=O)C2=CC=C(C=C2)Cl"},
        {"name": "Ibuprofeno (FDA, AINE)", "clase": "AINE / Ácido graso mimético", "smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"},
        {"name": "Indometacina (FDA, AINE)", "clase": "AINE / Bolsillo hidrofóbico", "smiles": "CC1=C(C2=C(N1C(=O)C3=CC=C(C=C3)Cl)C=CC(=C2)OC)CC(=O)O"},
        {"name": "Rosiglitazona (FDA, PPARg)", "clase": "Modulador lipídico", "smiles": "CN(CCOC1=CC=C(C=C1)CC2C(=O)NC(=O)S2)C3=CC=CC=N3"},
        {"name": "Montelukast (FDA, asma)", "clase": "Antileucotrieno", "smiles": "CC(C)(O)C1=CC=CC=C1CC[C@@H](SCC2(CC2)CC(=O)O)C3=CC=CC(=C3)/C=C/C4=NC5=C(C=CC(=C5)Cl)C=C4"},
        {"name": "Zafirlukast (FDA, asma)", "clase": "Antileucotrieno", "smiles": "COC1=C(C=CC(=C1)CC2=CN(C3=C2C=C(C=C3)NC(=O)OC4CCCC4)C)C(=O)NS(=O)(=O)C5=CC=CC=C5C"},
        {"name": "Upadacitinib (FDA, JAK1)", "clase": "Control positivo JAK1", "smiles": "CC[C@@H]1CN(C[C@@H]1C2=CN=C3N2C=CN3)C(=O)NCC(F)(F)F"},
        {"name": "Abrocitinib (FDA, JAK1)", "clase": "Control positivo JAK1", "smiles": "CCCS(=O)(=O)NC1CC(C1)N(C)C2=NC=NC3=C2C=CN3"},
        {"name": "Ruxolitinib (FDA, JAK1/2)", "clase": "Inhibidor JAK", "smiles": "N#CC[C@H](C1CCCC1)N2C=C(C=N2)C3=NC=NC4=C3C=CN4"},
        {"name": "Leflunomida (FDA, inmunomodulador)", "clase": "Inmunomodulador", "smiles": "CC1=C(C=NO1)C(=O)NC2=CC=C(C=C2)C(F)(F)F"},
        {"name": "Mometasona (FDA, corticoide)", "clase": "Corticoide", "smiles": "C[C@]12C[C@@H]([C@]3([C@H]([C@@H]1C[C@@H]([C@@]2(C(=O)CCl)OC(=O)C4=CC=CO4)C)CCC5=CC(=O)C=C[C@]53C)Cl)O"},
        {"name": "Ciclosporina A (control negativo Lipinski)", "clase": "Péptido cíclico grande", "smiles": "CC[C@@H]1NC(=O)[C@H]([C@H](O)[C@H](C)C\\C=C\\C)N(C)C(=O)[C@H](C(C)C)N(C)C(=O)[C@H](CC(C)C)N(C)C(=O)[C@H](CC(C)C)N(C)C(=O)[C@@H](C)NC(=O)[C@H](C)NC(=O)[C@H](CC(C)C)N(C)C(=O)[C@H](C(C)C)N(C)C1=O"},
    ]


def screen_library_rdkit(panel: list[dict[str, str]] | None = None) -> pd.DataFrame:
    """Calcula descriptores 2D, QED, energía 3D (MMFF94) y similitud Tanimoto."""
    if not rdkit_available():
        raise ImportError("RDKit no está instalado. Instálalo con: pip install rdkit")

    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem, Descriptors, Descriptors3D, Lipinski, QED, rdFingerprintGenerator

    if panel is None:
        panel = get_sample_repurposing_panel()

    fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    ref_fabp5 = Chem.MolFromSmiles("CCCCCCCC/C=C\\CCCCCCCC(=O)O")  # Ácido oleico (ligando natural FABP5)
    ref_fp = fp_gen.GetFingerprint(ref_fabp5)

    rows = []
    for item in panel:
        mol = Chem.MolFromSmiles(item["smiles"])
        if mol is None:
            continue

        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        tpsa = Descriptors.TPSA(mol)
        rot_bonds = Lipinski.NumRotatableBonds(mol)
        qed_score = QED.qed(mol)
        lip_ok = passes_lipinski_rule_of_five(mw, logp, hbd, hba)

        fp = fp_gen.GetFingerprint(mol)
        sim_oleico = DataStructs.TanimotoSimilarity(fp, ref_fp)

        # Generación de confórmero 3D y minimización energética MMFF94
        mol_3d = Chem.AddHs(mol)
        status = AllChem.EmbedMolecule(mol_3d, AllChem.ETKDGv3())
        mmff_energy = float("nan")
        rgyr = float("nan")
        if status == 0:
            AllChem.MMFFOptimizeMolecule(mol_3d, maxIters=200)
            props = AllChem.MMFFGetMoleculeProperties(mol_3d)
            if props is not None:
                ff = AllChem.MMFFGetMoleculeForceField(mol_3d, props)
                if ff is not None:
                    mmff_energy = ff.CalcEnergy()
            rgyr = Descriptors3D.RadiusOfGyration(mol_3d)

        # Puntuación compuesta de priorización (QED + similitud lipídica + cumplimiento Lipinski)
        composite = (0.7 * qed_score + 0.3 * sim_oleico) if lip_ok else 0.0

        rows.append(
            {
                "name": item["name"],
                "clase": item["clase"],
                "mw": round(mw, 2),
                "logp": round(logp, 2),
                "hbd": int(hbd),
                "hba": int(hba),
                "tpsa": round(tpsa, 2),
                "rot_bonds": int(rot_bonds),
                "qed": round(qed_score, 3),
                "lipinski_ok": lip_ok,
                "sim_ligando_FABP5": round(sim_oleico, 3),
                "rgyr_3d_A": round(rgyr, 2) if pd.notna(rgyr) else float("nan"),
                "mmff94_kcal_mol": round(mmff_energy, 2) if pd.notna(mmff_energy) else float("nan"),
                "score_fase2": round(composite, 3),
            }
        )

    return pd.DataFrame(rows).sort_values("score_fase2", ascending=False).reset_index(drop=True)


def rank_docking_results(df: pd.DataFrame, affinity_col: str = "vina_kcal_mol") -> pd.DataFrame:
    """Filtra por Lipinski/ADMET básico y ordena por mejor afinidad de unión (más negativa)."""
    filtered = df[df["lipinski_ok"]].copy()
    return filtered.sort_values(affinity_col, ascending=True).reset_index(drop=True)


def run_phase2(project_root: Path) -> pd.DataFrame:
    """Ejecuta el cribado 2D/3D con RDKit, guarda CSV y gráfica QED vs LogP."""
    out_dir = project_root / "results"
    out_dir.mkdir(parents=True, exist_ok=True)

    df = screen_library_rdkit()
    df.to_csv(out_dir / "fase2_cribado_rdkit.csv", index=False)

    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(9, 6))
    sns.scatterplot(
        data=df,
        x="logp",
        y="qed",
        hue="lipinski_ok",
        size="mw",
        sizes=(60, 320),
        palette={True: "#1b9e77", False: "#d95f02"},
        alpha=0.85,
        ax=ax,
    )
    for _, r in df.iterrows():
        short_name = r["name"].split(" (")[0]
        ax.annotate(short_name, (r["logp"], r["qed"]), xytext=(5, 4), textcoords="offset points", fontsize=8)

    ax.axvline(5.0, color="grey", linestyle="--", linewidth=1, label="Límite Lipinski LogP=5")
    ax.set_title("Fase 2 (RDKit): Espacio Químico ADMET (QED vs LogP)")
    ax.set_xlabel("LogP (Lipofilicidad)")
    ax.set_ylabel("QED (Drug-likeness 0–1)")
    fig.tight_layout()
    fig.savefig(out_dir / "fase2_admet_qed_plot.png", dpi=150)
    plt.close(fig)
    return df


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    df_res = run_phase2(root)
    print(df_res[["name", "mw", "logp", "qed", "lipinski_ok", "sim_ligando_FABP5", "rgyr_3d_A", "score_fase2"]].to_string(index=False))
