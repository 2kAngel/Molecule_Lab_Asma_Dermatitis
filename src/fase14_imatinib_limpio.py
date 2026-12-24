"""Fase 14 (1B): Diseño de 'Imatinib limpio' (sin grupo hinge-binder de quinasa BCR-ABL) para PPARD + ALOX15 + FABP5."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import re
import subprocess
import time

import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt

# Bloques izquierdos NO-quinasa (reemplazan a piridina-pirimidina-NH de Imatinib)
LEFT_CAPS = [
    ("FPh", "Fc1ccc(cc1)"),
    ("DiFPh", "Fc1ccc(c(F)c1)"),
    ("CF3Ph", "FC(F)(F)c1ccc(cc1)"),
    ("Indole", "c1ccc2[nH]cc(c2c1)"),
    ("Benzodiox", "c1cc2c(cc1)OCO2"),
    ("Naphthyl", "c1ccc2ccccc2c1"),
    ("Cyclohex", "C1CCCCC1"),
    ("Furan", "c1ccoc1"),
]

# Conectores centrales + cola de Imatinib (toluamida + fenil-metilpiperazina / morfolina / ácido)
RIGHT_TAILS = [
    ("ImatTail_Pip", "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1"),
    ("ImatTail_Morph", "Cc1ccc(NC(=O)c2ccc(CN3CCOCC3)cc2)cc1"),
    ("ImatTail_COOH", "Cc1ccc(NC(=O)c2ccc(C(=O)O)cc2)cc1"),
    ("ImatTail_Tet", "Cc1ccc(NC(=O)c2ccc(-c3nnn[nH]3)cc2)cc1"),
]

# Plantillas SMILES verificadas combinando LEFT_CAPS (como sustituyente en el tolueno) + RIGHT_TAILS
CLEAN_TEMPLATES = [
    ("FPh_Pip", "Fc1ccc(-c2ccc(C)c(NC(=O)c3ccc(CN4CCN(C)CC4)cc3)c2)cc1"),
    ("DiFPh_Pip", "Fc1ccc(-c2ccc(C)c(NC(=O)c3ccc(CN4CCN(C)CC4)cc3)c2)c(F)c1"),
    ("CF3Ph_Pip", "FC(F)(F)c1ccc(-c2ccc(C)c(NC(=O)c3ccc(CN4CCN(C)CC4)cc3)c2)cc1"),
    ("Indole_Pip", "Cc1ccc(-c2ccc3[nH]ccc3c2)cc1NC(=O)c1ccc(CN2CCN(C)CC2)cc1"),
    ("Benzodiox_Pip", "Cc1ccc(-c2ccc3c(c2)OCO3)cc1NC(=O)c1ccc(CN2CCN(C)CC2)cc1"),
    ("Naphthyl_Pip", "Cc1ccc(-c2ccc3ccccc3c2)cc1NC(=O)c1ccc(CN2CCN(C)CC2)cc1"),
    ("Cyclohex_Pip", "Cc1ccc(C2CCCCC2)cc1NC(=O)c1ccc(CN2CCN(C)CC2)cc1"),
    ("Furan_Pip", "Cc1ccc(-c2ccoc2)cc1NC(=O)c1ccc(CN2CCN(C)CC2)cc1"),
    ("FPh_Morph", "Fc1ccc(-c2ccc(C)c(NC(=O)c3ccc(CN4CCOCC4)cc3)c2)cc1"),
    ("DiFPh_Morph", "Fc1ccc(-c2ccc(C)c(NC(=O)c3ccc(CN4CCOCC4)cc3)c2)c(F)c1"),
    ("CF3Ph_Morph", "FC(F)(F)c1ccc(-c2ccc(C)c(NC(=O)c3ccc(CN4CCOCC4)cc3)c2)cc1"),
    ("Indole_Morph", "Cc1ccc(-c2ccc3[nH]ccc3c2)cc1NC(=O)c1ccc(CN2CCOCC2)cc1"),
    ("Benzodiox_Morph", "Cc1ccc(-c2ccc3c(c2)OCO3)cc1NC(=O)c1ccc(CN2CCOCC2)cc1"),
    ("Naphthyl_Morph", "Cc1ccc(-c2ccc3ccccc3c2)cc1NC(=O)c1ccc(CN2CCOCC2)cc1"),
    ("FPh_COOH", "Fc1ccc(-c2ccc(C)c(NC(=O)c3ccc(C(=O)O)cc3)c2)cc1"),
    ("CF3Ph_COOH", "FC(F)(F)c1ccc(-c2ccc(C)c(NC(=O)c3ccc(C(=O)O)cc3)c2)cc1"),
    ("Indole_COOH", "Cc1ccc(-c2ccc3[nH]ccc3c2)cc1NC(=O)c1ccc(C(=O)O)cc1"),
    ("Benzodiox_COOH", "Cc1ccc(-c2ccc3c(c2)OCO3)cc1NC(=O)c1ccc(C(=O)O)cc1"),
    ("FPh_Tet", "Fc1ccc(-c2ccc(C)c(NC(=O)c3ccc(-c4nnn[nH]4)cc3)c2)cc1"),
    ("CF3Ph_Tet", "FC(F)(F)c1ccc(-c2ccc(C)c(NC(=O)c3ccc(-c4nnn[nH]4)cc3)c2)cc1"),
    ("Indole_Tet", "Cc1ccc(-c2ccc3[nH]ccc3c2)cc1NC(=O)c1ccc(-c2nnn[nH]2)cc1"),
    ("Benzodiox_Tet", "Cc1ccc(-c2ccc3c(c2)OCO3)cc1NC(=O)c1ccc(-c2nnn[nH]2)cc1"),
    # Variantes con linker -O- (tipo éter difenílico, cero afinidad hinge quinasa)
    ("FPhO_Pip", "Fc1ccc(Oc2ccc(C)c(NC(=O)c3ccc(CN4CCN(C)CC4)cc3)c2)cc1"),
    ("CF3PhO_Pip", "FC(F)(F)c1ccc(Oc2ccc(C)c(NC(=O)c3ccc(CN4CCN(C)CC4)cc3)c2)cc1"),
    ("FPhO_Morph", "Fc1ccc(Oc2ccc(C)c(NC(=O)c3ccc(CN4CCOCC4)cc3)c2)cc1"),
    ("CF3PhO_Morph", "FC(F)(F)c1ccc(Oc2ccc(C)c(NC(=O)c3ccc(CN4CCOCC4)cc3)c2)cc1"),
]


def _dock_worker(task: tuple) -> dict | None:
    tname, nm, qed, mw, lig_str, vina_str, rec_str, out_dir_str, center, ex = task
    out_p = Path(out_dir_str) / f"{tname}_{nm}_out.pdbqt"
    cmd = [
        vina_str, "--receptor", rec_str, "--ligand", lig_str,
        "--center_x", f"{center[0]:.2f}", "--center_y", f"{center[1]:.2f}", "--center_z", f"{center[2]:.2f}",
        "--size_x", "22.0", "--size_y", "22.0", "--size_z", "22.0",
        "--exhaustiveness", str(ex), "--num_modes", "3", "--cpu", "1", "--out", str(out_p),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    m = re.search(r"^\s*1\s+([-0-9.]+)\s+", res.stdout, flags=re.MULTILINE)
    if not m:
        return None
    return {"target": tname, "name": nm, "qed": qed, "mw": mw, "kcal": float(m.group(1))}


def run_fase14(project_root: Path, max_workers: int = 6) -> pd.DataFrame:
    t0 = time.perf_counter()
    vina_exe = project_root / "bin" / "vina.exe"
    work_dir = project_root / "data" / "docking_imatinib_clean"
    work_dir.mkdir(parents=True, exist_ok=True)

    # Preparar 4 receptores: FABP5, PPARD, ALOX15 + off-target ABL1 (2HYY)
    rec_info = {}
    for tname, pdb_code in [("FABP5_5UR9", "5UR9"), ("PPARD_3TKM", "3TKM"), ("ALOX15_4NRE", "4NRE"), ("ABL1_2HYY", "2HYY")]:
        pdb_p = project_root / "data" / "pdb" / f"{pdb_code}.pdb"
        rec_p = pdb_to_receptor_pdbqt(pdb_p, work_dir / f"{tname}_rec.pdbqt", chain_id="A")
        center = tuple(float(x) for x in parse_pdb_pocket(pdb_p)["pocket_center"])
        rec_info[tname] = (rec_p, center)
        print(f"[{tname}] Centro: {tuple(round(x, 2) for x in center)}", flush=True)

    chembl = pd.read_csv(project_root / "data" / "chembl_fda_approved.csv").set_index("name")
    imat_smi = str(chembl.loc["IMATINIB", "smiles"])

    mols = [("IMATINIB_ORIG", imat_smi)] + CLEAN_TEMPLATES
    lig_meta = {}
    for nm, smi in mols:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        lp = work_dir / f"{nm}.pdbqt"
        if not lp.exists():
            if not smiles_to_ligand_pdbqt(smi, lp):
                continue
        lig_meta[nm] = (lp, round(QED.qed(mol), 3), round(Descriptors.MolWt(mol), 1), Chem.MolToSmiles(mol))

    tasks = []
    for tname, (rec_p, center) in rec_info.items():
        for nm, (lp, qed, mw, _) in lig_meta.items():
            tasks.append((tname, nm, qed, mw, str(lp), str(vina_exe), str(rec_p), str(work_dir), center, 4))

    print(f"[Fase 14] Ejecutando {len(tasks)} dockings ({len(lig_meta)} moléculas x 4 dianas)...", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_dock_worker, tasks):
            if res is not None:
                rows.append(res)

    piv = pd.DataFrame(rows).pivot(index="name", columns="target", values="kcal").reset_index()
    piv["qed"] = piv["name"].map(lambda n: lig_meta[n][1])
    piv["mw"] = piv["name"].map(lambda n: lig_meta[n][2])
    piv["smiles"] = piv["name"].map(lambda n: lig_meta[n][3])
    piv["media_3_lip"] = piv[["FABP5_5UR9", "PPARD_3TKM", "ALOX15_4NRE"]].mean(axis=1).round(3)
    piv["gain_vs_ABL1"] = (piv["media_3_lip"] - piv["ABL1_2HYY"]).round(3)  # Más negativo = evita ABL1 y pega a las 3 lipídicas
    piv = piv.sort_values("gain_vs_ABL1", ascending=True).reset_index(drop=True)
    piv.to_csv(project_root / "results" / "fase14_imatinib_limpio.csv", index=False)

    top10 = piv.head(10)
    fig, ax = plt.subplots(figsize=(10, 5.2))
    y = range(len(top10))
    ax.barh([i - 0.18 for i in y], top10["media_3_lip"], height=0.35, label="Media 3 dianas (PPARD+ALOX15+FABP5)", color="#0ea5e9")
    ax.barh([i + 0.18 for i in y], top10["ABL1_2HYY"], height=0.35, label="ABL1 Cáncer (2HYY - off-target a evitar)", color="#ef4444")
    ax.set_yticks(list(y))
    ax.set_yticklabels([f"{r['name']} (QED {r['qed']})" for _, r in top10.iterrows()], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Afinidad Vina (kcal/mol)")
    ax.set_title(f"Imatinib Limpio: Mantener eje lipídico evitando quinasa ABL1 ({time.perf_counter()-t0:.0f}s)")
    ax.legend(); ax.grid(axis="x", alpha=0.3); plt.tight_layout()
    plt.savefig(project_root / "results" / "fase14_imatinib_limpio.png", dpi=150)
    plt.close(fig)
    return piv


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    df = run_fase14(root, max_workers=6)
    print("\n=== FASE 14: IMATINIB LIMPIO vs IMATINIB ORIGINAL (ordenado por ganancia vs ABL1) ===")
    cols = ["name", "qed", "mw", "PPARD_3TKM", "ALOX15_4NRE", "FABP5_5UR9", "media_3_lip", "ABL1_2HYY", "gain_vs_ABL1"]
    print(df[cols].head(15).to_string(index=False))
