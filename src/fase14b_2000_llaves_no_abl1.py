# -*- coding: utf-8 -*-
"""
Fase 14B: Campaña masiva de 2.000 llaves moleculares NO lineales (anti-ABL1).

Objetivo:
  En la Fase 14 vimos que los 26 análogos lineales de Imatinib (esqueleto
  toluamida para-sustituido) seguían encajando con fuerza en la quinasa ABL1
  (-10.22 a -11.54 kcal/mol).
  Aquí generamos 2.000 moléculas con esqueletos ramificados, voluminosos,
  doblados (orto/meta) o espiro/alicíclicos que rompen la geometría lineal de
  Imatinib:
    - Etapa 1: Docking rápido de las 2.000 en FABP5 (5UR9, exhaustiveness=2).
    - Etapa 2: Top 80 de FABP5 evaluado a fondo (exhaustiveness=4) frente a
      PPARD (3TKM), ALOX15 (4NRE) y la diana indeseada ABL1 (2HYY).
"""

from __future__ import annotations

import argparse
import csv
import os
import random
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdMolDescriptors

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt

VINA_EXE = ROOT / "bin" / "vina.exe"
PDB_DIR = ROOT / "data" / "pdb"
WORK_DIR = ROOT / "data" / "docking_2000_clean"
LIG_DIR = WORK_DIR / "ligands"
RES_DIR = ROOT / "results"

TARGETS = {
    "FABP5_5UR9": PDB_DIR / "5UR9.pdb",
    "PPARD_3TKM": PDB_DIR / "3TKM.pdb",
    "ALOX15_4NRE": PDB_DIR / "4NRE.pdb",
    "ABL1_2HYY": PDB_DIR / "2HYY.pdb",
}

# Núcleos NO lineales (doblados orto/meta, voluminosos, puenteados, espiro o ramificados)
BENT_CORES = [
    "c1cc([*:1])c([*:2])cc1",                     # orto-fenileno
    "c1cc([*:1])cc([*:2])c1",                     # meta-fenileno
    "Cc1c([*:1])cccc1[*:2]",                      # metil-meta-fenileno
    "Fc1c([*:1])cccc1[*:2]",                      # fluoro-meta-fenileno
    "c1ccc2c(c1)c([*:1])cn2[*:2]",                # indol 1,3-doblado
    "c1ccc2c(c1)oc([*:1])c2[*:2]",                # benzofurano 2,3-doblado
    "c1ccc2c(c1)sc([*:1])c2[*:2]",                # benzotiofeno 2,3-doblado
    "c1nc([*:1])c([*:2])s1",                      # tiazol 4,5-doblado
    "c1c([*:1])nn([*:2])c1C",                     # pirazol 1,4-doblado
    "C1CC([*:1])CC([*:2])C1",                     # ciclohexano 1,3-doblado
    "C1CC([*:1])C([*:2])CC1",                     # ciclohexano 1,2-doblado
    "C1CCN([*:1])CC1[*:2]",                       # piperidina 1,2
    "C1CN([*:1])CCC1[*:2]",                       # piperidina 1,3
    "C12CC3CC(C1)CC(C2)(C3[*:1])[*:2]",           # adamantano disustituido
    "CC([*:1])([*:2])c1ccccc1",                   # carbono cuaternario ramificado
    "O=S(=O)([*:1])c1cccc([*:2])c1",              # sulfonil-meta-fenileno
    "O=C([*:1])N(C)c1ccccc1[*:2]",                # N-metil-amida orto (doblada)
    "c1ccc2ncc([*:1])c([*:2])c2c1",               # quinolina 3,4-doblada
    "C1COc2c(O1)cc([*:1])cc2[*:2]",               # benzodioxano
    "C1CCC2(CC1)CCN([*:1])CC2[*:2]",              # espiro-piperidina
    "c1ccc(O[*:1])c([*:2])c1",                    # éter orto-fenólico
    "c1cc(C(F)(F)F)c([*:1])cc1[*:2]",             # CF3-orto-fenileno
    "C1=Cc2cc([*:1])ccc2OC1[*:2]",                # cromeno
    "O=C1c2ccccc2C([*:1])([*:2])N1",              # isoindolinona espiro
    "c1cnc([*:1])c([*:2])n1",                     # pirimidina 4,5-doblada
]

# Cabezas para bolsillo lipídico (ácidos, bioisósteros, polares compactas)
HEADS_A = [
    "[*:1]C(=O)O",
    "[*:1]CC(=O)O",
    "[*:1]C(C)(C)C(=O)O",
    "[*:1]c1nnn[nH]1",
    "[*:1]NS(=O)(=O)C",
    "[*:1]C(=O)NO",
    "[*:1]c1ccc(O)cc1",
    "[*:1]c1ccc(C(=O)O)cc1",
    "[*:1]N1CCOCC1",
    "[*:1]N1CCN(C)CC1",
    "[*:1]C(=O)N1CCOCC1",
    "[*:1]c1nccs1",
    "[*:1]c1ccco1",
    "[*:1]c1ccncc1",
    "[*:1]OC(F)(F)F",
]

# Colas hidrofóbicas voluminosas/ramificadas (incompatibles con túnel estrecho ABL1)
TAILS_B = [
    "[*:2]C(C)(C)C",
    "[*:2]C1CCCCC1",
    "[*:2]C12CC3CC(C1)CC(C2)C3",
    "[*:2]c1ccc(C(C)(C)C)cc1",
    "[*:2]c1ccc(Cl)c(Cl)c1",
    "[*:2]c1ccc(F)c(C(F)(F)F)c1",
    "[*:2]c1cccc2ccccc12",
    "[*:2]c1ccc2ccccc2c1",
    "[*:2]Oc1ccc(Cl)cc1",
    "[*:2]Oc1cccc(C(F)(F)F)c1",
    "[*:2]Sc1ccccc1",
    "[*:2]Cc1ccc(C(F)(F)F)cc1",
    "[*:2]N1CCCC1",
    "[*:2]c1ccc(OC)c(OC)c1",
    "[*:2]C(c1ccccc1)c1ccccc1",
]


def generate_2000_molecules(target_count: int = 2000, seed: int = 42) -> list[dict]:
    """Genera moléculas únicas válidas con RDKit Chem.molzip rompiendo el eje lineal."""
    rng = random.Random(seed)
    candidates: dict[str, dict] = {}
    combos = [
        (i, j, k, core, head, tail)
        for i, core in enumerate(BENT_CORES)
        for j, head in enumerate(HEADS_A)
        for k, tail in enumerate(TAILS_B)
    ]
    rng.shuffle(combos)

    for i, j, k, core, head, tail in combos:
        if len(candidates) >= target_count:
            break
        m_core = Chem.MolFromSmiles(core)
        m_head = Chem.MolFromSmiles(head)
        m_tail = Chem.MolFromSmiles(tail)
        if not (m_core and m_head and m_tail):
            continue
        try:
            combined = Chem.CombineMols(Chem.CombineMols(m_core, m_head), m_tail)
            mol = Chem.molzip(combined)
            Chem.SanitizeMol(mol)
        except Exception:
            continue

        smi = Chem.MolToSmiles(mol, isomericSmiles=False)
        if smi in candidates:
            continue

        mw = Descriptors.MolWt(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        logp = Descriptors.MolLogP(mol)
        qed_val = QED.qed(mol)
        if not (250.0 <= mw <= 460.0 and rot <= 6 and qed_val >= 0.40):
            continue

        idx = len(candidates) + 1
        candidates[smi] = {
            "id": f"NL_{idx:04d}",
            "smiles": smi,
            "core_idx": i,
            "head_idx": j,
            "tail_idx": k,
            "mw": round(mw, 2),
            "logp": round(logp, 2),
            "rot_bonds": int(rot),
            "qed": round(qed_val, 3),
        }

    return list(candidates.values())


def prepare_receptors() -> dict[str, dict]:
    """Prepara receptores PDBQT y centros de bolsillo."""
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    LIG_DIR.mkdir(parents=True, exist_ok=True)
    RES_DIR.mkdir(parents=True, exist_ok=True)

    receptors = {}
    for name, pdb_path in TARGETS.items():
        info = parse_pdb_pocket(pdb_path)
        cx, cy, cz = info["pocket_center"]
        rec_pdbqt = WORK_DIR / f"{name}_rec.pdbqt"
        if not rec_pdbqt.exists():
            pdb_to_receptor_pdbqt(pdb_path, rec_pdbqt)
        receptors[name] = {
            "pdbqt": str(rec_pdbqt),
            "cx": float(cx),
            "cy": float(cy),
            "cz": float(cz),
        }
    return receptors


def dock_single_job(task: tuple) -> dict:
    """Ejecuta un docking individual de AutoDock Vina."""
    mol_id, smiles, target_name, rec_pdbqt, cx, cy, cz, exhaustiveness = task
    lig_pdbqt = LIG_DIR / f"{mol_id}.pdbqt"
    out_pdbqt = WORK_DIR / f"{mol_id}_{target_name}_out.pdbqt"

    if not lig_pdbqt.exists():
        ok = smiles_to_ligand_pdbqt(smiles, lig_pdbqt)
        if not ok or not lig_pdbqt.exists():
            return {"id": mol_id, "target": target_name, "affinity": None, "error": "lig_prep"}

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
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", "1",
        "--cpu", "1",
        "--out", str(out_pdbqt),
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        m = re.search(r"^\s*1\s+(-?\d+\.\d+)", proc.stdout, re.MULTILINE)
        aff = float(m.group(1)) if m else None
        if out_pdbqt.exists():
            out_pdbqt.unlink(missing_ok=True)
        return {"id": mol_id, "target": target_name, "affinity": aff, "error": None if aff is not None else "no_score"}
    except Exception as exc:
        return {"id": mol_id, "target": target_name, "affinity": None, "error": str(exc)}


def run_stage1_fabp5(mols: list[dict], receptors: dict, workers: int) -> pd.DataFrame:
    """Etapa 1: Cribado de las 2.000 moléculas sobre FABP5 (5UR9)."""
    out_csv = RES_DIR / "fase14b_2000_fabp5.csv"
    done_map: dict[str, float] = {}
    if out_csv.exists():
        prev = pd.read_csv(out_csv)
        for _, row in prev.iterrows():
            if pd.notna(row.get("FABP5_5UR9")):
                done_map[str(row["id"])] = float(row["FABP5_5UR9"])

    rec = receptors["FABP5_5UR9"]
    pending = [
        (m["id"], m["smiles"], "FABP5_5UR9", rec["pdbqt"], rec["cx"], rec["cy"], rec["cz"], 2)
        for m in mols
        if m["id"] not in done_map
    ]
    print(f"[Etapa 1] FABP5_5UR9: {len(done_map)} ya hechas, {len(pending)} pendientes...", flush=True)

    t0 = time.time()
    completed = 0
    if pending:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(dock_single_job, t) for t in pending]
            for fut in as_completed(futs):
                res = fut.result()
                completed += 1
                if res["affinity"] is not None:
                    done_map[res["id"]] = res["affinity"]
                if completed % 100 == 0 or completed == len(pending):
                    elapsed = time.time() - t0
                    rate = completed / max(elapsed, 0.1)
                    eta_min = (len(pending) - completed) / max(rate, 0.01) / 60.0
                    print(
                        f"  [Etapa 1] {completed}/{len(pending)} ({rate:.1f} mol/s, ETA ~{eta_min:.1f} min)",
                        flush=True,
                    )
                    # Checkpoint periódico
                    rows = []
                    for m in mols:
                        rows.append({**m, "FABP5_5UR9": done_map.get(m["id"])})
                    pd.DataFrame(rows).to_csv(out_csv, index=False)

    rows = [{**m, "FABP5_5UR9": done_map.get(m["id"])} for m in mols]
    df = pd.DataFrame(rows).sort_values("FABP5_5UR9", ascending=True, na_position="last")
    df.to_csv(out_csv, index=False)
    print(f"[Etapa 1] Completada. Guardado {out_csv}", flush=True)
    return df


def run_stage2_selectivity(df_fabp5: pd.DataFrame, receptors: dict, top_n: int, workers: int) -> pd.DataFrame:
    """Etapa 2: Evalúa el Top N de FABP5 en PPARD, ALOX15 y ABL1 (exhaustiveness=4)."""
    top_df = df_fabp5.dropna(subset=["FABP5_5UR9"]).head(top_n).copy()
    stage2_targets = ["FABP5_5UR9", "PPARD_3TKM", "ALOX15_4NRE", "ABL1_2HYY"]

    tasks = []
    for _, row in top_df.iterrows():
        for tname in stage2_targets:
            rec = receptors[tname]
            tasks.append((row["id"], row["smiles"], tname, rec["pdbqt"], rec["cx"], rec["cy"], rec["cz"], 4))

    print(f"[Etapa 2] Lanzando {len(tasks)} dockings (Top {len(top_df)} x 4 dianas, exh=4)...", flush=True)
    scores: dict[str, dict[str, float]] = {str(r["id"]): {} for _, r in top_df.iterrows()}
    t0 = time.time()
    done = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(dock_single_job, t) for t in tasks]
        for fut in as_completed(futs):
            res = fut.result()
            done += 1
            if res["affinity"] is not None:
                scores[res["id"]][res["target"]] = res["affinity"]
            if done % 40 == 0 or done == len(tasks):
                print(f"  [Etapa 2] {done}/{len(tasks)} ({time.time()-t0:.1f}s)", flush=True)

    out_rows = []
    for _, row in top_df.iterrows():
        mid = str(row["id"])
        sc = scores[mid]
        fabp5 = sc.get("FABP5_5UR9")
        ppard = sc.get("PPARD_3TKM")
        alox15 = sc.get("ALOX15_4NRE")
        abl1 = sc.get("ABL1_2HYY")
        lip_vals = [v for v in (fabp5, ppard, alox15) if v is not None]
        media_3 = sum(lip_vals) / len(lip_vals) if len(lip_vals) == 3 else None
        gain_media_vs_abl1 = (media_3 - abl1) if (media_3 is not None and abl1 is not None) else None
        gain_fabp5_vs_abl1 = (fabp5 - abl1) if (fabp5 is not None and abl1 is not None) else None
        out_rows.append({
            "id": mid,
            "smiles": row["smiles"],
            "mw": row["mw"],
            "logp": row["logp"],
            "rot_bonds": row["rot_bonds"],
            "qed": row["qed"],
            "FABP5_5UR9": fabp5,
            "PPARD_3TKM": ppard,
            "ALOX15_4NRE": alox15,
            "ABL1_2HYY": abl1,
            "media_3_lip": round(media_3, 3) if media_3 is not None else None,
            "gain_media_vs_ABL1": round(gain_media_vs_abl1, 3) if gain_media_vs_abl1 is not None else None,
            "gain_FABP5_vs_ABL1": round(gain_fabp5_vs_abl1, 3) if gain_fabp5_vs_abl1 is not None else None,
        })

    res_df = pd.DataFrame(out_rows).sort_values("gain_media_vs_ABL1", ascending=True, na_position="last")
    out_csv = RES_DIR / "fase14b_top80_vs_ABL1.csv"
    res_df.to_csv(out_csv, index=False)
    print(f"[Etapa 2] Guardado {out_csv}", flush=True)
    return res_df


def plot_results(res_df: pd.DataFrame) -> None:
    """Genera gráfico comparando afinidad lipídica vs escape de ABL1."""
    clean = res_df.dropna(subset=["media_3_lip", "ABL1_2HYY"]).copy()
    if clean.empty:
        return

    fig, ax = plt.subplots(figsize=(9.5, 6.5))
    ax.scatter(
        clean["ABL1_2HYY"],
        clean["media_3_lip"],
        c=clean["gain_media_vs_ABL1"],
        cmap="RdYlGn_r",
        s=70,
        edgecolors="black",
        linewidths=0.6,
        alpha=0.9,
    )
    # Línea diagonal: media_3_lip == ABL1_2HYY
    lims = [min(clean["ABL1_2HYY"].min(), clean["media_3_lip"].min()) - 0.5,
            max(clean["ABL1_2HYY"].max(), clean["media_3_lip"].max()) + 0.5]
    ax.plot(lims, lims, "--", color="gray", linewidth=1.2, label="Igual afinidad lipídica y ABL1")
    ax.axvline(-8.0, color="crimson", linestyle=":", linewidth=1.1, label="Umbral peligro ABL1 (-8.0 kcal/mol)")

    for _, r in clean.head(8).iterrows():
        ax.annotate(
            f"{r['id']} ({r['gain_media_vs_ABL1']:+.2f})",
            (r["ABL1_2HYY"], r["media_3_lip"]),
            fontsize=8,
            xytext=(5, 4),
            textcoords="offset points",
        )

    ax.set_xlabel("Afinidad indeseada en ABL1 (2HYY) [kcal/mol] -> más a la derecha = MENOS ABL1")
    ax.set_ylabel("Afinidad media 3 dianas lipídicas (FABP5/PPARD/ALOX15) [kcal/mol]")
    ax.set_title("Fase 14B: 2.000 llaves no lineales — ¿Escapamos de la cerradura ABL1?")
    ax.legend(loc="upper left", fontsize=8.5)
    ax.grid(alpha=0.25)
    plt.tight_layout()
    out_png = RES_DIR / "fase14b_ganadores_sin_ABL1.png"
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"[Gráfico] Guardado {out_png}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--count", type=int, default=2000)
    parser.add_argument("--top-n", type=int, default=80)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    t_start = time.time()
    mols = generate_2000_molecules(target_count=args.count, seed=42)
    print(f"[Generador] Generadas {len(mols)} moléculas únicas no lineales.", flush=True)
    if args.dry_run:
        for m in mols[:5]:
            print(" ", m)
        return

    receptors = prepare_receptors()
    df_fabp5 = run_stage1_fabp5(mols, receptors, workers=args.workers)
    res_df = run_stage2_selectivity(df_fabp5, receptors, top_n=args.top_n, workers=args.workers)
    plot_results(res_df)

    print("\n=== TOP 10 SELECTIVIDAD VS ABL1 ===", flush=True)
    cols = ["id", "FABP5_5UR9", "PPARD_3TKM", "ALOX15_4NRE", "ABL1_2HYY", "media_3_lip", "gain_media_vs_ABL1"]
    print(res_df[cols].head(10).to_string(index=False), flush=True)
    print(f"\n[Fin] Tiempo total: {(time.time()-t_start)/60.0:.1f} min", flush=True)


if __name__ == "__main__":
    main()
