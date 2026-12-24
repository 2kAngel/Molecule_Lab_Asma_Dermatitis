# -*- coding: utf-8 -*-
"""
Fase 19 (Opción 2): Consulta en ChEMBL de fármacos aprobados y en ensayos clínicos
(Fases 1-4) para los nodos raíz compartidos:
  TNFRSF4 (OX40), TNFSF4 (OX40L), IL7R, IL6R, IL4R, ADRB2, PPARD, ALOX15, FABP5, LTB, HIF1A, STAT3.
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"

ROOT_TARGETS = [
    "TNFRSF4", "TNFSF4", "IL7R", "IL6R", "IL4R",
    "ADRB2", "PPARD", "ALOX15", "FABP5", "HIF1A", "STAT3",
]


def get_human_target_chembl_ids(symbol: str) -> list[dict]:
    url = f"{CHEMBL}/target/search.json"
    r = requests.get(url, params={"q": symbol, "limit": 10}, timeout=20)
    r.raise_for_status()
    hits = []
    for t in r.json().get("targets", []):
        if t.get("organism") != "Homo sapiens":
            continue
        # Comprobar si el símbolo aparece en algún componente
        syns = set()
        for comp in t.get("target_components", []):
            for syn in comp.get("target_component_synonyms", []):
                syns.add(str(syn.get("component_synonym", "")).upper())
        if symbol.upper() in syns or symbol.upper() in str(t.get("pref_name", "")).upper():
            hits.append({"target_chembl_id": t["target_chembl_id"], "pref_name": t.get("pref_name"), "target_type": t.get("target_type")})
    return hits


def get_mechanisms_for_target(target_id: str) -> list[dict]:
    url = f"{CHEMBL}/mechanism.json"
    r = requests.get(url, params={"target_chembl_id": target_id, "limit": 100}, timeout=20)
    r.raise_for_status()
    return r.json().get("mechanisms", [])


def get_molecule_info(mol_id: str, cache: dict[str, dict]) -> dict:
    if mol_id in cache:
        return cache[mol_id]
    try:
        r = requests.get(f"{CHEMBL}/molecule/{mol_id}.json", timeout=20)
        r.raise_for_status()
        d = r.json()
        info = {
            "pref_name": d.get("pref_name") or mol_id,
            "max_phase": d.get("max_phase"),
            "molecule_type": d.get("molecule_type"),
            "first_approval": d.get("first_approval"),
        }
    except Exception:
        info = {"pref_name": mol_id, "max_phase": None, "molecule_type": None, "first_approval": None}
    cache[mol_id] = info
    return info


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    mol_cache: dict[str, dict] = {}
    rows = []

    for sym in ROOT_TARGETS:
        targets = get_human_target_chembl_ids(sym)
        seen_mols = set()
        for t in targets:
            mechs = get_mechanisms_for_target(t["target_chembl_id"])
            for m in mechs:
                mid = m.get("molecule_chembl_id")
                if not mid or mid in seen_mols:
                    continue
                seen_mols.add(mid)
                minfo = get_molecule_info(mid, mol_cache)
                rows.append({
                    "gene": sym,
                    "target_chembl_id": t["target_chembl_id"],
                    "target_name": t["pref_name"],
                    "molecule_chembl_id": mid,
                    "drug_name": minfo["pref_name"],
                    "max_phase": minfo["max_phase"],
                    "first_approval": minfo["first_approval"],
                    "molecule_type": minfo["molecule_type"],
                    "action_type": m.get("action_type"),
                    "mechanism_of_action": m.get("mechanism_of_action"),
                })

    df = pd.DataFrame(rows)
    if not df.empty:
        df["max_phase_num"] = pd.to_numeric(df["max_phase"], errors="coerce").fillna(-1)
        df = df.sort_values(["gene", "max_phase_num", "drug_name"], ascending=[True, False, True]).drop(columns=["max_phase_num"])
    out_csv = RES_DIR / "fase19_farmacos_raiz_chembl.csv"
    df.to_csv(out_csv, index=False)

    print(f"Total registros ChEMBL encontrados: {len(df)}")
    if not df.empty:
        summary = df.groupby("gene").agg(
            total=("drug_name", "count"),
            aprobados_fase4=("max_phase", lambda s: int((pd.to_numeric(s, errors="coerce") >= 4).sum())),
            en_ensayos_1_3=("max_phase", lambda s: int(((pd.to_numeric(s, errors="coerce") >= 1) & (pd.to_numeric(s, errors="coerce") < 4)).sum())),
        ).reset_index()
        print("\n=== RESUMEN POR DIANA RAIZ ===")
        print(summary.to_string(index=False))

        print("\n=== TOP FARMACOS CLINICOS (TNFRSF4, TNFSF4, IL7R, IL6R, PPARD, ALOX15, STAT3, HIF1A) ===")
        focus = df[df["gene"].isin(["TNFRSF4", "TNFSF4", "IL7R", "IL6R", "PPARD", "ALOX15", "STAT3", "HIF1A"])]
        print(focus[["gene", "drug_name", "max_phase", "action_type", "molecule_type"]].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
