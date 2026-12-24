"""Fase 15 (Paso 2): Nivel ADN — Genética compartida Asma + Dermatitis Atópica (OpenTargets / GWAS)."""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path
import pandas as pd

TARGET_GENES = [
    "FABP5", "PPARD", "ALOX15", "ADRB2", "CTLA4", "FOXP3", "PDCD1", "TGFB1", "TIGIT",
    "CLDN1", "FLG", "FLG2", "SPINK5", "SERPINB3", "SERPINB4", "KRT6A", "CH25H", "MSMB",
    "HIF1A", "STAT3", "NFKB1", "RELB", "CCR4", "SELPLG", "OSMR", "CLEC7A", "IL4R", "IL13", "TSLP", "IL33",
]

QUERY = """
query DiseaseTargets($efoId: String!, $size: Int!) {
  disease(efoId: $efoId) {
    id
    name
    associatedTargets(page: {index: 0, size: $size}) {
      count
      rows {
        target { id approvedSymbol }
        score
        datatypeScores { id score }
      }
    }
  }
}
"""


def fetch_ot(efo_id: str, size: int = 500) -> pd.DataFrame:
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=json.dumps({"query": QUERY, "variables": {"efoId": efo_id, "size": size}}).encode("utf-8"),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    rows = []
    for r in data["data"]["disease"]["associatedTargets"]["rows"]:
        dt = {d["id"]: d["score"] for d in r["datatypeScores"]}
        rows.append(
            {
                "ensembl_id": r["target"]["id"],
                "symbol": r["target"]["approvedSymbol"],
                "overall_score": round(r["score"], 4),
                "genetic_association": round(dt.get("genetic_association", 0.0), 4),
                "known_drug": round(dt.get("known_drug", 0.0), 4),
            }
        )
    return pd.DataFrame(rows)


def run_fase15(project_root: Path) -> pd.DataFrame:
    # MONDO_0004979 = asthma, MONDO_0004980 = atopic eczema / dermatitis
    asthma_df = fetch_ot("MONDO_0004979", size=1000)
    eczema_df = fetch_ot("MONDO_0004980", size=1000)

    merged = asthma_df.merge(eczema_df, on=["ensembl_id", "symbol"], suffixes=("_asma", "_derma"), how="outer").fillna(0.0)
    merged["genetic_shared_score"] = (merged["genetic_association_asma"] * merged["genetic_association_derma"]).round(4)
    merged["en_nuestro_proyecto"] = merged["symbol"].isin(TARGET_GENES)

    # 1. Nuestros genes del proyecto en genética ADN (GWAS/OpenTargets)
    ours = merged[merged["en_nuestro_proyecto"]].sort_values("genetic_shared_score", ascending=False)
    ours.to_csv(project_root / "results" / "fase15_adn_nuestros_genes.csv", index=False)

    # 2. Top 30 genes genéticos compartidos en ADN entre Asma y Dermatitis (aunque no los hubiéramos mirado aún)
    top_shared = merged[(merged["genetic_association_asma"] > 0.1) & (merged["genetic_association_derma"] > 0.1)].sort_values(
        "genetic_shared_score", ascending=False
    )
    top_shared.to_csv(project_root / "results" / "fase15_adn_top_compartidos_asma_derma.csv", index=False)
    return ours, top_shared


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    ours, top_shared = run_fase15(root)
    print("\n=== FASE 15 (ADN / GWAS): NUESTROS GENES EN ASMA + DERMATITIS ===")
    print(ours[["symbol", "genetic_association_asma", "genetic_association_derma", "overall_score_asma", "overall_score_derma"]].to_string(index=False))
    print("\n=== TOP 20 GENES CON MAYOR EVIDENCIA GENÉTICA (ADN) COMPARTIDA ASMA + DERMATITIS ===")
    print(top_shared.head(20)[["symbol", "genetic_association_asma", "genetic_association_derma", "genetic_shared_score", "en_nuestro_proyecto"]].to_string(index=False))
