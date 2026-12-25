# -*- coding: utf-8 -*-
"""
Fase 22: Genera poses 3D reales (AutoDock Vina 1.2.7, exh=8) de NL_1675 y NL_0669
en FABP5 (5UR9) y ABL1 (2HYY) y construye un visor 3D interactivo autocontenido
(HTML + 3Dmol.js) en docs/visor_3d_NL1675_vs_ABL1.html.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fase2_5_docking_3d import parse_pdb_pocket
from src.fase3_vina_docking import pdb_to_receptor_pdbqt, smiles_to_ligand_pdbqt

VINA_EXE = ROOT / "bin" / "vina.exe"
PDB_DIR = ROOT / "data" / "pdb"
WORK_DIR = ROOT / "data" / "docking_2000_clean"
DOCS_DIR = ROOT / "docs"

LIGANDS = {
    "NL_1675": "O=C(C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3)N1CCOCC1",
    "NL_0669": "O=C(c1cn(C23CC4CC(CC(C4)C2)C3)c2ccccc12)N1CCOCC1",
}
RECEPTORS = {
    "FABP5_5UR9": PDB_DIR / "5UR9.pdb",
    "ABL1_2HYY": PDB_DIR / "2HYY.pdb",
}


def extract_clean_protein_pdb(pdb_path: Path, chain: str = "A") -> str:
    lines = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[21] == chain:
            lines.append(line)
    lines.append("END")
    return "\n".join(lines)


def pdbqt_first_model_to_pdb(pdbqt_path: Path) -> str:
    lines = []
    in_model = False
    for line in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL 1"):
            in_model = True
            continue
        if line.startswith("ENDMDL") and in_model:
            break
        if line.startswith(("ATOM  ", "HETATM")):
            # Convertir a HETATM estándar (primeros 66 caracteres) limpiando carga/tipo Vina
            atom_line = "HETATM" + line[6:54].ljust(48) + "  1.00  0.00"
            lines.append(atom_line)
    lines.append("END")
    return "\n".join(lines)


def run_pose(mol_id: str, smiles: str, rec_name: str, pdb_path: Path) -> tuple[str, float | None]:
    info = parse_pdb_pocket(pdb_path)
    cx, cy, cz = info["pocket_center"]
    rec_pdbqt = WORK_DIR / f"{rec_name}_rec.pdbqt"
    if not rec_pdbqt.exists():
        pdb_to_receptor_pdbqt(pdb_path, rec_pdbqt)
    lig_pdbqt = WORK_DIR / "ligands" / f"{mol_id}.pdbqt"
    if not lig_pdbqt.exists():
        smiles_to_ligand_pdbqt(smiles, lig_pdbqt)

    out_pdbqt = WORK_DIR / f"vis3d_{mol_id}_{rec_name}.pdbqt"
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
        "--exhaustiveness", "8",
        "--num_modes", "1",
        "--seed", "101",
        "--cpu", "4",
        "--out", str(out_pdbqt),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", proc.stdout, re.MULTILINE)
    aff = float(m.group(1)) if m else None
    pdb_str = pdbqt_first_model_to_pdb(out_pdbqt)
    return pdb_str, aff


def build_html(receptors_pdb: dict[str, str], poses: list[dict]) -> str:
    data_json = json.dumps({"receptors": receptors_pdb, "poses": poses})
    return f"""<!DOCTYPE html>
<html lang="es">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Visor 3D: NL_1675 y NL_0669 en FABP5 vs ABL1</title>
  <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
  <style>
    body {{ margin: 0; font-family: system-ui, -apple-system, sans-serif; background: #0f172a; color: #e2e8f0; }}
    .wrap {{ max-width: 1100px; margin: 0 auto; padding: 16px; }}
    h1 {{ font-size: 1.15rem; margin: 0 0 6px 0; }}
    .sub {{ font-size: 0.85rem; color: #94a3b8; margin-bottom: 12px; }}
    .bar {{ display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 12px; align-items: center; }}
    button {{ background: #1e293b; color: #e2e8f0; border: 1px solid #334155; padding: 8px 12px; border-radius: 8px; cursor: pointer; font-size: 0.82rem; }}
    button.active {{ background: #0ea5e9; color: #0f172a; font-weight: 700; border-color: #38bdf8; }}
    button.warn.active {{ background: #f43f5e; color: #fff; border-color: #fb7185; }}
    #viewer {{ width: 100%; height: 560px; position: relative; border-radius: 12px; border: 1px solid #334155; background: #020617; }}
    .info {{ margin-top: 10px; padding: 10px 14px; border-radius: 8px; background: #1e293b; border: 1px solid #334155; font-size: 0.85rem; }}
  </style>
</head>
<body>
  <div class="wrap">
    <h1>Visor 3D Interactivo: NL_1675 y NL_0669 en FABP5 (5UR9) vs ABL1 (2HYY)</h1>
    <div class="sub">Rota con el ratón/dedo y haz zoom. Compara cómo el núcleo 3D entra en la cueva lipídica de FABP5 y pierde afinidad en la ranura de ABL1.</div>
    <div class="bar" id="buttons"></div>
    <div class="bar">
      <button onclick="toggleSurface()">Mostrar/Ocultar Superficie Bolsillo</button>
      <button onclick="viewer.zoomTo({{hetflag: true}})">Centrar en Molécula</button>
      <button onclick="viewer.zoomTo()">Ver Proteína Completa</button>
    </div>
    <div id="viewer"></div>
    <div class="info" id="infoBox"></div>
  </div>
  <script>
    const DATA = {data_json};
    const viewer = $3Dmol.createViewer("viewer", {{ backgroundColor: "#020617" }});
    let currentIdx = 0;
    let showSurf = true;

    function renderPose(idx) {{
      currentIdx = idx;
      const p = DATA.poses[idx];
      viewer.clear();
      viewer.addModel(DATA.receptors[p.receptor], "pdb");
      viewer.setStyle({{}}, {{ cartoon: {{ color: p.is_abl1 ? "#64748b" : "#38bdf8", opacity: 0.82 }} }});
      if (showSurf) {{
        viewer.addSurface($3Dmol.SurfaceType.VDW, {{ opacity: 0.42, color: "#1e293b" }}, {{}});
      }}
      viewer.addModel(p.ligand_pdb, "pdb");
      viewer.setStyle({{ model: 1 }}, {{ stick: {{ colorscheme: "greenCarbon", radius: 0.22 }}, sphere: {{ scale: 0.28, colorscheme: "greenCarbon" }} }});
      viewer.zoomTo({{ model: 1 }});
      viewer.zoom(0.75);
      viewer.render();

      document.querySelectorAll("#buttons button").forEach((b, i) => {{
        b.classList.toggle("active", i === idx);
      }});
      document.getElementById("infoBox").innerHTML =
        `<strong>${{p.label}}</strong> · Afinidad Vina: <code>${{p.affinity}} kcal/mol</code> · ${{p.note}}`;
    }}

    function toggleSurface() {{
      showSurf = !showSurf;
      renderPose(currentIdx);
    }}

    const btnWrap = document.getElementById("buttons");
    DATA.poses.forEach((p, i) => {{
      const b = document.createElement("button");
      b.textContent = p.label + ` (${{p.affinity}})`;
      if (p.is_abl1) b.classList.add("warn");
      b.onclick = () => renderPose(i);
      btnWrap.appendChild(b);
    }});
    renderPose(0);
  </script>
</body>
</html>"""


def main() -> None:
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    (WORK_DIR / "ligands").mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)

    receptors_pdb = {k: extract_clean_protein_pdb(v) for k, v in RECEPTORS.items()}
    poses = []
    notes = {
        ("NL_1675", "FABP5_5UR9"): "Encaja en el túnel lipídico de FABP5 (cueva ancha, media 5 semillas: -9,278 kcal/mol).",
        ("NL_1675", "ABL1_2HYY"): "El núcleo adamantano choca con la ranura estrecha de ABL1 (media 5 semillas: -7,835 kcal/mol).",
        ("NL_0669", "FABP5_5UR9"): "Indol-adamantilo alojado en FABP5 (media 5 semillas: -9,622 kcal/mol, QED 0,806).",
        ("NL_0669", "ABL1_2HYY"): "Rebota/pierde afinidad en ABL1 (media 5 semillas: -7,914 kcal/mol).",
    }
    for mol_id, smi in LIGANDS.items():
        for rec_name, pdb_path in RECEPTORS.items():
            lig_pdb, aff = run_pose(mol_id, smi, rec_name, pdb_path)
            poses.append({
                "id": mol_id,
                "receptor": rec_name,
                "label": f"{mol_id} @ {rec_name}",
                "affinity": aff,
                "is_abl1": rec_name == "ABL1_2HYY",
                "ligand_pdb": lig_pdb,
                "note": notes[(mol_id, rec_name)],
            })
            print(f"Generada pose {mol_id} @ {rec_name}: {aff} kcal/mol", flush=True)

    html = build_html(receptors_pdb, poses)
    out_docs = DOCS_DIR / "visor_3d_NL1675_vs_ABL1.html"
    out_docs.write_text(html, encoding="utf-8")
    print(f"Visor guardado en {out_docs}")


if __name__ == "__main__":
    main()
