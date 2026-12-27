# -*- coding: utf-8 -*-
"""Genera docs/PITCH_INVESTIGADORES.pdf con resumen ejecutivo, tablas clave y figuras."""

from __future__ import annotations

from pathlib import Path
from fpdf import FPDF

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
OUT_PDF = ROOT / "docs" / "PITCH_INVESTIGADORES.pdf"


class PitchPDF(FPDF):
    def header(self) -> None:
        if self.page_no() == 1:
            return
        self.set_font("Sans", "I", 8)
        self.set_text_color(100, 116, 139)
        self.cell(0, 6, "AsmaHumana (Fases 1-25B) | https://github.com/2kAngel/Molecule_Lab_Asma_Dermatitis", align="R")
        self.ln(7)

    def footer(self) -> None:
        self.set_y(-12)
        self.set_font("Sans", "I", 8)
        self.set_text_color(120, 120, 120)
        self.cell(0, 8, f"Documento informativo in silico para validación experimental | Página {self.page_no()}", align="C")


def add_section_title(pdf: PitchPDF, title: str) -> None:
    pdf.set_x(pdf.l_margin)
    pdf.set_font("Sans", "B", 12)
    pdf.set_text_color(15, 23, 42)
    pdf.set_fill_color(226, 232, 240)
    pdf.cell(pdf.epw, 7.5, title, ln=True, fill=True)
    pdf.ln(2.5)


def add_bullet(pdf: PitchPDF, lead: str, body: str) -> None:
    pdf.set_x(pdf.l_margin)
    pdf.set_font("Sans", "B", 9.5)
    pdf.set_text_color(15, 23, 42)
    pdf.write(5, f"• {lead}: ")
    pdf.set_font("Sans", "", 9.5)
    pdf.set_text_color(51, 65, 85)
    pdf.write(5, body)
    pdf.ln(6)


def main() -> None:
    pdf = PitchPDF(format="A4")
    pdf.set_auto_page_break(auto=True, margin=15)
    pdf.add_font("Sans", "", "C:/Windows/Fonts/arial.ttf")
    pdf.add_font("Sans", "B", "C:/Windows/Fonts/arialbd.ttf")
    pdf.add_font("Sans", "I", "C:/Windows/Fonts/ariali.ttf")

    # PÁGINA 1: Portada ejecutiva + Hallazgos clave
    pdf.add_page()
    pdf.set_x(pdf.l_margin)
    pdf.set_font("Sans", "B", 16)
    pdf.set_text_color(14, 116, 144)
    pdf.multi_cell(pdf.epw, 8, "Resumen Ejecutivo para Investigadores y Clínicos")
    pdf.set_x(pdf.l_margin)
    pdf.set_font("Sans", "B", 11)
    pdf.set_text_color(30, 41, 59)
    pdf.multi_cell(pdf.epw, 6, "De la Persistencia de TRM tras Dupilumab al Eje Compartido Piel <-> Pulmón y Nuevos Candidatos Anti-FABP5 Selectivos (Fases 1-25B)")
    pdf.ln(2)
    pdf.set_x(pdf.l_margin)
    pdf.set_font("Sans", "I", 9)
    pdf.set_text_color(71, 85, 105)
    pdf.multi_cell(pdf.epw, 5, "Repositorio reproducible: https://github.com/2kAngel/Molecule_Lab_Asma_Dermatitis\nEvidencia in silico sobre cohortes públicas (GSE157194, GSE193816, GSE181710), OpenTargets, ChEMBL, AlphaFold DB, AutoDock Vina 1.2.7, Gnina v1.1 y CellGemma (google/cellgemma-e4b).")
    pdf.ln(4)

    add_section_title(pdf, "1. Qué aporta este proyecto frente al consenso actual")
    add_bullet(pdf, "Persistencia metabólica común (FABP5)",
               "En biopsias de piel (GSE157194, n=166), FABP5 persiste elevado tras 3 meses de dupilumab (+1,71 log2FC, FDR=1,3e-4), es ~4x mayor en TRM pulmonares (GSE193816, TRMDP 0,611 vs TCM 0,137) y sube en asma grave en reposo (GSE181710, 32,2% -> 38,0%, FDR=1,64e-37).")
    add_bullet(pdf, "Raíz compartida en dos turnos (FLG + BACH2 / IL7R / OX40 / ADRB2)",
               "OpenTargets sitúa en la raíz genética compartida a FLG (0,932), IL13 (0,893), IL7R y BACH2. En asma grave en reposo caen BACH2 (4,9% -> 3,6%) y CTLA4 (36,4% -> 26,6%). Al activarse el brote (piel y pulmón Ag), se dispara TNFRSF4/OX40 (8,3% -> 35,1% en pulmón; +0,544 residual tras dupilumab en piel) + LTB (+1,055 residual) + IL7R, desplazando a CD8+ ADRB2+.")
    add_bullet(pdf, "Origen en células madre basales",
               "El puente epitelial compartido (SERPINB3/B4, KRT6A/17, ALOX15, caída de SLPI/MSMB) nace en células Basal / Cycling basal bajo HIF1A, STAT3, NFKB1/RELB y PPARD.")
    add_bullet(pdf, "Huecos en la farmacia actual (ChEMBL)",
               "OX40/OX40L ya tienen anticuerpos en Fase 3 (rocatinlimab, amlitelimab), pero FABP5, IL7R y ALOX15 tienen 0 fármacos aprobados directos, y los fármacos aprobados de PPARD (elafibranor, seladelpar) son agonistas.")
    add_bullet(pdf, "Validación IA celular (CellGemma, google/cellgemma-e4b)",
               "En linfocitos T asmáticos reales, KD_TNFRSF4 (OX40) predice simultáneamente -IL7R, -TNFRSF4 y -LTB. En células basales bronquiales, KD_FABP5, Mometasona, NL_0034 y NL_0108 convergen exactamente en -SERPINB4.")

    pdf.ln(2)
    img1 = RES_DIR / "fase18_ox40_il7r_3_sitios.png"
    if img1.exists():
        pdf.image(str(img1), w=185)

    # PÁGINA 2: Candidatos químicos, Gnina y AlphaFold Kinome
    pdf.add_page()
    add_section_title(pdf, "2. Candidatos listos para validación experimental (Wet Lab)")
    add_bullet(pdf, "Vía A - Reposicionamiento rápido (catálogo actual)",
               "Sobre la triple diana lipídica (FABP5 + PPARD + ALOX15) destacan en Vina: Tadalafil (-9,06 kcal/mol), Mizolastina (-8,93), Triamcinolona (-8,40) y Mometasona (FABP5 -8,90 kcal/mol; predice -IL7R en TRM y -SERPINB4 en basal según CellGemma).")
    add_bullet(pdf, "Vía B - Espacio químico nuevo anti-ABL1 (2.000 diseños no lineales)",
               "Imatinib (-9,82 kcal/mol) queda descartado por su fuerte unión a ABL1 (-10,2 a -11,5 kcal/mol en 26 análogos lineales). Nuestros diseños con núcleo 3D (adamantano/espiro) sueltan ABL1 (2HYY) manteniendo 0 alertas PAINS/Brenk y 0 violaciones de Lipinski.")

    pdf.ln(1)
    # Tabla compacta de candidatos
    pdf.set_font("Sans", "B", 8.5)
    pdf.set_fill_color(241, 245, 249)
    headers = ["Candidato", "QED", "Vina 3-Lip", "ABL1 (2HYY)", "Gnina FABP5", "Gnina ABL1 / CSF1R", "CellGemma Basal"]
    widths = [28, 14, 24, 24, 28, 42, 30]
    for h, w in zip(headers, widths):
        pdf.cell(w, 6.5, h, border=1, fill=True, align="C")
    pdf.ln()

    rows = [
        ["NL_0034", "0,548", "-10,133", "-7,323", "6,304 (0,517)", "6,154 / 5,280", "-SERPINB4 (limpio)"],
        ["NL1675_BetaAla", "0,737", "-8,771", "-7,986", "6,733 (0,778)", "6,486 / 4,909", "(pendiente)"],
        ["NL_1675", "0,736", "-9,468", "-7,835", "6,831 (0,591)", "6,007 / 4,841", "-SLPI / -ADRB2"],
        ["Imatinib (Ctrl)", "0,389", "-9,823", "-10,80", "6,225 (0,377)", "7,694 / 5,721", "-"],
    ]
    pdf.set_font("Sans", "", 8.2)
    for r in rows:
        for val, w in zip(r, widths):
            pdf.cell(w, 6, val, border=1, align="C")
        pdf.ln()

    pdf.ln(3)
    img2 = RES_DIR / "fase14b_ganadores_sin_ABL1.png"
    if img2.exists():
        pdf.image(str(img2), x=15, w=175)

    # PÁGINA 3: Seguridad Kinoma AlphaFold + Protocolo de Laboratorio
    pdf.add_page()
    add_section_title(pdf, "3. Perfilado Off-Target (10 Quinasas AlphaFold DB) y Protocolo Mínimo")
    img3 = RES_DIR / "fase24_acidos_anti_kinome.png"
    if img3.exists():
        pdf.image(str(img3), x=15, w=175)
    pdf.ln(3)

    add_bullet(pdf, "Paso 1 - Ensayo bioquímico en placa",
               "Medir unión a FABP5 (TR-FRET / ITC) y actividad ALOX15 para Mometasona, Tadalafil, Mizolastina y síntesis piloto de NL_0034 / NL1675_BetaAla / NL_1675, junto a un panel de quinasas (ABL1, CSF1R, LCK, BTK, JAK1).")
    add_bullet(pdf, "Paso 2 - Co-cultivo epitelio basal + TRM",
               "Comprobar si el bloqueo FABP5/ALOX15 reduce la supervivencia de TRM IL7R+ OX40+ y la expresión de SERPINB4 tras retirada de anti-IL-4Ra.")
    add_bullet(pdf, "Paso 3 - Limitaciones explícitas",
               "Todos los resultados son computacionales (in silico) y no sustituyen IC50/Kd experimentales ni ensayos de seguridad (hERG/CYP). Código y CSV íntegros disponibles en GitHub.")

    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    pdf.output(str(OUT_PDF))
    print(f"PDF generado correctamente en {OUT_PDF} ({OUT_PDF.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
