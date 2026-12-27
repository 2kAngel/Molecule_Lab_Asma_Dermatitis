# AsmaHumana — Investigación Computacional Multi-Ómica y *Drug Repurposing*

Proyecto reproducible en Python (**Fases 1–25**) para investigar por qué el bloqueo de `IL-4Rα` (**dupilumab**) controla la inflamación Th2 aguda pero no elimina la memoria patogénica (`T_RM`), mapear el eje genético y celular compartido entre **dermatitis atópica** y **asma** (piel ↔ pulmón), y diseñar/priorizar inhibidores selectivos sin toxicidad *off-target* sobre `ABL1` y el kinoma humano.

---

## Hallazgos Clave (Resumen Rápido)

1. **Supervivencia metabólica (`FABP5`):** En biopsias de piel (`GSE157194`, `n=166`), `FABP5` persiste elevado tras 3 meses de dupilumab (`+1,71 log2FC`, `FDR = 1,3e-4`), está ~4× más alto en `T_RM` pulmonares (`GSE193816`, `TRMDP 0,611` vs `TCM 0,137`) y sube en asma grave en reposo (`GSE181710`, `32,2 % → 38,0 %`, `FDR = 1,64e-37`).
2. **Raíz compartida en dos turnos (`FLG` + `BACH2/IL7R/OX40/ADRB2`):**
   * *Genética (OpenTargets):* `FLG` (`0,932`), `IL13` (`0,893`), `IL7R`, `BACH2` e `IL2RA` lideran el plano genético compartido asma + dermatitis.
   * *En reposo grave (`GSE181710`):* caen **`BACH2`** (`4,9 % → 3,6 %`) y los frenos **`CTLA4`** (`36,4 % → 26,6 %`) / `FOXP3` / `PDCD1`.
   * *En brote activo (`GSE157194` + `GSE193816 Ag`):* se dispara **`OX40` (`TNFRSF4`)** (`8,3 % → 35,1 %` en pulmón; `+0,544` residual tras dupilumab en piel) + **`LTB`** (`+1,055` residual) + **`IL7R`**, desplazando a los linfocitos `CD8+ ADRB2+` (`6,6 % → 2,0 %`).
   * *Origen basal:* el puente epitelial (`SERPINB3/B4`, `KRT6A/17`, `ALOX15`, pérdida de `SLPI`/`MSMB`) nace en células madre **`Basal / Cycling basal`**.
3. **Reposicionamiento + Diseño *de novo* sin `ABL1` (Fases 2–22):**
   * *Catálogo FDA / ChEMBL:* `Mometasona` (`FABP5 -8,90`), `Tadalafil` (`-9,06`), `Mizolastina` (`-8,93`) y `Triamcinolona` (`-8,40`) destacan sobre la triple diana lipídica (`FABP5 + PPARD + ALOX15`); mientras `OX40`/`OX40L` cuentan con anticuerpos en Fase 3 (`Rocatinlimab`, `Amlitelimab`), **`FABP5`, `IL7R` y `ALOX15` carecen de fármaco aprobado directo**.
   * *2.000 llaves no lineales anti-`ABL1` + `Gnina` + AlphaFold Kinome:* **`NL_1675`**, **`NL1675_BetaAla`** y **`NL_0034`** mantienen afinidad por las 3 dianas lipídicas soltando `ABL1 (2HYY)` y mejorando frente a `Imatinib` en `Gnina` (`FABP5` `CNNscore 0,778` en `NL1675_BetaAla` vs `0,377` en `Imatinib`; `AF_CSF1R` `4,841`/`4,909`), con `0` alertas PAINS/Brenk.
   * *Simulación celular con `CellGemma` (`google/cellgemma-e4b`, Fase 25B):* sobre células reales de `GSE193816`, `KD_TNFRSF4` (`OX40`) predice `-IL7R` y `-LTB` en linfocitos T, mientras `KD_FABP5`, `Mometasona`, `NL_0034` y `NL_0108` convergen en `-SERPINB4` en células madre basales.

---

## Demo 3D en `FABP5 (5UR9)` y Visor Interactivo

* **Visor 3D interactivo (HTML + `3Dmol.js`):** [docs/visor_3d_NL1675_vs_ABL1.html](docs/visor_3d_NL1675_vs_ABL1.html) (`NL_1675` y `NL_0669` en `FABP5` frente a `ABL1`).
* Rotación 3D de las poses de **AutoDock Vina 1.2.7** para **`HYB_458`** (`-8,735 kcal/mol`), **`Mometasone Furoate`** (`-8,898 kcal/mol`) y **`HYB_252`** (`-8,368 kcal/mol`, anclaje polar en **`ARG129`**):

![FABP5 3D Demo](docs/media/fabp5_3d_demo.gif)

### Comparativa estática 2×2 (Corticoides, Híbridos *de novo* y Control)
![FABP5 3D Showcase](docs/media/fabp5_3d_showcase.png)

---

## Documentación principal
* **[Pitch para Investigadores](docs/PITCH_INVESTIGADORES.md):** Comparativa frente al estado del arte médico/científico, candidatos listos para *wet lab* y protocolo mínimo experimental.
* **[Documento Técnico](docs/DOCUMENTACION_TECNICA.md):** Referencia completa (Fases 1–21: `GSE157194`, `GSE193816`, `GSE181710`, Vina 1.2.7, `Gnina`, `FABP4`, `OpenMM` MD, célula origen basal, factores locales, 2.000 llaves anti-`ABL1`, GWAS/ChEMBL, eje `BACH2/IL7R/OX40/ADRB2` y validación ADMET).
* **[Documento Funcional](docs/DOCUMENTO_FUNCIONAL.md):** Explicación clara y visual (con metáforas) para lectores sin perfil bioinformático.
* **[Informe Ejecutivo](docs/INFORME_FINAL_PROYECTO.md)** y **[Hallazgos Cicatriz Molecular](docs/RESULTADOS_HALLAZGOS.md)**.

---

## Fuentes de Datos y Bases Públicas
Todos los análisis parten de datos biomédicos y estructurales públicos reproducibles:
* **Transcriptómica humana (NCBI GEO):**
  * [`GSE157194`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157194): Biopsias de piel humana en dermatitis atópica (lesional `AL`, no lesional `AN` y seguimiento longitudinal a 3 meses bajo dupilumab, `n=166` muestras).
  * [`GSE193816`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193816): *Single-cell RNA-seq* de vía aérea humana (`T_cells` y epitelio bronquial `AEC`) en pacientes alérgicos con asma (`AA`) y sin asma (`AC`) en reposo (`Bln`) y tras alérgeno (`Ag`).
  * [`GSE181710`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181710): *Single-cell RNA-seq* de linfocitos `CD4+` pulmonares en reposo comparando asma moderada (`MA`) frente a asma grave (`SA`).
* **Estructuras cristalográficas 3D (RCSB PDB):**
  * `FABP5` ([`5UR9`](https://www.rcsb.org/structure/5UR9)), `FABP4` ([`4LKP`](https://www.rcsb.org/structure/4LKP)), `PPARD` ([`3TKM`](https://www.rcsb.org/structure/3TKM)), `ALOX15` ([`4NRE`](https://www.rcsb.org/structure/4NRE)), `ABL1` ([`2HYY`](https://www.rcsb.org/structure/2HYY)), `STAT6` ([`4Y5W`](https://www.rcsb.org/structure/4Y5W)) y `JAK1` ([`3EYG`](https://www.rcsb.org/structure/3EYG)).
* **Genética, fármacos y química médica:**
  * **OpenTargets Platform** (asociaciones genéticas GWAS `MONDO_0004979` asma y `MONDO_0004980` dermatitis atópica).
  * **ChEMBL** (catálogo de fármacos aprobados/ensayos clínicos y búsqueda de similitud 2D).
  * **PubChem** (búsqueda de análogos estructurales públicos).

---

## Estructura del proyecto
* `docs/`: Documentación técnica, funcional, *pitch* para investigadores y visor 3D interactivo.
* `src/`: Scripts reproducibles de **Fases 1 a 22** (`fase1_bioinformatica.py` → `fase22_visor_3d_nl1675_abl1.py`).
* `notebooks/`: Notebooks `00` a `12` (visor 3D `py3Dmol` y re-puntuación `Gnina` en Colab).
* `results/`: Tablas CSV y figuras PNG generadas en todas las fases.
* `data/pdb/`: Estructuras cristalográficas (`5UR9`, `3TKM`, `4NRE`, `2HYY`, `4LKP`, `4Y5W`, `3EYG`).
* `tests/`: Suite de tests unitarios (`unittest`).

## Cómo ejecutar
```powershell
# Ejecutar tests unitarios
.\.venv\Scripts\python.exe -m unittest discover -s .\tests -t . -v

# Ejecutar pipeline de Fase 1 (offline)
.\.venv\Scripts\python.exe .\src\fase1_bioinformatica.py
```
