# AsmaHumana — Investigación Computacional Multi-Ómica y *Drug Repurposing*

Proyecto reproducible en Python para investigar por qué el bloqueo de `IL-4Rα` (**dupilumab**) controla la inflamación T2 aguda pero no elimina la memoria patogénica (`T_RM`), identificar dianas persistentes (**`FABP5`**) en biopsias de piel y células individuales de asma humana, y priorizar inhibidores mediante cribado virtual 3D (*drug repurposing* FDA + diseño *de novo*).

## Demo 3D en `FABP5 (5UR9)`
Rotación 3D de las poses de **AutoDock Vina 1.2.7** para nuestro híbrido líder **`HYB_458`** (`-8,735 kcal/mol`), **`Mometasone Furoate`** (`-8,898 kcal/mol`, FDA #1) y **`HYB_252`** (`-8,368 kcal/mol`, anclaje polar en **`ARG129`**):

![FABP5 3D Demo](docs/media/fabp5_3d_demo.gif)

### Comparativa estática 2×2 (Corticoides, Híbridos *de novo* y Control)
![FABP5 3D Showcase](docs/media/fabp5_3d_showcase.png)

## Documentación principal
* **[Pitch para Investigadores](docs/PITCH_INVESTIGADORES.md):** Comparativa frente al estado del arte médico/científico, candidatos listos para *wet lab* y protocolo mínimo experimental.
* **[Documento Funcional](docs/DOCUMENTO_FUNCIONAL.md):** Explicación clara y visual (con metáforas) para pacientes, clínicos y cualquier lector sin perfil técnico.
* **[Documento Técnico](docs/DOCUMENTACION_TECNICA.md):** Referencia completa para investigadores (Fases 1–21: `GSE157194`, `GSE193816`, `GSE181710`, Vina 1.2.7, `Gnina`, `FABP4`, `OpenMM` MD, célula origen basal, factores locales, 2.000 llaves anti-`ABL1`, GWAS/ChEMBL, eje `BACH2/IL7R/OX40/ADRB2`, validación ADMET y búsqueda de gemelos).
* **[Dossier Clínico Personal](docs/DOSSIER_CLINICO_PERSONAL.md):** Resumen estructurado de evolución clínica, medicación y patrón de síntomas para consulta médica.
* **[Contexto Clínico e Hipótesis](docs/CONTEXTO.md):** Antecedentes clínicos y registro cronológico.
* **[Informe Ejecutivo](docs/INFORME_FINAL_PROYECTO.md)** y **[Hallazgos Cicatriz Molecular](docs/RESULTADOS_HALLAZGOS.md)**.

## Estructura del proyecto
* `docs/`: Documentación técnica, funcional y contexto clínico.
* `src/`: Scripts reproducibles de Fases 1 a 6 (`fase1_bioinformatica.py` → `fase6_hibridacion_fabp5.py`).
* `notebooks/`: Notebooks `00` a `12` (incluyendo visor 3D `py3Dmol` y re-puntuación `Gnina` en Colab).
* `results/`: Tablas CSV y figuras PNG generadas en todas las fases.
* `data/pdb/`: Estructuras cristalográficas (`5UR9`, `4LKP`, `4Y5W`, `3EYG`).
* `tests/`: Suite de tests unitarios (`unittest`).

## Cómo ejecutar
```powershell
# Ejecutar tests unitarios
.\.venv\Scripts\python.exe -m unittest discover -s .\tests -t . -v

# Ejecutar pipeline de Fase 1 (offline)
.\.venv\Scripts\python.exe .\src\fase1_bioinformatica.py
```
