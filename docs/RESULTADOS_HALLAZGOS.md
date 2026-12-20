# Hallazgos de Fase 1.5 — La "Cicatriz Molecular" tras Dupilumab (`GSE157194`)

Al analizar los **17.221 genes** expresados en piel lesional (`AL_m0`) frente a piel no lesional (`AN_m0`) y tras 3 meses de dupilumab (`AL_dupilumab_m3`), encontramos **178 genes** significativamente elevados en la enfermedad que **NO se normalizan** tras el bloqueo de `IL-4Rα`.

## Top candidatos encontrados ("las moléculas malvadas")

| Ensembl ID | Gen | `AN_m0` | `AL_m0` | `Dupilumab_m3` | `log2FC residual` | `FDR residual` | Rol biológico |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `ENSG00000143546` | **`S100A8`** | 5.67 | 10.19 | 8.74 | +3.07 | 0.0050 | Alarmina / Calprotectina (vía innata TLR4/RAGE) |
| `ENSG00000163220` | **`S100A9`** | 6.98 | 10.86 | 9.34 | +2.37 | 0.0176 | Alarmina / Calprotectina (pareja de S100A8) |
| `ENSG00000211896` | **`IGHG1`** | 2.79 | 4.38 | 5.15 | +2.36 | 0.0195 | Cadena pesada IgG1 (células plasmáticas persistentes) |
| `ENSG00000211592` | **`IGKC`** | 3.24 | 4.68 | 5.39 | +2.15 | 0.0198 | Cadena ligera kappa (inmunoglobulinas residentes) |
| `ENSG00000164687` | **`FABP5`** | 7.67 | 9.08 | **9.38** | **+1.71** | **0.00013** | Proteína de unión a ácidos grasos (supervivencia `T_RM` e inflamación epidérmica) |
| `ENSG00000196611` | **`MMP1`** | 0.45 | 2.98 | 2.41 | +1.96 | 0.0492 | Metaloproteinasa de matriz (remodelado tisular) |
| `ENSG00000108821` | **`COL1A1`** | 9.51 | 10.41 | 11.29 | +1.79 | 0.0016 | Colágeno tipo I (remodelado/fibrosis) |
| `ENSG00000168542` | **`COL3A1`** | 9.60 | 10.62 | 11.35 | +1.74 | 0.0017 | Colágeno tipo III (remodelado/fibrosis) |
| `ENSG00000154096` | **`THY1` (CD90)** | 5.05 | 6.63 | 6.59 | +1.54 | 0.00011 | Marcador estromal/fibroblástico activado |

## Conclusión para Fase 2 (Cribado Virtual)
1. **Validación biológica directa en datos humanos:** Dupilumab apaga mediadores T2 clásicos (`CCL17`), pero deja intactos **tres pilares de la recaída**:
   - **Alarma innata (`S100A8/S100A9`)**
   - **Células plasmáticas locales (`IGHG1`, `IGKC`)**
   - **Metabolismo lipídico / supervivencia (`FABP5`)** + **señalización intracelular basal (`STAT6`)**.
2. **Diana estrella añadida a Fase 2:** **`FABP5`** (`ENSG00000164687`, `FDR = 0.00013`) posee un bolsillo hidrofóbico clásico altamente *druggable* y es esencial para la supervivencia de linfocitos **`T_RM`**, convirtiéndolo en un candidato ideal junto a **`STAT6_SH2`** para el cribado virtual con RDKit + AutoDock Vina / Gnina.
