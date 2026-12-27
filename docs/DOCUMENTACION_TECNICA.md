# Documentación Técnica — Proyecto `AsmaHumana`

**Título:** *Identificación multi-ómica de mecanismos residuales al bloqueo `IL-4Rα` (dupilumab), cribado virtual FDA y diseño combinatorio de novo sobre `FABP5 (5UR9)`*  
**Fecha:** 20 de diciembre de 2026  
**Propósito:** Referencia técnica completa para investigadores en bioinformática, inmunología T2 y química médica que deseen auditar, reproducir o ampliar el *pipeline* hacia validación experimental.

---

## 1. Arquitectura del Repositorio y Entorno Computacional

### 1.1 Entorno Python y binarios
* **Intérprete:** Python `3.13.15` (`AsmaHumana/.venv`)
* **Dependencias principales:**
  * Bioinformática / Estadística: `GEOparse`, `pandas`, `numpy`, `scipy`, `statsmodels`, `anndata`, `scanpy` (para `.h5ad`), `matplotlib`, `seaborn`
  * Quimioinformática / 3D: `rdkit`, `meeko`, `gemmi`, `py3Dmol`
  * Motor de *docking*: **AutoDock Vina 1.2.7** (`bin/vina.exe`)
* **Verificación unitaria:** `python -m unittest discover -s tests -t . -v` (`6/6` tests OK en [test_fase1.py](file:///e:/Users/legna/OPENCODE/Asma/AsmaHumana/tests/test_fase1.py) y [test_fase2.py](file:///e:/Users/legna/OPENCODE/Asma/AsmaHumana/tests/test_fase2.py)).

### 1.2 Mapa de módulos y notebooks
| Fase | Script principal (`src/`) | Notebook (`notebooks/`) | Entradas principales | Salidas clave (`results/`) |
| :--- | :--- | :--- | :--- | :--- |
| **1. Diferencial Dupilumab** | `fase1_bioinformatica.py` | `01`, `02` | `GSE157194` (166 muestras) | `fase1_dianas_clave.csv`, `fase1_diferencial_dupilumab.csv` |
| **1.5 Cicatriz Molecular** | `fase1_5_cicatriz_molecular.py` | `03` | `GSE157194` | `fase1_5_cicatriz_residual.csv` (178 genes) |
| **1.6 Asma *Single-Cell* (T)** | `fase1_6_validacion_asma_sc.py` | `07` | `GSE193816_t_cell_data.h5ad` | `fase1_6_asma_por_subtipo.csv`, `fase1_6_asma_AA_vs_AC_Ag.csv` |
| **1.7 Asma *Single-Cell* (Epitelio)** | `fase1_7_validacion_epitelio_asma.py` | `08` | `GSE193816_AEC_data.h5ad` | `fase1_7_aec_por_subtipo.csv`, `fase1_7_aec_AA_vs_AC_Ag.csv` |
| **2–3. ADMET + Vina inicial** | `fase2_cribado_virtual.py`, `fase2_5_docking_3d.py`, `fase3_vina_docking.py` | `04`, `05`, `06` | `3EYG`, `4Y5W`, `5UR9`, `4LKP` | `fase2_cribado_rdkit.csv`, `fase3_vina_FABP5_5UR9.csv`, `fase3_vina_STAT6_4Y5W.csv` |
| **4. Cribado FDA + Corticoides** | `fase4_cribado_fda_escalado.py` | `09` | `chembl_fda_approved.csv` (1.242) | `fase4_vina_fda_FABP5_5UR9.csv`, `fase4_corticoides_FABP5_5UR9.csv` |
| **5. Interacciones 3D** | `fase5_interacciones_3d_FABP5.py` | `10`, `11` (`py3Dmol`) | Poses `*_out.pdbqt` en `5UR9` | `fase5_interacciones_FABP5.csv`, `fase5_distancias_residuos_FABP5.csv` |
| **6. Hibridación *de novo*** | `fase6_hibridacion_fabp5.py` | `12` (Colab `Gnina`) | 500 híbridos RDKit en `5UR9` | `fase6_hibridos_500_FABP5.csv`, `fase6_hibridos_top5_FABP5.csv` |

---

## 2. Evidencia Transcriptómica Humana (Fases 1 a 1.7)

### 2.1 Cohorte longitudinal bajo Dupilumab (`GSE157194`)
* **Diseño:** Biopsias de piel humana (*Bulk mRNA-Seq*, `166` muestras totales, `17.221` genes tras filtrado de baja expresión, normalización `log2(CPM + 1)`).
* **Contrastes:** Piel lesional basal (`AL_m0`) vs. piel no lesional (`AN_m0`) vs. piel lesional tras 3 meses de dupilumab (`AL_dupilumab_m3`), mediante estadística pareada con corrección Benjamini-Hochberg (`FDR`).
* **Resultados clave:**
  * **Control positivo (`CCL17`, `ENSG00000102970`):** `3,45` (`AL_m0`) → `1,98` (`AL_m3`), `log2FC = -1,47`, indistinguible de `AN_m0` (`1,70`, `FDR vs AN_m0 = 0,558`).
  * **Cicatriz molecular residual (`178` genes significativos no resueltos):**
    * `FABP5` (`ENSG00000164687`): `7,67` (`AN_m0`) → `9,08` (`AL_m0`) → **`9,38` (`Dupilumab_m3`)**, `log2FC residual = +1,71`, **`FDR = 0,00013`**.
    * `S100A8` (`ENSG00000143546`): `log2FC residual = +3,07` (`FDR = 0,0050`).
    * `S100A9` (`ENSG00000163220`): `log2FC residual = +2,37` (`FDR = 0,0176`).
    * `IGHG1` (`ENSG00000211896`) / `IGKC` (`ENSG00000211592`): `log2FC residual = +2,36` (`FDR = 0,0195`) y `+2,15` (`FDR = 0,0198`).
    * `STAT6` (`7,97 → 7,88`), `GATA3` (`6,55 → 6,51`) y `BCL2` (`4,17 → 4,30`) permanecen prácticamente estables.
* **Base biológica:** `FABP4/FABP5` son esenciales para la captación de ácidos grasos libres y supervivencia por $\beta$-oxidación mitocondrial de linfocitos `T_RM` residentes en piel y pulmón (*Pan et al., Nature 2017*).

### 2.2 Validación *Single-Cell* en Asma Humana (`GSE193816`)
* **Cohorte:** Mucosa respiratoria de asmáticos alérgicos (`AA`) frente a controles alérgicos sin asma (`AC`) en estado basal (`Bln`) y tras provocación alergénica (`Ag`).
* **Compartimento T (`18.714` células × `23.561` genes):**
  * En **`CD4 Th2 (GATA3+)`**, `FABP5` (`0,803`) co-expresa con `CD69` (`2,765`), `BCL2` (`1,579`), `GATA3` (`3,133`), `IL4R` (`1,675`), `IL13` (`2,617`) y `STAT6` (`0,660`).
  * Globalmente (`AA` vs `AC` tras `Ag`), aumentan `IL4R` (`9,8 % → 34,0 %`, `FDR = 4,3e-97`), `BCL2` (`23,1 % → 48,5 %`, `FDR = 3,0e-68`), `GATA3` (`17,2 % → 29,8 %`, `FDR = 4,1e-23`) y `STAT6` (`10,1 % → 19,2 %`, `FDR = 1,1e-17`).
* **Compartimento epitelial (`20.410` células × `26.605` genes):**
  * `FABP5` se concentra en `Cycling basal` (`2,387`), `Club` (`2,260`), `Deuterosomal` (`2,205`) y `Goblet` (`2,084`), alcanzando **`51,8 %`** de células positivas en asma tras alérgeno (vs. `44,8 %` en `AC`).
  * `S100A8/S100A9` se restringen principalmente a `Hillock` (`6,396` y `7,689`) y `Club` (`S100A9 = 2,534`).
* **Dataset adicional descargado:** `data/asthma/GSE181710.txt` (metadatos de `27.771` células CD4+ en reposo y `27.583` estimuladas de lavado broncoalveolar en asma leve/grave) listo para descarga de matrices UMI y replicación.

---

## 3. Cribado Virtual 3D y *Drug Repurposing* (Fases 2 a 5)

### 3.1 Selección de diana estructural
* Estructuras PDB evaluadas (cadena A, `box_size = 22 × 22 × 22 Å` centrada en bolsillo nativo):
  * **`STAT6` (`4Y5W.pdb`, dominio SH2 superficial):** mejor afinidad obtenida = **`-5,087 kcal/mol`** (baja *druggability* para moléculas pequeñas clásicas).
  * **`FABP5` (`5UR9.pdb`, cavidad lipídica profunda):** control positivo `(S)-SBFI-26` = **`-8,077`** a **`-8,287 kcal/mol`**.
  * **`JAK1` (`3EYG.pdb`):** usado para calibración del método (`O3A + ShapeTanimoto` de RDKit posicionó `Ruxolitinib`, `Upadacitinib` y `Abrocitinib` en el Top 3).

### 3.2 Embudo FDA (`ChEMBL max_phase=4`, 1.242 compuestos) + Corticoides
1. **Con filtro `QED >= 0,55` (Top 50 en Vina):**
   * **`PAROXETINE` (`CHEMBL490`):** `-8,097 kcal/mol`, `QED = 0,934`, `71,4 %` de solapamiento con el bolsillo nativo, **contactos polares (`<= 3,5 Å`) con `ARG129`, `TYR131`, `ALA78`, `GLU75`**.
   * **`PERICIAZINE` (`CHEMBL251940`):** `-8,093 kcal/mol`, `QED = 0,887`.
   * **`TOFACITINIB` (`CHEMBL221959`):** `-7,450 kcal/mol` (`-7,202` en re-ejecución), `QED = 0,928`, contacto polar con `THR56` (`ARG129` a `3,6 Å`).
2. **Evaluación dirigida de corticoides respiratorios/sistémicos (sin filtro `QED >= 0,55`):**
   * **`MOMETASONE FUROATE` (`CHEMBL1161`):** **`-8,898 kcal/mol`** (`MW = 521,44`, `QED = 0,449`), `78,6 %` de solapamiento hidrofóbico (`19` residuos).
   * **`DEXAMETHASONE` (`CHEMBL384467`):** `-8,534 kcal/mol` (`MW = 392,47`, `QED = 0,667`).
   * **`FLUTICASONE PROPIONATE` (`CHEMBL1473`):** `-8,431 kcal/mol` (`MW = 500,58`, `QED = 0,576`).
   * **`PREDNISONE`:** `-8,309 kcal/mol` | **`BUDESONIDE`:** `-8,095 kcal/mol` | **`PREDNISOLONE`:** `-8,087 kcal/mol`.

---

## 4. Diseño Combinatorio *de novo* (Fase 6: 500 Híbridos en `FABP5`)

### 4.1 Metodología (`src/fase6_hibridacion_fabp5.py`)
* **Ensamblaje:** `12` cabezas hidrofóbicas (`HYDRO_CAPS`) × `12` núcleos centrales (`CORES`) × `10` anclas polares (`POLAR_HEADS`) unidos mediante `RDKit Chem.molzip` y sanitización canónica.
* **Filtros físico-químicos:** `250 <= MW <= 580`, `1,0 <= LogP <= 5,5`, `QED >= 0,40`, `RotBonds <= 9`. Se generaron **500 moléculas únicas** (`results/fase6_hibridos_500_FABP5.csv`).
* **Cribado paralelo:** `AutoDock Vina 1.2.7` (`exhaustiveness=4`, `6` procesos en paralelo, `500/500 OK` en `1817,6 s`).
* **Refinamiento Top 5:** Re-*docking* con `exhaustiveness=8` y cálculo de solapamiento de bolsillo (`<= 4,2 Å` respecto al ligando cristalográfico de `5UR9`) y contactos polares (`<= 3,5 Å`).

### 4.2 Top 5 Híbridos Refinados (`results/fase6_hibridos_top5_FABP5.csv`)
| ID | Diseño | SMILES | MW | `QED` | Vina (`ex=8`) | Solapamiento | Contactos polares (`<= 3,5 Å`) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`HYB_458`** | `CF3Ph+Indole+CONHTet` | `O=C(Nc1nnn[nH]1)c1c[nH]c2ccc(-c3ccc(C(F)(F)F)cc3)cc12` | 372,31 | 0,511 | **`-8,735`** | **78,6 %** | Hidrofóbico |
| **`HYB_160`** | `DiFPh+Indole+CONHTet` | `O=C(Nc1nnn[nH]1)c1c[nH]c2ccc(-c3ccc(F)cc3F)cc12` | 340,29 | 0,534 | **`-8,570`** | 50,0 % | `SER58, THR62` |
| **`HYB_453`** | `CF3Ph+Indole+AcylSulf` | `CS(=O)(=O)NC(=O)c1c[nH]c2ccc(-c3ccc(C(F)(F)F)cc3)cc12` | 382,36 | **0,727** | **`-8,484`** | **85,7 %** | Hidrofóbico |
| **`HYB_252`** | `FPh+Indole+CONHTet` | `O=C(Nc1nnn[nH]1)c1c[nH]c2ccc(-c3ccc(F)cc3)cc12` | 322,30 | 0,540 | **`-8,368`** | **71,4 %** | **`ARG129`**, `ASP79` |
| **`HYB_348`** | `ClPh+Indole+CONHTet` | `O=C(Nc1nnn[nH]1)c1c[nH]c2ccc(-c3ccc(Cl)cc3)cc12` | 338,76 | 0,534 | **`-8,349`** | **71,4 %** | `ASP79` |

### 4.3 Re-puntuación IA 3D (`Gnina v1.3` CNN en GPU Tesla T4, `results/fase6_gnina_rescore_FABP5.csv`)
Se re-evaluaron las **65 poses** (Top 50 FDA + 8 corticoides + Top 5 híbridos) mediante `gnina --score_only --cnn_scoring rescore` en Google Colab:
* **Fármacos FDA destacados por `CNNscore`:** `FLURBIPROFEN` (`0,702`, `CNNaffinity = 3,075`), `FLUMAZENIL` (`0,683`), `ETHOXZOLAMIDE` (`0,615`, `CNNaffinity = 3,752`), `NABUMETONE` (`0,589`), `ETODOLAC` (`0,554`, `CNNaffinity = 3,791`), `INDOPROFEN` (`0,532`), `ANASTROZOLE` (`0,526`), `LOXOPROFEN` (`0,520`).
* **Validación de los híbridos *de novo* frente a `(S)-SBFI-26` (`CNNscore = 0,154`):**
  * **`HYB_160`**: **`CNNscore = 0,615`** (#4 global de 65, 4× superior al control).
  * **`HYB_458`**: **`CNNscore = 0,513`** (#10 global).
  * **`HYB_252`**: **`CNNscore = 0,478`** (#14 global) | **`HYB_348`**: **`0,476`** (#15 global) | **`HYB_453`** (`AcylSulf`): `0,254`.
* **Corticoides:** `FLUTICASONE PROPIONATE` (`CNNscore = 0,344`, **`CNNaffinity = 7,273`**) y `DEXAMETHASONE` (`0,224`, `6,867`) superan en geometría CNN a `MOMETASONE FUROATE` (`0,090`, `6,127`), filtrando el sesgo puramente hidrofóbico de Vina.

### 4.4 Cribado FDA Completo sin filtro `QED` (`src/fase4b_cribado_fda_completo.py`, `1.107 / 1.110` OK)
* Se evaluaron `1.107` fármacos FDA (`120–800 Da`, excluyendo sales y 3 moléculas con átomos `Se`/`B`: `SELENOMETHIONINE`, `BORTEZOMIB`, `TAVABOROLE`).
* **Top 20 re-evaluado en `Gnina v1.3` (`results/fase7b_gnina_pasob_top20.csv`):**
  * **`FLUOCINONIDE`** (`Vina = -9,424`, `QED = 0,603`, **`CNNscore = 0,196`**, `CNNaffinity = 6,868`).
  * **`IMATINIB`** (`Vina = -9,305`, `CNNscore = 0,154`, `CNNaffinity = 6,711`).
  * **`TRIAMCINOLONE ACETONIDE`** (`Vina = -9,086`, `QED = 0,694`, `CNNscore = 0,136`, `CNNaffinity = 6,101`).
  * **`TADALAFIL`** (`Vina = -9,628`, `QED = 0,693`, `CNNscore = 0,115`) y **`LOMITAPIDE`** (`Vina = -10,460`, `CNNscore = 0,112`, `CNNaffinity = 7,275`).

### 4.5 Selectividad Cruzada `FABP5 (5UR9)` vs. `FABP4 (2NNQ)` y Dinámica Molecular `OpenMM`
* **Selectividad (`src/fase7_selectividad_fabp4.py`, `src/fase7b_selectividad_top20_fda.py`):**
  * **Selectivos por `FABP5` ($\Delta = \text{FABP5} - \text{FABP4} < 0$):** **`IMATINIB`** ($\Delta = -4,004$), **`LOMITAPIDE`** ($\Delta = -1,817$), **`FLUOCINONIDE`** ($\Delta = -1,765$), **`TRIAMCINOLONE ACETONIDE`** ($\Delta = -1,661$), **`FLUTICASONE PROPIONATE`** ($\Delta = -0,878$) y **`MOMETASONE FUROATE`** ($\Delta = -0,386$).
  * **Inhibidores duales (`FABP4 >= FABP5`):** los 5 híbridos *de novo* (`HYB_160..348`, $\Delta = +1,04$ a $+1,34$), `(S)-SBFI-26` ($\Delta = +0,97$), `TADALAFIL` ($\Delta = +0,68$) y `FLURBIPROFEN` ($\Delta = +1,47$).
* **Dinámica Molecular (`notebooks/13_colab_openmm_md_FABP5.ipynb`):**
  * **Protocolo equilibrado (`50 ps` restringido `100 K -> 310 K`, paso `2 fs`, `1,0 ns` libre en `TIP3P`, `results/fase8_openmm_md_comparativa.csv`):**
    * **`HYB_252`** (con anclaje `ARG129`): RMSD medio **`3,78 Å`**, final **`3,79 Å`** (proteína `Cα`: `4,76 Å`) — el más estable y plano de los 3.
    * **`IMATINIB`**: RMSD medio **`4,24 Å`**, final **`3,55 Å`** (proteína `Cα`: `4,25 Å`).
    * **`FLUTICASONE PROPIONATE`**: RMSD medio **`4,16 Å`**, final **`5,32 Å`** (proteína `Cα`: `5,85 Å`).
    * *(Mejora notable frente a `HYB_160` sin equilibrado previo: `7,17 Å` medio / `10,80 Å` final.)*

### 4.6 Replicación *Single-Cell* en Asma Pulmonar (`GSE181710`, `src/fase1_8_validacion_gse181710.py`)
* **Cohorte:** `27.358` células `CD4+` de lavado broncoalveolar de `25` pacientes (`14.190` Asma Leve `MA` vs. `13.168` Asma Grave `SA`).
* **`FABP5` en `T_RM` pulmonares:** `TRMDP` (`0,611`) y `TRMSP` (`0,487`) expresan **`FABP5` ~4× más alto** que `TCM` (`0,137`) y `Treg` (`0,135`), mientras **`FABP4` es casi nulo** (`0,009`).
* **Asma Grave (`SA`) vs. Asma Leve (`MA`):** `FABP5` sube en `ALL_CD4` (`0,418 → 0,533`, `FDR = 3,58e-37`) y en `TRM_ONLY` (`0,510 → 0,603`, `FDR = 3,08e-17`) junto con `ITGAE` (`FDR = 3,39e-14`) y `CPT1A` (`FDR = 0,042`).

---

## 5. Limitaciones y Siguientes Pasos para Validación Experimental
1. **Naturaleza *in silico*:** Las energías de Vina y puntuaciones CNN de `Gnina` son filtros computacionales, no equivalen a $IC_{50}$ ni $K_d$ experimentales; las simulaciones MD futuras requieren protocolo con equilibrado NVT/NPT restringido.
2. **Selectividad `FABP5` vs `FABP4`:** Ya ejecutada en *docking* cruzado; confirma que los corticoides esteroideos y `Imatinib` prefieren `FABP5`, mientras los híbridos `Indol-CONHTet` requieren optimización estérica si se busca selectividad sistémica frente a `FABP4`.
3. **ADMET y síntesis:** Evaluar solubilidad, estabilidad microsomal y accesibilidad sintética (*SA Score*) para los derivados `Indol-CONHTet`.
4. **Ensayo bioquímico mínimo viable:** Desplazamiento de sonda fluorescente (ANS o NBD-estearato) sobre `FABP5` humana recombinante para **`Fluticasona`**, **`Fluocinonide`**, **`Triamcinolone`**, **`Imatinib`** y **`HYB_160`/`HYB_252`**.


---

## 6. Rama B — Causa Raíz (Barrera, Alarmas, Frenos `Treg`) y Puente Piel ↔ Pulmón (`Fase 9`)

Para investigar *por qué* el sistema inmune interpreta mal señales inofensivas frente a personas sanas y qué une exactamente la dermatitis con el asma, `src/fase9_causa_raiz_piel_pulmon.py` analizó los tres ejes anteriores a la inflamación efectora:

### 6.1 Piel humana (`GSE157194`, `AN_m0` sano vs. `AL_m0` dermatitis vs. `Dupilumab_m3`)
* **Barrera física defectuosa incluso tras 3 meses de Dupilumab (`results/fase9_ejes_causa_raiz_piel.csv`):**
  * **`FLG2`:** `-1,327 log2FC` (`FDR = 3,56e-8`), persiste baja tras Dupilumab (`-0,732`, `FDR = 0,013`).
  * **`CLDN1` (uniones estrechas):** `-0,863 log2FC` (`FDR = 3,10e-12`), persiste baja tras Dupilumab (`-0,798`, `FDR = 0,00022`).
  * **`SPINK5` (inhibidor de proteasas):** `-0,436 log2FC` (`FDR = 1,20e-6`), persiste bajo tras Dupilumab (`-0,470`, `FDR = 0,010`).
  * **`LOR`** (`-1,101`) y **`FLG`** (`-0,555`) sí se normalizan con Dupilumab.
* **Alarmas epiteliales:** `S100A8` (`+4,52`), `S100A9` (`+3,88`), `S100A7` (`+2,51`) y `KRT16` (`+3,64`) permanecen significativamente elevados tras Dupilumab.

### 6.2 Pulmón humano (`GSE193816`, Controles alérgicos sin asma `AC` vs. Asmáticos `AA`)
* **Frenos de tolerancia `Treg` en linfocitos T (`results/fase9_ejes_causa_raiz_pulmon_tcells.csv`):**
  * **En reposo basal (`Bln`, antes del alérgeno):** los asmáticos (`AA`) presentan **menos freno basal** que los alérgicos sin asma (`AC`): **`TGFB1`** (`1,134` vs. `1,396`, `FDR = 4,25e-5`) y **`PDCD1` / PD-1** (`0,298` vs. `0,490`, `FDR = 8,53e-9`).
  * **Tras alérgeno (`Ag`):** `FOXP3` (`1,5 % → 10,3 %`, `FDR = 2,77e-38`), `CTLA4` (`7,5 % → 16,9 %`, `FDR = 4,18e-24`) y `TIGIT` (`17,9 % → 25,0 %`, `FDR = 4,03e-9`) suben de forma reactiva tardía, cuando el epitelio ya ha disparado `CCL26` (`+1,762`) y `POSTN` (`+1,749`).

### 6.3 Puente Exacto Piel ↔ Pulmón (`results/fase9_puente_piel_pulmon.csv`)
Cruce genómico de genes alterados en la misma dirección (`FDR < 0,05`) en piel (`AL_m0` vs `AN_m0`, `|log2FC| >= 1,0`) y epitelio bronquial (`AA` vs `AC` tras `Ag`):
* **Suben en ambos órganos:** **`SERPINB4`** (`+4,20` piel / `+2,28` pulmón, `FDR=0`), **`SERPINB3`** (`+2,53` / `+0,98`), **`KRT6A`** (`+3,12` / `+0,69`, persiste `+2,00` tras Dupilumab), **`ALOX15`** (`+1,03` / `+1,99`), **`TNC`** (`+1,51` / `+1,33`), **`KRT17`** (`+1,95` / `+0,60`, persiste `+1,23`), **`HAS3`** (`+1,59` / `+0,67`), **`MMP1`** (`+2,53` / `+0,37`, persiste `+1,96`) y **`CH25H`** (`+1,29` / `+0,57`, persiste `+0,83`).
* **Baja en ambos órganos:** **`MSMB`** (`-1,20` piel, persiste `-0,95` tras Dupilumab / `-0,72` pulmón, `FDR = 1,10e-15`).


---

## 7. Fase 10 — Célula Origen del Puente y Directores de Orquesta Compartidos (`src/fase10_reguladores_maestros_y_origen.py`)

* **Célula origen en el bronquio (`GSE193816_AEC`, `results/fase10_celula_origen_puente.csv`):**
  * Los 4 primeros puestos de `BRIDGE_SCORE` corresponden íntegramente a las **células madre/progenitoras basales**: **`Basal` (`3,122`)**, **`Cycling basal` (`2,953`)**, **`Suprabasal` (`2,776`)** y **`quiesBasal` (`2,087`)** (frente a `-1,472` en `Goblet` o `0,589` en `Ciliated`).
  * En ellas se concentran `SERPINB3/B4`, `KRT6A/17`, `CH25H`, `TNC`, `MMP1` y `FABP5` (`2,740` en `Cycling basal`), con `MSMB` deprimido (`0,222`).
* **Reguladores maestros compartidos Piel ↔ Pulmón (`ambos_sig = True`, misma dirección, `results/fase10_reguladores_maestros.csv`):**
  * **`HIF1A`** (#1 global: piel `+0,344`, residual Dupilumab `+0,285`, pulmón `+0,289`, `FDR = 1,37e-12`, $\rho_{\text{puente}} = +0,242$).
  * **`STAT3`** (`+0,400` piel / `+0,263` pulmón, `FDR = 3,95e-5`), **`JUN`** (`+0,199` / `+0,345`), **`RELB`** (`+0,715` / `+0,075`), **`NFKB1`** (`+0,282` / `+0,142`), **`STAT1`** (`+0,419` / `+0,140`), **`IRF7`** (`+0,819` / `+0,067`) y **`PPARD`** (`+0,530` piel, `+0,269` residual, `+0,052` pulmón — regulador nuclear directo de `FABP5`).


---

## 8. Fases 11 y 11B — Factores Locales con el Mismo ADN (`AL` vs `AN`) y su Réplica en Pulmón (`src/fase11_factores_locales_AL_vs_AN.py`, `src/fase11b_factores_locales_pulmon.py`)

Dado que la dermatitis aparece en zonas anatómicas concretas pese a compartir el 100 % del ADN con la piel sana (`AN_m0`), se evaluaron los factores locales entre `AL_m0` y `AN_m0` (`GSE157194`) y se contrastaron en pulmón asmático (`GSE193816`):

* **Piel (`AL_m0` vs. `AN_m0`, `results/fase11_factores_locales_AL_vs_AN.csv`):**
  * **Microbioma y sensores fúngicos/bacterianos:** **`CLEC7A`** (Dectin-1: `+1,254`, residual Dupilumab **`+0,651`, `FDR = 0,049`**), `PI3` (`+3,177`), `DEFB4A` (`+2,403`), `LCN2` (`+1,190`), `TLR2` (`+0,639`), `NOD2` (`+0,487`).
  * **Estrés mecánico/fricción no resuelto por Dupilumab:** `KRT6C` (`+4,979 → +3,831`, `FDR = 0,006`), `KRT16` (`+3,637 → +2,383`), `KRT6A` (`+3,118 → +2,004`), `KRT6B` (`+2,112 → +1,694`).
  * **Código postal `T_RM`:** `CXCL9` (`+1,194 → +1,057`, `FDR = 0,036`), `CXCL10` (`+1,184`), `SELPLG` (`+0,899`), `CCR4` (`+1,027`), `CXCR6` (`+0,831`).
  * **Neuro-inmunología:** `NTRK1` (`+0,888`), `OSMR` (`+0,698`) y caída persistente de **`ADRB2`** (`-0,657`, residual Dupilumab **`-0,526`, `FDR = 0,002`**).
* **Pulmón asmático (`AA` vs. `AC`, `results/fase11b_factores_locales_pulmon.csv`):**
  * **Réplicas compartidas:** **`CCR4`** (`3,7 % → 19,3 %` en `T_cells Ag`, `FDR = 0`), **`SELPLG`** (`16,1 % → 26,7 %`, `FDR = 1,12e-15`), **`OSMR`** (`15,7 % → 38,0 %` en epitelio `Ag`, `FDR = 0`), **`LCN2`** (`71,4 % → 82,1 %`), **`TLR2`** (`FDR = 5,4e-6`), **`KRT6A/16/17`**, caída de **`SLPI`** en basal (`-0,427`, `FDR = 1,26e-43`) y caída de **`ADRB2`** en linfocitos T (`6,6 % → 2,0 %` en `Ag`, `FDR = 3,96e-21`).
  * **Diferencia clave:** `CLEC7A` no se replica en epitelio bronquial (expresión restringida a compartimento mieloide/piel).


---

## 9. Fases 12 y 13 — Circuito `ADRB2` y Cribado Multidiana (`PPARD + ALOX15 + FABP5`)

### 9.1 Regresión del freno `ADRB2` (`src/fase12_regresion_ADRB2.py`)
* En linfocitos T de vía aérea (`GSE193816 Ag`, `results/fase12_adrb2_correlaciones_pulmon.csv`), las células `ADRB2+` presentan **`IL13 = 0,000`** (vs. `0,101` en `ADRB2-`, `p = 0,013`), **`CCR4`** reducido a ~1/5 (`0,089` vs. `0,479`, `p = 3,5e-7`), **`IL4R`** a menos de la mitad (`0,421` vs. `0,916`, `p = 1,17e-6`), **`HIF1A`** (`0,531` vs. `0,921`, `p = 9,0e-5`) y **`NFKB1/RELB`** reducidos (`p = 2,6e-4`).

### 9.2 Cribado 3D Multidiana (`src/fase13_cribado_multidiana_raiz.py`, `61` fármacos FDA)
* **Estructuras evaluadas:** `PPARD` (`3TKM.pdb`), `ALOX15` (`4NRE.pdb`) y `FABP5` (`5UR9.pdb`).
* **Top multidiana (`results/fase13_multidiana_PPARD_ALOX15_FABP5.csv`):**
  * **`IMATINIB`** (#1 global, media **`-9,823 kcal/mol`**): `PPARD -9,554`, `ALOX15 -10,610`, `FABP5 -9,305` (y selectivo `Δ = -4,004` vs `FABP4`).
  * **`TADALAFIL`** (media `-9,056`, `QED = 0,693`): `PPARD -8,573`, `ALOX15 -8,968`, `FABP5 -9,628`.
  * **`MIZOLASTINE`** (media `-8,931`, antihistamínico H1): `PPARD -8,229`, `ALOX15 -9,198`, `FABP5 -9,365`.
  * **`TRIAMCINOLONE ACETONIDE`** (media `-8,401`, `QED = 0,694`): `ALOX15 -9,120`, `FABP5 -9,086`.


---

## 10. Fases 14, 14B y 15 — Escape de `ABL1` (2.000 Llaves No Lineales) y Raíz Genética Compartida (OpenTargets)

### 10.1 Fase 14 y 14B — Rediseño geométrico anti-`ABL1` (`src/fase14_imatinib_limpio.py`, `src/fase14b_2000_llaves_no_abl1.py`)
* **Problema detectado en Fase 14:** Al evaluar 26 análogos lineales de `Imatinib` (manteniendo el eje central `toluamida`) frente a `ABL1 (2HYY)`, todos conservaron afinidad muy alta por la quinasa (`-10,22` a `-11,54 kcal/mol`).
* **Estrategia Fase 14B (2.000 llaves *de novo* no lineales):** Generación combinatoria (`RDKit Chem.molzip`) de 2.000 moléculas únicas con núcleos voluminosos/doblados (`adamantano`, `indol-adamantilo`, `espiro-piperidina`, `espiro-isoindolinona`, anillos `orto/meta`), filtradas a `MW 250–460`, `RotBonds <= 6` y `QED >= 0,40`.
  * **Etapa 1 (`results/fase14b_2000_fabp5.csv`):** Cribado completo de las 2.000 moléculas en `FABP5 (5UR9)` (`exhaustiveness=2`).
  * **Etapa 2 (`results/fase14b_top80_vs_ABL1.csv`, `results/fase14b_ganadores_sin_ABL1.png`):** Re-evaluación del Top 80 (`exhaustiveness=4`) en `FABP5_5UR9`, `PPARD_3TKM`, `ALOX15_4NRE` y `ABL1_2HYY`.
* **Candidatos destacados que rompen la barrera de `-8,0 kcal/mol` en `ABL1`:**
  * **`NL_1675`** (#70/2.000 en `FABP5`, #1 en selectividad, `QED = 0,736`): `FABP5 -9,299`, `PPARD -9,524`, `ALOX15 -9,568` (`media_3_lip = -9,464`) frente a **`ABL1 -7,835`** (`gain_media_vs_ABL1 = -1,629 kcal/mol`).
  * **`NL_0669`** (#21/2.000, #5 en selectividad, `QED = 0,806`): `FABP5 -9,592`, `PPARD -9,596`, `ALOX15 -8,961` (`media_3_lip = -9,383`) frente a **`ABL1 -7,947`** (`gain = -1,436 kcal/mol`).
  * **`NL_0034`** (#43/2.000, #6 en selectividad, `QED = 0,548`): `FABP5 -9,338`, `PPARD -8,649`, `ALOX15 -10,280` (`media_3_lip = -9,422`) frente a **`ABL1 -7,997`** (`gain = -1,425 kcal/mol`).
  * **`NL_1503`** (#15/2.000, #10 en selectividad, `QED = 0,499`): `FABP5 -9,678`, `PPARD -7,969`, `ALOX15 -9,313` frente a **`ABL1 -7,669`** (`gain = -1,318 kcal/mol`).
  * **`NL_0108`** (#31/2.000, #13 en selectividad, `QED = 0,686`): `FABP5 -9,554`, `PPARD -9,531`, `ALOX15 -8,312` frente a **`ABL1 -7,905`** (`gain = -1,227 kcal/mol`).

### 10.2 Fase 15 — Genética de raíz compartida Asma + Dermatitis (`src/fase15_adn_gwas_compartido.py`)
* **Fuente:** API GraphQL de **OpenTargets** cruzando `MONDO_0004979` (asma) y `MONDO_0004980` (dermatitis atópica) (`results/fase15_adn_nuestros_genes.csv`, `results/fase15_adn_top_compartidos_asma_derma.csv`).
* **Genes de raíz compartidos en el ADN:** `FLG` (`0,9785` asma / `0,9524` derma, `shared = 0,9319`, #1 global), `IL13` (`0,9610` / `0,9292`, `shared = 0,8930`), `IL4R` (`0,9585` / `0,5979`), `IL33` (`0,9337` / `0,5390`), `NFKB1` (`0,6050` / `0,7545`), `ALOX15` (`0,7502` / `0,5957`), `PDCD1` (`0,5316` / `0,6191`), `FLG2` (`0,5236` / `0,5729`), `CCR4` (`0,4282` / `0,2079`), junto con `IL7R` (`0,9704` / `0,9491`), `IL6R` (`0,9156` / `0,9546`), `BACH2` (`0,9545` / `0,8272`), `IL2RA` (`0,8524` / `0,8531`) y `TLR1` (`0,9168` / `0,7465`).
* **Consecuencias locales / no GWAS (`0,0000`):** `FABP5`, `HIF1A`, `SERPINB3/B4` y `ADRB2` no aparecen como origen primario en GWAS, confirmando que son mediadores o frenos que fallan aguas abajo en el tejido.


---

## 11. Fases 16 y 17 — Investigación de la Raíz Compartida (`BACH2/IL7R`, `ADRB2/OX40` y Células Basales)

### 11.1 Fase 16 — Puente `BACH2` / `IL7R` entre el ADN y los frenos (`src/fase16_raiz_bach2_il7r.py`)
* **Piel (`GSE157194`, `results/fase16_piel_adn_frenos.csv`):** `BACH2` está significativamente reprimido en el brote (`-0,467`, `FDR = 1,65e-5`, residual Dupilumab `-0,215`), mientras **`IL7R`** (`+1,218`, `FDR = 1,17e-8`) e **`IL2RA`** (`+1,083`, residual `+0,769`, `FDR = 0,043`) están disparados.
* **Pulmón `T_cells` (`GSE193816`, `results/fase16_pulmon_tcells_AA_vs_AC.csv`, `fase16_puente_bach2_il7r_correlaciones.csv`):**
  * Tras alérgeno (`Ag`), `IL7R` sube en asmáticos (`51,4 % → 66,5 %`, `FDR = 3,39e-18`) junto con `IL4R` (`9,8 % → 34,0 %`), `IL6R` (`4,8 % → 20,3 %`), `IL2RA` (`4,4 % → 19,7 %`) y `CCR4` (`3,7 % → 19,3 %`).
  * **Polarización exacta de `IL7R` (`CD127`):** las células `IL7R+` presentan ~3× menos `FOXP3` (`0,149` vs. `0,467`, `rho = -0,180`, `p = 2,5e-49`), menos `TIGIT` (`rho = -0,149`), `CTLA4` (`rho = -0,110`) y `ADRB2` (`rho = -0,047`), pero casi el doble de `IL4R` (`1,108` vs. `0,566`, `rho = +0,114`).

### 11.2 Fase 17 — Barrido global de `ADRB2` (`OX40`/`LTB`) y Barrera Basal (`src/fase17_raiz_adrb2_y_barrera.py`)
* **Opción 2 — Qué ocupa el lugar cuando falta `ADRB2` (`results/fase17_adrb2_global_tcells.csv`):**
  * En linfocitos T pulmonares (`Ag`), las células `ADRB2-` sobreexpresan **`LTB`** (`3,096` vs. `1,759`, `FDR = 2,9e-15`), **`TNFRSF4` (`OX40`, `1,095` vs. `0,118`, ~9,3× mayor, `FDR = 2,9e-15`)**, `TNFRSF18` (`GITR`, `0,838` vs. `0,216`), `TNFRSF25`, `CCR7` e `IL7R` (`2,796` vs. `2,213`).
  * Por el contrario, `ADRB2+` identifica linfocitos citotóxicos residentes (`CD8A`, `GZMA`, `GZMB`, `PRF1`, `NKG7`, `CCL4`, `CCL5`), indicando que la caída de `ADRB2` (`6,6 % → 2,0 %`) refleja el desplazamiento de `CD8+` residentes por células `CD4+` de memoria patogénica `IL7R+ OX40(TNFRSF4)+`.
* **Opción 3 — Células basales bronquiales (`results/fase17_basal_barrera_pulmon.csv`, `fase17_basal_barrera.png`):**
  * En basales (`AA` vs. `AC`, `Ag`), `FLG` es casi nulo en bronquio (`0,0013`), cae el escudo **`SLPI`** (`5,339 → 5,161`, `FDR = 3,52e-4`) y se disparan **`SERPINB4`** (`+2,898`, `FDR = 0`), **`ALOX15`** (`+2,210`, `FDR = 0`), **`SERPINB3`** (`+1,331`), **`KRT6A`** (`+1,266`, `FDR = 0`), **`KRT17`** (`+0,789`), **`STAT3`** (`+0,478`) y **`HIF1A`** (`+0,402`).


---

## 12. Fase 18 — Validación del Eje `OX40` (`TNFRSF4`) / `LTB` / `IL7R` / `BACH2` en las 3 Cohortes (`src/fase18_ox40_il7r_bach2_3sitios.py`)

* **1. Piel (`GSE157194`, `results/fase18_piel_ox40_il7r.csv`):**
  * Se replica el eje completo y **persiste tras 3 meses de Dupilumab**: **`TNFRSF4` (`OX40`)** (`+0,791`, `FDR = 3,20e-8` → residual **`+0,544`, `FDR = 0,032`**), **`TNFSF4` (`OX40L`)** (`+0,270`, `FDR = 1,38e-3`), **`LTB`** (`+1,065` → residual **`+1,055`, `FDR = 0,010`**), **`CCR7`** (`+1,459` → residual **`+0,994`, `FDR = 0,022`**), **`IL7R`** (`+1,218`), mientras **`BACH2`** (`-0,467`) y **`ADRB2`** (`-0,657` → `-0,526`) permanecen reprimidos.
* **2. Pulmón alérgico/asma tras alérgeno (`GSE193816`, `results/fase18_pulmon_gse193816_ox40.csv`):**
  * Explosión tras `Ag` en `AA` vs. `AC`: **`TNFRSF4` (`OX40`)** (`8,3 % → 35,1 %`, `+1,094`, `FDR = 0`), **`LTB`** (`37,3 % → 74,9 %`, `+2,028`, `FDR = 0`), **`CCR7`** (`6,5 % → 31,3 %`, `+0,856`, `FDR = 0`), **`IL7R`** (`51,4 % → 66,5 %`, `FDR = 1,86e-18`), **`IL4R`** (`9,8 % → 34,0 %`), mientras **`ADRB2`** cae (`6,6 % → 2,0 %`).
* **3. Asma grave en reposo (`GSE181710`, `CD4+` `SA` vs. `MA`, `results/fase18_asma_grave_gse181710_ox40.csv`):**
  * Sin estímulo agudo, **`OX40`**, **`LTB`** e **`IL7R`** no están elevados en reposo (`OX40` `21,1 % → 16,8 %`), pero **`BACH2`** (`4,9 % → 3,6 %`, `FDR = 9,37e-7`), **`CTLA4`** (`36,4 % → 26,6 %`, `FDR = 0`), **`FOXP3`** (`6,5 % → 5,2 %`) y **`PDCD1`** (`14,8 % → 12,4 %`) están reprimidos mientras **`FABP5`** sube (`32,2 % → 38,0 %`, `+0,115`, `FDR = 1,64e-37`).
  * **Modelo unificado (`results/fase18_ox40_il7r_3_sitios.png`):** en reposo grave domina la **pérdida de frenos (`BACH2`/`CTLA4`) + supervivencia lipídica (`FABP5`)**; al activarse el brote (piel o pulmón con alérgeno) se dispara el circuito **`OX40` + `LTB` + `IL7R` + `CCR7`**, resistente a Dupilumab.


---

## 13. Fases 19 y 20 — Fármacos Clínicos en Dianas Raíz (ChEMBL) y Validación ADMET / Multi-Semilla (`NL_1675`, `NL_0669`)

### 13.1 Fase 19 — Fármacos clínicos sobre dianas raíz (`src/fase19_farmacos_raiz_clinicos.py`)
* **Resultado (`results/fase19_farmacos_raiz_chembl.csv`, `85` registros en ChEMBL):**
  * **`TNFRSF4` (`OX40`):** `5` fármacos en ensayos clínicos (`0` aprobados aún), destacando los antagonistas **`ROCATINLIMAB`** (Fase 3) y **`TELAZORLIMAB`** (Fase 2).
  * **`TNFSF4` (`OX40L`):** `2` inhibidores en ensayos clínicos: **`AMLITELIMAB`** (Fase 3) y **`OXELUMAB`** (Fase 2).
  * **`IL6R`:** `5` fármacos (`3` aprobados Fase 4: **`SARILUMAB`**, **`SATRALIZUMAB`**, **`TOCILIZUMAB`**).
  * **`IL4R`:** `2` fármacos (**`DUPILUMAB`** Fase 4).
  * **`ADRB2`:** `57` fármacos (`36` aprobados Fase 4).
  * **`PPARD`:** `14` fármacos (`ELAFIBRANOR`, `SELADELPAR` aprobados, todos **agonistas** — no antagonistas).
  * **Huecos terapéuticos (`0` fármacos con mecanismo en ChEMBL):** `IL7R`, `BACH2`, `ALOX15`, `FABP5`, `HIF1A` y `STAT3`.

### 13.2 Fase 20 — Validación ADMET y Estabilidad Multi-Semilla (`src/fase20_validacion_nl1675_nl0669.py`)
* **Seguridad medicinal (`results/fase20_admet_candidatos.csv`):** tanto **`NL_1675`** (`MW = 407,48`, `logP = 4,55`, `TPSA = 29,54`, `Fsp3 = 0,696`, `QED = 0,736`) como **`NL_0669`** (`MW = 364,49`, `logP = 4,04`, `TPSA = 34,47`, `Fsp3 = 0,609`, `QED = 0,806`) pasan con **`0` violaciones de Lipinski**, **`Veber = True`**, **`0` alertas PAINS** y **`0` alertas Brenk**.
* **Estabilidad Vina `exhaustiveness=16` (`5` semillas, `results/fase20_multiseed_exh16_resumen.csv`):**
  * **`NL_1675`:** `FABP5 -9,278 ± 0,015`, `PPARD -9,535 ± 0,008`, `ALOX15 -9,592 ± 0,024` (media `-9,468`) frente a **`ABL1 -7,835 ± 0,014 kcal/mol`** (brecha `-1,633 kcal/mol`).
  * **`NL_0669`:** `FABP5 -9,622 ± 0,014`, `PPARD -9,593 ± 0,021`, `ALOX15 -8,965 ± 0,017` (media `-9,393`) frente a **`ABL1 -7,914 ± 0,014 kcal/mol`** (brecha `-1,479 kcal/mol`).

### 13.3 Fase 21 — Búsqueda de gemelos comerciales en ChEMBL y PubChem (`src/fase21_gemelos_comerciales.py`)
* **Resultado (`results/fase21_gemelos_comerciales.csv`):** **`NL_1675`** no presenta análogos cercanos en ChEMBL (`>= 55 %`) ni PubChem (`>= 70 %`). **`NL_0669`** solo obtuvo dos análogos lejanos (`CHEMBL1876657` con `Tanimoto 0,560`, media lipídica `-7,129` vs `ABL1 -6,234`; y `CHEMBL1893886` con `Tanimoto 0,596`), confirmando que ambos líderes ocupan **espacio químico inédito**.
* **Síntesis para transferencia:** ver [PITCH_INVESTIGADORES.md](PITCH_INVESTIGADORES.md).

### 13.4 Fase 22 — Visor 3D Interactivo (`src/fase22_visor_3d_nl1675_abl1.py`)
* **Salida:** [visor_3d_NL1675_vs_ABL1.html](visor_3d_NL1675_vs_ABL1.html) (HTML autocontenido con `3Dmol.js` mostrando poses reales `exh=8` de `NL_1675` y `NL_0669` en `FABP5 5UR9` frente a `ABL1 2HYY`).

### 13.4 Fase 23 — Perfilado *Off-Target* en 10 Quinasas Humanas de AlphaFold DB (`src/fase23_alphafold_kinome_offtarget.py`)
* **Diseño:** Descarga de 10 dominios catalíticos humanos desde **AlphaFold DB** (`ABL1`, `KIT`, `PDGFRA`, `CSF1R`, `LCK`, `SRC`, `JAK1`, `BTK`, `EGFR`, `MAPK14`), localización automática del bolsillo ATP con **UniProt** y *docking* (`exhaustiveness=4`) de `NL_1675`, `NL_0669` y `Imatinib` (control).
* **Resultado (`results/fase23_alphafold_kinome_offtarget.csv`, `fase23_alphafold_kinome_offtarget.png`):**
  * **`NL_1675`** es menos afín que `Imatinib` en `7/10` quinasas en estado `DFG-in` de AlphaFold (destacando `KIT`: `-4,817` vs `-6,429`; `EGFR`: `-7,853` vs `-9,153`; `SRC`: `-8,935` vs `-9,925`; `JAK1`: `-8,680` vs `-9,271`).
  * **Alerta de diseño:** a diferencia de la conformación cristalina `DFG-out` de `ABL1 (2HYY)` (`-7,835` / `-7,914`), en conformación abierta `DFG-in` tanto `NL_1675` como `NL_0669` aún conservan afinidad moderada-alta por `CSF1R` (`-9,540` / `-9,661`), `LCK` (`-8,966` / `-9,240`) y `BTK` (`-9,116` / `-8,973`), por lo que el protocolo experimental debe incluir un panel amplio de quinasas y no solo `ABL1`.

### 13.5 Fase 24 — Optimización con cabezas ácidas frente al Kinoma AlphaFold (`src/fase24_nl1675_acidos_anti_kinome.py`)
* **Diseño:** Evaluación de 8 variantes ácidas/bioisósteras de `NL_1675` (`-COOH`, `Gly`, `BetaAla`, `Tetrazol`, `AcSulf`, `Benzoico`, `Isonipec`) más `NL_0034`, `NL_0108` y `NL_1732` frente a las 3 dianas lipídicas, `ABL1_2HYY` y las 6 quinasas AlphaFold más exigentes (`CSF1R`, `LCK`, `BTK`, `ABL1`, `JAK1`, `MAPK14`).
* **Resultados (`results/fase24_acidos_anti_kinome.csv`, `fase24_acidos_anti_kinome.png`):**
  * **`NL_0034`** (`0` PAINS/Brenk) alcanza **`-10,133 kcal/mol`** de media lipídica frente a **`-7,323`** en `ABL1_2HYY` (`Δ = -2,810`) y **`-9,232`** de media en 6 quinasas AlphaFold (`Δ = -0,901`).
  * **`NL_0108`** (`QED = 0,686`, `0` PAINS/Brenk) logra **`-9,151`** de media lipídica frente a **`-7,575`** en `ABL1_2HYY` y **`-8,455`** de media en AlphaFold (`Δ = -0,696`, `BTK = -7,486`).
  * **`NL1675_BetaAla`** (`QED = 0,737`, `0` PAINS/Brenk) reduce la afinidad media en AlphaFold a **`-8,487`** (vs `-9,166` en `NL_1675_REF`) manteniendo `ABL1_2HYY = -7,986`.
  * **Nota de método:** AutoDock Vina tiende a subestimar la penalización de desolvatación de grupos `-COO⁻` en cavidades ATP hidrofóbicas, por lo que `NL_0034`, `NL_0108`, `NL1675_BetaAla` y `NL_1675` quedan priorizadas para re-puntuación con red neuronal 3D (`Gnina`).

### 13.6 Fase 25A — Re-puntuación con Red Neuronal 3D (`Gnina v1.1`, Colab T4 GPU, `exhaustiveness=4`)
* **Resultado (`results/fase25a_gnina_colab.csv`, `notebooks/13_colab_gnina_candidatos_finales.ipynb`):**
  * **Control `Imatinib_CTRL`:** confirma el perfil esperado de quinasa: máximo en `ABL1_2HYY` (`CNNaffinity = 7,694`, `CNNscore = 0,892`) y `AF_CSF1R` (`5,721`, `0,686`), frente a menor puntuación en `FABP5_5UR9` (`6,225`, `CNNscore = 0,377`).
  * **`NL_1675`:** invierte el perfil por completo: lidera en **`FABP5` (`6,831`)** y **`PPARD` (`6,777`)** (`ALOX15 = 6,527`) mientras cae fuertemente en **`ABL1_2HYY` (`6,007`)** y **`AF_CSF1R` (`4,841`)**.
  * **`NL1675_BetaAla`:** obtiene el mayor **`CNNscore` en `FABP5` (`0,778`**, `CNNaffinity = 6,733`), `ALOX15 = 6,870`, `PPARD = 6,482` y cae en **`AF_CSF1R` (`4,909`, `CNNscore = 0,421`)** (`ABL1_2HYY = 6,486`).
  * **`NL_0034`:** destaca en `ALOX15` (`6,969`) y `PPARD` (`6,669`) frente a `ABL1` (`6,154`) y `AF_CSF1R` (`5,280`). En cambio, `NL_0108` conserva afinidad en `AF_CSF1R` (`6,588`), quedando por detrás de `NL_1675` y `NL1675_BetaAla`.

### 13.7 Fase 25B — Simulación Transcripcional Celular con `CellGemma` (`google/cellgemma-e4b`, Colab T4 GPU)
* **Diseño (`src/fase25_cellgemma_sentences.py`, `notebooks/14_colab_cellgemma_asma.ipynb`, `results/fase25b_cellgemma_colab.csv`):** Inferencia sobre *cell sentences* reales de `GSE193816_Tcell_AA_Ag_1`, `GSE193816_Basal_AA_Ag_1` y `GSE181710_TRM_SA_1`.
* **Hallazgos convergentes:**
  * En linfocitos T asmáticos (`GSE193816_Tcell_AA_Ag_1`), **`KD_TNFRSF4` (`OX40`)** predice simultáneamente **`-IL7R`**, **`-TNFRSF4`** y **`-LTB`** (además de `+GZMK` / `+GZMA`), replicando el módulo de memoria observado en la Fase 18.
  * En células madre basales (`GSE193816_Basal_AA_Ag_1`), **`KD_FABP5`**, **`Mometasona`**, **`NL_0034`** y **`NL_0108`** convergen exactamente en **`-SERPINB4`** (el marcador #1 del puente epitelial basal Piel ↔ Pulmón).
  * En `T_RM` de asma grave (`GSE181710_TRM_SA_1`), **`Mometasona`** predice **`-IL7R`** y `+NKG7`. Por el contrario, `NL_1675` predijo `-SLPI` en basal y `-ADRB2` en `T_RM`, reforzando a **`NL_0034`** (y a la familia **`NL1675_BetaAla`** pendiente de testar en CellGemma) como prioritarias para el ensayo experimental.
