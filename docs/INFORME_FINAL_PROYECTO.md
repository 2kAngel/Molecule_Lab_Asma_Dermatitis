# Informe Ejecutivo de Investigación Computacional — `AsmaHumana`
**Título:** *Identificación multi-ómica de mecanismos residuales al bloqueo `IL-4Rα` (dupilumab) y cribado virtual 3D para reposicionamiento de fármacos sobre `FABP5`*  
**Fecha:** 20 de diciembre de 2026  

---

## 1. Resumen Ejecutivo (Hipótesis y Hallazgo Principal)
Los anticuerpos monoclonales anti-`IL-4Rα` (**dupilumab**) controlan eficazmente la inflamación T2 aguda en dermatitis atópica y asma grave, pero **no inducen remisión definitiva**: tras suspender el tratamiento, la enfermedad suele recaer.

Mediante un *pipeline* reproducible en Python (bioinformática sobre cohortes humanas públicas + quimioinformática 3D y *docking* molecular), este proyecto demuestra computacionalmente:
1. **Qué persiste tras dupilumab (`GSE157194`, piel humana):** Aunque dupilumab apaga mediadores agudos como `CCL17`, **178 genes** de enfermedad permanecen elevados tras 3 meses de tratamiento. Entre ellos destaca **`FABP5`** (*Fatty Acid-Binding Protein 5*, `FDR = 0.00013`), junto a alarminas (`S100A8/S100A9`) e inmunoglobulinas locales (`IGHG1/IGKC`).
2. **Validación en asma humana (*single-cell*, `GSE193816`, vía aérea):** Analizando **39.124 células** de mucosa respiratoria humana (`18.714` linfocitos T + `20.410` células epiteliales bronquiales), **`FABP5`** se expresa intensamente en el compartimento patogénico **`CD4 Th2 (GATA3+)`** tras provocación alergénica y en el epitelio secretor de moco (**`Club`**, **`Goblet`**, `51,8 %` positivas en asma).
3. **Superioridad estructural de `FABP5` frente a `STAT6`:** En *docking* flexible con **AutoDock Vina 1.2.7**, la cavidad hidrofóbica profunda de **`FABP5` (`5UR9.pdb`)** alcanza energías de unión de **`-7,4` a `-8,9 kcal/mol`**, frente a **`-5,1 kcal/mol`** máximo en el dominio superficial SH2 de **`STAT6` (`4Y5W.pdb`)**.
4. **Reposicionamiento de fármacos FDA (`ChEMBL max_phase=4` → `AutoDock Vina`):** De **1.242** fármacos aprobados evaluados, varios superan o igualan al inhibidor experimental de referencia `(S)-SBFI-26` (`-8,077 kcal/mol`), destacando **`Paroxetine`** (`-8,097 kcal/mol`, contacto polar directo con la díada canónica `ARG129`/`TYR131`), **`Tofacitinib`** (`-7,450 kcal/mol`, `QED = 0,928`, posible acción dual `JAK + FABP5`) y **`Mometasone`** (`-8,926 kcal/mol`, `78,6 %` de solapamiento con el bolsillo nativo).

---

## 2. Evidencia Fase 1: Transcriptómica Humana bajo Dupilumab (`GSE157194`)
* **Dataset:** `GSE157194` (NCBI GEO, *Bulk mRNA-Seq*, `166` biopsias de piel lesional `AL` y no lesional `AN` antes `m0` y a los `3 meses` con dupilumab o ciclosporina; `17.221` genes expresados tras filtrado).
* **Control positivo biológico:** **`CCL17`** cae de `3,45` (`AL_m0`) a `1,98` (`AL_dupilumab_m3`, `log2FC = -1,47`), normalizándose hasta niveles indistinguibles de piel no lesional (`AN_m0 = 1,70`, `FDR vs AN_m0 = 0,558`).
* **Cicatriz molecular residual (`178` genes no resueltos):**
  * **`FABP5` (`ENSG00000164687`):** `7,67` (`AN_m0`) → `9,08` (`AL_m0`) → **`9,38` (`Dupilumab_m3`)**, `log2FC residual = +1,71`, **`FDR = 0,00013`**.
  * **`S100A8` / `S100A9`:** `log2FC residual = +3,07` (`FDR = 0,0050`) y `+2,37` (`FDR = 0,0176`).
  * **`IGHG1` / `IGKC`:** `log2FC residual = +2,36` (`FDR = 0,0195`) y `+2,15` (`FDR = 0,0198`), reflejando persistencia de células plasmáticas locales.
  * **`STAT6` y `GATA3`:** prácticamente estables (`STAT6`: `7,97 → 7,88`; `GATA3`: `6,55 → 6,51`).

* **Soporte bibliográfico:** Estudios metabólicos en células T de memoria residente (**Pan et al., *Nature* 2017**) demuestran que las `T_RM` de piel y pulmón dependen de **`FABP4/FABP5`** para captar ácidos grasos libres y sobrevivir vía $\beta$-oxidación mitocondrial.

---

## 3. Evidencia Fase 1.6 y 1.7: Validación *Single-Cell* en Asma Humana (`GSE193816`)
* **Dataset:** Mucosa respiratoria de asmáticos alérgicos (`AA`) frente a controles alérgicos sin asma (`AC`) en estado basal (`Bln`) y tras provocación con alérgeno (`Ag`).

### A. Linfocitos T de vía aérea (`18.714` células × `23.561` genes)
* En **`CD4 Th2 (GATA3+)`**, **`FABP5` (`0,803`)** co-expresa con el marcador de residencia tisular **`CD69` (`2,765`)**, **`BCL2` (`1,579`)**, **`GATA3` (`3,133`)**, **`IL4R` (`1,675`)**, **`IL13` (`2,617`)** y **`STAT6` (`0,660`)**.
* Tras alérgeno (`Ag`), las células `CD4 Th2` de pacientes asmáticos (`AA`) elevan `FABP5` frente a controles (`AC`), corrigiendo el efecto de composición global (paradoja de Simpson) debido a la expansión de `CD4 T (CD40LG)` en `AA`.
* A nivel global (`AA` vs `AC` tras `Ag`), se disparan **`IL4R`** (`9,8 % → 34,0 %`, `FDR = 4,3e-97`), **`BCL2`** (`23,1 % → 48,5 %`, `FDR = 3,0e-68`), **`GATA3`** (`17,2 % → 29,8 %`, `FDR = 4,1e-23`) y **`STAT6`** (`10,1 % → 19,2 %`, `FDR = 1,1e-17`).

### B. Epitelio bronquial (`20.410` células × `26.605` genes)
* **`FABP5`** se concentra en células secretoras y proliferativas: **`Cycling basal` (`2,39`)**, **`Club` (`2,26`)**, **`Deuterosomal` (`2,20`)** y **`Goblet` (`2,08`)**, alcanzando el **`51,8 %`** de células positivas en asma tras alérgeno (vs `44,8 %` en `AC`).
* **`STAT6`** (`32,9 % → 47,6 %`, `FDR = 5,6e-15`), **`IL4R`** (`25,3 % → 37,1 %`, `FDR = 5,2e-12`), **`CCL26`** (`5,6 % → 45,2 %`) y **`POSTN`** (`25,6 % → 52,5 %`) confirman la activación epitelial T2.
* **`S100A8/S100A9`** se restringen casi exclusivamente a células **`Hillock`** (`6,40` y `7,69`) y **`Club`** (`S100A9 = 2,53`), sin aumentar en `AA` frente a `AC`.

---

## 4. Evidencia Fases 2–5: Cribado Virtual 3D, *Docking* y Poses en `FABP5 (5UR9)`
* **Calibración del método (`JAK1 3EYG.pdb`):** El alineamiento 3D rígido (`RDKit O3A + ShapeTanimoto`) situó en el Top 3 a los inhibidores reales aprobados (`Ruxolitinib`, `Upadacitinib`, `Abrocitinib`).
* **Comparación estructural de dianas (`AutoDock Vina 1.2.7`):**
  * **`FABP5 (5UR9.pdb)`** (cavidad lipídica profunda): control positivo `(S)-SBFI-26` = **`-8,077` a `-8,287 kcal/mol`**.
  * **`STAT6 (4Y5W.pdb)`** (bolsillo SH2 superficial): mejor afinidad = **`-5,087 kcal/mol`**.
* **Cribado escalado (`1.242` fármacos ChEMBL FDA `max_phase=4` → embudo RDKit Lipinski/`QED >= 0,55`/forma 3D → Top 50 en Vina):**

| Ligando | ChEMBL ID | `QED` | Vina ($\Delta G$, kcal/mol) | Solapamiento bolsillo nativo | Contactos polares (`<= 3,5 Å`) | Interés traslacional |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- |
| **`Nativo_5UR9`** | Cristalográfico | — | — | `100,0 %` (`14` res.) | `ARG129, TYR131` | Referencia experimental |
| **`(S)-SBFI-26`** | Control positivo | `0,650` | **`-8,077`** | `57,1 %` (`18` res.) | `ALA78, ASP79, THR56` | Inhibidor conocido `FABP5` |
| **`MOMETASONE`** | Corticoide FDA | `0,449` | **`-8,926`** | **`78,6 %`** (`19` res.) | Ninguno (hidrofóbico) | Corticoide inhalado/tópico ya usado en asma/DA |
| **`PAROXETINE`** | `CHEMBL490` | `0,934` | **`-8,097`** | **`71,4 %`** (`17` res.) | **`ARG129, TYR131`**, `ALA78, GLU75` | Mimetiza exactamente la díada polar canónica |
| **`TOFACITINIB`** | `CHEMBL221959` | `0,928` | **`-7,450`** | `64,3 %` (`16` res.) | `THR56` (`ARG129` a `3,6 Å`) | Inmunomodulador JAK; posible acción dual `JAK + FABP5` |

---

## 5. Limitaciones Honestas y Próximos Pasos (Camino a Validación)
1. **Naturaleza *in silico*:** Las energías de Vina y contactos 3D son **hipótesis computacionales**, no demostración bioquímica de inhibición funcional.
2. **Siguientes pasos recomendados para un proyecto de tesis / *paper*:**
   * Re-puntuación con redes neuronales 3D (**Gnina**) o dinámica molecular corta sobre las poses de `Tofacitinib`, `Mometasone` y `Paroxetine` en `5UR9`.
   * Ampliar el cribado a toda la librería FDA (~2.500–3.000 compuestos) sin filtro previo restrictivo.
   * **Validación experimental *in vitro*:** ensayo de desplazamiento de sonda fluorescente (p. ej. ANS/NBD-estearato) sobre `FABP5` recombinante humana y ensayo de supervivencia de células `T_RM` aisladas.

---

## 6. Reproducibilidad (Mapa de Notebooks y Scripts)
* **Bioinformática:** `src/fase1_bioinformatica.py`, `src/fase1_5_cicatriz_molecular.py`, `src/fase1_6_validacion_asma_sc.py`, `src/fase1_7_validacion_epitelio_asma.py` (notebooks `01`, `02`, `03`, `07`, `08`).
* **Quimioinformática y Docking:** `src/fase2_cribado_virtual.py`, `src/fase2_5_docking_3d.py`, `src/fase3_vina_docking.py`, `src/fase4_cribado_fda_escalado.py`, `src/fase5_interacciones_3d_FABP5.py` (notebooks `04`, `05`, `06`, `09`, `10`).
* **Tests:** `python -m unittest discover -s tests -t . -v` (`6/6 OK`).
