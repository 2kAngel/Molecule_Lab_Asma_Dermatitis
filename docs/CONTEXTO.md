# Contexto del Proyecto — Asma Humana, Dermatitis Atópica e Inmunología T2

> **Origen:** Resumen generado a partir de la conversación inicial en `AsmaGatuna` (20/12/2026) para trasladar el trabajo y el proyecto de investigación a la carpeta `AsmaHumana`.

---

## 1. Contexto clínico del usuario (puntos clave comentados)
* **Diagnóstico:** Asma diagnosticada desde **2018**, con sensibilización alérgica conocida a ***Alternaria*** y **ciprés**, además de **dermatitis atópica** (con brotes fuertes tratados con crema **Elocom** — furoato de mometasona 0,1 %).
* **Pruebas realizadas hasta ahora:** Seguimiento en unidad hospitalaria donde le realizan espirometrías completas: basal en rango **asma moderada-grave**, mejorando a **moderada-leve** con broncodilatador/inhalador (respuesta objetiva en gráfica, aunque baja percepción subjetiva de obstrucción durante el día). **No se le ha realizado TAC torácico** ni estudio de imagen pulmonar.
* **Patrón de síntomas muy específico:**
  * **Silbidos nocturnos al tumbarse:** estando bien, al acostarse de noche empieza a silbar en ~30 segundos (compatible con caída posicional de volumen pulmonar + tono vagal nocturno + posible desplazamiento de secreciones/goteo posnasal o reflujo).
  * **Esfuerzo matutino recién despertado:** caminar ~25 min + escaleras a los 30 minutos de despertar provoca ahogo asmático; ese mismo esfuerzo más tarde o de noche (sin haber dormido) lo tolera casi sin síntomas (*morning dipping* / variación circadiana).
  * **Moco matutino en garganta/esófago:** los días de ir a trabajar nota una sensación de moco en zona esofágica/faríngea que, si consigue expulsar/aclarar antes de salir, reduce prácticamente del todo la sensación de asma diurna.
  * **Reflujo puntual:** empeoramiento asmático tras comidas muy copiosas (buffets/bodas) que mejora con antirreflujo. Derivado anteriormente a Endocrino (que no correspondía para reflujo; correspondería a Digestivo / Otorrino).
  * **Episodio agudo en julio:** crisis fuerte y prolongada estando de viaje sin inhalador de rescate y sin poder respirar tumbado.

### Medicación comentada y observada
* **Medicación diaria reciente (suspendida por el usuario por mala tolerancia):** **Trimbow 87/5/9 µg** (Chiesi, envase a presión: *beclometasona / formoterol dihidrato / glicopirronio*). Con ella notaba más silbidos diurnos y brotes; al dejarla notó mejoría sintomática subjetiva (pendiente de comentar con su médica).
* **Medicación diaria anterior:** **Atectura Breezhaler 125 µg / 127,5 µg** (polvo para inhalación: *indacaterol / furoato de mometasona*). Le iba algo mejor que Trimbow (nota: el blíster mostrado tenía caducidad `10 2026`).
* **Dermatitis:** **Elocom** (furoato de mometasona tópico, corticoide de potencia alta) en brotes fuertes.

---

## 2. Resumen técnico-molecular discutido (Dupilumab y vía T2)
* **Dupilumab (Dupixent):** anticuerpo monoclonal humano recombinante **IgG4** (~147 kDa, producido en células CHO).
* **Mecanismo de acción:** se une a la subunidad **`IL-4Rα`**, bloqueando simultáneamente la señalización de **IL-4** (receptor Tipo I: `IL-4Rα/γc`) e **IL-13** (receptor Tipo II: `IL-4Rα/IL-13Rα1`), inhibiendo la cascada **JAK-STAT (`STAT6`)**.
* **Por qué mitiga (~2 semanas) pero no cura:** bloquea el receptor mientras circula en sangre, pero no elimina ni reprograma las células de memoria patogénicas (**linfocitos `T_RM`** residentes en tejido y **células plasmáticas IgE+** de larga vida).
* **Efectos adversos relevantes:** reacción local en el pinchazo, **conjuntivitis/ojo seco** (especialmente en dermatitis atópica por efecto sobre células caliciformes conjuntivales), herpes labial leve, artralgias ocasionales y **eosinofilia transitoria en sangre** (por bloqueo de la migración tisular de eosinófilos).
* **Barrera económica y regulatoria:** coste elevado (~1.000–1.300 €/mes; financiado en sanidad pública mediante Farmacia Hospitalaria bajo criterios estrictos de asma grave no controlada o dermatitis atópica grave tras fallo de sistémicos clásicos). La patente impide copias comerciales/biosimilares hasta su vencimiento.

---

## 3. Posibles líneas para el Proyecto (IA + Medicina / Bioinformática)
El objetivo del usuario es dedicar sesiones nocturnas a desarrollar un proyecto con IA (que eventualmente pueda servir de base para un médico/dermatólogo/alergólogo interesado en un doctorado o investigación clínica/computacional):

1. **Análisis molecular/ómico en datos públicos (sin chocar con patentes):**
   * Explorar datasets públicos (p. ej. NCBI GEO / *single-cell RNA-seq*) de biopsias de piel (dermatitis atópica) y epitelio bronquial (asma) antes y después de dupilumab para identificar **firmas génicas y poblaciones de memoria (`T_RM`, vías de supervivencia) que permanecen activas** y explican la recaída al suspender el fármaco.
2. **Cribado computacional / *Drug Repurposing*:**
   * Investigar dianas intracelulares de la vía T2 (como **`STAT6`**, **`GATA3`** o supervivencia de `T_RM`) y fármacos ya aprobados / moléculas pequeñas sin patente como hipótesis computacionales.
3. **IA clínica y medicina de precisión (muy aplicable a tesis hospitalaria):**
   * Modelos de **espaciado de dosis (*dose tapering*)** de biológicos para reducir costes manteniendo remisión.
   * Modelos predictivos de **respuesta a biológicos** según perfil clínico/biomarcadores (eosinófilos, FeNO, IgE, comorbilidades).
   * Algoritmos de **fenotipado de "asma difícil" vs imitadores** (intolerancia a dispositivos inhaladores, goteo posnasal, reflujo nocturno, obstrucción laríngea).
4. **Dossier clínico personal:**
   * Preparar un resumen estructurado para la próxima consulta (crisis de julio, intolerancia a Trimbow frente a Atectura, petición de valoración de **TAC torácico de alta resolución**, estudio de vía aérea superior y criterios de escalón terapéutico).

---

## 4. Próximo paso
Continuar la conversación desde la carpeta `AsmaHumana` eligiendo la primera línea de trabajo a explorar y estructurar en código/documentación.

---

## 5. Estado del proyecto implementado (sesión 20/12/2026)
* **Entorno local:** `AsmaHumana/.venv` (Python `3.13.15`, GPU GTX 1650) con `jupyterlab`, `GEOparse`, `pandas`, `scipy`, `statsmodels`, `matplotlib`, `seaborn`, `rdkit`, `meeko`, `gemmi` y binario oficial `bin/vina.exe` (AutoDock Vina 1.2.7).
* **Fase 1 (Bioinformática en `GSE157194`, 166 muestras / 17.221 genes):**
  * `src/fase1_bioinformatica.py` y `src/fase1_5_cicatriz_molecular.py` + notebooks `01`, `02`, `03`.
  * Hallazgo principal: dupilumab apaga `CCL17` (`log2FC = -1.47`), pero deja **178 genes** de cicatriz residual activa; destaca **`FABP5`** (`log2FC residual = +1.71`, `FDR = 0.00013`, supervivencia de `T_RM`), junto a **`S100A8/S100A9`** e **`IGHG1/IGKC`**.
* **Fase 2 y 3 (Quimioinformática ADMET + Docking 3D):**
  * `src/fase2_cribado_virtual.py`, `src/fase2_5_docking_3d.py`, `src/fase3_vina_docking.py` + notebooks `04`, `05`, `06`.
  * Estructuras PDB descargadas en `data/pdb/`: `5UR9` (`FABP5`), `4Y5W` (`STAT6`), `3EYG` (`JAK1`), `4LKP` (`FABP5` apo).
  * Docking flexible con `AutoDock Vina 1.2.7`: **`FABP5 (5UR9)`** muestra alta *druggability* (`Mometasona -8.444`, `(S)-SBFI-26 -8.287`, `Indometacina -7.910`, `Ruxolitinib -7.758 kcal/mol`), frente a **`STAT6 (4Y5W)`** (máximo `-5.087 kcal/mol`).
* **Tests:** `tests/test_fase1.py` y `tests/test_fase2.py` (6/6 OK).
* **Pendiente para mañana:**
  1. Validar `FABP5` y `S100A8/S100A9` en datos *single-cell* de asma (`GSE193816` / `GSE181710`).
  2. Escalar el cribado de `FABP5 (5UR9)` a una librería FDA completa (~2.500 fármacos) + re-puntuación con IA 3D (`Gnina`).


---

## 6. Actualización de sesión (20–21/12/2026) — Estado al cierre
* **Visor 3D y Panel Interactivo:**
  * Instalado `py3Dmol` en `.venv` y creado [11_visor_3D_FABP5_py3Dmol.ipynb](notebooks/11_visor_3D_FABP5_py3Dmol.ipynb).
  * Creado dashboard interactivo y visores 3D en `artifacts` (`asmahumana_panel_1_2.html`, `fabp5_visor_3d.html`, `fabp5_hibridos_inline.html`).
* **Cribado dirigido de corticoides FDA (`FABP5 5UR9`, sin filtro `QED >= 0,55`):**
  * `MOMETASONE FUROATE`: **`-8,898 kcal/mol`** (#1 global), `DEXAMETHASONE`: `-8,534`, `FLUTICASONE PROPIONATE`: `-8,431`, `PREDNISONE`: `-8,309`, `BUDESONIDE`: `-8,095`, `PREDNISOLONE`: `-8,087` (`results/fase4_corticoides_FABP5_5UR9.csv`).
* **Fase 6 — Hibridación molecular *de novo* (`500` híbridos en `FABP5 5UR9`):**
  * Script [src/fase6_hibridacion_fabp5.py](src/fase6_hibridacion_fabp5.py): 500 híbridos únicos generados con RDKit (`Chem.molzip`) y evaluados con AutoDock Vina 1.2.7 (`500/500 OK`).
  * Top 5 refinado (`exhaustiveness=8`, `results/fase6_hibridos_top5_FABP5.csv`): `HYB_458` (`-8,735`), `HYB_160` (`-8,570`), `HYB_453` (`-8,484`, `QED=0,727`, `85,7%` bolsillo), `HYB_252` (`-8,368`, contacto polar `ARG129` + `ASP79`), `HYB_348` (`-8,349`).
* **Documentación y GitHub:**
  * Creados [docs/DOCUMENTACION_TECNICA.md](docs/DOCUMENTACION_TECNICA.md) y [docs/DOCUMENTO_FUNCIONAL.md](docs/DOCUMENTO_FUNCIONAL.md), organizada la carpeta `docs/`, generados `docs/media/fabp5_3d_demo.gif` y `docs/media/fabp5_3d_showcase.png` en el `README.md`.
  * Subido a GitHub: `https://github.com/2kAngel/Molecule_Lab_Asma_Dermatitis` (rama `main`).
* **Pendiente para la próxima sesión:**
  1. Ver/completar la ejecución de `notebooks/12_colab_gnina_rescore_FABP5.ipynb` (commit `ba72043`, ya con CUDA 12 + `libnvtoolsext1` + `nvidia-cusolver-cu12` y fallback `--no_gpu` para `gnina v1.3`) en Colab T4.
  2. Opcional: cruzar selectividad `FABP5` vs `FABP4`, replicar en `GSE181710` o preparar el dossier clínico personal (Línea 4).


---

## 7. Actualización de sesión (21–22/12/2026) — Estado al cierre
* **Re-puntuación IA 3D (`Gnina v1.3` en Colab T4):**
  * Completadas las 65 poses (`results/fase6_gnina_rescore_FABP5.csv`). Confirma la familia híbrida `Indol + CONHTet` (`HYB_160 = 0,615`, `HYB_458 = 0,513`, `HYB_252 = 0,478` vs control `(S)-SBFI-26 = 0,154`) y destaca `Flurbiprofen` (`0,702`) y `Fluticasona` (`0,344`, `CNNaffinity = 7,273`).
* **Paso A — Selectividad cruzada `FABP5 (5UR9)` vs `FABP4 (2NNQ)` (`src/fase7_selectividad_fabp4.py`):**
  * `results/fase7_selectividad_FABP5_vs_FABP4.csv`: `FLUTICASONE PROPIONATE` (`Δ = -0,878 kcal/mol`) y `MOMETASONE FUROATE` (`Δ = -0,386 kcal/mol`) son los únicos selectivos por `FABP5`; los híbridos *de novo* actúan como inhibidores duales (`FABP4 > FABP5`).
* **Paso C — Dinámica Molecular `OpenMM` 1 ns a 310 K (`notebooks/13_colab_openmm_md_FABP5.ipynb`):**
  * En 1 ns sin equilibrado restringido previo sobre `FABP5 + HYB_160`, tanto el ligando (`RMSD medio 7,17 Å`, final `10,80 Å`) como el esqueleto proteico derivaron (`~8–12,5 Å`), por lo que no se confirma estabilidad dinámica sin equilibrado restringido.
* **Paso B — Cribado FDA completo sin filtro `QED` (`src/fase4b_cribado_fda_completo.py`):**
  * Pausado limpiamente para continuar mañana con **reanudación automática** (las poses ya calculadas en `data/docking_fda_all/*_out.pdbqt` se reutilizan sin repetirse).
* **Paso B completado (22/12/2026) — Cribado FDA completo sin filtro `QED` (`results/fase4b_vina_fda_completo.csv`, `1.107 / 1.110` OK):**
  * Destacan por afinidad y relevancia clínica/química: `LOMITAPIDE` (`-10,460`), `TADALAFIL` (`-9,628`, `QED=0,693`), `FLUOCINONIDE` (`-9,424`, `QED=0,603`), `MIZOLASTINE` (`-9,365`, antihistamínico H1), `IMATINIB` (`-9,305`) y `TRIAMCINOLONE ACETONIDE` (`-9,086`, `QED=0,694`, corticoide respiratorio/dermatológico).
* **Sesión 24/12/2026 — Pasos 1 y 2 completados:**
  * **Paso 2 (`GSE181710`):** Validado en `27.358` CD4+ BAL (`MA` vs `SA`): `FABP5` en `TRMDP` (`0,611`) es ~4× superior a `TCM`/`Treg`, `FABP4` es nulo (`0,009`), y `FABP5` + `ITGAE` + `CPT1A` suben en asma grave (`FDR = 3,08e-17` en `T_RM`).
  * **Paso 1 (`OpenMM MD` equilibrado, `results/fase8_openmm_md_comparativa.csv`):** Con equilibrado `50 ps` (`100 K -> 310 K`, `2 fs`) + `1,0 ns` libre en T4: **`HYB_252`** fue el más estable (`3,78 Å` medio, `3,79 Å` final), seguido de **`IMATINIB`** (`4,24 Å` medio, `3,55 Å` final) y **`FLUTICASONE_PROPIONATE`** (`4,16 Å` medio, `5,32 Å` final).
* **Fase 9 completada (24/12/2026) — Causa Raíz y Puente Piel ↔ Pulmón (`src/fase9_causa_raiz_piel_pulmon.py`):**
  * Piel: `FLG2`, `CLDN1` y `SPINK5` siguen significativamente bajas tras Dupilumab.
  * Pulmón: en reposo (`Bln`), los asmáticos (`AA`) tienen menos freno basal (`PDCD1` y `TGFB1`) que los alérgicos sin asma (`AC`).
  * Puente compartido Piel ↔ Pulmón (`results/fase9_puente_piel_pulmon.csv`): `SERPINB4`, `SERPINB3`, `KRT6A`, `ALOX15`, `TNC`, `KRT17`, `HAS3`, `MMP1`, `CH25H` (suben en ambos) y `MSMB` (baja en ambos).
* **Fases 11 y 11B completadas (24/12/2026) — Factores locales (mismo ADN) en Piel y Pulmón:**
  * En `AL` vs `AN` (`GSE157194`): `CLEC7A` (hongos), `KRT6C/16` (roce), `CXCL9` (homing) y caída de `ADRB2` (`-0,526` residual tras Dupilumab).
  * En pulmón (`GSE193816`): se replican `CCR4`, `SELPLG`, `OSMR`, `LCN2`, `TLR2`, `KRT6A/16/17` y la caída de `ADRB2` en linfocitos T (`FDR = 3,96e-21`).
