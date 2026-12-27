# Resumen Ejecutivo para Investigadores y Clínicos
**De la Persistencia de `T_RM` tras Dupilumab al Eje Compartido Piel ↔ Pulmón y Nuevos Candidatos Anti-`FABP5` sin `ABL1`**

> **Repositorio reproducible:** [`2kAngel/Molecule_Lab_Asma_Dermatitis`](https://github.com/2kAngel/Molecule_Lab_Asma_Dermatitis)  
> **Naturaleza de la evidencia:** Análisis computacional multi-ómico sobre 3 cohortes humanas públicas (`GSE157194`, `GSE193816`, `GSE181710`), OpenTargets, ChEMBL y cribado 3D con AutoDock Vina 1.2.7. Todo el código y los CSV están disponibles para auditoría y validación experimental.

---

## 1. Consenso actual vs. Aportación integradora de este proyecto

| Pregunta clínica / biológica | Lo que ya sabe la comunidad científica | Lo que aporta e integra este proyecto (Fases 1–21) |
| :--- | :--- | :--- |
| **¿Por qué recaen dermatitis y asma al suspender Dupilumab?** | El bloqueo de `IL-4Rα` apaga la inflamación Th2 aguda, pero persisten células de memoria residente (`T_RM`). | **`FABP5` como soporte metabólico común no resuelto:** en biopsias de piel (`GSE157194`), `FABP5` persiste elevado tras 3 meses de Dupilumab (`+1,71 log2FC`, `FDR = 1,3e-4`), está ~4× más alto en `T_RM` pulmonares (`TRMDP 0,611` vs `TCM 0,137`, `GSE193816`) y sube en asma grave en reposo (`32,2 % → 38,0 %`, `FDR = 1,64e-37`, `GSE181710`). |
| **¿Por qué coexisten piel y pulmón (Marcha Atópica)?** | Se conocen genes de barrera compartidos en GWAS (`FLG`, `IL13`, `IL4R`, `IL33`). | **Circuito basal + eje `OX40`/`IL7R`/`BACH2` en dos turnos:** en reposo grave (`GSE181710`) caen **`BACH2`** (`4,9 % → 3,6 %`) y los frenos **`CTLA4`** (`36,4 % → 26,6 %`) / `FOXP3` / `PDCD1`. En el brote activo (piel y pulmón `Ag`), se dispara **`TNFRSF4` (`OX40`)** (`8,3 % → 35,1 %` en pulmón; `+0,544` residual tras Dupilumab en piel) + **`LTB`** (`+1,055` residual) + **`IL7R`**, desplazando a los linfocitos `CD8+ ADRB2+` (`6,6 % → 2,0 %`). |
| **¿Dónde nace la señal epitelial compartida?** | El epitelio participa en la respuesta T2 mediante alarminas (`TSLP`, `IL33`). | **Origen en células madre basales:** el núcleo común Piel ↔ Pulmón (`SERPINB3/B4`, `KRT6A/17`, `ALOX15`, pérdida de `SLPI`/`MSMB`) nace en **`Basal / Cycling basal`** bajo **`HIF1A`**, **`STAT3`**, **`NFKB1/RELB`** y **`PPARD`**. |
| **¿Qué hay hoy en la farmacia (ChEMBL) para esta raíz?** | `Dupilumab` (`IL4R`) aprobado; anti-`OX40`/`OX40L` (**`Rocatinlimab`**, **`Amlitelimab`**) en Fase 3. | **Hueco terapéutico en nodos metabólicos:** `FABP5`, `IL7R` y `ALOX15` tienen **`0` fármacos aprobados directos** en ChEMBL, y los fármacos aprobados de `PPARD` (`Elafibranor`, `Seladelpar`) son **agonistas** (opuestos al bloqueo de `FABP5`). |
| **¿Cómo inhibir `FABP5`/`PPARD`/`ALOX15` sin toxicidad tipo `Imatinib`?** | `Imatinib` tiene afinidad conocida por varias cavidades hidrofóbicas, pero su toxicidad sistémica (`ABL1`) impide su uso crónico benigno. | **Solución geométrica anti-`ABL1`:** los 26 análogos lineales de `Imatinib` siguen anclados a `ABL1` (`-10,2` a `-11,5 kcal/mol`). Al pasar a **2.000 núcleos 3D no lineales** (`adamantano`, `espiro-anillos`), **`NL_1675`** y **`NL_0669`** mantienen `-9,47` y `-9,39 kcal/mol` en las 3 dianas lipídicas (`exh=16`, 5 semillas) bajando `ABL1` a `-7,84` y `-7,91 kcal/mol`. |

---

## 2. Candidatos listos para validación experimental (*Wet Lab*)

### Vía A — Reposicionamiento inmediato (fármacos ya en catálogo / clínica)
* **Triple cerradura lipídica (`FABP5` + `PPARD` + `ALOX15`):** `Tadalafil` (media `-9,06 kcal/mol`), `Mizolastina` (`-8,93`), `Triamcinolona` (`-8,40`) y `Mometasona` (`FABP5 -8,90 kcal/mol`, ya presente en inhaladores y cremas tópicas).
* **Complemento inmunológico sobre la memoria persistente:** el eje **`OX40` (`TNFRSF4`) / `OX40L` (`TNFSF4`)** que sobrevive a Dupilumab coincide directamente con los anticuerpos en Fase 3 **`Rocatinlimab`** y **`Amlitelimab`**.

### Vía B — Espacio químico nuevo (*de novo*, sin gemelos cercanos en ChEMBL/PubChem)
La búsqueda de similitud 2D (Fase 21) confirmó que **`NL_1675`** no tiene análogos cercanos en ChEMBL/PubChem (`>= 55%` / `>= 70%`) y **`NL_0669`** solo tiene análogos lejanos (`Tanimoto 0,56–0,60`) que pierden potencia, lo que sitúa a ambos en espacio químico inédito:

| Candidato | SMILES | `QED` / ADMET | `FABP5` (`5UR9`) | `PPARD` (`3TKM`) | `ALOX15` (`4NRE`) | `ABL1` (`2HYY`) | Brecha vs `ABL1` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`NL_1675`** | `O=C(C1C2CC3CC(C2)CC1(Cc1ccc(C(F)(F)F)cc1)C3)N1CCOCC1` | `0,736` · `0` Lipinski · `0` PAINS/Brenk | `-9,278 ± 0,015` | `-9,535 ± 0,008` | `-9,592 ± 0,024` | **`-7,835 ± 0,014`** | **`-1,633`** |
| **`NL_0669`** | `O=C(c1cn(C23CC4CC(CC(C4)C2)C3)c2ccccc12)N1CCOCC1` | `0,806` · `0` Lipinski · `0` PAINS/Brenk | `-9,622 ± 0,014` | `-9,593 ± 0,021` | `-8,965 ± 0,017` | **`-7,914 ± 0,014`** | **`-1,479`** |

*(Actualización `Gnina` IA 3D en Colab T4, `exhaustiveness=4`: **`NL_1675`** logra `CNNaffinity 6,831` en `FABP5` y `6,777` en `PPARD` frente a `6,007` en `ABL1` y `4,841` en `AF_CSF1R`; y su derivada ácida **`NL1675_BetaAla`** alcanza el mayor `CNNscore` en `FABP5` (`0,778`, `CNNaffinity 6,733`) y cae en `AF_CSF1R` (`4,909`, `CNNscore 0,421`), invirtiendo claramente el perfil del control `Imatinib` (`ABL1 7,694`, `CNNscore 0,892`; `FABP5 CNNscore 0,377`).)*

*(Actualización `CellGemma` (`google/cellgemma-e4b`) sobre células reales de `GSE193816` y `GSE181710`: en linfocitos T asmáticos, **`KD_TNFRSF4` (`OX40`)** predice simultáneamente **`-IL7R`**, **`-TNFRSF4`** y **`-LTB`**; en células basales bronquiales, **`KD_FABP5`**, **`Mometasona`**, **`NL_0034`** y **`NL_0108`** convergen exactamente en **`-SERPINB4`**; y en `T_RM` de asma grave, **`Mometasona`** predice **`-IL7R`**.)*

---

## 3. Protocolo mínimo sugerido para laboratorio (3 pasos decisivos)
1. **Ensayo bioquímico en placa (sin células):** medir desplazamiento fluorescente / `TR-FRET` o `ITC` sobre **`FABP5`** y actividad enzimática sobre **`ALOX15`** para `Mometasona`, `Tadalafil`, `Mizolastina` y síntesis piloto de `NL_1675` / `NL_0669`, junto con un **panel de quinasas** (`ABL1`, `CSF1R`, `LCK`, `BTK`, `JAK1`) — ya que en conformación abierta `DFG-in` de AlphaFold DB (Fase 23) `NL_1675` mejora frente a `Imatinib` en `KIT`/`EGFR`/`SRC`/`JAK1` (`7/10`), pero aún conserva afinidad teórica en `CSF1R`/`LCK`/`BTK`.
2. **Modelo epitelial-inmune ex vivo (biopsia o co-cultivo `Basal` + `CD4+ T_RM`):** comprobar si el bloqueo de `FABP5`/`ALOX15` reduce la supervivencia de `T_RM` `IL7R+ OX40+` tras retirada de anti-`IL-4Rα`.
3. **Validación en sangre/biopsia humana:** medir simultáneamente `OX40 (TNFRSF4)`, `LTB`, `IL7R`, `BACH2` y `FABP5` en pacientes con dermatitis atópica + asma comórbida tratados con `dupilumab`.

---

## 4. Limitaciones explícitas
* Todos los valores energéticos proceden de *docking* rígido-flexible (*AutoDock Vina 1.2.7*) y no sustituyen valores experimentales de $IC_{50}$ o $K_d$.
* Las cohortes transcriptómicas (`GSE157194`, `GSE193816`, `GSE181710`) son conjuntos públicos independientes; la relación causal directa entre `FABP5`, `OX40` y la recaída clínica requiere confirmación funcional en laboratorio.
