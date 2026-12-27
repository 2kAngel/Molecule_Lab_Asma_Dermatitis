# Documento Funcional — Proyecto `AsmaHumana`

**¿Por qué el asma y la dermatitis vuelven cuando dejas el tratamiento, y qué hemos encontrado?**  
**Fecha:** 20 de diciembre de 2026  
**Público:** Pacientes, médicos clínicos y cualquier persona que quiera entender el proyecto sin tecnicismos.

---

## 1. El problema explicado fácil: cortar el timbre no echa a los okupas

Imagina tu piel y tus bronquios como un **edificio** en el que se han metido unos **okupas**: unas células de defensa con memoria que viven dentro del tejido llamadas **`T_RM`**.

1. **Qué hacen los tratamientos modernos (como Dupilumab):**
   * Funcionan como **desconectar el timbre de la puerta** (bloquean el receptor `IL-4Rα`).
   * En ~2 semanas deja de sonar la alarma: se apaga la inflamación rápida (`CCL17`), respiras mucho mejor y la piel se limpia.
2. **Por qué no curan de forma definitiva:**
   * Aunque desconectes el timbre, **los okupas (`T_RM`) siguen viviendo dentro del edificio**.
   * En cuanto dejas el tratamiento, vuelven a encender la inflamación.

---

## 2. La pista en datos reales de pacientes: encontramos su "nevera" (`FABP5`)

En lugar de adivinar, analizamos datos públicos reales de pacientes humanos:
* **Biopsias de piel** de personas tratadas 3 meses con dupilumab (`GSE157194`, 166 muestras).
* **Casi 40.000 células individuales de pulmón** de personas con asma frente a personas sin asma (`GSE193816`).
* **Más de 27.000 linfocitos T de lavado broncoalveolar** comparando asma leve frente a asma grave (`GSE181710`): **`FABP5`** está ~4× más activo en los okupas residentes del pulmón (`T_RM`) que en la sangre circulante, y **aumenta significativamente en asma grave** (`FDR = 3,08e-17`), mientras su proteína prima `FABP4` es prácticamente nula (`0,009`).

### ¿Qué vimos?
* Dupilumab apaga la alarma rápida (`CCL17`), pero deja **178 genes** encendidos en el tejido ("cicatriz molecular").
* Entre ellos destaca una proteína llamada **`FABP5`**, que también está muy activa en las células de memoria (`CD4 Th2`) y en las células que fabrican moco en el pulmón asmático (`Club` y `Goblet`).
* **La metáfora de la nevera:** En la piel y los bronquios no sobra azúcar; las células `T_RM` sobreviven años porque **`FABP5` actúa como su camión de reparto de grasa**, recogiendo ácidos grasos del entorno para darles energía.

---

## 3. Buscando una llave para cerrar esa "nevera" (Simulador 3D)

Si bloqueamos `FABP5`, podemos dejar sin gasolina a los okupas sin destruir el edificio. Probamos **tres estrategias** en nuestro simulador 3D (**AutoDock Vina**):

### A. Fármacos que ya existen en farmacia (*Drug Repurposing*)
Evaluamos más de **1.240 fármacos ya aprobados** y seguros en humanos:
* **`Mometasona` (`-8,9 kcal/mol`):** El propio corticoide de inhaladores como *Atectura* y cremas como *Elocom*. Rellena el **78,6 %** del túnel de `FABP5` como un tapón de corcho, por delante de otros corticoides como *Fluticasona* (`-8,4`) o *Budesonida* (`-8,1`).
* **`Paroxetina` (`-8,1 kcal/mol`):** Su forma 3D engancha justo en los dos "dientes" principales de la cerradura (`ARG129` y `TYR131`), imitando a la llave experimental de laboratorio (`(S)-SBFI-26`).
* **`Tofacitinib` (`-7,2` a `-7,45 kcal/mol`):** Un antiinflamatorio ya usado en dermatitis que podría hacer un "2×1" (frenar inflamación JAK y estorbar en `FABP5`).

### B. Diseñar una "llave maestra" híbrida (*de novo*)
Vimos que `Mometasona` tapona muy bien el túnel pero no engancha en los dientes polares (`ARG129`/`TYR131`), mientras que `Paroxetina` sí engancha pero ocupa menos túnel.

Así que generamos **500 moléculas híbridas** combinando las mejores piezas de cada una y las probamos todas en el simulador 3D:
* El **Top 5 completo** convergió en la misma receta: un núcleo plano (**Indol**), una cola con flúor/cloro y una cabeza ácida.
* Todas superaron a la llave experimental de laboratorio (`-8,35` a `-8,74 kcal/mol`) siendo moléculas mucho más pequeñas y ligeras que la Mometasona (`322–382` frente a `521` de masa).
* Destacan **`HYB_453`** (ocupa el **85,7 %** del túnel con muy buenas propiedades químicas) y **`HYB_252`** (engancha directamente en el diente **`ARG129`**).
* Al pasar todas las moléculas por una **segunda opinión con Inteligencia Artificial 3D (`Gnina`)**, cuatro de nuestros híbridos (`HYB_160`, `HYB_458`, `HYB_252`, `HYB_348`) sacaron hasta **4 veces más puntuación de encaje real** que la llave de laboratorio (`(S)-SBFI-26`), destacando **`HYB_160`** (`0,615`) y **`HYB_458`** (`0,513`), junto a fármacos ya aprobados como **`Flurbiprofeno`** (`0,702`) y **`Fluticasona`**.

### C. Prueba de selectividad (`FABP5` vs. `FABP4`), cribado FDA completo y movimiento en agua real (`OpenMM`)
* **Cribado completo (1.107 fármacos FDA sin filtros previos) + selectividad:** Al quitar filtros de tamaño, aparecieron otros candidatos ya aprobados que prefieren **`FABP5` sobre `FABP4`** (evitando efectos en tejido graso): los corticoides **`Fluocinonide`**, **`Triamcinolone Acetonide`** y **`Fluticasona`**, además del fármaco **`Imatinib`** (estudiado en asma grave, con una selectividad récord $\Delta = -4,0\text{ kcal/mol}$).
* **Simulación en movimiento con agua a 37 °C (`OpenMM`, 1 ns):** Al poner las moléculas en movimiento real en lugar de una foto fija, **`HYB_252`** (que engancha el diente `ARG129`) e **`Imatinib`** fueron los que se mantuvieron más estables dentro del túnel (`RMSD` medio `3,78 Å` y `4,24 Å`).

---

## 4. Qué significa esto en la práctica (y qué NO significa)

* **Para un paciente hoy:** Esto **no** es una receta ni un tratamiento listo para tomar. Es una investigación computacional que ayuda a entender por qué vuelven los síntomas y por qué ciertos fármacos locales (como el furoato de mometasona) pueden funcionar mejor que otros.
* **Para un médico o investigador:** Deja sobre la mesa una hipótesis sólida respaldada por datos humanos reales y 5 candidatos químicos concretos listos para probar en tubo de ensayo sobre `FABP5` recombinante.

---

## 5. Cómo explorar el proyecto de forma visual
* **Panel interactivo completo:** [asmahumana_panel_1_2.html](file:///C:/Users/legna/.gemini/antigravity/brain/fc1222b1-5379-40d3-a234-506002171536/asmahumana_panel_1_2.html)
* **Visor 3D en JupyterLab:** [11_visor_3D_FABP5_py3Dmol.ipynb](file:///e:/Users/legna/OPENCODE/Asma/AsmaHumana/notebooks/11_visor_3D_FABP5_py3Dmol.ipynb)
* **Resumen de contexto clínico:** [CONTEXTO.md](CONTEXTO.md)


---

## 6. Rama B — Buscando la Causa Raíz (¿por qué falla frente a una persona sana?)

Además de buscar fármacos para frenar `FABP5` (Rama A), abrimos una segunda línea (**Fase 9**) para entender **por qué el cuerpo interpreta mal los alérgenos** respecto a una persona sana y **qué conecta la piel con el pulmón**:

1. **En la piel (`GSE157194`), la puerta física sigue abierta incluso con Dupilumab:**
   * Proteínas que sellan la piel como **`CLDN1`** (el "cemento" entre células), **`FLG2`** y **`SPINK5`** están hundidas frente a piel sana y **no terminan de recuperarse tras 3 meses de Dupilumab**. Mientras la puerta siga entreabierta, siguen entrando alérgenos y saltando las alarmas (`S100A8/S100A9`).
2. **En el pulmón (`GSE193816`), el freno llega tarde:**
   * Comparando personas alérgicas **sin asma (`AC`)** frente a **con asma (`AA`)**, los asmáticos tienen **menos freno basal en reposo** (`PDCD1` casi a la mitad y `TGFB1` más bajo antes de que llegue el alérgeno). Cuando entra el alérgeno, intentan echar el freno (`FOXP3`, `CTLA4`), pero ya es tarde.
3. **El puente exacto Piel ↔ Pulmón (Marcha Atópica):**
   * Al cruzar todo el genoma de piel y bronquio, ambos órganos comparten un núcleo exacto de estrés epitelial y lípidos: suben **`SERPINB4`**, **`SERPINB3`**, **`KRT6A/KRT17`**, **`ALOX15`**, **`CH25H`**, **`TNC`/`MMP1`**, y se pierde en ambos una proteína protectora de mucosas llamada **`MSMB`**.
* **Fase 10 — ¿Dónde nace todo y quién manda desde arriba? (`results/fase10_celula_origen_puente.csv` y `fase10_reguladores_maestros.csv`):**
  * **Célula origen en pulmón:** El puente Piel ↔ Pulmón (`SERPINB3/B4`, `KRT6A/17`, `CH25H`, `FABP5`, falta de `MSMB`) **nace en las células madre basales del bronquio** (`Basal`, `Cycling basal`, `Suprabasal`), no solo en las células de moco superficiales.
  * **Interruptores maestros compartidos en ambos órganos:** **`HIF1A`** (sensor de estrés/hipoxia), **`STAT3`**, **`NFKB1`/`RELB`**, **`JUN`** y **`PPARD`** (que enciende directamente `FABP5`) están encendidos a la vez en piel y bronquio, y **no se apagan del todo con Dupilumab**.
* **Fases 11 y 11B — ¿Por qué sale en zonas concretas si el ADN es el mismo en todo el cuerpo? (`results/fase11_factores_locales_AL_vs_AN.csv`, `fase11b_factores_locales_pulmon.csv`):**
  * Comparando placas con brote (`AL`) frente a piel sana del **mismo paciente** (`AN`), vimos que la zona del brote tiene encendidas señales locales que no están en la piel sana de al lado: **defensa contra hongos/bacterias** (`CLEC7A`, `PI3`, `DEFB4A`, `LCN2`), **queratinas de roce/fricción** (`KRT6C`, `KRT16`, que siguen altas tras Dupilumab), **"código postal" de retención** (`CXCL9`, `CCR4`, `SELPLG`) y **pérdida del receptor $\beta_2$-adrenérgico (`ADRB2`)**.
  * Al comprobarlo en el **pulmón asmático**, se repiten exactamente la **caída de `ADRB2`** en linfocitos T (`6,6 % → 2,0 %`), la subida de **`CCR4`/`SELPLG`**, **`OSMR`**, **`LCN2`/`TLR2`** y las queratinas de estrés (`KRT6A/16/17`).
* **Fases 12 y 13 — El freno `ADRB2` y la "triple cerradura" lipídica (`results/fase12_*.csv`, `fase13_multidiana_PPARD_ALOX15_FABP5.csv`):**
  * Las células T del pulmón que conservan **`ADRB2`** tienen **`IL13 = 0`**, 5× menos **`CCR4`** y la mitad de **`IL4R`** y **`HIF1A`**. Perder `ADRB2` suelta el brote.
  * Al probar 61 fármacos sobre **3 cerraduras lipídicas a la vez** (**`PPARD`** que enciende `FABP5`, **`ALOX15`** del puente Piel ↔ Pulmón, y **`FABP5`**), destacaron **`Imatinib`** (`-9,82 kcal/mol` de media, aunque es un fármaco oncológico con toxicidad sistémica), **`Tadalafil`** (`-9,06`), el antihistamínico **`Mizolastina`** (`-8,93`) y **`Triamcinolona`** (`-8,40`).
* **Fases 14 y 14B — Rediseño de 2.000 llaves "con codo" para escapar de `ABL1` (`results/fase14b_2000_fabp5.csv`, `fase14b_top80_vs_ABL1.csv`):**
  * Como el `Imatinib` clásico es como una regla plana y larga que entra perfecto en la ranura estrecha de `ABL1` (la diana del cáncer que da efectos adversos, `-10,2` a `-11,5 kcal/mol`), probamos **2.000 llaves no lineales** con un "dado" o bisagra 3D en el centro (adamantano, espiro-anillos).
  * **Resultado:** moléculas como **`NL_1675`** (`QED = 0,736`, puesto #70/2.000 en `FABP5` y **#1 en selectividad**) y **`NL_0669`** (`QED = 0,806`, puesto #21/2.000) mantienen fuerza en las 3 cerraduras lipídicas (`-9,46` y `-9,38 kcal/mol` de media) mientras bajan de `-8,0 kcal/mol` en `ABL1` (`-7,835` y `-7,947 kcal/mol`). Siguen siendo prototipos por ordenador para controlar el circuito, no una cura de raíz.
* **Fase 15 — ¿Qué viene en el ADN para Asma + Dermatitis a la vez? (`results/fase15_adn_nuestros_genes.csv`, `fase15_adn_top_compartidos_asma_derma.csv`):**
  * Al cruzar los datos genéticos humanos reales de asma y dermatitis en **OpenTargets**, vimos que la raíz genética compartida de fábrica está encabezada por **`FLG`** (filagrina, ladrillo de la barrera, #1 compartido `0,9319`) y el eje inmune **`IL13`**, **`IL4R`**, **`IL33`**, **`IL7R`**, **`IL6R`**, **`BACH2`** e **`IL2RA`**.
  * En cambio, **`FABP5`**, **`HIF1A`**, **`SERPINB3/B4`** y **`ADRB2`** marcan `0,0000` en ADN: son la respuesta o el freno que se rompe después en el tejido, no el defecto de nacimiento.
* **Fases 16 y 17 — El mapa completo de la raíz compartida (`results/fase16_*.csv`, `fase17_*.csv`):**
  * **Puente `BACH2` / `IL7R`:** en piel brotada se apaga **`BACH2`** (`-0,467`, el interruptor que fabrica frenos `Treg`) y se dispara **`IL7R`** (`+1,218`). En pulmón asmático, las células con **`IL7R`** alto pierden 3× **`FOXP3`** y ganan el doble de **`IL4R`**: es la antena exacta que separa a los "okupas" de los "frenos".
  * **El secreto de `ADRB2` y `OX40` (`TNFRSF4`):** al mirar todo el genoma de las células sin `ADRB2`, descubrimos que **`TNFRSF4` (`OX40`)** está **~9 veces más alto** (`1,095` vs. `0,118`) junto a **`LTB`** e **`IL7R`**. La pérdida de `ADRB2` significa que un ejército `CD4+` de memoria (`IL7R+ OX40+`) desplaza a los defensores normales `CD8+`.
  * **Barrera basal:** en piel falla el ladrillo físico (`FLG`/`FLG2`/`CLDN1`), mientras que en las células madre basales del bronquio cae **`SLPI`** y se dispara un "parche de cicatriz" (`SERPINB4`, `ALOX15`, `KRT6A`, `HIF1A`, `STAT3`).
* **Fase 18 — La foto completa en los 3 sitios a la vez (`results/fase18_ox40_il7r_3_sitios.png`):**
  * En **piel** (incluso con Dupilumab) y en **pulmón cuando entra el alérgeno**, el equipo de okupas enciende el mismo circuito **`OX40` (`TNFRSF4`) + `LTB` + `IL7R` + `CCR7`** (`OX40` sube de `8,3 %` a `35,1 %` en pulmón y sigue encendido `+0,544` en piel tras Dupilumab).
  * En **asma grave en reposo (`GSE181710`)**, cuando aún no ha sonado la alarma aguda, lo que ya está roto de base es **`BACH2`** y **`CTLA4`/`FOXP3`** (frenos bajos) con **`FABP5`** encendido (`32,2 % → 38,0 %`) manteniendo viva la memoria en la nevera.
* **Fases 19 y 20 — Fármacos reales en ensayos clínicos sobre la raíz y prueba de fuego a `NL_1675`/`NL_0669` (`results/fase19_*.csv`, `fase20_*.csv`):**
  * **Fármacos ya en clínica (ChEMBL):** mientras `FABP5`, `IL7R` y `ALOX15` aún no tienen ningún fármaco aprobado directo, el eje **`OX40` / `OX40L`** ya cuenta con anticuerpos en **Fase 3** (**`Rocatinlimab`** y **`Amlitelimab`**) pensados precisamente para desalojar la memoria inmune que sobrevive a Dupilumab.
  * **Prueba de fuego a nuestras moléculas (`NL_1675` y `NL_0669`):** ambas pasan con **`0` alertas tóxicas (PAINS/Brenk)**, **`0` violaciones de Lipinski** y mantienen exactamente su ventaja frente a `ABL1` al repetir 5 veces el docking de alta precisión (`NL_1675`: `-9,47` lipídico vs `-7,84` en `ABL1`; `NL_0669`: `-9,39` vs `-7,91`). Además, al buscar "gemelos" en **ChEMBL y PubChem** (Fase 21), comprobamos que son **diseños químicos nuevos** sin copia comercial cercana (resumen para laboratorio en [PITCH_INVESTIGADORES.md](PITCH_INVESTIGADORES.md)).
* **Fases 23 a 25B — Control de seguridad en el kinoma humano (AlphaFold DB), `Gnina` y `CellGemma` (`results/fase23_*.csv`, `fase24_*.csv`, `fase25a_*.csv`, `fase25b_*.csv`):**
  * **Filtro de AlphaFold Kinome (Fase 23–24):** al probar `NL_1675` frente a 10 quinasas humanas en conformación abierta (`DFG-in`), vimos que su morfolina neutra aún tocaba `CSF1R`/`LCK`/`BTK`; al cambiarla por cabezas ácidas, **`NL_0034`**, **`NL_0108`** y **`NL1675_BetaAla`** mejoraron la selectividad frente al kinoma.
  * **Red neuronal 3D `Gnina` (Fase 25A):** invirtió por completo el perfil frente al control `Imatinib`: **`NL1675_BetaAla`** obtuvo el mayor `CNNscore` en `FABP5` (`0,778`) y el menor en `AF_CSF1R` (`0,421`), mientras **`NL_1675`** lideró la afinidad en `FABP5` (`6,831`) y `PPARD` (`6,777`) cayendo en `ABL1` (`6,007`) y `AF_CSF1R` (`4,841`).
  * **Simulación celular `CellGemma` (`google/cellgemma-e4b`, Fase 25B):** sobre células reales de asma humana, apagar **`OX40` (`TNFRSF4`)** redujo a la vez **`IL7R` y `LTB`** en linfocitos T; y en células basales bronquiales, apagar **`FABP5`**, **`Mometasona`**, **`NL_0034`** y **`NL_0108`** convergieron exactamente en bajar **`SERPINB4`** (`-SERPINB4`), el gen #1 del puente Piel ↔ Pulmón.

---

## 7. Metáfora Unificada: La Fiesta de los Okupas
1. **El edificio:** tu piel y tus bronquios.
2. **La puerta que no cierra bien de fábrica (`FLG` / barrera):** deja colarse polvo, ácaros y polen todo el día.
3. **Los okupas (`T_RM`):** células inmunes de memoria que se quedan a vivir dentro del edificio.
4. **La fiesta / el ruido (`IL-4`, `IL-13`, `CCL17`):** el picor en la piel y el ahogo al respirar.
5. **Dupilumab (`IL-4Rα`):** **apaga la música / desenchufa los altavoces** de la fiesta. Deja de sonar el ruido y tú te encuentras genial, pero **los okupas siguen sentados dentro del piso**; en cuanto dejas el tratamiento, vuelven a darle al *play*.
6. **Su nevera / despensa (`FABP5`):** lo que les da comida (grasa) para aguantar viviendo dentro años sin salir.
7. **Su grupo de aviso (`OX40` + `IL7R`):** cuando entra polen por la puerta, llaman a más colegas para montar la fiesta a la vez en piel y pulmón.
8. **El problema de `Imatinib`:** cierra su despensa a cañonazos, destrozando también la instalación eléctrica del edificio (`ABL1` y quinasas sanas).
9. **Nuestras moléculas (`NL_0034`, `NL1675_BetaAla`, `NL_1675`):** poner un **candado a medida solo en su nevera/despensa** para dejarlos sin comida sin tocar la luz ni las tuberías del edificio.
