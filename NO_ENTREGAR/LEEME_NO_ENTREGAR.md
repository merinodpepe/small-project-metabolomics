# ⚠️ DOCUMENTO INTERNO — NO ENTREGAR

# Guía interna del proyecto: diferencias por sexo en metabolitos urinarios

**⚠️ DOCUMENTO INTERNO — NO ENTREGAR.** Esta guía es para que el equipo entienda el proyecto de principio a fin antes de defenderlo. No es el informe para el profesor.

Equipo: Pepe Merino, Oscar Miguel, Yeray De Manuel, Ivan Rodriguez. Asignatura: *Introduction to Statistical Learning for Health* (Universitat de Barcelona, prof. Santiago Marco). Fecha de esta guía: 30 de noviembre de 2026.

**Cómo leer esta guía.** Si solo tenéis 5 minutos, leed las secciones 1 y 4. Si tenéis que preparar la defensa, leed la 2 (conceptos), la 3 (pipeline) y la 7 (preguntas). Las secciones 6 y 9 cuentan qué se ha cambiado y qué queda por decidir.

## 1. De qué va el proyecto en 1 minuto

**La pregunta.** Con solo los metabolitos que aparecen en una muestra de orina, ¿podemos saber si la muestra viene de un hombre o de una mujer? Y, si sí, ¿qué metabolitos marcan la diferencia?

Un **metabolito** es una molécula pequeña que produce el cuerpo al procesar comida, medicinas o sus propias células (azúcares, ácidos, grasas). La orina contiene cientos de ellos, en distintas cantidades.

**El estudio original.** Fan et al. (2018), *Scientific Reports* 8, 11883. Recogieron orina de voluntarios sanos de 45 a 65 años y la midieron con espectrometría de masas. Nosotros no medimos nada: reanalizamos la tabla suplementaria del artículo.

**Los datos.** 133 inyecciones (muestras medidas en el aparato) con 414 metabolitos cada una:

- 61 mujeres, 60 hombres y 12 muestras de control de calidad (QC, ver sección 2).
- De los 414, 143 están identificados por nombre y 271 son desconocidos (los llamamos "BB" más un número).

**La respuesta.** Sí. Un modelo llamado PLS-DA predice el sexo de personas que no ha visto nunca con un AUC de unos **0.87** (media de 30 repeticiones del análisis; ver sección 4). El AUC es una medida de acierto entre 0 y 1; lo explicamos en la sección 2.

**Qué metabolitos.**

- **Más altos en mujeres:** succínico, málico, fumárico y cítrico (intermediarios del ciclo TCA, la "central de energía" de la célula), además de 2-hidroxiglutárico, N-acetilaspartato y glicina.
- **Más altos en hombres:** α-cetoglutarato (también del ciclo TCA), 4-hidroxibutírico y ácidos grasos saturados (caprílico, cáprico, pelargónico, esteárico, heptadecanoico).

Matiz importante: no es que "el ciclo TCA sube en mujeres". Algunos intermediarios suben en mujeres y el α-cetoglutarato sube en hombres. Es una diferencia *dentro* del ciclo (sección 5).

## 2. Conceptos básicos, explicados para tontos

**Metabolómica.** Medir a la vez muchas moléculas pequeñas de una muestra biológica. Es como hacer una "foto química" de la orina. Aquí, cada columna del fichero de datos es una inyección y cada fila un metabolito.

**Muestra QC (control de calidad, o "pool").** Mezclamos un poco de todas las muestras y esa mezcla se mide 12 veces a lo largo del experimento. Como es siempre la misma mezcla, si los 12 resultados varían mucho es ruido del aparato, no diferencia entre personas. Se mide con el RSD (desviación típica dividida entre la media, en %). Es como pesar siempre la misma manzana en una báscula: si cada vez marca un peso distinto, la báscula es poco fiable.

**Normalización mTIC.** Unas orinas están más diluidas que otras (como un zumo más o menos aguado). Dividimos cada muestra entre la suma de sus metabolitos identificados y la multiplicamos por la media de esas sumas. Así comparamos "proporciones" y no cuánta agua bebió la persona.

**Transformación log10.** Muchos valores son enormes y otros pequeños. El logaritmo en base 10 comprime los valores grandes: 10, 100 y 1000 pasan a ser 1, 2 y 3, con los mismos pasos. Sirve para que los datos se parezcan más a una campana (distribución normal), que es lo que suponen muchos métodos. Aquí ayuda, pero no del todo.

**Normalidad y test de Shapiro-Wilk.** Una distribución normal tiene forma de campana simétrica. El test de Shapiro-Wilk dice si unos datos parecen una campana. Si p es menor que 0.05, se rechaza que sean normales. Solo el 10 % de los metabolitos son "normales" sin transformar, y el 22 % tras log10. Por eso usamos métodos no paramétricos en lo univariante.

**Test de Mann-Whitney (U de Mann-Whitney).** Compara dos grupos (hombres y mujeres) sin suponer que los datos son normales. Ordena todos los valores de menor a mayor, les da un puesto (rango) y mira si un grupo ocupa sistemáticamente los puestos altos. Es como comparar corredores por su puesto de llegada, no por sus tiempos exactos. Es el test principal porque es el mismo que usó el artículo.

**Test t de Welch.** Compara medias y supone normalidad. Lo dejamos como comprobación secundaria.

**p-valor.** La probabilidad de ver una diferencia igual de grande (o mayor) si en realidad no hubiera ninguna diferencia. Un p de 0.01 dice que el resultado sería raro si no existiera diferencia real. No dice cuánta diferencia hay ni que la diferencia sea importante.

**Corrección por comparaciones múltiples (Benjamini-Hochberg, BH).** Si pruebas 414 metabolitos con el umbral de 0.05, esperas unos 21 falsos positivos por puro azar (414 × 0.05 ≈ 21). BH ajusta los p-valores para controlar la proporción de falsos descubrimientos entre los que declaras significativos (FDR). Es menos severa que Bonferroni, que se usa como comprobación lateral y deja solo 2 metabolitos. Con BH quedan 5 metabolitos significativos en el conjunto de entrenamiento.

**PCA (análisis de componentes principales).** Si cada persona es un punto en un espacio de 414 dimensiones, el PCA busca los ejes en los que la nube de puntos varía más, ordenados de mayor a menor variación (PC1, PC2, ...). Es como hacer una sombra de un objeto 3D desde el ángulo que más se ve. Aquí, PC1 explica el 17.4 % de la variación y PC2 el 6.4 %: la sombra en 2D enseña poco.

**Broken-stick (palo roto).** Una regla para decidir cuántos componentes del PCA son reales: compara la variación de cada componente con la que se obtendría al partir un palo al azar. Aquí da 8 componentes.

**Distancias T² y Q (outliers).** T² mide si una muestra está muy lejos del centro de la nube dentro del modelo PCA. Q mide si la muestra no encaja en el modelo: cae fuera del "plano" donde vive la nube. Una muestra es outlier de verdad solo si es extrema en las dos.

**PLS-DA y variables latentes (LV).** PLS-DA es una regresión PLS donde la variable a predecir es 1 para hombre y 0 para mujer. PLS crea unas combinaciones de metabolitos, las **variables latentes** (LV), que son lo más correlacionadas posible con el sexo y, a la vez, explican bien los datos. Más LV no siempre es mejor: con demasiadas, el modelo "memoriza" el entrenamiento.

**Validación cruzada k-fold.** Para elegir cuántas LV usar sin tocar el conjunto de test: partimos el entrenamiento en 5 trozos (folds), entrenamos con 4 y predecimos el quinto, y rotamos. Lo repetimos 5 veces con cortes distintos ("5 × 5-fold"). Es como un examen de práctica corregido por turnos.

**Conjunto de test (hold-out).** Una parte de los datos (30 personas: 15 mujeres y 15 hombres) se aparta al principio y no se mira hasta el final. Sirve para estimar cómo se comportará el modelo con personas nuevas. Es la caja fuerte del proyecto.

**AUC (área bajo la curva ROC).** Mide la capacidad de separar hombres de mujeres: la probabilidad de que un hombre elegido al azar reciba una puntuación más alta que una mujer elegida al azar. Un AUC de **0.5** es lanzar una moneda (no sirve). **1** es separación perfecta. **0.87** significa que, en unas 87 de cada 100 parejas (hombre, mujer), el modelo puntúa más alto al hombre. A diferencia de la precisión (accuracy), el AUC no depende de un umbral concreto.

**VIP (Variable Importance in Projection).** Puntuación de la importancia de cada metabolito en el modelo PLS-DA. La media de los VIP² es 1, así que un VIP mayor que 1 significa "por encima de la media". Aquí, 168 metabolitos tienen VIP mayor que 1 en el modelo con todos.

**RFE (eliminación recursiva de variables).** Es como ir echando en cada ronda al jugador menos útil de un equipo, volver a entrenar, y quedarse con el equipo que mejor juega. Aquí: en cada paso se quita el 10 % de los metabolitos con menor VIP, hasta llegar a 2.

**Regla de 1 error estándar (1-SE).** Entre todos los modelos que quedan casi tan buenos como el mejor (a menos de un error estándar de su AUC), se elige el más sencillo. Es una forma de no sobreajustar a la validación cruzada. Aviso: el error estándar que usamos es demasiado pequeño, porque los folds comparten muestras (sección 3, paso 10).

**Test de permutación.** Barajamos al azar las etiquetas hombre/mujer y repetimos todo el análisis. Si con las etiquetas reales el modelo acierta mucho más que con las barajadas, hay señal real. Con 200 permutaciones, el mejor p-valor posible es 1/201 ≈ 0.005.

**Reparticiones repetidas (repeated hold-out).** Un solo conjunto de test de 30 personas es muy inestable. Repetimos todo el pipeline (partición, elección de LV, RFE, modelo final) 30 veces con 30 particiones aleatorias distintas. Así obtenemos una distribución del resultado, no un único número.

**Sesgo de selección.** Si eliges los metabolitos (RFE) mirando los mismos datos que usas para evaluar con validación cruzada, la evaluación sale optimista, como un examen cuyas preguntas se eligieron mirando las respuestas. Por eso el AUC de la validación cruzada tras RFE (0.965) es optimista. Para una cifra honesta usamos el conjunto de test y las 30 reparticiones.

**Efecto de lote (batch).** Las muestras se midieron en 3 días distintos (170915, 170916, 170917). Cada día el aparato se comporta un poco distinto, como una báscula que varía de un día a otro. Aquí es un problema serio porque el sexo también está desigual entre días. Lo tratamos en la sección 14 del script.

## 3. El pipeline paso a paso

El script `small_project_analysis.R` tiene una sección 0 de configuración y 14 secciones de análisis (1 a 14). **Ojo con la numeración del informe:** el informe (`Rmd_report`) numera cada sección una posición más alta (la sección 11 del script es la 12 del informe, y la 14 del script es la 15 del informe). Si el profesor os pregunta por "la sección X", aclarad a qué documento os referís.

**Sección 0. Configuración.** Carga paquetes, fija la semilla `set.seed(2023)` para que los números se repitan y define los parámetros: 25 % para test, validación cruzada 5 × 5-fold, hasta 10 LV, RFE quita el 10 % por paso, 200 permutaciones, 2000 remuestreos bootstrap y 30 reparticiones. No hay figura propia.

**Paso 1. Importar datos.** Lee el Excel del artículo (`41598_2018_29592_MOESM3_ESM.xlsx`). Las 8 primeras filas son cabecera (etiqueta de muestra y grupo) y luego hay una tabla de metabolitos.
- Número clave: 133 × 414; 61 F, 60 M, 12 QC; 143 identificados y 271 desconocidos.
- Dónde se ve: `output_log.txt` (primeras líneas). No tiene figura.

**Paso 2. Preprocesado y control de calidad.** Sustituye los 3 ceros por la mitad del mínimo positivo de ese metabolito (para poder usar log10), aplica mTIC y calcula el RSD de los QC.
- Número clave: RSD mediano de los QC 26.6 % tras normalizar (25.6 % antes; el paper dice 24.5 %). 176 metabolitos superan el 30 %, y los mantenemos como hizo el paper.
- Dónde se ve: `output/figures/02_qc_rsd_histogram.png`.

**Paso 3. Análisis exploratorio.** Resumen estadístico por metabolito, test de normalidad por sexo y asimetría (skewness), antes y después de log10.
- Número clave: normales en ambos sexos, 10.1 % en bruto y 21.7 % con log10. La mediana de la asimetría absoluta baja de 2.05 a 0.67.
- Dónde se ve: `output/tables/03_summary_statistics.csv`, `output/tables/03_gaussianity.csv`, `output/figures/03_skewness_raw_vs_log.png`, `03_example_distribution.png` y `03_total_signal_by_sex.png`.

**Paso 4. Detección de outliers.** PCA sobre los datos log10 autoescalados y distancias T² y Q con límites del 95 % y del 99 %.
- Número clave: al 99 %, 4 muestras superan T² y 2 superan Q. Solo se elimina M60_052, la única extrema en ambas. Quedan 120 muestras biológicas (61 F y 59 M) tras quitarla.
- Dónde se ve: `output/figures/04_outlier_map.png`, `output/tables/04_outliers_T2_Q.csv`.

**Paso 5. PCA.** Calcula la varianza por componente, el número de componentes necesarios y los gráficos de puntuaciones.
- Número clave: PC1 17.4 %, PC2 6.4 %. Hacen falta 41 componentes para el 80 % y 64 para el 90 %. La regla del palo roto da 8. La componente más ligada al sexo es PC6 (p = 4.7e-04). Hombres y mujeres se solapan completamente en PC1-PC2.
- Dónde se ve: `output/figures/05_pca_scree.png`, `05_pca_scores_with_qc.png`, `05_pca_scores_sex.png`, y `output/tables/05_pca_variance.csv`.

**Paso 6. Partición de test.** Partición estratificada por sexo (la proporción se mantiene dentro de cada sexo).
- Número clave: entrenamiento 90 (46 F, 44 M); test 30 (15 F, 15 M). El enunciado pone "Macht per sex", que interpretamos como "match per sex".
- Dónde se ve: `output/tables/06_split.csv` y `06_sample_assignment.csv`. No tiene figura.

**Paso 7. Univariante en entrenamiento.** Mann-Whitney para cada metabolito, AUC de cada uno por separado y fold change (mediana de hombres / mediana de mujeres). Corrección BH como primaria, Bonferroni y t-test como comprobaciones.
- Número clave: 84 con p < 0.05 (esperados 21 por azar), 5 con BH < 0.05. Bonferroni deja 2, ambos dentro del conjunto BH. El t-test da 78 con p < 0.05.
- Dónde se ve: `output/figures/07_volcano_training.png`, `07_pvalue_histogram.png`, `07_top12_boxplots.png`, y `output/tables/07_univariate_training.csv`.

**Paso 8. PLS-DA y número de LV.** Entrena PLS-DA con todos los metabolitos y elige el número de LV (1 a 10) con validación cruzada y la regla 1-SE.
- Número clave: mejor AUC de validación cruzada 0.843 con 4 LV, y la regla 1-SE también elige 4.
- Dónde se ve: `output/figures/08_plsda_lv_selection.png` (la CV AUC sube hasta cierto punto y luego se estanca mientras R²Y sigue subiendo, señal de sobreajuste), `08_plsda_scores_training.png`, y `output/tables/08_plsda_lv_selection.csv`.

**Paso 9. Ranking VIP.** Calcula el VIP de cada metabolito en el modelo con todos.
- Número clave: 168 metabolitos con VIP > 1. Los primeros coinciden con los ácidos significativos del paso 7.
- Dónde se ve: `output/figures/09_vip_top25.png`, y `output/tables/09_vip_ranking_full_model.csv`.

**Paso 10. RFE guiada por VIP.** En cada paso reajusta el modelo, calcula la CV AUC, y elimina el 10 % con menor VIP. Baja hasta 2 metabolitos.
- Número clave: el mejor AUC de la curva es 0.970 con 98 metabolitos. La regla 1-SE escoge **73 metabolitos y 3 LV** (CV AUC 0.965). Esa elección cae en una meseta (entre unos 20 y 273 metabolitos el AUC se mantiene por encima de 0.93), no en un pico afilado.
- Aviso: el SE de la regla 1-SE es 0.006, demasiado pequeño. Los folds repetidos comparten muestras y eso no se tiene en cuenta.
- Dónde se ve: `output/figures/10_rfe_curve.png`, y `output/tables/10_rfe_path.csv`.

**Paso 11. Modelo final y test.** Entrena el PLS-DA final con los 73 metabolitos y 3 LV sobre las 90 muestras de entrenamiento y lo evalúa una sola vez sobre las 30 de test.
- Número clave: 25 de 30 aciertos (accuracy 83.3 %). Matriz de confusión: de 15 mujeres, 12 bien y 3 predichas como hombres; de 15 hombres, 13 bien y 2 predichos como mujeres.
- Dónde se ve: `output/figures/11_roc_final.png`, `11_prediction_scores.png`, `11_heatmap_selected.png`, y `output/tables/11_final_selected_features.csv`.

**Paso 12. Incertidumbre.** Intervalos de confianza del AUC (DeLong y bootstrap), de la precisión (Clopper-Pearson), test de permutación y 30 reparticiones repetidas, más la estabilidad de la selección de metabolitos.
- Número clave: AUC de test 0.947 (IC 95 %: 0.876–1.000). Permutación: AUC de validación cruzada real 0.833 frente a una media de 0.556 con etiquetas barajadas, p ≤ 0.005. Reparticiones: RFE 0.873 ± 0.046, todos los metabolitos 0.847 ± 0.060.
- Dónde se ve: `output/figures/12_permutation_test.png`, `12_repeated_holdout.png`, `12_selection_stability.png`, y `output/tables/12_external_validation_metrics.csv`, `12_permutation_null.csv`, `12_repeated_holdout.csv`, `12_selection_stability.csv`.

**Paso 13. Comparación con el paper.** Repite el test de Mann-Whitney con todas las muestras y compara con los p-valores publicados (tabla suplementaria 2).
- Número clave: correlación de Spearman de 0.98 en p-valores (comprobación de reproducción, no validación independiente). 40 metabolitos a FDR < 0.05 frente a 25 del paper. Correlación de VIP de 0.58.
- Dónde se ve: `output/figures/13_pvalues_vs_paper.png`, `output/tables/13_comparison_with_paper.csv`, y `13_paper_highlighted_metabolites.csv`.

**Paso 14. Efecto de lote (día de adquisición).**
- Qué hace: tabla día × sexo, Kruskal-Wallis por metabolito, PCA por día, corrección del efecto del día ajustada solo con entrenamiento y con el sexo en el modelo (se resta solo el efecto del día), y 30 reparticiones con y sin corrección.
- Número clave: 146 metabolitos difieren entre días (p < 0.05), 111 con BH < 0.05. La PC3 está muy ligada al día (p ≈ 3e-13). Con corrección, RFE 0.854 ± 0.063 frente a 0.873 ± 0.046 sin corrección. La diferencia pareada es −0.019 ± 0.047, o sea, ruido.
- Aviso: la fecha del día sale del inicio del código de cada inyección (YYMMDD). Es una inferencia muy probable, no un dato confirmado por el paper.
- Dónde se ve: `output/figures/14_pca_by_day.png`, y `output/tables/14_day_by_group.csv`, `14_day_kruskal.csv`, `14_batch_sensitivity.csv`, `14_selection_stability_daycorrected.csv`.

## 4. Resultados y qué significan

| Número | Valor | Qué significa |
|---|---|---|
| AUC en el test único (30 personas) | 0.947 (IC 95 %: 0.876–1.000) | Un solo reparto favorable. **No es la cifra principal.** |
| AUC en 30 reparticiones, modelo RFE | **0.873 ± 0.046** | **Cifra honesta principal: AUC ≈ 0.87.** |
| AUC en 30 reparticiones, todos los metabolitos | 0.847 ± 0.060 | RFE no mejora de forma clara (ver abajo). |
| Diferencia RFE − todos | 0.027 ± 0.070; RFE gana en 17 de 30 | Como tirar una moneda. |
| Rango 2.5–97.5 % de las reparticiones | 0.784–0.940 | El 0.947 queda por encima del percentil 97.5. |
| Precisión en el test único | 83.3 % (65.3–94.4 %) | Sensibilidad 86.7 %, especificidad 80.0 %. |
| Permutación (modelo con todos) | p ≤ 0.005 | Hay señal real. |
| AUC validación cruzada tras RFE | 0.965 | Optimista (sesgo de selección). |
| AUC reparticiones con corrección por día | 0.854 ± 0.063 | Prácticamente igual. |
| Metabolitos con p < 0.05 (sin corregir) | 84 (21 esperados por azar) | Hay señal débil y difusa. |
| Metabolitos con BH < 0.05 | 5 | Solo 5 sobreviven la corrección por comparaciones. |

**Por qué 0.87 y no 0.95.** El 0.947 sale de un único reparto de 30 personas. Con 30 personas, un reparto puede ser favorable por puro azar, y eso es lo que pasó: el 0.947 está por encima del percentil 97.5 de las 30 reparticiones. La cifra honesta es la media de las 30 reparticiones (0.87 ± 0.05), porque repite todo el proceso con 30 cortes distintos.

**Un detalle que hay que admitir.** El conjunto de test se miró dos veces durante el desarrollo. Una corrección de reproducibilidad cambió la partición: el primer reparto dio 0.933 y el actual 0.947. Por eso el informe dice explícitamente que la estimación principal es la de las reparticiones repetidas, no la del reparto único. Si el profesor pregunta, decid esto tal cual: es mejor reconocerlo que esconderlo.

**Por qué RFE no mejora el modelo.** En las 30 reparticiones, RFE da +0.027 frente a usar todos los metabolitos, con una desviación de 0.070, y gana solo en 17 de 30. La lista de metabolitos cambia mucho entre reparticiones (de 20 a 180 metabolitos, mediana 98). Lo que sí es estable es un núcleo pequeño (sección 5). Por eso RFE sirve para interpretar, no para predecir mejor.

## 5. Qué dice la biología

**Más altos en mujeres.** Succínico, málico, fumárico y cítrico (todos del ciclo TCA), 2-hidroxiglutárico (derivado del α-cetoglutarato), glicina y N-acetilaspartato (que **no** son del ciclo TCA), y varios azúcares (xilosa, lixosa, maltosa).

**Más altos en hombres.** El α-cetoglutarato (**sí** es del ciclo TCA), el 4-hidroxibutírico (el "cluster de butiratos" del paper) y ácidos grasos saturados de cadena media y larga (caprílico, cáprico, pelargónico, esteárico, heptadecanoico).

**El matiz del ciclo TCA.** Decir "el ciclo TCA sube en mujeres" sería falso: la mayoría de sus intermediarios sube en mujeres, pero el α-cetoglutarato sube en hombres. Lo que mostramos es una diferencia de sexo *dentro* del ciclo. Eso sí es coherente con la conclusión de "enriquecimiento TCA" del paper, que no dice una dirección para todo el ciclo.

**Explicación del paper.** Los autores relacionan parte de la diferencia con hormonas sexuales. Por ejemplo, los andrógenos estimulan la UDP-glucosa deshidrogenasa, que produce ácido UDP-glucurónico, más alto en hombres. Es una hipótesis del paper, no algo que hayamos demostrado nosotros.

**Marcadores robustos.** Son los que se seleccionan en al menos el 90 % de las reparticiones, tanto con como sin corrección por día: succínico, málico, fumárico, 2-hidroxiglutárico, N-acetilaspartato y glicina (más altos en mujeres), más 5 metabolitos desconocidos. El α-cetoglutarato deja de estar en ese grupo al corregir por día. El 4-hidroxibutírico, más alto en hombres, sigue con BH < 0.05 tras corregir por día (p = 0.0011, BH = 0.049).

**Consecuencia práctica.** En estudios de biomarcadores urinarios (por ejemplo, la cistitis intersticial, mucho más frecuente en mujeres), el sexo hay que tenerlo en cuenta. Si no, las diferencias de base entre sexos pueden confundirse con efectos de la enfermedad.

## 6. Qué revisamos y qué cambiamos

**Fase anterior (30 de septiembre de 2026).** Otra herramienta escribió el script `small_project_analysis.R`, el informe en R Markdown, el README, un resumen y un documento explicativo (online y copias en .md y PDF).

**Fase 1: revisión independiente.** Ejecutamos el pipeline en una copia y reprodujo exactamente el log y las 17 tablas originales (unos 3 minutos). Es decir, **el cálculo era correcto**. Los problemas eran de interpretación, de un efecto de lote que no se había analizado y de documentos desfasados.

**Fase 2: comparación con otra revisión.** Otra instancia de Claude revisó el proyecto sin ejecutar nada y sin leer el paper. Coincidían en casi todo. Ella aportó: el informe y el script ya no eran iguales (12 frente a 20 metabolitos destacados), el documento online era privado, había una errata en el README, hacía falta ggplot2 ≥ 3.4 y no había control de versiones. Ella asumía "un solo lote analítico", y eso era falso.

**Problemas por gravedad.**

| Nº | Problema | Qué significaba | Cómo quedó |
|---|---|---|---|
| 1 | Efecto de lote sin analizar | Las muestras de 3 días distintos difieren, y el sexo está desigual entre días. Podía inflar o distorsionar el resultado. | Sección 14 del script. Corrección por día ajustada solo con entrenamiento y con el sexo en el modelo. El efecto es ruido (0.873 frente a 0.854). |
| 2 | Error biológico: "en mujeres sube el ciclo TCA" | Falso: el α-cetoglutarato es del TCA y sube en hombres. Glicina y N-acetilaspartato no son TCA. | Reescrito: diferencia dentro del ciclo (secciones 1 y 5). |
| 3 | "La RFE mejora el modelo" | No lo mejora: +0.027 ± 0.070, gana 17 de 30. La lista es inestable. | Se presenta como herramienta de interpretación, con núcleo estable. |
| 4 | Concordancia con el paper exagerada | ρ = 0.98 en p-valores es casi automático (mismo test, mismos datos). Hay diferencias reales: 40 frente a 25 metabolitos con FDR, VIP con ρ = 0.58, fold changes distintos (4-hidroxibutírico 1.47 frente a 4.41; α-KG 1.89 frente a 2.29). | Pasa a llamarse "comprobación de reproducción". |
| 5 | Test de permutación mal interpretado | Solo prueba el modelo con los 414 metabolitos, no el de 73. p = 0.005 es el mínimo posible con 200 permutaciones. | Se escribe "p ≤ 0.005" y se aclara el alcance. |
| 6 | Documentos desfasados | El documento explicativo (.md y PDF) decía 49 metabolitos y AUC 0.933. | Actualizado a las cifras finales. |
| 7 | Test mirado dos veces | Una corrección de reproducibilidad cambió la partición (0.933 a 0.947). | La estimación principal es la de las 30 reparticiones. |
| 8 | Reparticiones con 2 repeticiones de CV en lugar de 5 | Por tiempo de cálculo. | Documentado en el informe. |
| 9 | Menores | Curva ROC de CV sin aviso de optimismo; SE de la regla 1-SE demasiado pequeño; comentario de outliers que contradecía al código; límite T² para observaciones nuevas en lugar del de calibración (no cambiado, documentado); código duplicado entre Rmd y script. | Avisos añadidos; código duplicado eliminado (el Rmd ahora carga los resultados del script). |

**Historial en GitHub.** El repositorio es privado: https://github.com/merinodpepe/small-project-metabolomics. Hay 4 commits:

| Commit | Qué contiene |
|---|---|
| `da08c2f` | Estado inicial (antes de la revisión). |
| `504ee2e` | P1: análisis del lote por día (sección 14), Rmd que ya no duplica el pipeline, arreglos pequeños. |
| `29f2404` | P2: conclusiones del informe corregidas. |
| `ee6a145` | P3: README, resumen, plan y documento explicativo actualizados. |

**Reparto de trabajo con modelos.** Opus revisó, planificó, redactó las correcciones y revisó todo el resultado. Sonnet programó la parte difícil (análisis del lote y unificación del Rmd). Haiku hizo los arreglos pequeños y la documentación.

## 7. Preguntas que os puede hacer el profesor (y cómo responder)

**1. ¿Por qué Mann-Whitney y no t de Student?**
Porque los datos no son normales: solo el 10 % de los metabolitos pasan el test de normalidad en bruto (22 % tras log10). Mann-Whitney compara rangos y no supone normalidad. El t-test queda como comprobación secundaria: da 78 metabolitos con p < 0.05, y 65 coinciden con Mann-Whitney.

**2. ¿Por qué hay un conjunto de test separado?**
Para estimar cómo funciona con personas que el modelo no ha visto. Si eligiéramos los metabolitos y evaluáramos con los mismos datos, el resultado saldría inflado. Por eso el test no se toca hasta el final. (Y hay que admitir que lo miramos dos veces: ver sección 4.)

**3. ¿Por qué 0.87 y no 0.95?**
0.95 sale de un único reparto de 30 personas, y fue favorable. Repitiendo todo el proceso 30 veces, la media es 0.87 ± 0.05. Esa es la cifra que defendemos.

**4. ¿La RFE ayuda?**
No de forma clara. Frente a usar todos los metabolitos da +0.027 ± 0.070 y gana en 17 de 30 reparticiones. Su valor es interpretativo: el núcleo estable de metabolitos sí es informativo.

**5. ¿Y el efecto de lote?**
Existe: 111 metabolitos cambian según el día, y el día está ligado al sexo. Corregimos el día solo con datos de entrenamiento y manteniendo el sexo en el modelo. La AUC pasa de 0.873 a 0.854, una diferencia dentro del ruido (−0.019 ± 0.047). Las conclusiones se mantienen.

**6. ¿Basta con que coincida con el paper para validar el resultado?**
No. Es una comprobación de reproducción: aplicamos el mismo test a casi los mismos datos, así que coincidir era esperable si importamos bien los datos. Además hay diferencias reales (40 frente a 25 metabolitos con FDR, fold changes distintos).

**7. ¿Por qué p ≤ 0.005 en la permutación?**
Con 200 permutaciones, el p-valor mínimo posible es 1/201 ≈ 0.005. Ninguna de las 200 permutaciones igualó el AUC real (0.833, frente a una media de 0.556 con etiquetas barajadas). Por eso escribimos "≤ 0.005" y no un valor exacto.

**8. ¿Por qué PLS-DA y no regresión logística?**
Tenemos 414 metabolitos y solo 120 muestras, y muchos metabolitos están correlacionados entre sí. La regresión logística clásica se vuelve inestable en ese caso. PLS-DA resume los metabolitos en pocas variables latentes que predicen bien la clase.

**9. ¿Qué significa VIP > 1?**
Que el metabolito aporta más que la media a la predicción del modelo (la media de los VIP² es 1). Son 168 metabolitos con el modelo completo. Es un criterio orientativo, no un test estadístico.

**10. ¿Qué significa un AUC de 0.87?**
Que, tomando una persona de cada sexo al azar, el modelo puntúa más alto a la persona correcta en el 87 % de los casos. Un AUC de 0.5 sería azar.

**11. ¿Qué limitaciones tiene el estudio?**
- Test muy pequeño (30 personas): intervalos de confianza anchos.
- La validación cruzada tras RFE es optimista, porque la selección se hizo fuera del bucle.
- 271 de 414 metabolitos son desconocidos y no se pueden interpretar biológicamente.
- Se mantuvieron metabolitos ruidosos (RSD de QC > 30 %), como hizo el paper.
- Algunos pasos usan todas las muestras antes de dividir (la constante de mTIC, la PCA de outliers). No usan las etiquetas, así que el efecto es pequeño.
- Efecto de lote: 3 días, con el día 170917 solo con 21 muestras biológicas.
- Variables no medidas: dieta, edad, estado hormonal. Una sola clínica y sin cohorte de validación independiente.
- Atajos: las reparticiones usan 2 repeticiones de CV en lugar de 5; el límite T² usa la fórmula de observaciones nuevas.

**12. ¿Por qué 30 reparticiones y no más?**
Por tiempo de cálculo. Cada reparto repite todo el pipeline (incluida la RFE). Con 30 la media ya es estable, y lo dejamos documentado como limitación.

## 8. Cómo ejecutarlo

Requisitos: R ≥ 4.1 (la última ejecución usó R 4.3.3 en Ubuntu 24.04) y ggplot2 ≥ 3.4. Paquetes: `readxl`, `pls`, `pROC`, `ggplot2`, `ggrepel`, `pheatmap`, `e1071`, `gridExtra`, `knitr`, `rmarkdown` y `kableExtra`.

**Orden obligatorio:**

1. Desde la carpeta del proyecto, ejecutad el análisis (unos 6 minutos):
   ```bash
   Rscript small_project_analysis.R > output_log.txt 2>&1
   ```
2. Luego, renderizad el informe (segundos). El Rmd **no recalcula nada**: carga `output/results.RData` y las figuras y tablas, y muestra el código del script.
   ```bash
   cd Rmd_report && Rscript -e 'rmarkdown::render("small_project_report.Rmd", output_format = "all")'
   ```

Todos los parámetros están en la sección 0 del script. La semilla es 2023.

**Dónde está cada salida:**

- Log con todos los números: `output_log.txt`.
- Figuras: `output/figures/`. Tablas CSV: `output/tables/`.
- Informe: `Rmd_report/small_project_report.html` y `.pdf`.

**Qué mirar primero:** `output_log.txt` (todas las cifras), después `output/figures/11_roc_final.png`, `12_repeated_holdout.png` y `14_pca_by_day.png`.

## 9. Qué queda pendiente y decisiones vuestras

**Pendiente (opcional, según el tiempo):**

- Validación cruzada anidada. Eliminaría el sesgo de la RFE; la repetición de reparticiones hace ese papel aquí.
- Probar lasso/elastic-net o random forest como comparación.
- Incluir la RFE dentro del test de permutación (ahora no está).
- Para la ejecución final, poner `reps = N_REPEATS` en las reparticiones. Tarda más, y las cifras de las reparticiones cambiarán un poco.

**Decisiones del equipo:**

- **Compartir o no el documento explicativo online.** Ahora es privado.
- **Declarar el uso de IA** según la normativa de la asignatura.
- **Qué entregar exactamente.** Ver la sección 10. Hay archivos que decidís vosotros.
- **Qué cifra poner en la defensa.** Recomendación: AUC ≈ 0.87 (30 reparticiones), con 0.947 como nota de que fue un reparto favorable.
- Si cambiáis algo del análisis, **rehaced el informe y comprobad todas las cifras contra `output_log.txt`**. El texto del informe tiene cifras fijas.

## 10. Mapa de archivos

Leyenda: **Entregar** = probablemente sí; **Decidid** = depende de lo que pida el enunciado o de vuestra decisión; **No entregar** = interno o intermedio; **Datos** = entrada; **Referencia** = material de apoyo.

| Ruta (dentro de `Small_project/`) | Qué es | Clasificación |
|---|---|---|
| `small_project_analysis.R` | Pipeline completo (sección 0 y 14 secciones). | **Entregar** (el enunciado pide desarrollar un script propio) |
| `Rmd_report/small_project_report.Rmd` | Fuente del informe en R Markdown. | **Entregar** (código del informe) |
| `Rmd_report/small_project_report.html` | Informe renderizado en HTML. | **Entregar** (el informe; confirmad el formato con el profesor) |
| `Rmd_report/small_project_report.pdf` | Informe renderizado en PDF. | **Decidid** (copia del HTML) |
| `output/figures/` | 23 figuras PNG del análisis. | **Decidid** (las usa el informe; no hace falta entregarlas sueltas) |
| `output/tables/` | 21 tablas CSV de resultados. | **Decidid** (igual que las figuras) |
| `output/results.RData` | Objetos R intermedios; los lee el Rmd. | **No entregar** |
| `output/sessionInfo.txt` | Versiones de R y de paquetes. | **Decidid** (útil si piden reproducibilidad) |
| `output_log.txt` | Log de la última ejecución. | **Decidid** (es la referencia de todas las cifras) |
| `README.md` | Instrucciones de ejecución y lista de archivos. | **Decidid** (útil si entregáis el código) |
| `PLAN.md` | Checklist y registro de progreso. | **No entregar** |
| `SUMMARY.txt` | Resumen de una página. | **No entregar** (salvo que lo pidan) |
| `Small Project — Statistical Learning How Everything Works.md` | Documento explicativo (copia del PDF). | **No entregar** (material para el equipo) |
| `Small Project(final project V 1.0 — Statistical Learning How Everything Works.pdf` | Documento explicativo en PDF (la versión de la fase 3). | **Decidid** (su nombre dice "final project"; confirmad con el profesor) |
| `Small_Project_2023.pdf` | Enunciado del profesor (4 páginas). | **Referencia** |
| `41598_2018_29592_MOESM1_ESM.pdf` | Material suplementario 1 del paper. | **Referencia** |
| `41598_2018_29592_MOESM2_ESM.xlsx` | Estadísticas del paper por metabolito (para comparar). | **Datos** |
| `41598_2018_29592_MOESM3_ESM.xlsx` | Intensidades crudas: 414 metabolitos × 133 inyecciones. | **Datos** (entrada del script) |
| `Sex-associated differences in baseline urinary metabolites … _ Scientific Reports.html` | Copia web del paper. | **Referencia** |
| `.git/` y `.gitignore` | Historial de versiones y reglas de ignorado. | **No entregar** (no tocar a mano) |
| `NO_ENTREGAR/` | Esta guía y su PDF. | **No entregar** |
