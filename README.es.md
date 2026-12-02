# exploratory_pca_clustering_ilia

[Read in English](README.md)

PCA y clustering exploratorios de los **subindicadores del ILIA 2026** (126 subindicadores × 20 países de América Latina y el Caribe).
El estudio observa cómo se comportan los países en los subindicadores, **antes de cualquier agregación en el índice**:
qué direcciones los separan, si forman grupos y cuánto de eso depende de los datos imputados.

> Las figuras, los nombres de archivo y las etiquetas de configuración (A-full, I-pruned, `level`, `profile`) se mantienen en inglés,
> igual que en el código. En este documento, *level* se traduce como **nivel** y *profile* como **perfil**.

## Preguntas

1. ¿Cuáles son las principales direcciones de variación entre países y qué subindicadores las explican?
2. ¿Forman los países grupos distintos (tipologías) y qué tan estables son?
3. ¿Cuánto cambian los resultados al excluir los valores imputados o al eliminar subindicadores redundantes?
4. ¿Hay países individuales que determinen los resultados?

## Resumen

* **Los datos faltantes no son aleatorios.** Los países con más celdas imputadas obtienen puntajes más bajos en lo observado (Spearman ρ = −0.79).
* **PC1 es el nivel general** (36–39% de la varianza). Solo PC1 y PC2 se distinguen del ruido.
* **PC2 contrasta la estrategia e institucionalidad nacional de IA con infraestructura, datos, talento y adopción.**
  Cuba, El Salvador y República Dominicana se inclinan hacia la estrategia; Trinidad y Tobago, Paraguay, Panamá y Chile, hacia las capacidades.
  **Este eje depende en gran medida de Cuba:** sin Cuba, el lado de la estrategia se mantiene, pero el de la conectividad desaparece (sección 6).
* **La agrupación robusta es una división por nivel:** superior {ARG, BRA, CHL, COL, CRI, ECU, MEX, PER, URY} e inferior
  {BOL, CUB, SLV, GTM, HND, JAM, PRY, TTO, VEN}. República Dominicana y Panamá son casos limítrofes.
* **Solo con datos reales aparecen cuatro grupos:** líderes (BRA, CHL, URY), medio-alto, bajo y
  *estrategia por delante de las capacidades* (CUB, SLV, DOM). Este último es esencialmente **Cuba más dos países limítrofes**:
  sin Cuba, se disuelve.
* **No hay tipos de perfil diferenciados.** Una vez eliminado el nivel, los países forman un gradiente, no grupos.
* **La imputación y la depuración apenas cambian la vista de nivel.** Con k = 2, los datos reales y los imputados dan grupos idénticos.
* **Brasil, aunque es extremo en varios subindicadores, casi no tiene influencia;** Cuba define PC2 y la vista de perfil.
  PC1 y la división superior/inferior no dependen de ninguno de los dos países.

---

## Datos

`data/raw/ilia_2026_resultados_consolidados.xlsx` tiene tres hojas alineadas:

* `bruto`: valores brutos, con celdas vacías donde no hay dato;
* `normalizado`: un paso intermedio de normalización;
* `final`: puntajes de 0 a 100, con las celdas vacías imputadas mediante MICE con regresión ridge bayesiana y predictores auxiliares
  (PIB, población, crecimiento del PIB en 10 años, entre otros).

Un valor de `final` es imputado exactamente cuando la misma celda de `bruto` está vacía. **Los 20 países se mantienen en todos los análisis.**

## Configuraciones

|  | **todos los subindicadores** | **depurada** (redundancia eliminada con Spearman \|ρ\| ≥ 0.9) |
|---|---|---|
| **A: solo datos reales** (subindicadores sin vacíos) | A-full: 86 | A-pruned: 70 |
| **I: hoja `final` imputada con MICE** | I-full: 126 | I-pruned: 106 |

Cada configuración se analiza en dos vistas:

* **nivel** (`level`): puntajes estandarizados (z-scores);
* **perfil** (`profile`): se resta a cada país su z-score promedio, de modo que queda su patrón de fortalezas y debilidades relativas.

Los subindicadores se identifican con códigos cortos `<DIM>.<SUBDIM>.<nn>` (p. ej. `FH.INF.19`); [`data/processed/codebook.csv`](data/processed/codebook.csv)
los asocia a sus nombres. Dimensiones: **FH** factores habilitantes, **GOB** gobernanza, **IDA** I+D y adopción.

## Método

Esta sección explica cada técnica y cómo leer sus números. Las secciones de resultados usan estos términos sin volver a explicarlos.

### Preparación de los datos

* **Enmascarar los valores imputados.** Un valor de `final` se considera imputado cuando la misma celda de `bruto` está vacía. A conserva
  solo los subindicadores sin celdas imputadas para ningún país; I conserva todo tal como está en `final`.
* **z-scores.** Cada subindicador se reescala entre los 20 países como z = (valor − promedio) / desviación estándar (desviación estándar
  poblacional). Así, cada subindicador tiene promedio 0 y desviación estándar 1, y ninguno pesa más en el análisis solo porque sus puntajes
  están más dispersos. Un z-score de +2 significa dos desviaciones estándar sobre el promedio regional. Estandarizar cambia el centro y la
  dispersión, no la forma: un subindicador asimétrico sigue siéndolo. Con 20 países, el mayor z-score posible es √19 ≈ 4.36 (un país en un
  extremo y los otros 19 empatados en el otro).
* **Vistas de nivel y de perfil.** Ver [Configuraciones](#configuraciones).

### Eliminación de subindicadores redundantes (depuración)

* **La correlación de Spearman (ρ)** mide qué tan parecido es el *orden* en que dos subindicadores ubican a los países, de −1 (orden
  inverso) a +1 (mismo orden). Al usar rangos, es robusta a valores atípicos y a relaciones curvas pero monótonas. Se calcula solo con datos
  reales, usando los países observados en ambos subindicadores (al menos 10).
* **Agrupación por enlace completo.** La distancia entre dos subindicadores es 1 − |ρ|, así que los fuertemente correlacionados quedan cerca,
  sea cual sea el signo. El enlace completo solo une grupos cuando *todos* los pares del resultado quedan dentro del corte, así que cortar en
  0.1 garantiza |ρ| ≥ 0.9 entre todos los miembros de un grupo.
* **Elección de un representante.** Se conserva un subindicador por grupo: el observado para más países; en caso de empate, el menos
  correlacionado con los subindicadores fuera del grupo (el que aporta información más distinta); y luego el orden de código. La misma lista
  se aplica a A y a I, para que las versiones depuradas sean comparables. Los grupos con 0.85 y 0.8 se reportan, pero no se usan.

### Análisis de componentes principales (PCA)

* **Qué hace.** El PCA encuentra ejes nuevos, los **componentes principales**, cada uno una combinación ponderada de todos los
  subindicadores. PC1 es la dirección en la que los países más difieren; PC2, la dirección de mayor variación restante, perpendicular a PC1;
  y así sucesivamente. Con 20 países hay como máximo 19 componentes.
* **Los puntajes** (*scores*) son las posiciones de los países en cada componente; son los puntos de los mapas.
* **Las cargas** (*loadings*) son las correlaciones entre cada subindicador y cada componente (de −1 a 1); son las flechas de los biplots.
  Un subindicador con carga cercana a +1 en PC1 sube casi a la par con el puntaje del país en PC1.
* **La varianza explicada** es la proporción de la variación total que captura un componente. Su tamaño bruto es el **valor propio**.
* **Cuántos componentes conservar** lo decide el análisis paralelo de Horn, que compara cada valor propio con lo que producen datos
  permutados, sin estructura. Se explica en detalle en [¿Cuántos componentes son reales?](#cuántos-componentes-son-reales-análisis-paralelo).
* **Signos.** La dirección de un componente es arbitraria: invertir todos sus signos describe el mismo eje. Para facilitar la lectura, PC1
  se orienta de modo que su carga promedio sea positiva (más alto = mejor en general), y cada uno de los demás componentes de modo que su
  carga más grande sea positiva. Por eso, un mismo componente puede aparecer reflejado entre dos corridas.

### Clustering

Los países se agrupan solo según sus puntajes en los componentes retenidos, lo que deja fuera las direcciones que no se distinguen del ruido.

* **El clustering jerárquico de Ward** (el método principal) parte con cada país por separado y une repetidamente los dos grupos cuya unión
  aumenta menos la dispersión interna (suma de distancias al cuadrado al centro del grupo). La secuencia completa de uniones es el
  **dendrograma**; cortarlo entrega k grupos. Con 20 países, el dendrograma muestra la estructura en todos los niveles, y por eso Ward es el
  método principal.
* **k-means** (el control) ubica k centros, asigna cada país a su centro más cercano, mueve cada centro al promedio de sus países y repite
  hasta que nada cambia. El resultado depende de los centros iniciales, así que se ejecuta desde 200 inicios aleatorios con semilla fija y se
  conserva la mejor solución.
* **Numeración de los grupos.** Los grupos se numeran por tamaño (1 = el más grande). Los grupos de k-means se renumeran para coincidir lo
  más posible con los de Ward (asignación húngara), de modo que el mismo número signifique el mismo grupo. Al seguir los grupos desde k = 2
  hasta 6, cada solución se empareja con la vecina, así que un grupo conserva su número y su color mientras persiste.
* **La silueta** mide qué tan bien ubicado está cada país en su grupo. Si *a* es su distancia promedio a los demás miembros de su grupo y *b*
  su distancia promedio a los miembros del grupo más cercano, la silueta es (b − a) / máx(a, b), de −1 a 1. Cerca de 1: bien dentro de su
  grupo. Cerca de 0: entre dos grupos. Negativa: en promedio más cerca de otro grupo, un país **limítrofe**. El promedio sobre los países
  califica la partición completa; una lectura habitual es sobre 0.5 estructura razonable, 0.25–0.5 débil, bajo 0.25 escasa.
* **Elección de k.** Se prueban k = 2 a 6, y se elige el k con mayor silueta promedio de Ward entre las soluciones en que ningún grupo tiene
  un solo país. La tabla completa está en cada `results/<configuración>_<vista>/k_evaluation.csv`.
* **Estadístico gap.** La silueta no puede decir si debería haber grupos: no está definida para k = 1. El estadístico gap (Tibshirani,
  Walther y Hastie, 2001) sí puede. Para cada k mide qué tan compactos son los grupos (dispersión interna, en escala logarítmica) y lo compara
  con agrupar **datos sin estructura**: 200 conjuntos de puntos aleatorios repartidos uniformemente en el mismo rango que los puntajes de los
  países. El gap es cuánto más compactos son los grupos reales que los aleatorios. La regla elige el menor k cuyo gap es al menos el gap del
  k siguiente menos un error estándar. **Si elige k = 1, los países no están más agrupados que puntos aleatorios**: forman un gradiente, y
  cualquier partición es un corte conveniente más que una tipología descubierta.
* **El índice de Rand ajustado (ARI)** mide qué tan parecidas son dos particiones de los mismos países. Revisa cada par de países y pregunta
  si ambas particiones coinciden en él (juntos en ambas, o separados en ambas). El índice de Rand simple es la proporción de pares en que
  coinciden; la versión ajustada resta la coincidencia esperada por azar entre particiones aleatorias con los mismos tamaños de grupo.
  ARI = 1 significa particiones idénticas, 0 significa no más coincidencia que el azar, y puede ser levemente negativo. Los números de los
  grupos no importan, solo quién queda con quién. Se usa para comparar Ward con k-means, las configuraciones entre sí, y las corridas con y
  sin un país.

### Estabilidad (bootstrap)

* **Remuestreo.** 1000 veces se sortean 20 países **con reposición**, así que algunos aparecen dos veces y cerca de 7 quedan fuera cada vez.
  Cada remuestra se vuelve a agrupar con Ward y el mismo k.
* **Jaccard por grupo** (Hennig, 2007). Para cada grupo original se busca el grupo de la remuestra que más se le superpone, y la
  superposición se mide con el índice de Jaccard: países compartidos dividido por países en cualquiera de los dos (1 = mismos miembros,
  0 = ninguno en común), contando solo los países presentes en la remuestra. El promedio sobre las remuestras indica qué tan reproducible es
  el grupo: sobre 0.75 **estable**; 0.6–0.75 un **patrón**, real pero con pertenencia incierta; bajo 0.5 se **disuelve**.
* **Co-pertenencia.** Para cada par de países, la proporción de remuestras que contienen a ambos en que quedan en el mismo grupo. Los mapas
  de calor muestran qué países se mueven juntos y cuáles cambian de grupo; la co-pertenencia promedio de un país con su propio grupo señala
  a los limítrofes.

### Comparación de resultados

* **Alineamiento de Procrustes.** Dos mapas de PCA pueden describir la misma imagen con los ejes rotados o reflejados. El análisis de
  Procrustes centra ambos mapas, los lleva al mismo tamaño y rota o refleja uno para que coincida lo mejor posible con el otro. La
  **disparidad** es la suma de diferencias al cuadrado que queda: 0 = mapas idénticos, 1 = sin relación. El **desplazamiento** de un país es
  cuánto se mueve entre los mapas alineados.
* **La congruencia de Tucker** compara dos componentes a través de sus cargas en los subindicadores que comparten. Es el coseno del ángulo
  entre los dos vectores de cargas, en valor absoluto porque los signos son arbitrarios. Sobre 0.95 los componentes son el mismo, 0.85–0.95
  similares, bajo 0.85 describen cosas distintas.
* **ARI** entre particiones, como se describió arriba.
* **Excluir un país** repite todo sin Cuba o sin Brasil, para ver qué resultados dependen de un solo país. El método y los resultados están
  en la [sección 6](#6-hay-países-individuales-que-determinen-los-resultados-excluyendo-a-cuba-y-a-brasil).

---

## Resultados

### 1. Dónde están los vacíos y por qué importa

141 de las 2520 celdas (5.6%) están imputadas. 86 de los 126 subindicadores están completos para los 20 países; esos forman A-full.

![Mapa de datos faltantes](figures/01_missingness_map.png)

* **Por país:** cinco países no tienen vacíos (ARG, BRA, CHL, MEX, PER). Cuba tiene 34 (27% de su fila), seguida de Trinidad y Tobago con 17,
  Jamaica con 15 y Venezuela con 14.
* **Por dimensión:** los vacíos están en FH (84 celdas) e IDA (49); gobernanza tiene solo 8. Por eso A se inclina hacia la gobernanza:
  34 de sus 86 subindicadores (40%), frente a 37 de 126 (29%) en I. De los 37 subindicadores de gobernanza, 24 son categóricos
  (2–3 valores, típicamente si existe o no una estrategia, un presupuesto o una institución).

![Celdas imputadas por país y dimensión](figures/01_missing_by_country_dimension.png)

**Los vacíos no son aleatorios.** Los países con más celdas imputadas tienen puntajes más bajos en los 86 subindicadores observados para todos
(Spearman ρ = −0.79, p < 0.001). La información faltante corresponde a los países de menor puntaje. A la deja fuera; I la completa con valores
predichos en parte a partir del PIB, la población y el crecimiento. Ninguna opción es neutral, y por eso se analizan ambas.

![Nivel versus datos faltantes](figures/01_level_vs_missing.png)

> El dominio del inglés de Jamaica y de Trinidad y Tobago está vacío en `bruto` y se fijó manualmente en 100 en `final`.
> Aquí cuenta como imputado, así que está ausente en A y presente en I.

### 2. Subindicadores redundantes

![Mapa de calor de correlaciones](figures/02_correlation_heatmap.png)

Las correlaciones son mayoritariamente positivas: los países que puntúan bien en un subindicador tienden a puntuar bien en los demás.
**Unos pocos subindicadores van en contra del nivel general** (las franjas azules): productividad de investigadores (IDA.INV.03),
interconexión relativa en IXP (FH.INF.25), dominio del inglés (FH.TAL.04/05), productividad en código abierto (IDA.IDI.08)
y proporción de autoras en IA (IDA.INV.06). Son en su mayoría razones en las que países pequeños o de baja producción obtienen puntajes altos.
Los valores se verificaron contra los datos de origen y se conservaron.

![Resumen por umbral](figures/02_threshold_summary.png)

**Con |ρ| ≥ 0.9, 20 subindicadores caen en 13 grupos redundantes**, y quedan 106 (I-pruned), 70 de ellos sin vacíos (A-pruned).
Umbrales más bajos eliminan muchos más (91 se conservan con 0.85, 78 con 0.8). Los grupos son intuitivos:

* memoria, capacidad y cantidad de GPU, junto con la capacidad de CPU;
* adopción de IA en empresas grandes, medianas y pequeñas (ρ = 1.00, en la práctica una sola variable);
* dominio del inglés general y en mujeres;
* investigación consistente en IA, general y de autoras;
* publicaciones en IA e investigadores activos en IA;
* las marcas sí/no de temas de la estrategia nacional, que se reducen a unos pocos grupos.

Un grupo cruza dimensiones: programas de magíster en IA (FH.TAL.12) con participación en *side tracks* (IDA.INV.10).
Las listas completas están en [`results/pruning/`](results/pruning/).

### 3. Componentes principales

| configuración | subindicadores | PCs sobre el ruido | PC1 | PC2 | PC1+PC2 |
|---|---:|---:|---:|---:|---:|
| A-full · nivel | 86 | 2 | 39.5% | 11.5% | 51.0% |
| A-pruned · nivel | 70 | 2 | 35.6% | 11.3% | 46.9% |
| I-full · nivel | 126 | 2 | 39.3% | 10.2% | 49.5% |
| I-pruned · nivel | 106 | 2 | 37.5% | 10.1% | 47.6% |
| A-full · perfil | 86 | 4 | 17.2% | 12.3% | 29.4% |
| I-full · perfil | 126 | 4 | 15.5% | 13.0% | 28.4% |

![Gráfico de sedimentación, A-full nivel](figures/03_A-full_level_scree.png)

**PC1 es el nivel general de cada país.** Cerca del 95% de los subindicadores carga positivamente en él, y sus puntajes se correlacionan
0.997–0.998 con el z-score promedio del país en todas las configuraciones. Ordenar a los países según PC1 equivale, en la práctica, a ordenarlos por su promedio.
**Solo dos componentes se distinguen del ruido**: después de PC2, los componentes no se diferencian de los que producen datos permutados con 20 países.

#### ¿Cuántos componentes son reales? Análisis paralelo

**Qué mide un valor propio.** Cada subindicador está estandarizado, así que aporta cerca de una unidad de varianza; A-full tiene alrededor
de 90 en total (86 subindicadores, algo más por la convención n − 1). El **valor propio** de un componente indica a cuántos subindicadores
equivale la varianza que captura. De forma equivalente, es la varianza de los puntajes de los países a lo largo de ese eje, o aproximadamente
la suma de sus cargas al cuadrado. Los valores propios suman el total, así que valor propio / total es la proporción de varianza explicada.

**Por qué se necesita un punto de referencia.** Con 20 países, dos subindicadores sin relación alguna igual se correlacionan en torno a ±0.23
por azar. Con 86–126 subindicadores hay miles de esas correlaciones casuales, y el PCA las alinea en componentes que parecen sustantivos.
La regla de "conservar valores propios mayores que 1" falla gravemente aquí: la teoría de matrices aleatorias sitúa el mayor valor propio
del ruido puro cerca de (1 + √(p/n))², que es alrededor de 9.5 para A-full y 12.3 para I-full. El problema surge de la razón entre
subindicadores y países, y es severo cuando esa razón es grande, como en este caso.

**Por qué permutar.** El análisis paralelo construye el caso "nada está relacionado" a partir de los propios datos. La columna de cada
subindicador se permuta de forma independiente, de modo que sus 20 valores se reasignan a los países al azar. Cada columna conserva exactamente
su distribución, incluidos la asimetría, los empates, los límites 0–100 y las marcas categóricas 0/50/100 de gobernanza, pero se destruye
el vínculo entre columnas, es decir, qué país es alto en qué. Los datos permutados difieren de los reales en un solo aspecto, así que un
componente real que los supera solo puede reflejar relaciones genuinas entre subindicadores. Esta versión por permutación se prefiere a la
referencia original de Horn, con datos normales aleatorios, porque muchas columnas aquí están lejos de ser normales.

**Procedimiento.**

1. Permutar cada columna de forma independiente, ejecutar el PCA y registrar los valores propios, ordenados.
2. Repetir 1000 veces. Para cada posición (PC1, PC2, …) esto entrega una distribución de valores propios del ruido: `null_mean` es su promedio,
   el tamaño típico de ese componente cuando nada está relacionado, y `null_q95` el valor bajo el cual queda el 95% de las permutaciones.
3. Comparar cada componente real con el ruido **en la misma posición**, y conservarlo mientras supere `null_q95`.
4. Detenerse en la primera falla, de modo que solo se conserva la secuencia inicial. Para el clustering siempre se usan al menos dos
   componentes, para tener un plano sobre el cual trabajar; nunca fue necesario aplicar este mínimo.

| A-full | nivel: valor propio | nivel: media del ruido | nivel: ruido p95 | perfil: valor propio | perfil: ruido p95 |
|---|---:|---:|---:|---:|---:|
| PC1 | 35.8 | 9.2 | 10.1 | 10.5 | 7.5 |
| PC2 | 10.5 | 8.3 | 8.9 | 7.5 | 6.4 |
| PC3 | 6.8 | 7.6 | 8.1 | 6.6 | 5.7 |
| PC4 | 6.0 | 7.0 | 7.4 | 5.5 | 5.1 |

El ruido puro por sí solo produce un PC1 de alrededor de 9, cerca del 10% de la varianza, así que un "PC1 explica 10%" no significaría nada aquí.
El PC1 real de la vista de nivel es 3.5 veces eso. Las tablas completas están en `results/<configuración>_<vista>/parallel_analysis.csv`.

**Vista de perfil.** Restar el promedio de cada país elimina alrededor de un tercio de la varianza (A-full: 90.5 → 61.3) y deja la fila de
cada país con promedio exactamente cero. La referencia nula debe cumplir esas mismas dos condiciones. Por eso se permuta la matriz de perfil y
cada matriz permutada se vuelve a centrar por país. Permutar los puntajes originales y restar el nivel después conservaría la varianza que
los datos reales de perfil ya perdieron, y rechazaría casi todos los componentes de perfil. Cuatro componentes de perfil pasan la prueba,
con márgenes más estrechos que en la vista de nivel.

**Advertencias.**

* Después de un PC1 dominante, la prueba es **conservadora**. El PC1 real consume varianza que luego falta en PC3 y los componentes siguientes,
  mientras que los componentes del ruido no se reducen de la misma manera. PC3 y PC4 de la vista de nivel podrían contener algo de señal
  (I-full: 9.7 y 9.3 frente a 10.9 y 10.3), así que "dos componentes" es un conteo prudente.
* Permutar trata a los 20 países como intercambiables dentro de cada columna, lo que es razonable aquí.
* Cada carga es una correlación calculada sobre 20 países y puede moverse en torno a ±0.2 por azar, así que los bloques de subindicadores que
  apuntan en la misma dirección son más confiables que cualquier flecha aislada.

![Biplot, A-full nivel](figures/03_A-full_level_biplot.png)

**PC2 contrasta la estrategia e institucionalidad nacional de IA con las capacidades.** Las flechas muestran los 12 subindicadores más
asociados con el plano. Las marcas de temas de la estrategia (GOB.VIS) apuntan hacia arriba; I+D y adopción (investigación consistente,
desarrolladores de software, gobierno digital) apuntan hacia abajo. Cuba es el extremo del lado de la estrategia, seguida de El Salvador y
República Dominicana. Trinidad y Tobago, Paraguay, Panamá y Chile se inclinan hacia el lado de las capacidades. **Buena parte de este eje
es el patrón propio de Cuba** (estrategia fuerte, conectividad débil): excluir a Cuba cambia PC2 de forma sustancial, mientras que excluir
a Brasil no lo cambia (sección 6).

![Carga promedio por subdimensión, A-full nivel](figures/03_A-full_level_subdim_loadings.png)

Por subdimensión, todos los bloques cargan positivamente en PC1. En PC2, estrategia e institucionalidad (GOB.VIS +0.37) se oponen a
infraestructura (−0.32), datos (−0.35) y talento (−0.24).

Los datos imputados dan la misma estructura; el signo de PC2 es arbitrario y se invierte:

![Biplot, I-full nivel](figures/03_I-full_level_biplot.png)

**Vista de perfil.** Sin el nivel general, la varianza se reparte más (PC1 15–17%, 3–4 componentes sobre el ruido). El eje principal es otra
vez estrategia frente a capacidades, aquí la conectividad básica y su asequibilidad: cobertura 3G, latencia fija y costo de la banda ancha
fija y móvil. En los datos reales (A-full), el segundo eje es la **profundidad de la investigación** (investigación consistente en IA), que
separa a Brasil, Chile y Uruguay del resto.

![Grupos en el mapa de perfil, A-full](figures/04_A-full_profile_cluster_map.png)

Con los datos imputados (I-full), PC1 es el mismo eje de estrategia frente a conectividad, con el signo invertido (la estrategia ahora apunta
a la derecha). **PC2 es distinto.** Opone gobierno digital (IDA.ADO.07) y subindicadores de datos (FH.DAT) a la relevancia de la producción
de software (IDA.IDI.11), la productividad de investigadores (IDA.INV.03) y el dominio del inglés (FH.TAL.04, .05). La profundidad de la
investigación (IDA.INV.07) pasa a PC3. Cuba queda muy apartada en la esquina de estrategia/PC2. Esto corresponde a la baja congruencia de PC2
(0.52) reportada en la sección 5: los 40 subindicadores que existen solo en I cambian el segundo eje de la vista de perfil, mientras que el
primero se mantiene.

![Grupos en el mapa de perfil, I-full](figures/04_I-full_profile_cluster_map.png)

### 4. Grupos

| configuración | k elegido | k según gap | silueta Ward | Jaccard promedio | tamaños |
|---|---:|---:|---:|---:|---|
| A-full · nivel | 4 | 2 | 0.53 | 0.83 | 8/6/3/3 |
| A-pruned · nivel | 2 | 2 | 0.52 | 0.95 | 10/10 |
| I-full · nivel | 2 | 2 | 0.51 | 0.91 | 11/9 |
| I-pruned · nivel | 2 | 1 | 0.49 | 0.86 | 11/9 |
| A-full · perfil | 2 | 1 | 0.24 | 0.66 | 11/9 |
| A-pruned · perfil | 2 | 1 | 0.53 | 0.81 | 19/1 |
| I-full · perfil | 2 | 1 | 0.20 | 0.62 | 11/9 |
| I-pruned · perfil | 2 | 1 | 0.19 | 0.57 | 11/9 |

#### Vista de nivel: una división robusta por nivel general

En las cuatro configuraciones, los países se dividen en una **mitad superior** {ARG, BRA, CHL, COL, CRI, ECU, MEX, PER, URY} y una
**mitad inferior** {BOL, CUB, SLV, GTM, HND, JAM, PRY, TTO, VEN}. k-means coincide con Ward (ARI 0.62–1.00).

![Perfiles de grupo, I-full nivel](figures/04_I-full_level_cluster_profiles.png)

Las dos mitades difieren en todas las subdimensiones a la vez, como se espera de una división impulsada por PC1. La brecha es mayor en
vinculación internacional (GOB.VIN), adopción (IDA.ADO), datos (FH.DAT) y estrategia nacional (GOB.VIS).

**Países limítrofes:** República Dominicana (silueta negativa en A-full e I-full; se une a la mitad superior en ambas versiones depuradas)
y Panamá (mitad superior en I-pruned).

#### Una lectura más fina solo con datos reales: cuatro grupos

A-full alcanza su mejor silueta con k = 4 (0.53 frente a 0.50 con k = 2). El margen es pequeño y la regla gap prefiere 2, pero los cuatro grupos se pueden interpretar:

![Dendrograma, A-full nivel](figures/04_A-full_level_dendrogram.png)

![Perfiles de grupo, A-full nivel](figures/04_A-full_level_cluster_profiles.png)

| grupo | países | perfil | estabilidad (Jaccard) |
|---|---|---|---:|
| 3 · líderes | BRA, CHL, URY | sobre el promedio en todo, especialmente en adopción (+1.60), investigación e infraestructura | 0.92 |
| 2 · medio-alto | ARG, COL, CRI, ECU, MEX, PER | sobre el promedio y bastante parejo | 0.83 |
| 1 · bajo | BOL, GTM, HND, JAM, PAN, PRY, TTO, VEN | bajo el promedio en todo, más débil en estrategia nacional (−0.98) | 0.91 |
| 4 · estrategia por delante de las capacidades | CUB, SLV, DOM | sobre el promedio en estrategia (GOB.VIS +0.53), bajo en infraestructura (−0.76) y datos | 0.67 |

El grupo de estrategia es la **segunda división** del dendrograma: se separa de la mitad inferior antes de que los líderes se separen del grupo medio-alto.
Seguir los grupos desde k = 2 hasta k = 6 muestra el orden en que se dividen:

![Pertenencia según k, A-full nivel](figures/04_A-full_level_membership_by_k.png)

El bootstrap muestra que los grupos de líderes, medio-alto y bajo son sólidos. El grupo de estrategia mantiene juntos a Cuba y El Salvador,
mientras que República Dominicana se mueve a menudo al grupo medio-alto:

![Co-pertenencia bootstrap, A-full nivel](figures/04_A-full_level_comembership.png)

El grupo está anclado en Cuba. Sin Cuba, República Dominicana se une al grupo medio-alto y El Salvador queda solo (sección 6).

#### Vista de perfil: un gradiente, no grupos

El estadístico gap prefiere **k = 1** en todas las corridas de perfil, las siluetas son 0.19–0.24 y el Jaccard ronda 0.6. La división con
k = 2 igual tiene un contenido interpretable, el mismo contraste entre estrategia y capacidades de PC2: relativamente más fuertes en estrategia
{ARG, BRA, COL, CRI, CUB, ECU, SLV, PER, DOM}, frente a relativamente más fuertes en capacidades {BOL, CHL, GTM, HND, JAM, MEX, PAN, PRY, TTO, URY, VEN}.
Conviene leerla como una posición a lo largo de un continuo. En A-pruned, Cuba sola se separa de todos los demás (19/1).

![Perfiles de grupo, A-full perfil](figures/04_A-full_profile_cluster_profiles.png)

### 5. Datos reales frente a imputados, completos frente a depurados

**Qué mide A → I.** Los 86 subindicadores de A no tienen celdas imputadas, así que son idénticos en I. La diferencia entre A e I es el efecto de
**agregar los 40 subindicadores que tienen vacíos**: variables nuevas y sus valores imputados, en conjunto.

| comparación | disparidad de Procrustes | ρ(desplazamiento, celdas imputadas) | congruencia PC1 | congruencia PC2 |
|---|---:|---:|---:|---:|
| A-full → I-full · nivel | 0.035 | −0.23 | 0.998 | 0.949 |
| A-pruned → I-pruned · nivel | 0.035 | 0.01 | 0.999 | 0.962 |
| A-full → A-pruned · nivel | 0.029 | 0.03 | 0.996 | 0.940 |
| I-full → I-pruned · nivel | 0.022 | 0.13 | 0.998 | 0.955 |
| A-full → I-full · perfil | 0.224 | 0.14 | 0.857 | 0.521 |
| A-pruned → I-pruned · perfil | 0.101 | 0.13 | 0.798 | 0.627 |

Disparidad: 0 = mapas idénticos, 1 = sin relación. Congruencia: > 0.95 mismo componente, 0.85–0.95 similar, < 0.85 distinto.

![Procrustes, A-full a I-full nivel](figures/05_procrustes_A-full_level.png)

* **Vista de nivel: la imputación apenas cambia el panorama.** Los mapas alineados son casi iguales y los componentes conservan su significado.
* **Cuánto se mueve un país no depende de cuánto de su fila está imputado.** Venezuela y El Salvador son los que más se mueven (alrededor de 0.07),
  pero Costa Rica, con una sola celda imputada, se mueve casi lo mismo. Cuba, con 34 celdas imputadas, se mantiene en el extremo de la estrategia.

![Desplazamiento frente a celdas imputadas, vista de nivel](figures/05_displacement_vs_imputed_level.png)

* **Con un k = 2 común, las particiones coinciden:** A-full e I-full son idénticas (ARI 1.00). Las versiones depuradas difieren solo en
  República Dominicana (ambas) y Panamá (I-pruned). La matriz de abajo compara cada corrida con su propio k elegido, así que A-full (k = 4) parece menos similar de lo que es.

![ARI entre corridas](figures/05_ari_between_runs.png)

* **La depuración cambia aún menos** (disparidad 0.02–0.03 en la vista de nivel).
* **La vista de perfil es más sensible.** Los 40 subindicadores agregados son en su mayoría de FH e IDA, así que desplazan el equilibrio de cada
  país entre estrategia y capacidades. Los grupos de perfil ya no tenían respaldo, así que estos resultados siguen siendo exploratorios.

### 6. ¿Hay países individuales que determinen los resultados? Excluyendo a Cuba y a Brasil

Cuba y Brasil están entre los países que con más frecuencia quedan lejos de todos los demás, a más de 3 desviaciones estándar del promedio.
En A-full esto ocurre en 5 subindicadores para Cuba y 4 para Brasil (Uruguay también tiene 5); en I-full, en 5 para Cuba y 7 para Brasil, el máximo.
Algunos de estos valores llegan a 4.3 desviaciones estándar, cerca del máximo de √19 ≈ 4.36 posible con 20 países (un país en un extremo y
los otros 19 empatados en el otro).
Cada país se eliminó **antes** de la estandarización, y los otros 19 pasaron por la misma cadena: z-scores, PCA, análisis paralelo
y clustering de Ward. La corrida reducida se compara luego con la corrida completa sobre los países que comparten. Esto se hizo para A-full e
I-full, en ambas vistas; la estabilidad bootstrap no se recalcula. Código: [`notebooks/06_leave_one_out.ipynb`](notebooks/06_leave_one_out.ipynb);
tablas en [`results/leave_one_out/`](results/leave_one_out/).

![Excluir un país: congruencia de las cargas](figures/06_loo_congruence.png)

| corrida | país excluido | PCs sobre el ruido | congruencia PC1 | congruencia PC2 | PC2 explicado | disparidad de Procrustes | grupos frente a los 20 (ARI) |
|---|---|---:|---:|---:|---:|---:|---:|
| A-full · nivel | ninguno | 2 | — | — | 11.5% | — | — |
| A-full · nivel | Cuba | 2 | 0.996 | **0.75** | 9.7% | 0.028 | 0.90 |
| A-full · nivel | Brasil | 2 | 0.997 | 0.997 | 11.9% | 0.001 | 1.00 |
| I-full · nivel | ninguno | 2 | — | — | 10.2% | — | — |
| I-full · nivel | Cuba | 2 | 0.996 | **0.54** | 8.4% | 0.081 | 0.79 |
| I-full · nivel | Brasil | 2 | 0.997 | 0.977 | 10.4% | 0.004 | 1.00 |
| A-full · perfil | Cuba | 4 | **0.78** | 0.83 | 12.7% | 0.112 | 0.60 |
| A-full · perfil | Brasil | **3** | 0.995 | 0.88 | 12.4% | 0.066 | 0.79 |
| I-full · perfil | Cuba | 4 | **0.74** | **0.45** | 11.8% | 0.328 | 1.00 |
| I-full · perfil | Brasil | **3** | 0.92 | 0.88 | 12.4% | 0.018 | 0.04 |

La congruencia compara las cargas con la corrida completa (> 0.95 el mismo eje, < 0.85 uno distinto). El ARI compara los grupos con el k de
la corrida completa sobre los 19 países compartidos. Con los 20 países, 4 componentes de perfil pasan la prueba en ambas configuraciones.

**PC1 no depende de ninguno de los dos países.** Sus cargas mantienen una congruencia de 0.996 o más en la vista de nivel, y los puntajes en
PC1 de los países compartidos se correlacionan en 1.000 con la corrida completa. El factor de nivel general, y el ordenamiento que implica,
no es un efecto de valores atípicos.

**Brasil casi no tiene influencia,** aunque es el país más extremo en varios subindicadores. Sus valores extremos apuntan en la misma
dirección que el factor común: Brasil es líder en lo que los líderes hacen bien, así que no crea una dirección propia. Sin Brasil, los grupos
de la vista de nivel son idénticos (ARI 1.00), y Chile y Uruguay siguen formando el grupo líder.

**Cuba determina el PC2 de la vista de nivel.** Con los 20 países, PC2 opone la estrategia (GOB.VIS) a la conectividad básica: cobertura 3G
(FH.INF.02), latencia fija (FH.INF.05, donde Cuba está 4.3 desviaciones estándar bajo el promedio) y asequibilidad de la banda ancha
(FH.INF.12, .13). Sin Cuba:

* **A-full:** el lado de la estrategia se mantiene, ahora encabezado por los mecanismos de evaluación (GOB.VIS.03) y las iniciativas legales
  (GOB.REG.01). El lado de la conectividad desaparece, y la estrategia se opone a una mezcla de infraestructura, talento e investigación
  (publicaciones e investigadores en IA, proporción de desarrolladores de software).
* **I-full:** PC2 se convierte en un eje distinto. El dominio del inglés y el talento (FH.TAL.04, .05, .14, .15), encabezados por Trinidad y
  Tobago y Jamaica, se oponen a la gobernanza. Los puntajes de inglés de esos dos países se asignaron manualmente (sección 1), así que este eje
  descansa en parte sobre valores imputados.

![A-full nivel sin Cuba](figures/06_A-full_level_without_CUB_cluster_map.png)

**El grupo *estrategia por delante de las capacidades* está anclado en Cuba.** En A-full con k = 4, República Dominicana se une al grupo
medio-alto y El Salvador queda solo; los otros tres grupos no cambian. En I-full con k = 2, solo República Dominicana cambia de lado, y ya
era el país menos estable.

![I-full nivel sin Cuba](figures/06_I-full_level_without_CUB_cluster_map.png)

**Vista de perfil: Cuba define incluso el eje principal.** Su propio perfil, con la estrategia muy por delante de la conectividad, es lo
bastante extremo como para definir buena parte de PC1 (congruencia 0.74–0.78 sin Cuba), y el PC2 de I-full se convierte en un eje distinto
(0.45). Sin Brasil, un componente de perfil menos supera el análisis paralelo, pero la profundidad de la investigación (IDA.INV.07) se
mantiene como eje gracias a Chile y Uruguay. Los grupos de perfil se reordenan (ARI de hasta 0.04), tal como anticipaba la regla gap:
los perfiles forman un gradiente, así que cualquier división en 2 grupos es arbitraria.

**Cómo leer los resultados anteriores a la luz de esto:**

* *PC1 = nivel general* y la *división superior/inferior* son sólidos.
* *PC2 = estrategia frente a capacidades* es real en su lado de la estrategia, pero su lado de la conectividad es en gran parte Cuba. Se
  describe mejor como el patrón de un país que como una dimensión que organiza a toda la región.
* El grupo *estrategia por delante de las capacidades* se lee mejor como **Cuba más dos países limítrofes** (El Salvador y República Dominicana).
* El patrón de Cuba es información genuina, y Cuba se mantiene en todos los análisis. Lo importante es saber qué resultados descansan sobre él.

---

## Estructura del repositorio

```
data/raw/            libro de Excel original (sin cambios)
data/processed/      codebook, puntajes enmascarados e imputados, las cuatro matrices de configuración
src/ilia_explore/    data.py · pruning.py · pca.py · clustering.py · pipeline.py · influence.py · plots.py
notebooks/           01_data_and_missingness · 02_correlation_pruning · 03_pca · 04_clustering · 05_real_vs_imputed
                     06_leave_one_out
figures/             todas las figuras en PNG, con prefijo según número de notebook y configuración
results/             tablas detrás de cada figura; una carpeta por configuración y vista, además de pruning/, comparisons/ y leave_one_out/
```

Este documento muestra una selección de figuras; [`figures/`](figures/) contiene las 103, incluidas todas las configuraciones y vistas.

## Reproducción

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
cd notebooks
for f in 0*.ipynb; do ../.venv/bin/jupyter nbconvert --to notebook --execute --inplace "$f"; done
```

Los notebooks deben ejecutarse en orden (cada uno lee lo que escribió el anterior). Todos los pasos aleatorios tienen semilla fija, así que los
resultados son idénticos entre ejecuciones. El notebook 04 tarda unos 4 minutos por el bootstrap.
