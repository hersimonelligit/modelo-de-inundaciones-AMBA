# ¿Adónde va el agua en un diluvio? Zonas inundables de CABA y el AMBA

Modelo físico de dónde se junta el agua de lluvia, armado solo con datos oficiales del relieve y de la red de drenaje. Las inundaciones observadas se usan recién al final, para validar.

## Regla anti-fuga

Los datos de inundaciones observadas no se usan para construir, calibrar ni ajustar el modelo, y tampoco se miran durante el desarrollo. Incluye:
- imágenes de radar Sentinel-1 de eventos;
- reclamos al 147 por anegamiento;
- mapas oficiales de riesgo hídrico;
- fotos y notas de tormentas históricas.

Cada parámetro se fija desde bibliografía o datos de diseño, con la fuente documentada. La comparación con lo observado es la última fase, y sus resultados se reportan tal como salgan.

Las cuencas y los arroyos entubados del GCBA sí se usan como insumos y controles de sentido común. Describen la red de drenaje, no dónde se inundó.

## Fases

1. **Relieve** (`relieve.py`): grilla del terreno a 5 m, interpolada desde las curvas de nivel oficiales. ✅ CABA
2. **Llenado y rebalse** (`llenado.py`, `inundacion.py`): para una lluvia de P mm, el agua se junta en los pozos del terreno, se rebalsa al pozo vecino cuando se llena y se fusiona con él (*Fill-Spill-Merge*). Salen mapas de profundidad y las cotas de cada lámina de agua. ✅ CABA, caso estático
3. **Pérdidas**: lo que absorbe el suelo (número de curva SCS, según cobertura) y lo que se llevan los desagües pluviales (capacidad de diseño, como parámetro).
4. **Validación** (`validacion.py`): comparación con reclamos al 147 y con la prensa de cada evento. ✅ primera pasada
5. **Mapa interactivo**.

## Fase 1: relieve de CABA

![Relieve de CABA](figuras/relieve_caba.png)

**Insumo**: curvas de nivel del GCBA cada 1 m, de 0 a 26 m (BA Data, "Elevación terreno"). Vienen en Gauss-Krüger BsAs (Campo Inchauspe) y se reproyectan a UTM 21S. La reproyección se verificó contra el límite de la ciudad: coinciden.

**Método**: interpolación lineal entre las dos curvas que encierran cada píxel, según la distancia a cada una. No se usa una triangulación (TIN), que deja mesetas planas en los fondos de valle. Las zonas encerradas por una sola curva son pozos o lomas, y se distinguen según hacia dónde sube el terreno del otro lado. Adentro se supone un cono de 0,5 m de profundidad o altura (`PROF_CERRADA`), porque la curva no dice cuánto. Ese supuesto se va a variar en la fase 2.

**Control** (detalle en `datos/relieve_caba.json`):
- **Validación cruzada**: se rehízo el relieve sin las curvas de cota impar, o sea con equidistancia de 2 m, y se comparó contra esas curvas omitidas. Error: RMSE 0,38 m, sesgo 0,01 m, 95 % de los píxeles con error menor a 0,77 m. Con todas las curvas (1 m) el error esperable es del orden de la mitad.
- **Sentido común**: las divisorias de las cuencas oficiales corren por las lomas del relieve, y el Maldonado, el Vega y el Medrano por el fondo de sus valles.
- **Cobertura**: 93 % de CABA. A más de 250 m de toda curva no se interpola: son los rellenos costeros (Aeroparque, Reserva, Puerto Madero) y partes de la costa del Riachuelo.

**Limitaciones conocidas**:
- Con curvas cada 1 m no se ven depresiones de menos de 1 m. En una ciudad tan plana, esas depresiones importan para inundaciones de calle.
- La franja costera tiene curvas cortadas en el original: el 23 % de CABA queda en una zona donde la interpolación es menos confiable. Ver la distancia a la curva más cercana en `datos/distancia_curva_5m.tif`.
- Las cuencas del Maldonado, el Medrano y el Cildáñez nacen en la Provincia, donde estas curvas no llegan. Para el AMBA hace falta el MDT de 5 m del IGN (bloques "AMBA 1.1-1.3"). El IGN lo entrega a pedido, por mail (ver más abajo).

![Alturas del terreno](figuras/alturas_caba.png)

## Fase 2: dónde se junta el agua (llenado y rebalse)

**Escenario:** cae toda la lluvia de golpe y no hay desagües ni infiltración. El agua escurre, llena los pozos, rebalsa al pozo vecino y finalmente sale de la ciudad por el río, el Riachuelo o el límite con la Provincia. Es el peor caso estático: dice dónde termina quieta el agua, no cuándo ni cuánto tiempo se queda.

**Lluvias simuladas.** Son totales de tormentas que inundaron la ciudad. Solo se usa el total de lluvia, como dato de entrada:

| lluvia | evento | fuente |
|---|---|---|
| 125 mm | 12/3/2024 | Aeroparque, igualó el récord diario de 1994 ([La Nación](https://www.lanacion.com.ar/sociedad/se-batio-hoy-un-record-cuanta-lluvia-cayo-en-la-ciudad-nid12032024/)) |
| 159 mm | 1-2/4/2013 | Observatorio Central, 24 h ([SMN, boletín abril 2013](https://repositorio.smn.gob.ar/bitstream/handle/20.500.12160/1937/0004CL2013.pdf)) |
| 300 mm | 30-31/5/1985, "lluvia del siglo" | más de 300 mm en el evento ([Meteored](https://www.meteored.com.ar/noticias/actualidad/aniversario-de-la-lluvia-del-siglo-mas-de-300-mm-sobre-buenos-aires.html)) |

![159 mm](figuras/inundacion_159mm.png)

![Comparación](figuras/inundacion_comparacion.png)

### Resultado

| lluvia | área con más de 10 cm | área con más de 50 cm | profundidad máxima | lluvia que queda en la ciudad |
|---|---|---|---|---|
| 125 mm | 4,4 km² (2,1 % de CABA) | 0,54 km² | 1,8 m | 5,8 % |
| 159 mm | 4,4 km² | 0,56 km² | 1,8 m | 4,6 % |
| 300 mm | 4,5 km² | 0,61 km² | 1,8 m | 2,5 % |

**Los pozos de CABA se llenan con unos 50-75 mm; más lluvia ya no agranda casi nada la zona con agua quieta.**
- La ciudad tiene muy poca capacidad de almacenamiento en depresiones cerradas: entre 1,1 y 1,8 hm³, según el supuesto sobre los pozos encerrados.
- Con 300 mm, el 97 % del agua sale escurriendo hacia el río y el Riachuelo.

Esto dice algo físico importante. En este modelo, 125 mm y 300 mm se parecen mucho. En la realidad no se parecen. Entonces las inundaciones de CABA no se explican por agua que queda atrapada en pozos. Se explican por agua que corre por los valles de los arroyos entubados más rápido de lo que la red la puede sacar. Eso necesita un modelo dinámico, con tiempos, caudales y la capacidad de los desagües. Es el siguiente paso.

![Área inundada vs lluvia](figuras/inundacion_vs_lluvia.png)

**Sensibilidad al supuesto de los pozos encerrados por una sola curva.** La curva no dice qué tan hondos son.

| profundidad supuesta | área con agua a 159 mm | almacenamiento máximo |
|---|---|---|
| 0 m (planos) | 3,3 km² | 1,1 hm³ |
| 0,5 m (por defecto) | 4,4 km² | 1,4 hm³ |
| 1 m | 4,5 km² | 1,7 hm³ |

La saturación aparece en los tres casos. El área cambia en alrededor de un 25 %.

**Verificación del algoritmo** (`test_llenado.py`, 5 pruebas):
- Relieves sintéticos con respuesta conocida: un pozo guarda su lluvia; un pozo lleno rebalsa justo a la cota del collado; dos pozos se fusionan en un único lago; una salida al borde limita el nivel.
- Relieves al azar, en los que se exige que cada lago tenga superficie horizontal, que ningún borde seco quede por debajo del agua y que el volumen se conserve exactamente.

### Limitaciones de la fase 2

- **Sin tiempos:** no ve el agua que corre por las calles ni la que se acumula transitoriamente porque los desagües no dan abasto.
- **Sin aporte de la Provincia:** las cuencas del Maldonado, el Medrano y el Cildáñez reciben agua de afuera de CABA, y acá no entra.
- **Huecos sin dato que funcionan como salidas:** los rellenos costeros y los huecos sin curvas absorben el agua como si fueran el río. Eso subestima el agua cerca de la costa.
- **Depresiones chicas invisibles:** las de menos de 1 m de profundidad (bocacalles, bajos de un par de cuadras) no aparecen en curvas cada 1 m.
- **Sin validación:** todavía no se comparó con inundaciones observadas. Eso queda para la fase 4 (ver la regla anti-fuga).

## Extensión al conurbano: CABA + primer cordón + La Matanza (relieve interino)

El conurbano se inunda más que CABA, y además tiene bajos reales: planicies del Matanza y del Reconquista, y zonas como Virrey del Pino. El modelo estático debería decir más ahí que en la ciudad.

**Dominio:**
- Partidos: Vicente López, San Isidro, San Martín, Tres de Febrero, Hurlingham, Morón, Ituzaingó, La Matanza (completa), Lomas de Zamora, Lanús, Avellaneda, Quilmes, Almirante Brown, Esteban Echeverría y Ezeiza.
- Más CABA y un borde de 1,5 km.
- Unos 2.000 km², en una grilla de 15 m (8,3 millones de celdas).

### El relieve: oficial pedido, FABDEM mientras tanto

El dato oficial es el **MDT 5 m aerofotogramétrico del IGN** (bloques AMBA 1.1-1.3). No se descarga: el buscador del IGN remite a un pedido por mail. El borrador del pedido está en [`pedido_mdt_ign.md`](pedido_mdt_ign.md), con la lista de las 45 hojas que cubren el dominio en `datos/ign/hojas_dominio.csv`. Cuando lleguen:
1. Guardar los archivos en `datos/ign/`.
2. Correr `python relieve_amba.py`: primero compara contra el relieve oficial de CABA, para ver si trae edificios o un corrimiento de datum vertical.
3. Correr `python inundacion_amba.py`: toma la fuente IGN automáticamente.

Mientras tanto se usa **FABDEM** (Hawker et al. 2022): el Copernicus GLO-30 al que se le quitaron edificios y árboles con aprendizaje automático. No es oficial, y su licencia es solo para uso no comercial. Se baja únicamente la hoja S35W059 (14 MB), leyéndola dentro del zip remoto por rangos HTTP.

Comparación con el relieve oficial dentro de CABA:

| | Copernicus − GCBA | FABDEM − GCBA |
|---|---|---|
| sesgo | +5,6 m | +2,4 m |
| RMSE | 7,1 m | 3,6 m |
| RMSE relativo en 1 km (lo que decide hacia dónde corre el agua) | 3,0 m | 1,5 m |
| correlación | | 0,94 |
| RMSE relativo en 1 km, solo comunas de casas bajas (4, 7-12) | 2,0 m | **0,9 m** |

![FABDEM vs oficial](figuras/relieve_amba_fabdem_vs_caba.png)

FABDEM todavía deja restos de edificios altos (errores de +6 m en el centro), pero en barrios de casas bajas, que es como es casi todo el conurbano, el error baja a menos de 1 m. Alcanza para ver los bajos grandes. No alcanza para la escala de una cuadra. El Copernicus crudo daba 380 km² de "lagunas" que eran manzanas rodeadas de edificios, y queda solo como prueba de que el proceso corre (`figuras/*_copernicus.png`, sellados PROVISORIO).

### Resultado con FABDEM (interino)

![159 mm en el conurbano](figuras/inundacion_amba_159mm_fabdem.png)

| lluvia | área con más de 10 cm | lluvia que queda en el dominio | volumen guardado |
|---|---|---|---|
| 125 mm | 115 km² | 36 % | 85 hm³ |
| 159 mm | 117 km² | 29 % | 87 hm³ |
| 300 mm | 119 km² | 17 % | 94 hm³ |

Área con más de 10 cm de agua, por partido, con 159 mm:

| partido | km² |
|---|---|
| La Matanza | 25,9 |
| Ezeiza | 20,3 |
| Quilmes | 15,5 |
| CABA | 12,8 |
| Esteban Echeverría | 7,9 |
| Lomas de Zamora | 7,3 |
| Avellaneda | 5,1 |
| Almirante Brown | 3,2 |
| resto (8 partidos) | < 2,5 cada uno |

**Lectura:**
- **El agua se junta donde el terreno es bajo de verdad**: la planicie del Matanza entre Laferrere, González Catán y Virrey del Pino; los bajos de Ezeiza y Esteban Echeverría; y la franja costera de Quilmes y Avellaneda. El primer cordón norte y oeste (Vicente López, Morón, San Martín) casi no retiene agua.
- **También acá los pozos se llenan antes de los 125 mm.** Entre 125 y 300 mm el área crece solo un 3 %. Lo que cambia es cuánta agua sale hacia los ríos. La capacidad de almacenamiento del conurbano (unos 90 hm³) es 60 veces la de CABA.
- **Virrey del Pino** ([recorte](figuras/inundacion_amba_matanza_fabdem.png)): el centro de la localidad queda seco, pero hay láminas de más de 2 m a 1-3 km al este, sobre el valle del Matanza. Es una zona de bajos anegables junto al río, no una ciudad dentro de un pozo.
- **Control interno**: con FABDEM, CABA da 12,8 km² con agua; con el relieve oficial daba 4,4 km². El exceso viene de los restos de edificios. En el conurbano, que tiene menos edificios altos, el error debería ser menor, pero hay que esperar el relieve del IGN para cuantificarlo.

![Virrey del Pino y La Matanza sur](figuras/inundacion_amba_matanza_fabdem.png)

### Limitaciones del conurbano

- **Relieve interino**: FABDEM tiene alrededor de 1 m de error relativo. Pozos de menos de 1 m pueden ser falsos o no verse. Las figuras salen selladas como INTERINO.
- **Cuenca alta afuera**: la cuenca alta del Matanza (Cañuelas, Marcos Paz, General Las Heras) queda fuera del dominio. El agua que viene de río arriba no entra al modelo, y para Virrey del Pino eso importa.
- **Estático**: igual que en CABA, no hay tiempos, desagües ni infiltración.
- **Sin validación**: todavía no se comparó con inundaciones observadas (regla anti-fuga).

## Fase 4: comparación con inundaciones reales

Es lo primero del proyecto que mira datos observados. El modelo quedó fijo antes, y el diseño de la comparación (fuentes, radio, umbral y métricas) quedó escrito en `validacion.py` antes de cruzar nada. Los resultados van tal como salieron.

**Qué datos observados hay:**
- **12/3/2024 en CABA:** reclamos al 147 por "calle anegada" o "destape de sumideros", ingresados entre el 12 y el 14 de marzo (BA Data, SUACI 2024): 204 reclamos, 173 dentro del área con relieve.
- **2/4/2013 en CABA:** el SUACI 2013 publicado es una muestra de 3.300 reclamos y no tiene ninguno de pluviales. Se usan las 6 esquinas anegadas que nombra la prensa del día, geocodificadas con USIG.
- **12/3/2024 en el conurbano:** solo hay localidades nombradas en la prensa.
- **Satélite:** Sentinel-1 no pasó sobre el AMBA entre el 10 y el 22 de marzo de 2024. En 2013 y 1985 todavía no existía.
- **1985:** no hay datos espaciales.

**Métrica:** profundidad máxima modelada a menos de 100 m del punto. Cuenta como acierto si es de 10 cm o más.

![Validación CABA](figuras/validacion_caba.png)

### CABA, 12/3/2024 (125 mm, relieve oficial)

| | acierto (IC 95 %) |
|---|---|
| reclamos del evento | **20,8 %** (15-27 %) |
| reclamos de pluviales de días normales | 10,1 % (8-12 %) |
| puntos al azar en CABA | 12,2 % (12-13 %) |

- **Ganancia:** el modelo acierta 1,7 veces más que el azar y 2,1 veces más que los reclamos de días normales.
- **AUC:** 0,56 contra el azar y 0,56 contra los días normales.
- **Por barrio:** los reclamos por km² y la fracción del barrio con agua modelada tienen Spearman ρ = 0,40 (p = 0,005, 48 barrios).

### CABA, 2/4/2013 (159 mm)

**El modelo no predice agua quieta en ninguna de las 6 esquinas** (0/6): Cabildo y Blanco Encalada, el viaducto Carranza, Cramer y Elcano, Álvarez Thomas y La Pampa, Libertador y Campos Salles, Juan B. Justo y San Martín. Las seis están sobre los valles de los arroyos entubados Vega, Medrano y Maldonado.

### Conurbano, 12/3/2024 (125 mm, FABDEM interino)

Percentil de cada localidad nombrada por la prensa entre las 208 localidades del dominio, según la fracción con agua modelada en un radio de 2 km:

| localidad | percentil |
|---|---|
| Gerli | 79-86 |
| Valentín Alsina | 83 |
| Lanús Este | 71 |
| Ramos Mejía | 54 |
| Lanús Oeste | 43 |
| Morón | 9 |

La zona de Lanús y el Riachuelo queda arriba de la mediana. Morón no: ahí la prensa reportó la lluvia más intensa (80-120 mm en pocas horas), no un bajo.

### Lectura

- **El modelo estático tiene señal, pero débil.** Donde predice agua quieta hay el doble de reclamos de lo esperable, y el orden de los barrios coincide moderadamente. Pero la mayoría de los anegamientos reales (79 % de los reclamos y 6 de 6 esquinas en 2013) ocurren donde el modelo no deja agua.
- **Eso confirma lo que la fase 2 anticipaba.** En CABA el agua no se inunda por quedar atrapada en pozos. Se inunda porque corre por los valles de los arroyos entubados y la red no da abasto. Las esquinas de 2013 están todas en esos valles. El siguiente modelo tiene que ser dinámico, o al menos tener en cuenta la acumulación de flujo.
- **Sesgos de los datos observados:**
  - Los reclamos al 147 miden quién reclama, y "destape de sumideros" también aparece sin inundación (de ahí la base de control).
  - Barracas concentra 40 reclamos alrededor de unos pocos puntos.
  - La prensa nombra lo noticioso, no una muestra.
  - En el conurbano la comparación es solo cualitativa.

### Conurbano: frecuencia de agua observada por radar en 12 lluvias (`validacion_amba.py`)

En CABA casi no hay inundaciones, así que la validación que importa es la del conurbano. Ahí no hay reclamos georreferenciados, así que la idea fue **promediar las zonas con agua en muchas lluvias distintas** y comparar ese promedio con la simulación.

**Cómo se eligieron los eventos (sin mirar mapas de inundación):**
- Lluvia diaria de la reanálisis ERA5 (Open-Meteo), promedio de 4 puntos del dominio.
- Evento: toda pasada de Sentinel-1 con 50 mm o más en los 3 días anteriores.
- Referencia: una pasada seca de la misma órbita, dentro de los 48 días previos.
- Resultado: 16 eventos entre 2016 y 2025.

**Agua nueva:** VV < −18 dB y una caída de más de 3 dB respecto de la referencia. Se excluye el agua permanente. Son umbrales estándar, no se ajustaron.

**Control de calidad posterior a la primera corrida:** la primera figura mostró una franja falsa en el borde de una pasada que cubría el 8 % del dominio. Por eso se descartaron los eventos con menos de la mitad de cobertura (quedan 12) y se recortaron 500 m del borde de cada imagen. Es un control de la observación: el modelo y las métricas no cambiaron. La corrida sin control queda en `datos/validacion_amba_sin_control.json`.

![Validación conurbano](figuras/validacion_amba.png)

| métrica (simulación de 159 mm, FABDEM) | sin control | con control |
|---|---|---|
| AUC por píxel, modelo | 0,57 | **0,80** |
| AUC por píxel, "cuanto más bajo, más agua" | 0,47 | 0,74 |
| ganancia: P(agua observada \| modelo con agua) / P(agua observada) | 2,8 | **9,5** |
| Spearman por localidad (208, radio 2 km) | 0,36 | **0,37** (p < 10⁻⁷) |
| Spearman por partido o comuna (41) | 0,36 | 0,38 (p = 0,015) |

**Lectura:**
- **En el conurbano, el modelo estático sí acierta.** Donde simula agua, el radar la ve 9,5 veces más seguido que en promedio. Y el modelo le gana a la referencia ingenua de "lo más bajo se inunda" (AUC 0,80 contra 0,74): el llenado y rebalse aporta algo más que la altura del terreno.
- **El radar ve poca agua:** entre 0,05 y 1,3 km² por evento, contra los aproximadamente 117 km² que simula el modelo. Hay tres razones:
  1. el satélite pasa 1 a 3 días después de la lluvia, y para entonces mucha agua ya escurrió o se infiltró;
  2. el radar no ve agua entre edificios;
  3. el modelo es un peor caso sin desagües ni infiltración.
  Por eso la comparación sirve para ver **dónde** se junta el agua, no **cuánta** hay.
- **Dónde se ve agua repetida:** en la planicie del Matanza (Virrey del Pino, Ezeiza), en Villa Riachuelo y Villa Soldati, y en Villa Fiorito. Son zonas que el modelo también marca.
- **Contraste con CABA:** allá la AUC fue 0,56, porque en la ciudad el agua corre por los valles entubados. En el conurbano, en cambio, se queda en los bajos.

## Uso

```
pip install -r requirements.txt
python datos.py                     # baja curvas, cuencas, arroyos y barrios a ./datos
python relieve.py                   # relieve a 5 m y validación cruzada (~1-2 min)
python relieve.py --prof-cerrada 0 --sufijo _pc00 --sin-validacion    # variantes para
python relieve.py --prof-cerrada 1 --sufijo _pc10 --sin-validacion    # la sensibilidad
python inundacion.py                # lluvias, barrido y mapas (~5 min)
python -m pytest test_llenado.py    # pruebas del algoritmo

# conurbano
python datos_amba.py                # partidos, localidades y ríos (IGN, WFS) + Copernicus y FABDEM
python relieve_amba.py              # relieve a 15 m de cada fuente disponible y comparación con CABA
python inundacion_amba.py           # lluvias y mapas con el mejor relieve: IGN > FABDEM > Copernicus (~1 min)
python inundacion_amba.py copernicus   # forzar una fuente

# validación (fase 4: única parte que mira datos observados)
python validacion.py                # CABA: requiere datos/observado/suaci_2024.csv (BA Data, 160 MB)
python validacion_amba.py           # conurbano: baja ~1,3 GB de Sentinel-1 (VV, 20 m) la primera vez
```

## Fuentes

| qué | fuente |
|---|---|
| curvas de nivel cada 1 m | GCBA, BA Data, [Elevación terreno](https://data.buenosaires.gob.ar/dataset/elevacion-terreno) |
| cuencas hidrográficas | GCBA, BA Data, [Cuencas](https://data.buenosaires.gob.ar/dataset/cuencas) |
| arroyos entubados y aliviadores | GCBA, BA Data, [Arroyos](https://data.buenosaires.gob.ar/dataset/arroyos) |
| límite de CABA (barrios) | GCBA, BA Data |
| partidos, localidades, cursos de agua | IGN, servicio WFS (wms.ign.gob.ar) |
| relieve del conurbano (oficial, pedido) | IGN, MDT 5 m aerofotogramétrico, bloques AMBA 1.1-1.3, a pedido por mail |
| reclamos al 147 (validación) | GCBA, BA Data, [Sistema Único de Atención Ciudadana](https://data.buenosaires.gob.ar/dataset/sistema-unico-atencion-ciudadana) 2024 |
| esquinas anegadas 2/4/2013 (validación) | [Diario de Cuyo/DyN, 2/4/2013](https://diariodecuyo.com.ar/argentina/Buenos-Aires-tras-las-lluvias-hay-barrios-inundados-y-sin-luz-20130402-0031.html), geocodificadas con USIG |
| localidades afectadas 12/3/2024 (validación) | [Meteored](https://www.meteored.com.ar/noticias/actualidad/temporal-graves-inundaciones-buenos-aires-alerta-naranja-un-muerto-ezeiza-aeroparque-lluvias-valentin-alsina.html), [Montevideo Portal](https://www.montevideo.com.uy/Noticias/Intensas-lluvias-en-Buenos-Aires-inundaciones-muertes-arboles-caidos-y-personas-nadando-uc882289) |
| lluvia diaria para elegir eventos | ERA5 vía [Open-Meteo](https://open-meteo.com/) |
| agua observada por radar (validación) | Sentinel-1 RTC, Microsoft Planetary Computer |
| relieve interino | FABDEM V1-2 (Hawker et al. 2022, *Environ. Res. Lett.* 17 024016), Universidad de Bristol, licencia CC BY-NC-SA 4.0 |
| relieve provisorio (solo pruebas) | Copernicus GLO-30 DEM, vía Microsoft Planetary Computer |
