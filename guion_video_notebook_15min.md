# Guion de Video (15 Minutos en 3 Bloques Continuos): Recorrido del Notebook

**Proyecto:** Reducción de artefactos oculares en el EEG de polisomnografía durante el sueño REM mediante descomposición en valores singulares (SVD)  
**Entrega:** Metodología de la Investigación, tercera entrega (Resultados), UDFJC  
**Notebook en pantalla:** `prueba_concepto_svd_rem.ipynb` (`github.com/Nicolxsy/ponencia-svd-rem-eeg`)  
**Duración objetivo:** **15:00 minutos** (rango válido: 14:00 a 16:00)

---

## Logística rápida antes de grabar

1. **Grabar en 3 clips continuos (recomendado):** cada integrante abre el mismo notebook ya ejecutado (en Google Colab o Jupyter local) con el zoom del navegador en **125% o 133%** y graba su bloque completo entre **4:40 y 5:20 minutos**. Luego unen los 3 videos en Clipchamp, CapCut o DaVinci.
2. **Ritmo de lectura:** lean a velocidad normal de conversación (~140 palabras por minuto). Cada bloque tiene alrededor de 680 palabras para cuadrar **5:00 minutos** exactos sin correr.
3. **Al subir a YouTube:** publiquen el video como **Público**, copien el enlace en `\newcommand{\VideoURL}{...}` dentro de `reporte_resultados_svd_rem.tex` y recompilen con `.\tools\tectonic.exe reporte_resultados_svd_rem.tex`.

---

## Mapa rápido de bloques

| Bloque | Expositor | Minutaje | Celdas en pantalla |
| :--- | :--- | :---: | :--- |
| **1. Problema, datos y preprocesamiento** | **Cristian Aguilar** | `00:00 - 05:00` | Celdas 1, 2, 3 y 4 |
| **2. Matriz $X$, filtro SVD y línea base** | **Sergio Osorio** | `05:00 - 10:00` | Celdas 5 y 6 |
| **3. Resultados, sensibilidad y cierre** | **Nicolas Velasco** | `10:00 - 15:00` | Celdas 7, 8, 9, 10 y 11 |

---

## BLOQUE 1: Cristian Aguilar (`00:00 - 05:00`)

### `00:00 - 01:30` · Presentación, problema y estructura
> **[En pantalla: Celda 1 (Título y estructura del cuaderno).]**

"Buenos días, profesor Duvan Tellez y compañeros. Somos Sergio Osorio, Nicolas Velasco y quien les habla, Cristian Aguilar, estudiantes de Ingeniería de Sistemas de la Universidad Distrital. En este video vamos a recorrer el notebook reproducible de nuestra tercera entrega de Metodología de la Investigación, titulada *Reducción de artefactos oculares en el EEG de polisomnografía durante el sueño REM mediante descomposición en valores singulares*.

Para ubicarnos en el problema: durante el sueño REM ocurren ráfagas de movimientos oculares rápidos que generan potenciales muy grandes, entre 50 y 200 microvoltios. El inconveniente es que su energía se concentra entre 0.5 y 4 Hz, exactamente encima de la banda delta del cerebro. Por eso un filtro clásico en frecuencia no puede separarlos: si corta debajo de 0.5 Hz deja pasar el ojo, y si corta en 4 Hz borra la señal cerebral. Además, en polisomnografía estándar como *Sleep-EDF* solo tenemos tres canales (`Fpz-Cz`, `Pz-Oz` y `EOG`), donde métodos como ICA no funcionan por falta de electrodos.

Nuestra pregunta de investigación busca medir en qué medida la SVD aplicada en escala física de microvoltios supera a un filtro clásico Butterworth de 0.5 a 30 Hz para limpiar ese artefacto ocular conservando la banda delta.

Como ven aquí en la Celda 1, dividimos el cuaderno en cinco partes: primero la carga de datos y partición por sujeto; segundo, la selección de épocas limpias y la mezcla controlada; tercero, la matriz $X$, el filtro SVD y la línea base Butterworth; cuarto, los resultados en evaluación con Bootstrap; y quinto, la sensibilidad al umbral, el análisis de fallos y la reproducibilidad."

---

### `01:30 - 03:15` · Carga de datos y partición por sujeto
> **[En pantalla: bajar a la Celda 2 (`BASE_DIR`, `X_all`, tabla `df_subj`).]**

"Pasando a la Celda 2, lo primero que resolvimos fue la portabilidad del cuaderno. Con este bloque de detección de entorno (`BASE_DIR`), si alguien abre el notebook en Google Colab o en otra máquina donde no exista la carpeta `data`, el script clona automáticamente nuestro repositorio de GitHub para que corra sin errores de rutas.

Luego cargamos el archivo comprimido `sleep_edf_rem_10subjects.npz` en el tensor `X_all`. Si miran la salida impresa, su forma es `(1594, 3000, 3)`: son 1,594 épocas reales de sueño REM de 30 segundos cada una, grabadas a 100 Hz (3000 muestras por época) y con los tres canales en orden: `Fpz-Cz`, `Pz-Oz` y `EOG`. En total suman 13.28 horas de sueño REM real de diez pacientes de *Sleep-EDF*.

Si bajamos a la tabla `df_subj`, se ve una decisión metodológica importante: separamos los diez sujetos en dos grupos sin mezclar pacientes. Los cinco primeros (`SC4001` a `SC4041`, con 863 épocas REM) forman el conjunto de **Desarrollo** para calibrar el umbral del filtro. Los otros cinco (`SC4051` a `SC4091`, con 731 épocas REM) quedan aparte como **Evaluación** para probar el método en personas nunca vistas y evitar fuga de datos."

---

### `03:15 - 05:00` · Selección de épocas de referencia y mezcla controlada
> **[En pantalla: bajar a las Celdas 3 y 4 (`mask_ref`, `X_ref` y tabla de descriptivos).]**

"Ahora, en las Celdas 3 y 4 resolvemos un problema práctico de la señal clínica: en un registro del hospital que ya viene contaminado no conocemos cómo era la onda cerebral limpia antes del movimiento del ojo, así que no podríamos calcular la relación señal a ruido.

Para tener esa verdad de referencia sin inventar señales sintéticas, filtramos con `mask_ref` épocas REM reales donde el ojo estuvo prácticamente quieto. Exigimos cuatro condiciones a la vez: correlación absoluta menor a 0.15 entre cada canal de EEG y el EOG; desviación estándar del EEG menor a 25 microvoltios; amplitud máxima menor a 120 microvoltios para descartar saturaciones; y desviación estándar del EOG mayor a 15 microvoltios para asegurarnos de que el electrodo ocular tenga actividad real.

Con ese filtro obtenemos 465 épocas limpias de referencia: 282 en Desarrollo y 183 en Evaluación. Después restamos la media por canal en `X_ref` para quitar el nivel DC antes de aplicar la SVD.

Miren los estadísticos impresos al final de la Celda 4: la desviación estándar promedio del canal EOG es de 33.23 microvoltios, mientras que la de `Fpz-Cz` es de 9.68 microvoltios. Es decir, la señal del ojo es más de tres veces más grande que el EEG, y esa diferencia de escala será clave más adelante.

Por último, como muestra la ecuación de la Celda 3, sobre cada época limpia sumamos el EOG del mismo paciente multiplicado por un factor $\alpha$ en `Fpz-Cz` y por $0.30\,\alpha$ en `Pz-Oz` (porque el electrodo posterior está más lejos de los ojos), probando contaminación baja ($\alpha = 0.25$), moderada ($\alpha = 0.50$) y severa ($\alpha = 0.80$). Con los datos listos, le doy paso a Sergio para explicar cómo construimos la matriz $X$ y el filtro SVD."

---

## BLOQUE 2: Sergio Osorio (`05:00 - 10:00`)

### `05:00 - 06:15` · Formulación matricial y construcción de `X_cont_demo`
> **[En pantalla: Celda 5 y bajar al bloque de simulación al final de la Celda 6.]**

"Gracias, Cristian. Aquí en la Celda 5 resumimos la formulación del filtro. Cada época de 30 segundos se organiza como una matriz $X$ de 3000 filas (los instantes de tiempo) por 3 columnas (los canales `Fpz-Cz`, `Pz-Oz` y `EOG`). Al aplicar la SVD, esa matriz se descompone en la suma de tres modos independientes: $\sigma_1 u_1 v_1^\top + \sigma_2 u_2 v_2^\top + \sigma_3 u_3 v_3^\top$. Si un modo se parece al canal del ojo, lo apagamos poniendo su valor singular $\sigma_i$ en cero y sumamos los modos restantes para recuperar el EEG limpio.

Bajando a la parte inferior de la Celda 6, vemos cómo armamos la prueba en vivo con contaminación moderada ($\alpha = 0.50$). Tomamos una copia de `X_ref` y sumamos el EOG escalado por $\alpha$ al canal frontal y por $0.30\,\alpha$ al posterior. Un detalle importante de diseño está en `dev_std_demo`: calculamos la desviación estándar de normalización usando **únicamente** las épocas de Desarrollo (`dev_mask`), de modo que la variante con Z-score nunca vea información del conjunto de Evaluación."

---

### `06:15 - 08:30` · Implementación de `svd_ocular_filter`
> **[En pantalla: subir al inicio de la Celda 6 y señalar la función `svd_ocular_filter`.]**

"Ahora revisemos la función central del proyecto: `svd_ocular_filter(X_epoch, tau=0.50, dev_std=None)`.

Primero, la función decide si trabaja en escala física real (`dev_std=None`, en microvoltios) o si divide las columnas por `dev_std` para normalizar con Z-score. Luego llama a `np.linalg.svd(X_in, full_matrices=False)`. Usamos `full_matrices=False` por eficiencia, porque nuestra matriz tiene 3000 filas y solo 3 columnas, así que no tiene sentido calcular una matriz cuadrada de 3000 por 3000; obtenemos directamente los tres modos útiles: `U` con las tres formas de onda en el tiempo, `S` con sus tres amplitudes ordenadas de mayor a menor, y `Vt` con el peso de cada modo en los tres electrodos.

Aquí tomamos una decisión clave: en lugar de borrar a ciegas el primer modo, calculamos `r_eog`, que es la correlación absoluta de Pearson entre cada columna de `U` y la señal del `EOG`. Con `S_clean[r_eog >= tau] = 0.0` anulamos únicamente los modos cuya correlación iguale o supere el umbral $\tau = 0.50$. Así el algoritmo se adapta por época y puede anular cero, uno o más modos si hace falta. Finalmente reconstruimos `X_hat = (U * S_clean) @ Vt`, revertimos el escalado si se usó Z-score y devolvemos solo las dos primeras columnas, que son `Fpz-Cz` y `Pz-Oz`.

¿Por qué comparamos escala física contra Z-score? Porque en microvoltios reales el ojo tiene más del triple de amplitud que el EEG, así que la SVD lo coloca de forma natural en el Modo 1. En cambio, al aplicar Z-score forzamos los tres canales a tener la misma varianza, y eso puede confundir a la descomposición."

---

### `08:30 - 10:00` · Línea base Butterworth, métricas y salida en vivo
> **[En pantalla: mitad de la Celda 6 (`butterworth_baseline`, funciones `calc_*`) y bajar a la salida impresa + Figura 2.]**

"Justo debajo de la SVD implementamos la línea base clásica: `butterworth_baseline`. Usamos un filtro pasa banda Butterworth de orden 4 entre 0.5 y 30 Hz con `filtfilt` para garantizar fase cero y no desfasar las ondas. Elegimos este filtro porque representa el preprocesamiento estándar en PSG, aunque por diseño no puede separar el ojo de la banda delta cerebral.

Para medir objetivamente qué tanto recupera cada método implementamos tres métricas: `calc_snr_db` mide en decibelios qué tan cerca quedó la señal limpia respecto a la referencia original; `calc_frob_rel_err` mide el error global conjunto sobre los dos canales de EEG; y `calc_delta_rel_err` calcula la densidad espectral de potencia con el método de Welch entre 0.5 y 4.0 Hz para comprobar que realmente estamos restaurando la banda delta y no borrándola.

Cuando ejecutamos este bucle en vivo sobre las 183 épocas de Evaluación para $\alpha = 0.50$, miren los resultados impresos al final de la Celda 6: la señal sin filtrar arranca en `-2.55 dB`; Butterworth apenas sube a `+1.07 dB`; SVD con Z-score llega a `+5.28 dB`; y nuestra **SVD en escala física alcanza `+11.39 +/- 2.87 dB`**, más de 10 dB por encima de Butterworth. En la gráfica debajo se ve claramente la razón: en escala física el Modo 1 concentra alrededor del 86% de la energía con una correlación casi unitaria frente al EOG. Ahora Nicolas presenta los resultados completos en los tres niveles, la sensibilidad a $\tau$ y el caso donde falla el método."

---

## BLOQUE 3: Nicolas Velasco (`10:00 - 15:00`)

### `10:00 - 12:15` · Evaluación completa e intervalos Bootstrap
> **[En pantalla: Celdas 7 y 8 (Tablas 1, 2, 3 y Figura 4).]**

"Gracias, Sergio. Aquí en las Celdas 7 y 8 consolidamos la evaluación completa sobre los cinco sujetos independientes ($N = 183$ épocas) y los tres niveles de contaminación: baja ($\alpha = 0.25$), moderada ($\alpha = 0.50$) y severa ($\alpha = 0.80$). Como decisión de implementación, leemos los CSV precalculados por `compute_eval_metrics.py` porque el remuestreo Bootstrap con $B = 10\,000$ réplicas toma más tiempo, pero como acabamos de verificar en la Celda 6, el `+11.39 dB` calculado en vivo coincide exactamente con la Tabla 2.

Si miramos la Tabla 1, en escala física el Modo 1 concentra entre 82.25% y 90.32% de la energía según el nivel de contaminación, con una correlación frente al EOG de `0.97` a `0.98`, mientras que el Modo 2 se mantiene entre `0.12` y `0.17` y solo se remueve 1.01 a 1.02 componentes por época. En cambio, con Z-score la energía del Modo 1 cae a 65.52% en $\alpha = 0.25$ y a 72.29% en $\alpha = 0.50$.

En la Tabla 2 vemos el impacto sobre `Fpz-Cz`: la SVD en microvoltios logra **`+18.37 dB`** en contaminación baja, **`+11.39 dB`** en moderada y **`+7.35 dB`** en severa, frente a `+3.87`, `+1.07` y `-1.77 dB` de Butterworth. En el canal posterior `Pz-Oz` para $\alpha = 0.50$ también sube de `+3.64 dB` (Butterworth) a `+16.89 dB`. Además, en $\alpha = 0.50$ el error relativo de Frobenius baja de `0.867` en Butterworth a `0.257` (una reducción del 70.4%), y el error en banda delta cae de `1.263` a `0.419`, es decir, **66.8% menos error espectral**.

Por último, en la Tabla 3 y la Figura 4 mostramos el contraste Bootstrap pareado por sujeto (`seed = 2026`). Los intervalos de confianza al 95% de la SVD en microvoltios frente a Butterworth quedan completamente por encima de cero en los tres niveles: `[+11.96, +15.60] dB`, `[+7.93, +11.26] dB` y `[+6.91, +9.99] dB`, mejorando entre el 96.2% y el 97.8% de las épocas. En contraste, SVD con Z-score frente a Butterworth en $\alpha = 0.25$ da un intervalo de `[-1.24, +1.83] dB` que cruza el cero, por lo que no logra mejora significativa en ese escenario."

---

### `12:15 - 13:15` · Sensibilidad al umbral $\tau$ en Desarrollo
> **[En pantalla: Celdas 9 y 10 (tabla `piv_sens` y Figura 3).]**

"Pasando a las Celdas 9 y 10, mostramos cómo calibramos el umbral $\tau$ usando únicamente las 282 épocas de Desarrollo para $\alpha = 0.50$, dejándolo fijo antes de pasar a Evaluación.

Miren la tabla `piv_sens` y el panel derecho de la Figura 3: en escala física de microvoltios se forma una meseta completamente plana. Desde $\tau = 0.30$ hasta $\tau = 0.85$, la SNR se mantiene estable entre `+12.31` y `+12.32 dB` y el filtro remueve exactamente `1.00` componente entre 0.45 y 0.85. Esto demuestra que nuestro método no es frágil a la elección exacta del umbral.

Por el contrario, en el panel izquierdo con Z-score la curva sube y baja de forma pronunciada y alcanza su pico de `+4.39 dB` en $\tau = 0.50$. Por esa razón fijamos $\tau^* = 0.50$ para toda la fase de Evaluación."

---

### `13:15 - 15:00` · Caso de fallo, limitaciones, reproducibilidad y cierre
> **[En pantalla: Celda 11 (diagnóstico en $\alpha = 0.25$ y Figura 7).]**

"Para cerrar, en la Celda 11 analizamos cuándo falla el método. En contaminación baja ($\alpha = 0.25$), `SVD_Fisico_uV` anula un solo modo en el 99.5% de las épocas y apenas sobre-trunca el 0.5%. En cambio, `SVD_Zscore` anula dos o más modos en el **44.3% de las épocas**. La causa es clara: al dividir cada canal por su desviación estándar, obligamos al ojo y al cerebro a tener varianza unitaria. Cuando el artefacto es pequeño, la onda ocular y la onda cerebral quedan empatadas en energía ($\sigma_1 \approx \sigma_2$), la SVD las mezcla entre el Modo 1 y el Modo 2, y al apagar ambos se termina borrando parte de la señal cerebral, como se ve en el panel derecho de la Figura 7.

Reconocemos tres limitaciones principales: primero, la mezcla inyectada es lineal e instantánea sin retardos de fase entre electrodos; segundo, aplicamos una sola SVD a toda la ventana de 30 segundos aunque las sacadas oculares duren pocos segundos, por lo que a futuro conviene usar ventanas deslizantes de 2 a 5 segundos; y tercero, el criterio depende de contar con un canal EOG íntegro.

Con esto respondemos positivamente la pregunta de investigación: la SVD en escala física supera a Butterworth en más de 9 dB en todos los niveles evaluados con intervalos de confianza al 95% estrictamente positivos. Todo el código, los datos pre-extraídos de *Sleep-EDF* y los scripts de reproducción están públicos en nuestro repositorio de GitHub (`Nicolxsy/ponencia-svd-rem-eeg`) con semilla fija `seed = 2026`. Muchas gracias por su atención."
