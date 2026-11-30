# Guion de Recorrido del Notebook (15 Minutos) y Guía Rápida para Grabar el Video

**Proyecto:** Reducción de artefactos oculares en el EEG de polisomnografía durante el sueño REM mediante descomposición en valores singulares (SVD)  
**Asignatura:** Metodología de la Investigación — Tercera Entrega: Resultados (UDFJC)  
**Notebook a mostrar en pantalla:** `prueba_concepto_svd_rem.ipynb` (en Google Colab o Jupyter local)  

---

## Guía Rápida de Grabación (Checklist Antes de Empezar)

1. **Regla estricta de duración:** El video debe durar **entre 14:00 y 16:00 minutos** (objetivo exacto: **15:00 min**). Si dura menos de 14 o más de 16 minutos, no cumple el requisito.
2. **Formato obligatorio:** Es un **recorrido en vivo por el notebook** explicando las partes clave del código y sus decisiones de implementación. **NO usen diapositivas** ni lean un texto palabra por palabra.
3. **Configuración visual antes de grabar:**
   - Abran `prueba_concepto_svd_rem.ipynb` en **Google Colab** (recomendado: clic en *Archivo $\to$ Abrir cuaderno $\to$ GitHub $\to$ `Nicolxsy/ponencia-svd-rem-eeg`*) o en **JupyterLab / VS Code** con todas las celdas ya ejecutadas.
   - Suban el zoom del navegador a **125% o 133%** para que el código sea completamente legible en el video.
   - Hagan una prueba de audio de 10 segundos antes de grabar (OBS Studio, Zoom o Google Meet) para verificar que los tres micrófonos suenen al mismo volumen.
4. **Al terminar de grabar:**
   - Suban el video a **YouTube** como **Público** (o *No listado* si prefieren, aunque la guía indica *Público*).
   - Copien el enlace de YouTube, péguenlo en la línea `\newcommand{\VideoURL}{...}` de `reporte_resultados_svd_rem.tex` y recompilen el PDF con:
     ```powershell
     .\tools\tectonic.exe reporte_resultados_svd_rem.tex
     ```

---

## Mapa de Tiempos (Cuadro 1 de la Guía Oficial — 5:00 min por integrante)

| Parte del Recorrido (Cuadro 1) | Duración | Minutaje | Responsable | Celdas del Notebook en Pantalla |
| :--- | :---: | :---: | :--- | :--- |
| **1. Presentación, problema y estructura del notebook** | **1 min 30 s** | `00:00 - 01:30` | **Cristian Aguilar** | Celda 1 (Título y estructura) |
| **2. Carga de datos y preprocesamiento** | **3 min 00 s** | `01:30 - 04:30` | **Cristian Aguilar (`1:30-3:30`) $\to$ Sergio Osorio (`3:30-4:30`)** | Celdas 2, 3 y 4 (`X_all`, `mask_ref`, `X_ref`) |
| **3. Construcción de la matriz $X$ e implementación SVD** | **5 min 00 s** | `04:30 - 09:30` | **Sergio Osorio (`4:30-8:30`) $\to$ Nicolas Velasco (`8:30-9:30`)** | Celdas 5 y 6 (`svd_ocular_filter`) |
| **4. Cálculo de métricas y línea base** | **3 min 00 s** | `09:30 - 12:30` | **Nicolas Velasco** | Celdas 6, 7 y 8 (`butterworth_baseline`, SNR, Bootstrap) |
| **5. Sensibilidad, limitaciones y reproducibilidad** | **2 min 30 s** | `12:30 - 15:00` | **Nicolas (`12:30-13:30`) $\to$ Cristian (`13:30-15:00`)** | Celdas 9, 10 y 11 (`tau`, fallo Z-score, cierre) |

> **Total exacto por integrante:** **Cristian Aguilar = 5:00 min** (`1:30 + 2:00 + 1:30`) | **Sergio Osorio = 5:00 min** (`1:00 + 4:00`) | **Nicolas Velasco = 5:00 min** (`1:00 + 3:00 + 1:00`).

---

## Guion de Recorrido por Celdas (Puntos Clave — No Leer Robóticamente)

### PARTE 1: Presentación del grupo, problema y estructura (`00:00 - 01:30` | 1 min 30 s)
**Expositor: Cristian Aguilar**  
**En pantalla:** *Celda 1 (Encabezado Markdown del notebook).*

- **Qué decir en sus propias palabras:**
  1. Saludo breve: nombres de los 3 integrantes (Cristian Aguilar, Sergio Osorio, Nicolas Velasco), UDFJC, Tercera Entrega de Metodología de la Investigación.
  2. Problema en una frase: durante el sueño REM los movimientos oculares rápidos ($0.5\text{ a }4\text{ Hz}$) se montan exactamente encima de las ondas delta del cerebro, y en polisomnografía estándar solo hay 3 canales (`Fpz-Cz`, `Pz-Oz` y `EOG`), donde ICA no aplica.
  3. Recorrer con el cursor los 5 puntos de la **Estructura del cuaderno** en la Celda 1 para mostrar cómo está organizado de principio a fin.

---

### PARTE 2: Carga de datos y preprocesamiento (`01:30 - 04:30` | 3 min 00 s)

#### Tramo 2A (`01:30 - 03:30` | 2 min 00 s) — **Cristian Aguilar**
**En pantalla:** *Celda 2 (`import`, detección de entorno, carga de `sleep_edf_rem_10subjects.npz` y tabla de sujetos).*
- **Qué señalar en el código:**
  - Mostrar las líneas de **detección automática de entorno (`BASE_DIR`)**: si no encuentra la carpeta `data/` localmente (por ejemplo al abrirlo en Google Colab), clona automáticamente el repositorio de GitHub para que cualquier persona lo ejecute sin errores de rutas.
  - Señalar `X_all = npz["X_rem"]` con forma `(1594, 3000, 3)`: explicar que son **1,594 épocas de sueño REM** de 10 sujetos reales de *Sleep-EDF* ($100\text{ Hz} \times 30\text{ s} = 3000$ muestras, 3 canales).
  - Bajar a la tabla impresa de `df_subj` y explicar la **decisión clave de diseño**: dividir 5 sujetos para **Desarrollo** (`SC4001`–`SC4041`) y 5 sujetos completamente distintos para **Evaluación** (`SC4051`–`SC4091`) para evitar fuga de datos.
- *Pase:* *"Ahora Sergio explica cómo seleccionamos las épocas limpias de referencia y cómo armamos la mezcla."*

#### Tramo 2B (`03:30 - 04:30` | 1 min 00 s) — **Sergio Osorio**
**En pantalla:** *Celdas 3 y 4 (`mask_ref`, centrado `X_ref` y descriptivos).*
- **Qué señalar en el código:**
  - Mostrar `mask_ref` y explicar **por qué filtramos épocas limpias**: en un EEG hospitalario real no conocemos la señal limpia original, así que buscamos épocas REM reales donde el ojo estuvo quieto ($|r| < 0.15$ con el EOG, amplitud EEG $< 120\,\mu\text{V}$ y actividad EOG real $> 15\,\mu\text{V}$). Eso nos da $N_{\text{dev}}=282$ y $N_{\text{eval}}=183$ épocas de referencia.
  - Señalar la resta de la media (`X_all[mask_ref] - np.mean(...)`) para eliminar el nivel DC antes de la SVD, y mostrar en la salida que la desviación estándar del EOG ($\approx 39.7\,\mu\text{V}$) es casi 4 veces mayor que la del EEG ($\approx 10\,\mu\text{V}$).

---

### PARTE 3: Construcción de la matriz $X$ e implementación de la herramienta (`04:30 - 09:30` | 5 min 00 s)

#### Tramo 3A (`04:30 - 08:30` | 4 min 00 s) — **Sergio Osorio**
**En pantalla:** *Celdas 5 y 6 (fórmula de mezcla, función `svd_ocular_filter` y bucle de ejecución en vivo).*
- **Qué señalar en el código:**
  - Mostrar primero en la Celda 6 cómo se construye `X_cont_demo`: a cada época limpia $x_{\text{ref}}$ le sumamos el canal `EOG` del propio sujeto multiplicado por $\alpha$ en `Fpz-Cz` y por $0.30\,\alpha$ en `Pz-Oz` (porque el electrodo posterior está más lejos de los ojos).
  - Bajar a la función **`svd_ocular_filter(X_epoch, tau=0.50, dev_std=None)`**:
    1. Explicar que `X_epoch` es la matriz $X$ de **$3000 \times 3$** (filas = tiempo, columnas = los 3 canales).
    2. Mostrar la línea `U, S, Vt = np.linalg.svd(X_in, full_matrices=False)`: `U` guarda las ondas temporales de los 3 modos, `S` sus amplitudes ordenadas de mayor a menor, y `Vt` su reparto entre los 3 electrodos.
    3. Mostrar el cálculo de correlación `r_eog = [abs(np.corrcoef(U[:, k], eog)[0, 1]) ...]` y la decisión **`S_clean[r_eog >= tau] = 0.0`**: apagamos el modo que se parezca al EOG ($\ge 0.50$) y reconstruimos `X_hat = (U * S_clean) @ Vt`.
    4. Explicar la diferencia entre llamar la función con `dev_std=None` (escala física real en $\mu\text{V}$) frente a `dev_std=dev_std_demo` (normalización Z-score calculada solo con Desarrollo).
- *Pase:* *"Nicolas continúa mostrando la comparación de salida y cómo implementamos la línea base y las métricas."*

#### Tramo 3B (`08:30 - 09:30` | 1 min 00 s) — **Nicolas Velasco**
**En pantalla:** *Final de la Celda 6 (salida impresa + Figura 2 de espectro SVD).*
- **Qué señalar en el código y salida:**
  - Mostrar los 4 resultados impresos en vivo para $\alpha = 0.50$: `Raw` ($-2.55\text{ dB}$), `Butterworth` ($+1.07\text{ dB}$), **`SVD Escala Física` ($+11.39\text{ dB}$)** y `SVD Z-score` ($+5.28\text{ dB}$).
  - Señalar brevemente en la salida gráfica debajo de la Celda 6 cómo en escala física el Modo 1 concentra la mayor parte de la energía y tiene correlación casi $1.0$ con el EOG.

---

### PARTE 4: Cálculo de métricas y línea base (`09:30 - 12:30` | 3 min 00 s)
**Expositor: Nicolas Velasco**  
**En pantalla:** *Celdas 6 (`butterworth_baseline`, `calc_snr_db`, `calc_frob_rel_err`, `calc_delta_rel_err`), 7 y 8 (Tablas 1, 2, 3 y Figura 4).*

- **Qué señalar en el código:**
  - En la Celda 6, señalar `butter(4, [0.5/50, 30/50], btype="bandpass")` y `filtfilt`: explicar que usamos un **Butterworth de orden 4 y fase cero** como línea base porque representa el filtrado clásico en frecuencia (que no distingue señal ocular de delta).
  - Explicar las 3 funciones de métricas sin recitar fórmulas:
    - `calc_snr_db`: mide en decibelios qué tan limpia quedó la onda respecto a $x_{\text{ref}}$.
    - `calc_frob_rel_err`: mide el error global de toda la matriz EEG reconstruida.
    - `calc_delta_rel_err`: usa `welch` entre $0.5$ y $4.0\text{ Hz}$ para verificar si realmente recuperamos la **banda delta cerebral** (error baja $66.8\%$ frente a Butterworth).
  - En la Celda 8, recorrer las 3 tablas impresas y la Figura 4: resaltar que en los 3 niveles ($\alpha = 0.25, 0.50, 0.80$), los intervalos **Bootstrap al $95\%$ por sujeto** ($10\,000$ réplicas) de la SVD en $\mu\text{V}$ están completamente por encima de $0\text{ dB}$ ($[+11.96, +15.60]$, $[+7.93, +11.26]$ y $[+6.91, +9.99]\text{ dB}$), mientras que `SVD_Zscore` en $\alpha = 0.25$ cruza cero ($[-1.63, +2.07]\text{ dB}$).

---

### PARTE 5: Sensibilidad a parámetros, limitaciones y reproducibilidad (`12:30 - 15:00` | 2 min 30 s)

#### Tramo 5A (`12:30 - 13:30` | 1 min 00 s) — **Nicolas Velasco**
**En pantalla:** *Celdas 9 y 10 (curva de calibración de $\tau$ en Desarrollo y Figura 3).*
- **Qué señalar:**
  - Mostrar en la tabla de `piv_sens` que en **escala física ($\mu\text{V}$)** la $\text{SNR}$ es idéntica ($+10.89\text{ dB}$) desde $\tau = 0.25$ hasta $\tau = 0.70$ (removiendo $1.01$ modos), lo que demuestra que el método **no es frágil** al umbral. En cambio, con Z-score oscila mucho y tiene su pico en $\tau^* = 0.50$.
- *Pase:* *"Para cerrar, Cristian explica el caso de fallo de Z-score, las limitaciones y la reproducibilidad."*

#### Tramo 5B (`13:30 - 15:00` | 1 min 30 s) — **Cristian Aguilar**
**En pantalla:** *Celda 11 (diagnóstico de sobre-truncamiento en $\alpha = 0.25$ y Figura 7).*
- **Qué señalar:**
  - Mostrar la salida de la Celda 11: en $\alpha = 0.25$, `SVD_Fisico_uV` tiene **$0.0\%$ de sobre-truncamiento** (siempre apaga solo 1 modo), mientras que `SVD_Zscore` apaga $\ge 2$ modos en el **$47.5\%$ de las épocas** porque al igualar las desviaciones estándar deja empatadas la energía del ojo y del cerebro ($\sigma_1 \approx \sigma_2$).
  - Mencionar las 3 limitaciones clave (mezcla instantánea sin retardos, ventana fija de $30\text{ s}$ en vez de ventanas deslizantes de $2\text{--}5\text{ s}$, dependencia del canal EOG) y cerrar recordando que todo el repositorio en GitHub (`Nicolxsy/ponencia-svd-rem-eeg`) es 100% reproducible con `seed = 2026`.
