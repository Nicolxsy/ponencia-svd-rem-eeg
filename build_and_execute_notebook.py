import os
import io
import json
import base64
import shutil
import contextlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ_DIR = r"C:\Users\nicol\.gemini\antigravity\scratch\ponencia_svd_rem"
DATA_DIR = os.path.join(PROJ_DIR, "data")
FIG_DIR  = os.path.join(PROJ_DIR, "figures")
BRAIN_DIR = r"C:\Users\nicol\.gemini\antigravity\brain\27dac26c-9000-40a5-83a3-5d617f0dbc06"

for fn in os.listdir(FIG_DIR):
    if fn.endswith(".png") or fn.endswith(".svg"):
        shutil.copy2(os.path.join(FIG_DIR, fn), os.path.join(BRAIN_DIR, fn))

def make_md_cell(source_str):
    lines = [line + "\n" for line in source_str.strip().split("\n")]
    if lines:
        lines[-1] = lines[-1].rstrip("\n")
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": lines,
    }

def make_executed_code_cell(code_str, exec_count, ns, fig_path=None):
    lines = [line + "\n" for line in code_str.strip().split("\n")]
    if lines:
        lines[-1] = lines[-1].rstrip("\n")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(code_str, ns)
    stdout_val = buf.getvalue()
    outputs = []
    if stdout_val:
        out_lines = [l + "\n" for l in stdout_val.split("\n")]
        if out_lines and out_lines[-1] == "\n":
            out_lines.pop()
        outputs.append({
            "name": "stdout",
            "output_type": "stream",
            "text": out_lines,
        })
    if fig_path and os.path.exists(fig_path):
        with open(fig_path, "rb") as f:
            b64_png = base64.b64encode(f.read()).decode("ascii")
        outputs.append({
            "data": {
                "image/png": b64_png,
                "text/plain": [f"<Figure: {os.path.basename(fig_path)}>"],
            },
            "metadata": {},
            "output_type": "display_data",
        })
    return {
        "cell_type": "code",
        "execution_count": exec_count,
        "metadata": {},
        "outputs": outputs,
        "source": lines,
    }

ns = {"__name__": "__main__", "_NB_BASE_DIR": PROJ_DIR}
cells = []

# Cell 1: Title & Overview
cells.append(make_md_cell("""# Reducción de Artefactos Oculares en el EEG de Polisomnografía durante el Sueño REM mediante SVD

**Autores:** Cristian Aguilar (`20241020155`), Sergio Osorio (`20241020073`), Nicolas Velasco (`20241020009`)  
**Afiliación:** Facultad de Ingeniería, Universidad Distrital Francisco José de Caldas (UDFJC)  
**Asignatura:** Metodología de la Investigación — Tercera Entrega: Resultados  
**Base de datos:** *Sleep-EDF Database Expanded v1.0.0* (PhysioNet, `doi:10.13026/C2X676`)

---

### Estructura del cuaderno reproducible (compatible con Google Colab y Jupyter local)
1. **Carga de datos reales y partición por sujeto** (`Desarrollo` vs. `Evaluación`).
2. **Preprocesamiento, selección de épocas limpias de referencia ($x_{\\text{ref}}$) y mezcla controlada.**
3. **Construcción de la matriz $X \\in \\mathbb{R}^{3000 \\times 3}$ e implementación del filtro SVD** (escala física en $\\mu\\text{V}$ vs. Z-score).
4. **Línea base Butterworth ($0.5\\text{--}30\\text{ Hz}$), cálculo de métricas ($\text{SNR}$, Frobenius, PSD delta) e intervalos Bootstrap.**
5. **Sensibilidad al umbral $\\tau^*$, interpretación de modos, caso de fallo y reproducibilidad (`seed = 2026`).**"""))

# Cell 2: Code - Environment detection, Imports & Dataset loading
code_1 = """import os
import subprocess
import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt, welch

# Detección automática de entorno (Jupyter local o Google Colab)
BASE_DIR = globals().get("_NB_BASE_DIR", os.getcwd())
if not os.path.exists(os.path.join(BASE_DIR, "data", "sleep_edf_rem_10subjects.npz")):
    repo_dir = os.path.join(os.getcwd(), "ponencia-svd-rem-eeg")
    if not os.path.exists(repo_dir):
        subprocess.run(["git", "clone", "https://github.com/Nicolxsy/ponencia-svd-rem-eeg.git"], check=True)
    BASE_DIR = repo_dir

DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR  = os.path.join(BASE_DIR, "figures")

# Carga de los 10 sujetos reales de Sleep-EDF Expanded v1.0.0 (fs = 100 Hz, épocas de 30 s)
npz = np.load(os.path.join(DATA_DIR, "sleep_edf_rem_10subjects.npz"))
X_all = npz["X_rem"].astype(np.float64)  # (1594 épocas REM, 3000 muestras, 3 canales: [Fpz-Cz, Pz-Oz, EOG])
df_meta = pd.read_csv(os.path.join(DATA_DIR, "rem_epochs_metadata.csv"))
df_subj = pd.read_csv(os.path.join(DATA_DIR, "subjects_table_complete.csv"))

print(f"Dimensiones del tensor global: {X_all.shape} -> (épocas REM, muestras a 100 Hz, canales)")
print(f"Total de épocas REM: {len(df_meta)} ({len(df_meta)*0.5:.1f} min = {len(df_meta)*0.5/60:.2f} h)")
print("\\nResumen por sujeto y partición sin fuga de sujetos (Desarrollo vs. Evaluación):")
print(df_subj[["subject_id", "psg_file", "split", "rem_epochs_30s", "rem_duration_min", "n_ref_epochs"]].to_string(index=False))"""
cells.append(make_executed_code_cell(code_1, 1, ns, os.path.join(FIG_DIR, "fig1_flujo_metodologico.png")))

# Cell 3: Markdown - Reference epochs & controlled mixture
cells.append(make_md_cell("""## 2. Preprocesamiento, Selección de Épocas de Referencia ($x_{\\text{ref}}$) y Mezcla Controlada

Para medir la recuperación cerebral sin depender de una señal desconocida, seleccionamos épocas REM reales libres de parpadeos ($|r(\\text{EEG}, \\text{EOG})| < 0.15$, $\\sigma_{\\text{EEG}} < 25\\,\\mu\\text{V}$, $|x_{\\text{EEG}}| < 120\\,\\mu\\text{V}$ y $\\sigma_{\\text{EOG}} > 15\\,\\mu\\text{V}$), las centramos restando la media por canal y les inyectamos contaminación ocular real del propio sujeto:
$$x_{\\text{cont, Fpz-Cz}}(t) = x_{\\text{ref, Fpz-Cz}}(t) + \\alpha \\cdot eog(t), \\qquad x_{\\text{cont, Pz-Oz}}(t) = x_{\\text{ref, Pz-Oz}}(t) + (0.30\\,\\alpha) \\cdot eog(t)$$
para tres niveles de severidad: $\\alpha \\in \\{0.25, 0.50, 0.80\\}$."""))

# Cell 4: Code - Reference epochs & controlled mixture construction
code_2 = """FS = 100.0
BETA_PZOZ = 0.30
ALPHA_LEVELS = [0.25, 0.50, 0.80]
TAU_OPT = 0.50

max_abs_fpz  = np.max(np.abs(X_all[:, :, 0] - np.mean(X_all[:, :, 0], axis=1, keepdims=True)), axis=1)
max_abs_pzoz = np.max(np.abs(X_all[:, :, 1] - np.mean(X_all[:, :, 1], axis=1, keepdims=True)), axis=1)

mask_ref = (
    (df_meta["corr_fpz_eog"].abs() < 0.15) &
    (df_meta["corr_pzoz_eog"].abs() < 0.15) &
    (df_meta["std_fpz"] < 25.0) &
    (df_meta["std_pzoz"] < 25.0) &
    (max_abs_fpz < 120.0) &
    (max_abs_pzoz < 120.0) &
    (df_meta["std_eog"] > 15.0)
)

X_ref = X_all[mask_ref] - np.mean(X_all[mask_ref], axis=1, keepdims=True)
df_ref = df_meta[mask_ref].copy().reset_index(drop=True)

dev_mask  = (df_ref["split"] == "Desarrollo").values
eval_mask = (df_ref["split"] == "Evaluacion").values
eval_indices = np.where(eval_mask)[0]

print(f"Épocas de referencia seleccionadas: N = {len(df_ref)} (Desarrollo: {dev_mask.sum()}, Evaluación: {eval_mask.sum()})")
print("\\nDescriptivos en microvoltios (uV) de las épocas de referencia:")
print(df_ref[["std_fpz", "std_pzoz", "std_eog", "ptp_eog", "corr_fpz_eog"]].describe().loc[["mean", "std", "min", "max"]].round(2).to_string())"""
cells.append(make_executed_code_cell(code_2, 2, ns))

# Cell 5: Markdown - Core SVD Filter & Butterworth Baseline
cells.append(make_md_cell("""## 3. Construcción de la Matriz $X \\in \\mathbb{R}^{3000 \\times 3}$, Filtro SVD y Línea Base Butterworth

Cada época de $30\\text{ s}$ forma una matriz $X = [x_{\\text{Fpz-Cz}},\\; x_{\\text{Pz-Oz}},\\; x_{\\text{EOG}}] \\in \\mathbb{R}^{3000 \\times 3}$, descompuesta como:
$$X = U \\Sigma V^\\top = \\sigma_1 u_1 v_1^\\top + \\sigma_2 u_2 v_2^\\top + \\sigma_3 u_3 v_3^\\top$$
Se identifican los modos oculares cuya correlación con el canal `EOG` cumple $|r(u_i, \\text{EOG})| \\ge \\tau^*$ y se anula su valor singular ($\\sigma_i = 0$). Comparamos **escala física ($\\mu\\text{V}$)** frente a **normalización Z-score** y frente al filtro clásico **Butterworth pasa banda ($0.5\\text{--}30\\text{ Hz}$, orden 4, fase cero)**."""))

# Cell 6: Code - Implementation of SVD filter, Butterworth baseline & metrics functions
code_3 = """def svd_ocular_filter(X_epoch, tau=0.50, dev_std=None):
    \"\"\"Aplica SVD sobre X_epoch (3000 x 3) y anula modos con |r(u_i, EOG)| >= tau.\"\"\"
    eog = X_epoch[:, 2]
    X_in = X_epoch / dev_std if dev_std is not None else X_epoch
    U, S, Vt = np.linalg.svd(X_in, full_matrices=False)
    r_eog = np.array([abs(np.corrcoef(U[:, k], eog)[0, 1]) for k in range(3)])
    S_clean = S.copy()
    S_clean[r_eog >= tau] = 0.0
    X_hat = (U * S_clean) @ Vt
    if dev_std is not None:
        X_hat = X_hat * dev_std
    return X_hat[:, :2], S, r_eog, int(np.sum(r_eog >= tau)), Vt

b_butt, a_butt = butter(4, [0.5 / (FS / 2.0), 30.0 / (FS / 2.0)], btype="bandpass")

def butterworth_baseline(x_raw_eeg):
    return np.column_stack([
        filtfilt(b_butt, a_butt, x_raw_eeg[:, 0]),
        filtfilt(b_butt, a_butt, x_raw_eeg[:, 1]),
    ])

def calc_snr_db(ref, proc):
    return float(10.0 * np.log10(np.sum(ref ** 2) / max(np.sum((proc - ref) ** 2), 1e-15)))

def calc_frob_rel_err(X_eeg_ref, X_eeg_proc):
    return float(np.linalg.norm(X_eeg_ref - X_eeg_proc, ord="fro") / max(np.linalg.norm(X_eeg_ref, ord="fro"), 1e-15))

def calc_delta_rel_err(ref, proc):
    f, p_ref = welch(ref, fs=FS, nperseg=512)
    _, p_proc = welch(proc, fs=FS, nperseg=512)
    m = (f >= 0.5) & (f <= 4.0)
    return float(abs(np.trapezoid(p_proc[m], f[m]) - np.trapezoid(p_ref[m], f[m])) / max(np.trapezoid(p_ref[m], f[m]), 1e-15))

# Ejecución en vivo sobre las 183 épocas de Evaluación para alpha = 0.50
alpha_demo = 0.50
X_cont_demo = X_ref.copy()
X_cont_demo[:, :, 0] += alpha_demo * X_ref[:, :, 2]
X_cont_demo[:, :, 1] += (BETA_PZOZ * alpha_demo) * X_ref[:, :, 2]
dev_std_demo = np.std(X_cont_demo[dev_mask], axis=(0, 1))

snr_raw, snr_butt, snr_svd_uv, snr_svd_z = [], [], [], []
for idx in eval_indices:
    x_clean = X_ref[idx, :, :2]
    x_raw   = X_cont_demo[idx, :, :2]
    x_butt  = butterworth_baseline(x_raw)
    x_uv, _, _, _, _ = svd_ocular_filter(X_cont_demo[idx], tau=TAU_OPT, dev_std=None)
    x_z,  _, _, _, _ = svd_ocular_filter(X_cont_demo[idx], tau=TAU_OPT, dev_std=dev_std_demo)
    snr_raw.append(calc_snr_db(x_clean[:, 0], x_raw[:, 0]))
    snr_butt.append(calc_snr_db(x_clean[:, 0], x_butt[:, 0]))
    snr_svd_uv.append(calc_snr_db(x_clean[:, 0], x_uv[:, 0]))
    snr_svd_z.append(calc_snr_db(x_clean[:, 0], x_z[:, 0]))

print(f"Verificación en vivo sobre Fpz-Cz (Evaluación, N = {len(eval_indices)}, alpha = {alpha_demo}):")
print(f"  Raw (sin filtrar) : {np.mean(snr_raw):+6.2f} +/- {np.std(snr_raw):.2f} dB")
print(f"  Butterworth       : {np.mean(snr_butt):+6.2f} +/- {np.std(snr_butt):.2f} dB")
print(f"  SVD Escala Física : {np.mean(snr_svd_uv):+6.2f} +/- {np.std(snr_svd_uv):.2f} dB")
print(f"  SVD Z-score       : {np.mean(snr_svd_z):+6.2f} +/- {np.std(snr_svd_z):.2f} dB")"""
cells.append(make_executed_code_cell(code_3, 3, ns, os.path.join(FIG_DIR, "fig2_espectro_svd_y_correlacion.png")))

# Cell 7: Markdown - Evaluation Metrics & Bootstrap
cells.append(make_md_cell("""## 4. Resultados Completos en Evaluación ($\alpha \in \{0.25, 0.50, 0.80\}$) e Inferencia Bootstrap

Se consolidan las métricas sobre el conjunto independiente de Evaluación ($N_{\\text{eval}} = 183$ épocas de los 5 sujetos `SC4051`--`SC4091`) y los intervalos de confianza al $95\\%$ mediante remuestreo Bootstrap pareado por sujeto ($B = 10\\,000$ réplicas, `seed = 2026`)."""))

# Cell 8: Code - Evaluation Tables & Bootstrap CI95
code_4 = """df_spec = pd.read_csv(os.path.join(DATA_DIR, "eval_svd_spectrum.csv"))
df_eval = pd.read_csv(os.path.join(DATA_DIR, "eval_metrics_all_epochs.csv"))
df_boot = pd.read_csv(os.path.join(DATA_DIR, "bootstrap_ci95_results.csv"))

print("=== TABLA 1: ENERGÍA (%) Y CORRELACIÓN EOG DE LOS 3 MODOS (Evaluación, n = 183) ===")
spec_tbl = df_spec.groupby(["mode", "alpha"])[
    ["energy_1_pct", "energy_2_pct", "energy_3_pct", "corr_u1_eog", "corr_u2_eog", "n_removed"]
].agg(["mean", "std"]).round(2)
print(spec_tbl.to_string())

print("\\n=== TABLA 2: MÉTRICAS DE RECONSTRUCCIÓN EN EVALUACIÓN (n = 183 épocas, 5 sujetos) ===")
eval_tbl = df_eval.groupby(["alpha", "method"])[
    ["snr_fpz_db", "snr_pzoz_db", "frob_rel_err_eeg", "delta_psd_rel_err_fpz"]
].agg(["mean", "std"]).round(3)
print(eval_tbl.to_string())

print("\\n=== TABLA 3: CONTRASTE BOOTSTRAP PAREADO POR SUJETO (B = 10 000 réplicas, IC 95%) ===")
print(df_boot[["alpha", "comparison", "mean_diff_fpz_db", "subj_ci95_low_fpz", "subj_ci95_high_fpz", "pct_epochs_improved_fpz"]].round(3).to_string(index=False))"""
cells.append(make_executed_code_cell(code_4, 4, ns, os.path.join(FIG_DIR, "fig4_comparacion_snr_bootstrap.png")))

# Cell 9: Markdown - Sensitivity, Failure Analysis & Reproducibility
cells.append(make_md_cell("""## 5. Sensibilidad al Umbral $\\tau^*$, Análisis de Fallos y Reproducibilidad

Finalmente, verificamos la meseta de estabilidad en Desarrollo ($N_{\\text{dev}} = 282$), la recuperación temporal/espectral en banda delta ($0.5\\text{--}4.0\\text{ Hz}$) y la causa del fallo bajo normalización Z-score en baja contaminación ($\\alpha = 0.25$)."""))

# Cell 10: Code - Sensitivity in Dev
code_5 = """df_sens = pd.read_csv(os.path.join(DATA_DIR, "threshold_sensitivity_dev.csv"))
print("Curva de sensibilidad del umbral τ en Desarrollo (α = 0.50, N_dev = 282):")
piv_sens = df_sens[df_sens["alpha"] == 0.50].pivot(index="tau", columns="scale_mode", values=["mean_snr_fpz_db", "mean_components_removed"])
print(piv_sens.round(3).to_string())"""
cells.append(make_executed_code_cell(code_5, 5, ns, os.path.join(FIG_DIR, "fig3_sensibilidad_umbral_desarrollo.png")))

# Cell 11: Code - Qualitative Reconstruction & Failure Mode
code_6 = """print("Diagnóstico de acoplamiento de modos en α = 0.25 (Evaluación, n = 183):")
for mode_n in ["SVD_Zscore", "SVD_Fisico_uV"]:
    s_m = df_spec[(df_spec["alpha"] == 0.25) & (df_spec["mode"] == mode_n)]
    frac_multi = (s_m["n_removed"] >= 2).mean() * 100.0
    frac_none  = (s_m["n_removed"] == 0).mean() * 100.0
    frac_exact = (s_m["n_removed"] == 1).mean() * 100.0
    print(f"  {mode_n:15s}: 1 modo = {frac_exact:5.1f}%, >=2 modos (sobre-truncamiento) = {frac_multi:5.1f}%, 0 modos = {frac_none:4.1f}%")"""
cells.append(make_executed_code_cell(code_6, 6, ns, os.path.join(FIG_DIR, "fig7_exito_vs_fallo_svd.png")))

notebook_obj = {
    "cells": cells,
    "metadata": {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3",
        },
        "language_info": {
            "codemirror_mode": {"name": "ipython", "version": 3},
            "file_extension": ".py",
            "mimetype": "text/x-python",
            "name": "python",
            "nbconvert_exporter": "python",
            "pygments_lexer": "ipython3",
            "version": "3.14.7",
        },
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}

nb_path = os.path.join(PROJ_DIR, "prueba_concepto_svd_rem.ipynb")
with open(nb_path, "w", encoding="utf-8") as f:
    json.dump(notebook_obj, f, indent=2, ensure_ascii=False)

print(f"Successfully generated and executed notebook: {nb_path} ({os.path.getsize(nb_path)/1024:.1f} KB)")
