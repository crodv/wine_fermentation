# Fermentación de vino · v2

Repositorio reorganizado. El repositorio anterior, `wine-fermentation`, queda
como respaldo de solo lectura; nada de aquí lo importa ni lo lee.

## Estructura

| Carpeta | Contenido |
|---|---|
| `configs/` | `parametros_16_3.json` (calibración 16_3, para comparar), `calibracion_quimica.json` (datos y ajuste de LAB004–009), `biomass_initial_conditions.json` (X₀ corregidas de LAB019–021), `co2_instrument.json` (instrumento de CO₂), `inicio_theta_full.json` (vector de inicio para recalibrar), `datos_validacion.json` (preparación de LAB016–024), `calibracion_gas.json` (ajuste de kLa y ganancia), `ekf.json` (ajustes del EKF). |
| `src/fermentacion/` | `modelo.py` (ecuaciones G/F, regla de crecimiento, simulación con pulsos de YAN), `datos.py` (lotes de calibración LAB004–009 y de validación LAB016–024 con su CO₂ medido), `calibracion.py` (residuos ponderados y optimizador), `gas.py` (capa de CO₂: fuente, CO₂ disuelto, flujo predicho y ajuste de kLa/ganancia), `ekf.py` (EKF que asimila el flujo de CO₂ con las mismas ecuaciones del modelo). |
| `tests/` | Pruebas con `pytest`. Comprueban que el código reproduce exactamente la calibración 16_3 y la preparación de LAB016–024, que la regla de crecimiento hace lo que dice, y que la capa de CO₂ y el EKF cumplen sus propias ecuaciones (balances, jacobianos, caso sintético). |
| `gui_replay/` | Replay acelerado de LAB025–027 con el EKF dentro de la GUI (guía en `gui_replay/CLAUDE.md`). Incluye, como variante **experimental sin adoptar**, el botón que excluye el CO₂ de los muestreos |
| `results/` | Resultados de evaluaciones. `intervenciones_co2/` se regenera con `python gui_replay/evaluar_intervenciones.py` |
| `notebooks/` | Notebooks en pares `.source.ipynb` (código, sin salidas) y `.executed.ipynb` (misma versión, ejecutada con figuras y tablas). Importan desde `src/fermentacion/` y leen parámetros solo desde `configs/`. |
| `data/` | Copia completa de los datos. `original/` es lo irremplazable; `sources.csv` registra procedencia y hash. `cleaned/`, `processed/` y `compatibility/` son derivados congelados. |
| `docs/memoria/` | Fuentes LaTeX de la memoria. |
| `docs/presentaciones/` | Ppt vigente `modeloykalman_16_3_gf_sinumbral.pptx`, sus figuras y la plantilla. Las anteriores están en `anteriores/`. |
| `docs/P&ID/`, `docs/reference/` | P&ID de F1–F3 y auditoría temporal LAB001–018. |
| `references/` | Papers y código de referencia. |

`digital_twin/`, `hardware/` y `results/cad/` siguen en el repositorio anterior.

## Uso

Entorno conda `fermentation`. Para correr las pruebas, desde la raíz:

```powershell
python -m pytest
```

En un notebook dentro de `notebooks/`:

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parent / "src"))

from fermentacion import modelo
from fermentacion.datos import lotes_calibracion, lotes_validacion

theta, regla = modelo.cargar_parametros("../configs/parametros_16_3.json")
lotes, perfiles = lotes_calibracion("..")
tabla = modelo.simular(lotes[0], theta, regla)

validacion = lotes_validacion("..")          # {"LAB016": LoteValidacion, ...}
lab019 = validacion["LAB019"]                # .lote, .observaciones, .co2, .ventanas_co2, .horizonte, .muestras, .volumen

from fermentacion import gas, ekf
parametros = "../configs/parametros_16_3.json"
par_gas = gas.cargar_gas(parametros)
co2 = gas.simular(lab019.lote, theta, par_gas)          # química + Cd, q_pred
config = ekf.cargar_configuracion("../configs/ekf.json", parametros)
filtro = ekf.filtrar(lab019.lote, lab019.ventanas_co2, lab019.horizonte, theta, par_gas, config)
# filtro.estados (estados y sd), filtro.ventanas (innovación, NIS); ~1 min por lote
```

## Notebooks

La calibración de trabajo es `calibracion_secuencial`: YAN tratado, esquema
secuencial, ocho parámetros químicos libres de 16_3, crecimiento corregido y
CO₂ ajustado con medianas horarias. Sus parámetros están en
`configs/parametros_calibracion_secuencial.json`.

El notebook agrupa cada variable en una figura: los seis lotes de calibración
química se presentan juntos. Calibración, holdout y transferencia están separados.
En CO₂ se dibujan líneas medidas y predichas, sin marcadores, en paneles altos.
Las figuras y tablas se muestran únicamente en el notebook; no se exportan archivos.
El YAN de LAB004–009 se dibuja y evalúa con las mismas correcciones y exclusiones
utilizadas en el ajuste. Por defecto se conservan los parámetros ya estimados;
`ejecucion.recalibrar` en `configs/ajustes_calibracion_secuencial.json` permite
repetir la estimación.

| Tema | Código | Resultados |
|---|---|---|
| Preparación de datos LAB004–009, MS007–016 y LAB013–015; LAB016–024 tal como entran al modelo | [Código](notebooks/preparing_data/preparing_data.source.ipynb) | [Resultados](notebooks/preparing_data/preparing_data.executed.ipynb) |
| Perfiles LAB022–024 (Y15, Oculyze, temperatura y CO₂) | [Código](notebooks/preparing_data/lab022_024_data.source.ipynb) | [Resultados](notebooks/preparing_data/lab022_024_data.executed.ipynb) |
| Calibración secuencial vigente | [Código](notebooks/calibraciones/calibracion_secuencial.source.ipynb) | [Resultados](notebooks/calibraciones/calibracion_secuencial.executed.ipynb) |
| Referencia 16_3 con reglas vigentes, sin recalibrar | [Código](notebooks/calibraciones/16_3_reglas_vigentes.source.ipynb) | [Resultados](notebooks/calibraciones/16_3_reglas_vigentes.executed.ipynb) |
| Sensibilidad e identificabilidad de la calibración secuencial | [Código](notebooks/analisis/sensibilidad_identificabilidad.source.ipynb) | [Resultados](notebooks/analisis/sensibilidad_identificabilidad.executed.ipynb) |
| Exclusión del CO₂ perturbado por los muestreos, LAB025–027 (experimental) | [Código](notebooks/EKF/intervenciones_co2.source.ipynb) | [Resultados](notebooks/EKF/intervenciones_co2.executed.ipynb) |

Las recalibraciones de nueve libres (K_G0 libre; YAN tratado y crudo, esquemas
secuencial y conjunto) se descartaron por dar valores sin sentido físico. Se
borraron sus notebooks, sus archivos de parámetros y `ajustes_recalibracion.json`;
quedan en el historial de git.

Para regenerar un `.executed`, desde la carpeta del notebook:

```powershell
jupyter nbconvert --to notebook --execute nombre.source.ipynb --output nombre.executed.ipynb
```

`lab022_024_data` reescribe `data/processed/lab022_024_co2_30min_imputed.csv` (mismo contenido).

## Pendiente

- Decidir X₀ de LAB023–024 (ver `pendientes` en los configs).
