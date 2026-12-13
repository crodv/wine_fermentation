# Confirmed CO2 instrumentation

Before discussing or editing CO2 measurement, conversion or Kalman measurement
uncertainty, read `configs/co2_instrument.json`.

The user explicitly confirmed on 2026-11-05:

- Instrument range: **0–50 SCCM**.
- Calibration gas: **air**.
- CO2 conversion factor: **0.74**, confirmed correct for this setup.

Treat these as established user-provided facts. Do not ask the user to confirm
them again, and do not mark them as pending in reports or notebooks. Revisit
them only if the user reports an instrumentation change or contradictory new
evidence requires investigation. This confirmation does not supply a standard
deviation for R or resolve the manufacturer's unspecified basis for the ±4%
gas-conversion accuracy.

# Confirmed corrected initial viable biomass

Before preparing, plotting or interpreting initial biomass, read
`configs/biomass_initial_conditions.json`. The user confirmed on 2026-11-21
that the previously labelled reference values ARE the real corrected initial
measurements, not alternative model assumptions:

- LAB019: 0.2831619028436019 g/L.
- LAB020: 0.1533416694312796 g/L.
- LAB021: 0.2700000000000000 g/L.

Always use these values both as X0 and as the initial measured biomass point.
Earlier uncorrected initial values in archival chemistry tables are superseded;
do not plot, compare, or describe them as another valid initial measurement.
Do not infer a discrepancy between measured initial biomass and model initial
biomass from those superseded entries. Apply the correction in the analysis
view without overwriting raw archives. Keep subsequent samples unchanged.
Plot the initial sample with the same marker and series legend as the other
biomass samples, with no separate initial-sample legend or marker.
Sensitivity scenarios are hypothetical changes to this confirmed measurement,
not evidence that this corrected measurement is wrong. Revisit the values only
if the user supplies a new correction.

# Parámetros y modelo

- `configs/parametros_16_3.json` es la calibración 16_3 de la ppt
  `modeloykalman_16_3_gf_sinumbral`. Se conserva para comparar con las
  calibraciones nuevas. Sus `"pendientes"` siguen abiertos hasta que el usuario
  los decida.
- El usuario va a recalibrar la química. Cada calibración nueva va en su propio
  archivo de `configs/`, con el mismo formato.
- Regla de crecimiento (`src/fermentacion/modelo.py`): la regla válida es
  `"alguno"`. El crecimiento sigue mientras quede glucosa o fructosa y, si se
  agota uno, el azúcar restante paga todo el requerimiento de crecimiento.
  `"alguno_16_3"` existe solo para reproducir la calibración 16_3.
- `configs/inicio_theta_full.json` es un vector de inicio para recalibrar
  (theta_full normalizado), no una calibración: no tiene regla de crecimiento.
- La preparación de LAB016–024 (`lotes_validacion` en `datos.py`) se configura
  en `configs/datos_validacion.json` y reproduce exactamente la del 16_2/16_3.
  Sus `"pendientes"` siguen abiertos hasta que el usuario los decida.
- El EKF (`ekf.py`) usa las mismas ecuaciones de `modelo.py` y `gas.py`, y el
  mismo integrador (`modelo.integrar`), sin copias propias. Sus ajustes van en
  `configs/ekf.json`; kLa, ganancia y D_θ salen del archivo de parámetros de la
  calibración (un solo par de gas para el modelo y el EKF). No se compara ni se
  reproduce el EKF de la ppt 16_3. El "reparto del YAN" de los EKF17/18 queda fuera; si se quiere probar, entra como
  variante del modelo, calibrada y comparada como cualquier otra.
- Fuente de CO₂: Y_X/CO₂ = 12,72 kg X/kg CO₂ e Y_E/CO₂ = 1,05 kg E/kg CO₂, fijos,
  de Zenteno et al. (2010), tabla de parámetros (estimados estequiométricamente
  según Pascal et al., 1995). `references/modeling/Zenteno_2010.pdf`.
- Los parámetros se leen solo desde `configs/`. Los notebooks importan desde
  `src/fermentacion/`. No ejecutar celdas de otros notebooks ni leer valores
  desde salidas impresas. Nada de este repositorio importa ni lee archivos del
  repositorio anterior.
- `pytest` debe pasar después de cada cambio en `src/` o `configs/`.
- Notebooks en pares, en la misma carpeta: `nombre.source.ipynb` (sin salidas)
  y `nombre.executed.ipynb` (generado con `jupyter nbconvert --execute` desde el
  source, de arriba abajo). Se edita el source y se regenera el executed; los
  dos deben coincidir en código.

# Condiciones iniciales heredadas (LAB016–018 y E₀ de LAB022–024)

Decidido por el usuario el 2026-12-02: LAB016–018 son del mismo mosto que
LAB019–021 y no tienen química inicial medida. G₀, F₀, N₀ y E₀ son la media de
LAB019–021 en t = 0 (79,107 / 79,843 g/L, 228,93 mg N/L, 11,918 g/L),
calculada en `datos.py` según `iniciales_heredadas` de
`configs/datos_validacion.json`. Por la misma decisión, E₀ de LAB022–024 (sin
etanol medido) también es esa media; reemplaza el valor fijo 10,010194 g/L de
origen no documentado. Son entradas del modelo, no observaciones: no
se grafican como muestras ni entran al RMSE. X₀ se mantiene en 0,39 g/L (13
millones de células viables/mL, recuento del usuario). Las mediciones de cada
lote están en `LoteValidacion.observaciones`; los notebooks no arman muestras
por su cuenta.

# Densidad a azúcar en LAB016–018

Confirmado por el usuario el 2026-11-25: la conversión de densidad a azúcar
G+F para **LAB016–018** es `2.5*(rho - 1000)`, **sin restar 16 g/L**, y aplica
solo a esos lotes. Está en `densidad_a_azucar` de `configs/datos_validacion.json`. No tratar el −16 como vigente ni pedir confirmación de nuevo.

# Muestras en gráficos y RMSE

Decidido por el usuario el 2026-12-12:

- La medición inicial se grafica en **todos** los gráficos de muestras, con el
  mismo marcador que las demás, aunque la simulación parta después (LAB022–024
  parten a 0,25 h y su química inicial es de t = 0). No filtrar muestras por
  `lote.tiempo[0]` al graficar; sí se excluye la inicial del RMSE. Las
  condiciones iniciales heredadas siguen sin graficarse (no son mediciones).
- El YAN de los lotes de validación (LAB016–027) usa la misma regla que la
  calibración (`tratamiento_yan`: lecturas ≤ 20 mg N/L a cero; exclusión desde
  agotamiento + 12 h), en gráficos y RMSE. Está aplicado en
  `LoteValidacion.observaciones` (`yan_validacion` de
  `configs/datos_validacion.json`); las lecturas originales quedan en
  `observaciones_crudas`, que es lo que usa `lote_de_calibracion`. En
  LAB022–027 ninguna lectura llega a cero después del pulso y no se excluye
  nada.

# Forma de trabajo

- No escribir código ni archivos del proyecto hasta que el usuario lo pida de
  forma explícita. Responder preguntas o entregar datos no es una autorización.
  Leer el repositorio para fundamentar sí está permitido.
- Respaldar las decisiones de modelado y del EKF con literatura externa
  verificada (autor, año, revista y enlace), no solo con `references/`.
  Distinguir lo verificado de lo inferido.
- Entorno: en PowerShell, `Enable-Conda` y luego `conda activate fermentation`.
  `Enable-Conda` es una función del perfil
  `~/Documents/WindowsPowerShell/profile.ps1`. Ejecutar desde la raíz del repo.
