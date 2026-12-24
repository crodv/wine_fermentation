# Replay con EKF y mediana causal del CO₂

Responder en español. Esta guía da el contexto para trabajar en la Raspberry Pi,
donde no está el repositorio completo.

## Qué es

La GUI del tablero (Tkinter, 3 fermentadores) corre con datos ya grabados de
LAB025, LAB026 y LAB027 como si llegaran de los sensores, con un reloj
acelerado. Un filtro de Kalman extendido (EKF) recibe el CO₂ y la temperatura y
estima azúcares, etanol, biomasa y YAN. El volumen de cada fermentador cambia con
las extracciones y nutriciones registradas.

Hay dos versiones, independientes, para decidir cuál llevar a la GUI real:

| | `gui_replay/` | `gui_replay_median/` (esta) |
|---|---|---|
| Perturbaciones del CO₂ | Botón de muestreo: excluye el tramo | Mediana móvil causal de 20 min, sin botón |
| k_Q | 11,54 | 17,33, resintonizado para la mediana |
| Inicio del lote | Fijo, desde un archivo | Botón «Nueva fermentación» |
| Tras un corte | Empieza de cero | Recupera el estado guardado |
| Volumen | Constante | Cambia con extracciones y nutrición líquida |

Cambian dos cosas del cálculo a la vez, el filtro y k_Q. Para separar sus efectos,
poner `"k_Q": null` en `configs/ekf_mediana.json`: usa el valor original.

- Raspberry Pi 5 de 4 GB: equipo de prueba, sin sensores.
- Raspberry Pi 4 de 8 GB: la del tablero. No instalar ni probar nada en ella
  durante una fermentación.

## Cómo se ejecuta

En la Raspberry Pi 5, con el entorno que ya existe (Python 3.13). No crear otro ni usar
`/home/claudio/Desktop/voiceproject/.venv`, que es de otro proyecto:

```bash
source /home/claudio/Desktop/CyT/NEW_VERSION_CYT/.venv/bin/activate
cd /home/claudio/Desktop/CyT/NEW_VERSION_CYT/GUI_EKF_replay/gui_replay_median
python -c "import numpy, scipy, matplotlib, PIL, tkinter, pandas"   # si falla pandas: pip install pandas
python iniciar_replay.py --medir 12          # sin pantalla: velocidad del EKF en este equipo
python iniciar_replay.py                     # GUI a x60
python iniciar_replay.py --automatico        # parte con LAB025–027 ya iniciados
```

`--velocidad x300` cambia la velocidad inicial. `--recuperar` y `--nueva` evitan la
pregunta del inicio. Las dos versiones pueden estar abiertas al mismo tiempo; en la
Pi conviene correrlas de a una, porque cada una usa tres procesos.

**Al actualizar la carpeta**: borrar la anterior, o al menos su `ventana_co2.py`, que ya
no se usa. Las sesiones en `salidas/` de la versión sin volumen (formato 1) se conservan,
pero no se ofrecen para recuperar.

## Nueva fermentación

Cada fermentador tiene su botón. El cuadro pide código del lote, volumen (L),
biomasa viable, glucosa, fructosa y etanol (g/L), y YAN (mg N/L). El reloj simulado
se detiene mientras el cuadro está abierto.

- **t0**: al presionar «Iniciar», o fecha y hora escritas a mano. Si t0 ya pasó, el
  EKF se calcula desde la inoculación con las lecturas grabadas.
- **Condiciones incompletas**: se guarda t0 y el botón pasa a «Completar
  condiciones». Al completarlas, el EKF se reconstruye desde t0. El resultado es el
  mismo que si se hubieran ingresado al principio.
- **Precargar LAB02x**: condiciones y t0 reales del experimento grabado en ese
  fermentador. El etanol inicial no se midió: es la media de LAB019–021.
- **Copiar de**: volumen y condiciones de otro fermentador, sin lote, t0 ni nutrición.
- **Nutrición por reactor**: modalidad y dosis (ver «Volumen, extracciones y nutrición»).
- **Finalizar**: cierra la fermentación. Sus archivos se conservan.

Las muestras de laboratorio aparecen en el gráfico solo si el código del lote es el
del experimento grabado en ese fermentador.

## Volumen, extracciones y nutrición

El volumen es un dato conocido, no un estado del EKF: V = V₀ − retirado + añadido. Cada
panel muestra el actual, el inicial, lo retirado y lo añadido. Todo está en `balance.py`.

- **Registrar extracción**: solo lo que se retira y no se devuelve, en mL. Se registra a la
  hora simulada, con el reloj detenido mientras el cuadro está abierto. El mosto es
  homogéneo: cambia el volumen, no las concentraciones. No excluye lecturas ni toca la mediana.
- **Nutrición directa** (por omisión, la de los experimentos): N sube en m_N / V. El
  volumen no cambia.
- **Nutrición líquida**: V_nuevo = V + V_pulso y N_nuevo = (N·V + m_N) / V_nuevo. X, G, F, E y
  Cd se multiplican por V / V_nuevo, y la covarianza conjunta por el jacobiano de ese salto.
  La ganancia del CO₂ no se diluye. El modelo sin EKF recibe el mismo salto.
- FDA y SFX son los gramos que recibe **cada reactor**, no los del depósito. El N se calcula
  con las fracciones de `configs/datos_validacion.json`; 0,4 g de FDA y 1 g de SFX dan
  184,83 mg N. Los valores iniciales de la pantalla están en `configs/nutricion.json`.
- El botón **Nutrición** cambia la modalidad y la dosis de los pulsos que aún no ocurren.
  Los ya registrados no cambian.

**La hora de cada nutrición es la histórica** y la líquida reemplaza a la directa, no se
suma. Ese escenario sirve para probar la operación, no para predecir: el CO₂ grabado es de
reactores que no se diluyeron, y el EKF corregirá los estados hacia ese CO₂. Lo mismo vale
para las extracciones que se registren sobre LAB025–027, que no tuvieron ninguna documentada.

Detalles que importan al cambiar el código:

- El evento parte la ventana de 30 min: el modelo integra hasta su hora, salta y sigue.
- Una lectura del mismo segundo que el evento usa el volumen anterior. Un evento en el
  límite de una ventana pertenece a la ventana siguiente.
- La fuente de CO₂ se activa según el azúcar consumido, S₀ − (G + F). En un pulso líquido S₀
  se diluye igual que G y F; si no, la dilución parecería consumo.
- Las bombas no se controlan aquí. Referencia para la implementación real, calibradas a
  1000 Hz y con las mangueras cebadas: V [mL] = 1,087 · t [s], o t [s] = 0,92 · V [mL].

## Tratamiento del CO₂

1. Cada lectura cruda (SCCM) se reemplaza por la mediana de los últimos 20 min. El
   historial continúa entre bloques y se reinicia tras un hueco mayor a 2 min.
2. La mediana se convierte a g/(L·h) con el volumen que había en el instante de cada
   lectura. Cada 30 min, desde la inoculación, se promedia: eso recibe el EKF.
3. El bloque vale con al menos 30 lecturas y sin huecos mayores a 2 min. Corrige si
   el anterior también vale. Si no, el modelo avanza sin corregir.

En cada cierre entran solo lecturas de CO₂, temperatura y nutriciones hasta esa hora.
Es el tratamiento de `notebooks/EKF/ekf_mediana_co2_en_linea.source.ipynb`, con
`fermentacion/replay_mediana.py`. La mediana agrega unos 10 min de retardo y puede
saltar cuando el caudal alterna entre dos niveles (LAB019, 96–108 h).

La hora de las nutriciones viene de `lotes_replay.json`; los respaldos no la registran.

## Respaldos y recuperación

En `salidas/<fecha>/`:

| Archivo | Contenido |
|---|---|
| `Backup/backup_global_ekf.csv` | Una fila por cierre: estados, desviaciones (`sd_`), CO₂ medido y predicho, ganancia, NIS, asimilación |
| `Backup/backup_global_eventos.csv` | Inoculaciones, inicio del EKF, extracciones, nutriciones, bloques no válidos, errores, recuperaciones |
| `Backup/estados/<F>_<lote>_<corrida>.json` | Configuración, volumen, historial de extracciones y nutriciones, y estado completo del EKF |
| `sesion.json` | Hora simulada y velocidad |

- Unidades: X, N, G, F, E, Cd y GF en g/L (el YAN también, en la columna `N`); CO₂ en
  g/(L·h). Las columnas `_sin_ekf` son el modelo sin correcciones; ya no se grafican.
  `volumen_L` es el volumen al cierre.
- Cada extracción o nutrición guarda fecha y hora, tiempo desde la inoculación, volumen antes
  y después, mL retirados o añadidos y, si es nutrición, modalidad, FDA, SFX y masa de N.
- Las horas son siempre las del reloj simulado; solo el nombre de la carpeta es real.
- `corrida` numera las fermentaciones de una sesión. Una fila se identifica por
  corrida y cierre, y no se escribe dos veces.
- El estado y la sesión se escriben en un archivo temporal que reemplaza al anterior.
- Una extracción se guarda en disco al confirmarla, sin esperar el cierre de 30 min. Si no
  se pudo guardar, no se registra y el cuadro muestra el error. Al recuperar, el EKF recibe
  la lista completa y descarta los eventos que ya aplicó: no se pierden ni se repiten.
- Al iniciar, si quedaron fermentaciones abiertas, pregunta cuáles recuperar. El EKF
  sigue desde el último cierre guardado y procesa las lecturas pendientes.
- Si cambiaron los parámetros del EKF, no continúa el estado guardado: recalcula el
  lote desde la inoculación, como otra corrida.
- Si un CSV está abierto en Excel, el reloj se detiene, avisa y reintenta solo.

## Archivos

| Archivo | Qué hace |
|---|---|
| `iniciar_replay.py` | Lanzador. Fija `SIMULADOR=1`, así nunca se mueven relés ni bombas |
| `panel_replay.py` | Capa sobre la GUI: barra, cuadro del EKF, datos desde el CSV |
| `dialogo_fermentacion.py` | Cuadros de «Nueva fermentación» y de recuperación |
| `dialogo_volumen.py` | Cuadros de «Registrar extracción» y «Nutrición» |
| `balance.py` | Volumen, extracciones y masa de N de cada nutrición, sin pantalla |
| `operacion.py` | Fermentaciones en curso: lecturas, EKF y respaldos, sin pantalla |
| `respaldos.py` | CSV sin repetidos y archivos de estado |
| `gestor_ekf.py` | Un proceso del EKF por fermentador |
| `ekf_mediana.py` | Mediana causal y estado que se guarda |
| `ekf_en_linea.py` | Motor del EKF ventana a ventana. Parte del de `gui_replay/` y agrega el volumen y la dilución |
| `ventana_ekf.py` | Los seis gráficos del EKF |
| `replay.py` | Reloj simulado y lector de los CSV |
| `GUI_Final_corrected.py` | La GUI del tablero, sin cambios |
| `configs/ekf_mediana.json` | k_Q de esta versión |
| `configs/nutricion.json` | Modalidad y volumen de solución por omisión |
| `fermentacion/`, `configs/`, `datos/` | Modelo, parámetros y registros, copiados del repositorio |

Solo en el repositorio: `armar_paquete.py`, `validar.py`, `pruebas/` y `resultados/`.

## Qué no tocar aquí

- `fermentacion/`, `configs/`, `datos/`, `ekf_en_linea.py` y `GUI_Final_corrected.py`
  son copias. Se cambian solo en el PC, en el repositorio `wine_fermentation_v2`, y se
  vuelve a generar la carpeta con `python gui_replay_median/armar_paquete.py`.
- No quitar `SIMULADOR=1` del lanzador.
- Aquí sí se puede ajustar lo propio de la Raspberry: pantalla, tamaño y velocidad.
  Anotar cada cambio en la sección final, para llevarlo al repositorio.

## Hechos confirmados (no volver a preguntar)

- Caudalímetro 0–50 SCCM, calibrado con aire, factor de CO₂ 0,74.
- El EKF usa el caudal **crudo** (`flow_sccm`), no el filtrado de la GUI.
- Volumen fijo de 2 L en LAB025–027.

## Validación en el PC

`python gui_replay_median/validar.py` compara los tres lotes completos con el cálculo
del notebook, y un escenario con extracciones y nutrición líquida con el mismo escenario
interrumpido a la fuerza (`resultados/VALIDACION.md`).
La comparación falla si los resultados históricos difieren o si un dato ausente aparece
en un cierre distinto al de la referencia.

`python gui_replay_median/validar.py --dilucion` compara el pulso directo y el líquido
sin extracciones. Ambas corridas parten del mismo estado y covarianza del último cierre
previo al pulso. Muestra el YAN del primer cierre posterior y las mayores diferencias
con signo (líquida menos directa) hasta el final del lote. El YAN de ese primer cierre
ya incluye consumo y, cuando corresponde, corrección. Las diferencias se expresan en
g/L, salvo el flujo predicho en g/(L·h). Es una prueba de sensibilidad con las mismas
lecturas históricas, sin mediciones de una fermentación diluida.

Ejecutar las pruebas cortas con `pytest gui_replay_median/pruebas`, aparte de las de `gui_replay/`.

## Qué probar en la Raspberry

- [ ] `--medir 12`, con Claude Code cerrado: segundos por ventana y velocidad máxima.
- [ ] La GUI abre y cabe en la pantalla; el cuadro «Nueva fermentación» también.
- [ ] Los seis gráficos y la barra del cursor se leen completos en la pantalla.
- [ ] Registrar una extracción de 50 mL: el volumen baja a 1,950 L solo en ese fermentador.
- [ ] Elegir nutrición líquida en un fermentador y pasar su hora de nutrición (F1 27-11 10:23,
      F2 27-11 10:17, F3 26-11 15:25): sube 0,100 L, y los demás no cambian.
- [ ] Cortar justo después de una extracción y recuperar: aparece una sola vez.
- [ ] Precargar los tres lotes, copiar condiciones y dejar una incompleta.
- [ ] x60 y x300: la velocidad real se acerca a la pedida, también con gráficos abiertos.
- [ ] Cerrar la GUI, y también cortar la energía, y recuperar.
- [ ] Un lote completo termina sin errores y sin quedarse sin memoria.

## Pendiente para usarlo en operación real

- Decidir entre el botón de muestreo y la mediana.
- Conectar `Operacion` a los sensores: necesita las mismas consultas que
  `replay.FuenteCSV` (CO₂, temperatura y nutriciones entre dos horas), leídas de los
  respaldos de la GUI real. Mientras el programa está cerrado no hay lecturas; ese
  tramo queda como hueco.
- Que cada nutrición real entregue su hora y su dosis a `Operacion`. En el replay la hora
  viene de un archivo; con las bombas, el pulso dura unos 90 s y aquí se toma instantáneo.
- Falla del sensor DS18B20: la GUI entrega 20 °C fijos y el EKF los tomaría como
  una lectura real.

## Cambios hechos en la Raspberry

(Anotar aquí fecha, archivo y motivo.)
