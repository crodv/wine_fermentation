# Replay con EKF y mediana causal del CO₂

Responder en español. Esta guía da el contexto para trabajar en la Raspberry Pi,
donde no está el repositorio completo.

## Qué es

La GUI del tablero (Tkinter, 3 fermentadores) corre con datos ya grabados de
LAB025, LAB026 y LAB027 como si llegaran de los sensores, con un reloj
acelerado. Un filtro de Kalman extendido (EKF) recibe el CO₂ y la temperatura y
estima azúcares, etanol, biomasa y YAN.

Hay dos versiones, independientes, para decidir cuál llevar a la GUI real:

| | `gui_replay/` | `gui_replay_median/` (esta) |
|---|---|---|
| Perturbaciones del CO₂ | Botón de muestreo: excluye el tramo | Mediana móvil causal de 20 min, sin botón |
| k_Q | 11,54 | 17,33, resintonizado para la mediana |
| Inicio del lote | Fijo, desde un archivo | Botón «Nueva fermentación» |
| Tras un corte | Empieza de cero | Recupera el estado guardado |

Cambian dos cosas del cálculo a la vez, el filtro y k_Q. Para separar sus efectos,
poner `"k_Q": null` en `configs/ekf_mediana.json`: usa el valor original.

- Raspberry Pi 5 de 4 GB: equipo de prueba, sin sensores.
- Raspberry Pi 4 de 8 GB: la del tablero. No instalar ni probar nada en ella
  durante una fermentación.

## Cómo se ejecuta

Con el entorno (.venv) de la GUI activo, desde esta carpeta:

```bash
python -c "import numpy, scipy, matplotlib, PIL, tkinter, pandas"   # si falla pandas: pip install pandas
python iniciar_replay.py --medir 12          # sin pantalla: velocidad del EKF en este equipo
python iniciar_replay.py                     # GUI a x60
python iniciar_replay.py --automatico        # parte con LAB025–027 ya iniciados
```

`--velocidad x300` cambia la velocidad inicial. `--recuperar` y `--nueva` evitan la
pregunta del inicio. Las dos versiones pueden estar abiertas al mismo tiempo; en la
Pi conviene correrlas de a una, porque cada una usa tres procesos.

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
- **Copiar de**: volumen y condiciones de otro fermentador, sin lote ni t0.
- **Finalizar**: cierra la fermentación. Sus archivos se conservan.

Las muestras de laboratorio aparecen en el gráfico solo si el código del lote es el
del experimento grabado en ese fermentador.

## Tratamiento del CO₂

1. Cada lectura cruda (SCCM) se reemplaza por la mediana de los últimos 20 min. El
   historial continúa entre bloques y se reinicia tras un hueco mayor a 2 min.
2. Cada 30 min, desde la inoculación, se promedia esa mediana: eso recibe el EKF.
3. El bloque vale con al menos 30 lecturas y sin huecos mayores a 2 min. Corrige si
   el anterior también vale. Si no, el modelo avanza sin corregir.

En cada cierre entran solo lecturas de CO₂, temperatura y nutriciones hasta esa hora.
Es el tratamiento de `notebooks/EKF/ekf_mediana_co2_en_linea.source.ipynb`, con
`fermentacion/replay_mediana.py`. La mediana agrega unos 10 min de retardo y puede
saltar cuando el caudal alterna entre dos niveles (LAB019, 96–108 h).

La nutrición entra al modelo a su hora real, con su masa de nitrógeno dividida por
el volumen ingresado. Los respaldos no la registran: viene de `lotes_replay.json`.

## Respaldos y recuperación

En `salidas/<fecha>/`:

| Archivo | Contenido |
|---|---|
| `Backup/backup_global_ekf.csv` | Una fila por cierre: estados, desviaciones (`sd_`), CO₂ medido y predicho, ganancia, NIS, asimilación |
| `Backup/backup_global_eventos.csv` | Inoculaciones, inicio del EKF, nutriciones, bloques no válidos, errores, recuperaciones |
| `Backup/estados/<F>_<lote>_<corrida>.json` | Configuración y estado completo del EKF |
| `sesion.json` | Hora simulada y velocidad |

- Unidades: X, N, G, F, E, Cd y GF en g/L (el YAN también, en la columna `N`); CO₂ en
  g/(L·h). Las columnas `_sin_ekf` son el modelo sin correcciones.
- Las horas son siempre las del reloj simulado; solo el nombre de la carpeta es real.
- `corrida` numera las fermentaciones de una sesión. Una fila se identifica por
  corrida y cierre, y no se escribe dos veces.
- El estado y la sesión se escriben en un archivo temporal que reemplaza al anterior.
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
| `operacion.py` | Fermentaciones en curso: lecturas, EKF y respaldos, sin pantalla |
| `respaldos.py` | CSV sin repetidos y archivos de estado |
| `gestor_ekf.py` | Un proceso del EKF por fermentador |
| `ekf_mediana.py` | Mediana causal y estado que se guarda |
| `ekf_en_linea.py` | Motor del EKF ventana a ventana, igual al de `gui_replay/` |
| `ventana_ekf.py`, `ventana_co2.py` | Gráficos |
| `replay.py` | Reloj simulado y lector de los CSV |
| `GUI_Final_corrected.py` | La GUI del tablero, sin cambios |
| `configs/ekf_mediana.json` | k_Q de esta versión |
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
del notebook y con una corrida interrumpida a la fuerza (`resultados/VALIDACION.md`).
Las pruebas cortas: `pytest gui_replay_median/pruebas`, aparte de las de `gui_replay/`.

## Qué probar en la Raspberry

- [ ] `--medir 12`, con Claude Code cerrado: segundos por ventana y velocidad máxima.
- [ ] La GUI abre y cabe en la pantalla; el cuadro «Nueva fermentación» también.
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
- Registrar hora y dosis de cada nutrición.
- Falla del sensor DS18B20: la GUI entrega 20 °C fijos y el EKF los tomaría como
  una lectura real.

## Cambios hechos en la Raspberry

(Anotar aquí fecha, archivo y motivo.)
