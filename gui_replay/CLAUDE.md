# Replay de fermentaciones con EKF en la GUI

Responder en español. Esta guía da el contexto para trabajar en la Raspberry Pi,
donde no está el repositorio completo.

## Qué es

La GUI del tablero (Tkinter, 3 fermentadores) corre con datos ya grabados de
LAB025, LAB026 y LAB027 como si llegaran de los sensores, con un reloj
acelerado. Un filtro de Kalman extendido (EKF) recibe el CO₂ y la temperatura y
estima azúcares, etanol, biomasa y YAN. El objetivo es ver cómo se arma la curva
del EKF y probar el programa antes de usarlo en una fermentación real.

- Raspberry Pi 5 de 4 GB: equipo de prueba, sin sensores.
- Raspberry Pi 4 de 8 GB: la del tablero. No instalar ni probar nada en ella
  durante una fermentación.

## Cómo se ejecuta

Con el entorno (.venv) de la GUI activo, desde esta carpeta:

```bash
python -c "import numpy, scipy, matplotlib, PIL, tkinter, pandas"   # si falla pandas: pip install pandas
python iniciar_replay.py --medir 12          # sin pantalla: velocidad del EKF en este equipo
python iniciar_replay.py                     # GUI a x60
python iniciar_replay.py --velocidad x300
```

`pandas` es lo único que el EKF agrega a lo que ya usa la GUI. En la Pi 5 los
pines (`RPi.GPIO`) no hacen falta para el replay.

La barra superior tiene pausa, velocidad (x1 a x600 y Máxima), hora simulada y
avance. Cada fermentador muestra sus estimaciones (± 95 %) y el botón "Gráfico
EKF". Si el EKF no alcanza, el reloj lo espera: no se saltan ventanas.
Los resultados quedan en `salidas/<fecha>/ekf_<lote>_estados.csv` y
`ekf_<lote>_ventanas.csv`.

## Archivos

| Archivo | Qué hace |
|---|---|
| `iniciar_replay.py` | Lanzador. Fija `SIMULADOR=1`, así nunca se mueven relés ni bombas |
| `panel_replay.py` | Capa sobre la GUI: barra, cuadro del EKF, datos desde el CSV |
| `ventana_ekf.py` | Gráfico del EKF |
| `ekf_en_linea.py` | EKF ventana a ventana y un proceso por fermentador |
| `replay.py` | Reloj simulado y lector de los CSV |
| `GUI_Final_corrected.py` | La GUI del tablero, sin cambios |
| `fermentacion/`, `configs/` | Modelo, EKF y parámetros, copiados del repositorio |
| `datos/` | CSV originales y `lotes_replay.json` (iniciales, pulso, muestras) |

## Qué no tocar aquí

- `fermentacion/`, `configs/`, `datos/` y `GUI_Final_corrected.py` son copias.
  Se cambian solo en el PC, en el repositorio `wine_fermentation_v2`, y se
  vuelve a generar la carpeta con `gui_replay/armar_paquete.py`.
- No quitar `SIMULADOR=1` del lanzador.
- Aquí sí se puede ajustar lo propio de la Raspberry: `panel_replay.py`,
  `ventana_ekf.py` e `iniciar_replay.py` (pantalla, tamaño, velocidad).
  Anotar cada cambio en la sección final, para llevarlo al repositorio.

## Hechos confirmados (no volver a preguntar)

- Caudalímetro 0–50 SCCM, calibrado con aire, factor de CO₂ 0,74.
- El EKF usa el caudal **crudo** (`flow_sccm`) en medias de 30 min, no el
  filtrado de la GUI. Una ventana es válida con ≥ 30 lecturas y sin huecos
  mayores a 2 min, y se asimila si la anterior también es válida.
- Volumen fijo de 2 L en LAB025–027.
- E₀ no se midió: es la media de LAB019–021 y no se grafica como muestra.
- Los respaldos no registran la nutrición; su hora y dosis vienen de
  `lotes_replay.json`.

## Diferencia con el EKF fuera de línea

El filtro de temperatura del repositorio es centrado y fuera de línea usa datos
posteriores. En línea se aplica la misma función solo con lo registrado hasta
el cierre de cada ventana. Todo lo demás es igual: con la misma temperatura, el
resultado coincide con `ekf.filtrar` (`tests/test_gui_replay.py`).

Medido en el PC con los tres lotes completos (2026-12-22): las 415 ventanas por
lote son las mismas y el RMSE de azúcares, biomasa y YAN cambia menos de 2,5 %.
La mayor diferencia es el etanol final de LAB026 (1,8 g/L, la mitad de la banda
del 95 %), que crece desde las 150 h, con la glucosa casi agotada. En estos lotes
no se midió etanol, así que no se sabe cuál valor es mejor.

## Qué probar en la Raspberry

- [ ] `--medir 12`: anotar segundos por ventana y velocidad máxima (referencia
  en el PC: 0,16 s por ventana, o 0,37 s con el equipo ocupado). Hacerlo con
  Claude Code cerrado, porque ocupa memoria y procesador.
- [ ] La GUI abre y cabe en la pantalla; la barra y los botones responden.
- [ ] x60 y x300: la velocidad real se acerca a la pedida.
- [ ] Con los tres gráficos EKF abiertos no se congela.
- [ ] Un lote completo termina sin errores y sin quedarse sin memoria.

## Pendiente para usarlo en operación real

- Conectar el EKF a los sensores en vez del CSV (`GestorEKF.enviar` recibe
  segundos desde la inoculación, SCCM crudos y °C).
- Pantalla para ingresar inoculación, condiciones iniciales, nutrición (hora y
  dosis) y volumen.
- Recuperar el estado tras un reinicio, recalculando desde los respaldos.
- Falla del sensor DS18B20: la GUI entrega 20 °C fijos y el EKF los tomaría como
  una lectura real.

## Cambios hechos en la Raspberry

(Anotar aquí fecha, archivo y motivo.)
