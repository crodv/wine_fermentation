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
Los resultados quedan en `salidas/<fecha>/ekf_<lote>_estados.csv`,
`ekf_<lote>_ventanas.csv` y `muestreos_<lote>.csv`.

## Botón de muestreo

Al sacar una muestra o agregar la nutrición, el caudalímetro pierde la señal y
luego marca un pico: esas lecturas no son caudal real. Cada fermentador tiene un
botón con dos estados, independiente de los otros. Sirve igual para muestreos y
nutriciones:

1. **Iniciar muestreo**, antes de tocar el fermentador. Desde ahí el CO₂ no entra
   al EKF.
2. **Finalizar muestreo**, con el caudalímetro reconectado. Se excluye 1 min más
   (recuperación) y el CO₂ vuelve a usarse.

La duración la decide el operador: nunca se finaliza solo. A los 10 min la franja
se pone roja y pregunta si falta finalizar. La adquisición, los registros y el
modelo siguen igual durante el muestreo. El contador usa la hora simulada, no la
real. Las horas de inicio y fin quedan en `salidas/<fecha>/muestreos_<lote>.csv`.

- El replay pulsa solo: 9 muestreos y 1 nutrición por lote. **Esas pulsaciones son
  simuladas** (dicen "simulado"): se dedujeron de la señal, porque las horas reales
  del operador no se conocen. Inicio: 30 s antes de la primera lectura perturbada.
  Fin: primera lectura normal, si la señal no vuelve a perturbarse. Están en
  `datos/muestreos_simulados.csv`.
- En una nutrición el botón solo excluye el CO₂. La dosis y su hora entran al modelo
  por separado, desde `lotes_replay.json`.
- También se puede pulsar a mano. Lo simulado no interrumpe un muestreo manual.
- El EKF recibe cada pulsación cuando el reloj llega a su hora. Con el muestreo
  activo no sabe cuándo terminará. No se modifican ventanas ya cerradas.
- El tramo excluido no cuenta como hueco. La ventana vale si el resto cumple las
  reglas de siempre y cubre al menos 60 % de los 30 min: admite 11 min de muestreo
  más 1 de recuperación. Si no vale, no hay corrección y el modelo sigue avanzando.
- Ajustes en `muestreo.json`. Resultados en el PC, en
  `gui_replay/resultados_muestreos/RESULTADOS.md`.
- Para ver el contador conviene x10 a x60. A x600 o Máxima un muestreo dura un
  instante; el reloj se detiene en cada pulsación para mostrar el cambio de estado.

## Archivos

| Archivo | Qué hace |
|---|---|
| `iniciar_replay.py` | Lanzador. Fija `SIMULADOR=1`, así nunca se mueven relés ni bombas |
| `panel_replay.py` | Capa sobre la GUI: barra, cuadro del EKF, datos desde el CSV |
| `ventana_ekf.py` | Gráfico del EKF |
| `ventana_intervenciones.py` | Gráfico "CO₂ y muestreos": caudal crudo, tramos excluidos y estado de cada ventana |
| `muestreos.py`, `muestreo.json` | Estados del botón, operador simulado y ajustes |
| `ekf_muestreos.py` | EKF que excluye el CO₂ de los muestreos |
| `ekf_intervenciones.py` | Exclusión de tramos y cobertura, base del anterior |
| `ekf_en_linea.py` | EKF ventana a ventana y un proceso por fermentador |
| `replay.py` | Reloj simulado y lector de los CSV |
| `GUI_Final_corrected.py` | La GUI del tablero, sin cambios |
| `fermentacion/`, `configs/` | Modelo, EKF y parámetros, copiados del repositorio |
| `datos/` | CSV originales, `lotes_replay.json` (iniciales, pulso, muestras) y `muestreos_simulados.csv` (pulsaciones deducidas de la señal) |

## Qué no tocar aquí

- `fermentacion/`, `configs/`, `datos/` y `GUI_Final_corrected.py` son copias.
  Se cambian solo en el PC, en el repositorio `wine_fermentation_v2`, y se
  vuelve a generar la carpeta con `gui_replay/armar_paquete.py`.
- No quitar `SIMULADOR=1` del lanzador.
- Aquí sí se puede ajustar lo propio de la Raspberry: `panel_replay.py`,
  `ventana_ekf.py`, `ventana_intervenciones.py` e `iniciar_replay.py` (pantalla, tamaño, velocidad).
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
- [ ] A x60, desde las 15,5 h, el botón pasa solo a "Finalizar muestreo", el contador
  sube, y luego aparece la recuperación. Los tres fermentadores van por separado.
- [ ] Pulsar a mano Iniciar y Finalizar en un fermentador no afecta a los otros.
- [ ] Un muestreo de más de 10 min muestra el aviso rojo y sigue activo.
- [ ] "CO₂ y muestreos" abierto no frena la GUI.
- [ ] Un lote completo termina sin errores y sin quedarse sin memoria.

## Pendiente para usarlo en operación real

- Llevar el botón de muestreo a la GUI real, después de probarlo aquí. Guardar sus
  pulsaciones para recuperarlas tras un reinicio.
- Conectar el EKF a los sensores en vez del CSV (`GestorEKF.enviar` recibe
  segundos desde la inoculación, SCCM crudos y °C).
- Pantalla para ingresar inoculación, condiciones iniciales, nutrición (hora y
  dosis) y volumen.
- Recuperar el estado tras un reinicio, recalculando desde los respaldos.
- Falla del sensor DS18B20: la GUI entrega 20 °C fijos y el EKF los tomaría como
  una lectura real.

## Cambios hechos en la Raspberry

(Anotar aquí fecha, archivo y motivo.)
