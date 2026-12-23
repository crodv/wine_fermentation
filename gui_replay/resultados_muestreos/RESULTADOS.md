# Botón Iniciar / Finalizar muestreo: comprobación en LAB025–027

Adoptado **para el replay** (2026-12-22): cobertura mínima de 60 %, observación
simple, dos ventanas válidas consecutivas, regla de huecos de 2 min, Q y R sin
cambios. La duración la decide el operador. El replay pulsa el botón en los
muestreos y en las 3 nutriciones. No se recalibró nada.

Se regenera en el PC, desde la raíz del repositorio:

```powershell
python gui_replay/evaluar_muestreos.py
python gui_replay/analizar_recuperacion.py
```

## Pulsaciones simuladas

Las horas reales del operador **no se conocen**: la planilla tiene una sola hora
para los tres fermentadores y la perturbación aparece entre 13 min antes y 10 min
después de ella. Las del replay se dedujeron de la señal completa, en
retrospectiva (`simular_muestreos.py`):

| Instante | Definición | Motivo |
|---|---|---|
| Iniciar | 30 s antes de la primera lectura con firma de corte | La señal ya cambia hasta 2 lecturas (≈ 21 s) antes |
| Finalizar | Primera lectura normal después de la última perturbada (≈ 10 s) | Señal de vuelta: caudalímetro reconectado |

Si la meseta del caudalímetro reaparece antes de 90 s, la intervención sigue. Pasa
en la nutrición de LAB025 (a los 62 s) y en las muestras 3 y 5 de LAB026 (31 s).
Cualquier valor entre 62 y 155 s da lo mismo.

Son 30 muestreos, de 1,0 a 4,1 min, y 3 nutriciones, de 3,4 a 6,2 min
([tabla](muestreos_simulados.csv), [gráfico](muestreos_simulados.png)). Que cubran
la firma de corte es por construcción, no un resultado. El último muestreo de cada
lote ocurre después del fin del replay (207,55 h), así que se reproducen 30 de 33.

El programa lo conoce solo `OperadorSimulado`. El EKF recibe "inicio" o "fin" con
su hora cuando el reloj llega a ella; el inicio no trae la hora de término.

## Recuperación de 1 min: se mantiene

![Recuperación](recuperacion.png)

- Tras Finalizar, el exceso supera 5 SCCM en 15 de 30 muestreos durante los
  primeros 30 s, en 7 entre 30 y 60 s y en 1 entre 60 y 90 s. Sin muestreo se
  esperaría menos de 1 en cada tramo. El pico de reconexión dura cerca de 1 min.
- El efecto es **pequeño**: el sesgo mediano que la cola deja en la media de 30 min
  baja de 0,28 a 0,21 √R. Cuesta 3 puntos de cobertura y no pierde correcciones.
- También absorbe una pulsación de Finalizar hasta 1 min adelantada.
- No elimina toda la cola: quedan 0,7 a 1,5 SCCM (mediana) hasta el minuto 5, y 2 o 3
  muestreos sobre 5 SCCM entre los minutos 2 y 5. No se alarga porque cada minuto
  extra corrige menos, y ese CO₂ puede ser real, liberado por la agitación
  (inferencia, no demostrada).

## Resultados del EKF

| | A: sin exclusión | Sin recuperación | **1 min** | 2 min |
|---|---|---|---|---|
| RMSE G+F [g/L] | 5,71 | 5,73 | **5,72** | 5,72 |
| RMSE glucosa / fructosa [g/L] | 3,71 / 3,86 | 3,77 / 3,86 | **3,77 / 3,86** | 3,77 / 3,86 |
| RMSE biomasa [g/L] | 0,442 | 0,444 | **0,444** | 0,444 |
| RMSE YAN [mg N/L] | 43,9 | 43,5 | **43,5** | 43,5 |
| NIS medio | 0,88 | 0,87 | **0,87** | 0,86 |
| NIS medio en ventanas con botón | 6,2 | 5,7 | **5,6** | 5,6 |
| Lecturas excluidas | 0 | 500 | **650** | 830 |
| Cobertura mínima [%] | – | 79 | **76** | 73 |
| Correcciones perdidas (de 1239) | 0 | 0 | **0** | 0 |

- **No se pierde ninguna corrección.** La intervención más larga, la nutrición de
  LAB025, excluye 7,2 min con la recuperación.
- **El RMSE no mejora ni empeora de forma apreciable.** La justificación es física:
  esas lecturas no son caudal. Sin exclusión, desvían la media de 30 min en 0,6 √R
  (mediana), hasta 1,9 √R.
- Frente a A, los estados cambian a lo más 1,1 g/L de G+F, 0,6 g/L de etanol (no
  medido), 0,04 g/L de biomasa y 6,1 mg N/L.
- El EKF original (A) da exactamente lo mismo que en las corridas anteriores.

### Nutriciones

| Ventana que cierra a las | Excluido | Media con / sin exclusión [g/(L·h)] | Predicho | NIS con / sin |
|---|---|---|---|---|
| LAB025, 89,5 h | 7,2 min | 0,433 / 0,463 | 0,454 | 0,14 / 0,02 |
| LAB026, 89,5 h | 4,4 min | 0,526 / 0,555 | 0,712 | 8,8 / 6,4 |
| LAB027, 70,5 h | 6,2 min | 0,506 / 0,535 | 0,803 | 22,3 / 18,2 |

En LAB026 y LAB027 el modelo predice bastante más CO₂ que el medido en esa ventana,
con o sin botón. Las lecturas falsas de la meseta subían la media y tapaban parte
de esa diferencia; por eso el NIS sube al excluirlas. No es un efecto del botón,
y su causa no se estudió aquí.

### Si el operador no pulsa a tiempo

Diferencia con las pulsaciones a tiempo (1 min de recuperación):

| Variante | Media de 30 min: mediana / máx. [√R] | G+F, máx. [g/L] | Cobertura mínima | Perdidas |
|---|---|---|---|---|
| Inicia 1 min tarde | **0,19** / 0,49 | 0,69 | 79 % | 0 |
| Finaliza 1 min antes | 0,04 / 0,29 | 0,52 | 79 % | 0 |
| Finaliza 3 min después | 0,04 / 0,67 | 0,94 | 66 % | 0 |
| No pulsa en las nutriciones | 0,00 / 0,66 | 0,74 | 83 % | 0 |
| No pulsa nunca (A) | 0,61 / 1,94 | 1,06 | – | 0 |

- En la ventana típica, iniciar tarde es lo que más ensucia la media: deja entrar
  lecturas falsas. Finalizar antes o después casi no la mueve.
- Finalizar 3 min tarde no es inocuo: descarta caudal real y en LAB025 corre G+F
  hasta 0,9 g/L. El RMSE de G+F queda igual en todas las variantes (5,71 a 5,73).
- Los máximos de G+F son casi todos de LAB025, el lote más sensible.

## Límites

- Evaluación exploratoria: los mismos lotes definieron el tratamiento.
- Hay picos sin hora anotada que el replay no excluye. Varios aparecen de un
  fermentador al siguiente con cerca de 1 min de diferencia, por ejemplo el 24-11
  a las 17:05. Parecen manipulaciones no registradas (inferencia).
- No se ha medido velocidad ni memoria en la Raspberry Pi 5.
