# Revisión de la nutrición líquida en el replay

## Qué se comparó

Se procesaron LAB025, LAB026 y LAB027 hasta las 207,5 h, con 415 cierres por lote.
Se conservó el ajuste de `configs/ekf_mediana.json`. La rama histórica con nutrición
directa coincidió con el motor de referencia de `gui_replay` al aplicar la misma
mediana causal. La diferencia máxima fue cero en las 33 columnas comparadas.

En cada lote se usó el mismo estado previo, la misma masa nominal de nitrógeno
y la misma hora de aplicación para comparar la dosis directa con la incorporación
de 100 mL. El volumen inicial fue 2 L, sin extracciones. El caudal histórico en SCCM
se mantuvo idéntico entre ramas y se convirtió con el volumen vigente.

Para repetir la comparación de las dos ramas desde la raíz del repositorio, ejecutar
`python gui_replay_median/validar.py --dilucion`. Los diagnósticos de esta opción
se imprimen en la terminal y no cambian el paquete ni los respaldos.

## Resultados

El salto de concentración por dilución es de un 4,76 %. La primera estimación
publicada incluye la evolución hasta el cierre y la corrección si corresponde.
Los máximos son diferencias absolutas entre simulaciones en todo el lote.

| Lote | Primer cierre tras el pulso | YAN directo / líquido (mg N/L) | Máx. diferencia G+F (g/L) | Máx. diferencia etanol (g/L) | NIS medio directo / líquido |
|---|---:|---:|---:|---:|---:|
| LAB025 | 89,5 h | 152,5 / 145,3 | 11,47 | 9,12 | 0,538 / 0,595 |
| LAB026 | 89,5 h | 87,7 / 83,5 | 3,09 | 4,76 | 0,850 / 0,823 |
| LAB027 | 70,5 h | 88,9 / 84,7 | 4,31 | 3,92 | 0,775 / 0,759 |

## Por qué destaca LAB025

La mayor separación de etanol aparece a las 98 h, unas nueve horas después
del pulso. El EKF estima 38,15 g/L en la rama directa y 29,03 g/L en la líquida.
El YAN estimado en ese cierre es 11,2 y 95,6 mg N/L, respectivamente.

En una prueba de diagnóstico en memoria se mantuvo únicamente el valor de Cd
previo al salto, conservando el resto del evento líquido, incluida la transformación
de covarianza. El etanol a las 98 h pasó a 36,38 g/L. Esa perturbación aislada
sirve para identificar sensibilidad y no constituye una modalidad del replay.

El código de intercambio de gas depende de la distancia de Cd a la saturación.
La modificación de Cd cambia cómo se relaciona la emisión con los estados. A las
98 h la innovación de CO₂ fue negativa en ambas ramas, pero la corrección de
etanol fue +0,45 g/L en la directa y −0,13 g/L en la líquida. La diferencia acumulada
depende de las correcciones sucesivas, además del cambio inicial de volumen.

Los registros corresponden a lotes con nutrición directa. Se desconoce la señal
que se habría medido con solución líquida. El ensayo permite comprobar el balance
y la sensibilidad del algoritmo, pero no atribuir la diferencia a un error experimental
ni validar la exactitud del EKF tras una dilución real. Se conservan Cd como concentración,
las ecuaciones de gas, la covarianza del salto y la sintonización original del replay.
