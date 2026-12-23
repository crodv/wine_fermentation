# Validación del replay con mediana

Generado por `validar.py` el 2026-12-23 11:56 en 14 min, sobre el commit f36077f y los archivos de trabajo.

## Corrida continua frente al cálculo del notebook

Diferencia máxima entre `backup_global_ekf.csv` y `replay_mediana.ejecutar`, en todos los cierres.

| Lote | k_Q | Cierres | Columnas | Diferencia máxima | NIS medio |
|---|---|---|---|---|---|
| LAB025 | 17.3296 | 415 | 33 | 0 | 0.5383 |
| LAB026 | 17.3296 | 415 | 33 | 0 | 0.8498 |
| LAB027 | 17.3296 | 415 | 33 | 0 | 0.7746 |
| LAB025 | 11.5352 | 415 | 33 | 0 | 0.5834 |
| LAB026 | 11.5352 | 415 | 33 | 0 | 0.9027 |
| LAB027 | 11.5352 | 415 | 33 | 0 | 0.8582 |

## Corrida interrumpida y recuperada

Proceso terminado a la fuerza 5 veces, con 95, 253, 357, 423, 540 filas ya escritas.

- Filas de `backup_global_ekf.csv` idénticas a la corrida continua: sí (1245).
- Estado final del EKF idéntico, incluidas las covarianzas: sí.
- Eventos repetidos: 0.
