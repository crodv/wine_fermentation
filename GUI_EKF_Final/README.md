# GUI EKF Final

Aplicación autónoma para el tablero de tres fermentadores. Copiar la carpeta completa a la Raspberry Pi 4. El archivo de entrada es `GUI_EKF_Final.py`.

La distribución incluye exclusivamente el control del tablero, la adquisición, el procesamiento de lecturas, el modelo físico, el EKF y sus respaldos. El modo de prueba genera entradas sintéticas localmente.

## Ejecutar

En el entorno Python que utiliza actualmente la GUI del tablero, desde esta carpeta:

```bash
python GUI_EKF_Final.py --comprobar
python GUI_EKF_Final.py
```

Para una prueba sin hardware en la Raspberry Pi 5 o en Windows:

```bash
python GUI_EKF_Final.py --prueba
```

El modo de prueba utiliza una carpeta de datos independiente. La aplicación real usa las asignaciones de GPIO, ADS1115 y DS18B20 de la GUI del tablero. Se requieren Tkinter, los paquetes de `requirements.txt` y las bibliotecas de hardware que ya utiliza el tablero (RPi.GPIO, Blinka y ADS1115). Verificar los tres canales y las tres temperaturas con las conexiones reales antes de iniciar un lote.

## Operación

- Registrar una nueva fermentación por reactor, con volumen, hora de inoculación y condiciones iniciales. Se pueden completar después las condiciones pendientes.
- El EKF utiliza CO₂ crudo, mediana causal de 20 minutos, media de bloques de 30 minutos y k_Q = 17,32963394470172. Cada fermentador calcula en un proceso independiente.
- El gráfico contiene CO₂, biomasa viable, YAN, glucosa, fructosa y etanol, con sus bandas del 95 %. El CO₂ medido es el que entra al EKF.
- Registrar únicamente las extracciones que se retiran definitivamente. La nutrición líquida añade volumen y diluye todas las concentraciones, incluido Cd, junto con la covarianza.
- La dosis predeterminada por reactor es 0,4 g de FDA y 1 g de SFX en 100 mL. Modificarla en «Nutrición» cuando cambie la composición de la solución.
- Programar 92 segundos a 1000 Hz en el calendario existente para entregar aproximadamente 100 mL. La aplicación registra automáticamente solo los bombeos iniciados por el calendario. Calcula el volumen con 1,087 mL/s y escala la masa nominal de nutrientes según la concentración de la solución configurada. El pulso entra al EKF al terminar la activación programada.
- La bomba manual puede utilizarse para cebado, limpieza o aplicación manual. En caso de nutrición manual, registrar posteriormente el aporte mediante «Registrar dosis». Si una bomba ya está funcionando manualmente al llegar una hora del calendario, confirmar manualmente la dosis aplicada. Las activaciones programadas a otra frecuencia o interrumpidas por un corte requieren confirmar la dosis real.

## Respaldos

La carpeta predeterminada es `Datos/Backup/`. Se conservan los CSV de CO₂ y temperatura, además de los de estimaciones y eventos del EKF. `lecturas_ekf.sqlite` conserva las lecturas válidas con sus horas para reconstruir el filtro. Los archivos JSON de estado contienen las condiciones, volumen, eventos y estado del EKF, y `control.json` guarda los calendarios y ajustes.

Al volver a abrir la aplicación se retoman las fermentaciones abiertas desde su último cierre guardado. Los huecos de CO₂ quedan sin corrección y la predicción continúa con la última temperatura disponible. La recuperación no reactiva automáticamente una bomba que quedó en marcha durante un corte. Para reconstruir desde una inoculación anterior, la aplicación debe haber registrado las lecturas desde esa hora.

## Validación

Las pruebas en `pruebas/` comprueban adquisición de lecturas, arranque de la interfaz sin hardware, gráficos, balance de volumen, nutrición, restauración del EKF y ausencia de duplicación de eventos. La comunicación física con el tablero y la calibración de las bombas deben verificarse en la Raspberry Pi 4 en banco.
