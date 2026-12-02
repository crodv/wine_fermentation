# Protecciones pendientes de la GUI

Propuestas para ir probando de a una, sin sobrecargar la GUI. Marcar con `[x]`
o tachar (`~~texto~~`) a medida que se implementen o se descarten.

Versión de trabajo: `NEW_GUI_filtrado_vFINAL_CTRL_TEMP.py` (parte de
`NEW_GUI_filtrado_vFINAL.py`).

## Ya incluido en `NEW_GUI_filtrado_vFINAL_CTRL_TEMP.py`

- [x] Lógica de CTorrealba: al invertir entre frío y caliente, todo cerrado
  20 s (`min_off_between_sides`), con 60 s mínimos en un lado antes de invertir
  (`min_hold_seconds`).
- [x] Histéresis: un lado se abre al salir de la banda (SP ± banda) y se cierra
  recién al alcanzar el SP.
- [x] Tiempo mínimo abierto, 30 s (`min_on_seconds`), y tiempo mínimo cerrado,
  30 s (`min_off_seconds`), contra aperturas y cierres en segundos
  consecutivos.

Valores iniciales, a revisar con los registros: si al cerrar en el SP la
deriva lleva la temperatura hasta el borde opuesto de la banda, conviene
ajustar el punto de cierre o los tiempos.

## Pendientes

### 1. Falla del sensor DS18B20 (prioritaria)
- [ ] `read_temp_ds18b20` devuelve 20,0 °C fijos cuando falla la lectura. El
  control actúa con ese valor y se guarda en el CSV como dato real (episodio
  del 21 sep en F2: abrió el frío con SP 16 °C y el mosto bajó de 16,4 a
  14,9 °C).
- [ ] Ante lectura inválida: devolver "sin dato", cerrar ambas parejas tras
  varias fallas seguidas, alarma en la GUI y no registrar el valor.
- [ ] Validar lecturas con CRC correcto: descartar 85,0 °C (encendido),
  −127 °C (sin conexión), valores fuera de rango físico (p. ej. 0–40 °C) y
  saltos imposibles entre lecturas.
- [ ] Corregir el `finally` que reinicia `_last_temp_error` en cada lectura:
  impide que el aviso de error se imprima una sola vez.

### 2. Sensor equivocado
- [ ] Si falta un sensor, el índice se ajusta al último disponible y un
  fermentador puede quedar controlado con el sensor de otro, sin aviso.
  Asignar cada sensor por su número de serie (`28-xxxx`) y marcar falla si no
  está.

### 3. Frío y caliente nunca abiertos a la vez
- [ ] Hoy lo garantiza la lógica del control (y los botones manuales cierran un
  lado al abrir el otro). Opcional como respaldo: impedirlo también en
  `_apply_relays` y apagar siempre antes de encender.

### 4. Tiempo máximo con una pareja abierta (alarma)
- [ ] Si un lado lleva mucho tiempo abierto y la temperatura no se acerca al
  SP: baño apagado, válvula manual cerrada, solenoide pegada o manguera
  doblada. Solo alarma en la GUI, sin cerrar.

### 5. Límites absolutos de temperatura (alarma)
- [ ] Alarma si el mosto se aleja demasiado del SP (p. ej. ±3 °C) o supera un
  máximo absoluto peligroso para la levadura.

### 6. Estado seguro al cerrar o caerse la GUI
- [ ] Verificar en el banco que, al cerrar la GUI y al matar el proceso, los
  SSR quedan apagados (se cree que sí).
- [ ] Opcional: reinicio automático de la GUI (systemd) o watchdog.

### 7. Paso de manual a automático
- [ ] En modo manual el control automático no corre, así que sus variables
  (`last_mode_change`, `pending_mode`, `switch_lock_until`) quedan con valores
  de antes. Al volver a automático, el tiempo "en el estado actual" se calcula
  desde el último cambio hecho por el automático, no desde que se forzó a mano.
  Ejemplo: si se forzó el frío hace 10 s, el automático cree que lleva mucho
  más tiempo abierto y puede cerrarlo o invertirlo de inmediato. Corrección:
  al volver a automático (o al forzar a mano), poner `last_mode_change = now()`
  y limpiar el bloqueo y el modo pendiente.
