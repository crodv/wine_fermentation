"""Capa del replay con mediana sobre la GUI del tablero, sin modificar su archivo.

`GUI_Final_corrected.py` se importa tal cual. Aquí se reemplaza lo necesario:

- `now()` devuelve la hora simulada.
- Caudal, temperatura, SP y estado de válvulas salen del CSV, no de sensores.
- No se escriben los respaldos de CO₂ y temperatura ni los CSV de proceso: esos
  datos ya existen. Sí se escriben los del EKF y los eventos (`respaldos.py`).
- Se agregan la barra del replay, el cuadro del EKF por fermentador y su gráfico.
- «Nueva fermentación» y «Finalizar» por fermentador. El CO₂ entra al EKF sin
  botón de muestreo: lo trata la mediana causal de `ekf_mediana.py`.
- «Registrar extracción» y «Nutrición»: solo cambian el volumen y la dosis
  (`balance.py`). No excluyen lecturas ni mueven bombas.

Los relés y las bombas no se mueven: la GUI corre con `SIMULADOR=1` (lo fija
`iniciar_replay.py` antes de importar este módulo). Los botones de control
siguen visibles, pero no cambian datos que ya están grabados.
"""
from __future__ import annotations

import time
import tkinter as tk
from collections import deque
from tkinter import messagebox, ttk

import GUI_Final_corrected as base
import replay
from dialogo_fermentacion import DialogoFermentacion
from dialogo_volumen import DialogoExtraccion, DialogoNutricion
from operacion import ACTIVA, PENDIENTE, Operacion, sello, texto_asimilacion
from ventana_ekf import VentanaEKF

PASO_MS = 200               # intervalo del ciclo del replay
CIERRES_EN_ESPERA = 2       # el reloj espera si el EKF se atrasa más que esto
GUARDAR_SESION_S = 2.       # cada cuánto se anota la hora simulada
HORAS_AL_RECUPERAR = 6.     # caudal que se vuelve a cargar en pantalla
ESTIMACIONES = [            # etiqueta, columna, factor, decimales, unidad
    ("Glucosa", "G", 1., 1, "g/L"), ("Fructosa", "F", 1., 1, "g/L"),
    ("Etanol", "E", 1., 1, "g/L"), ("Biomasa", "X", 1., 2, "g/L"),
    ("YAN", "N", 1000., 0, "mg N/L"),
]


AMBAR, CELESTE, NEUTRO, GRIS = "#F3C969", "#CFE5F2", "#F2F2F2", "#666666"


def numero(valor, decimales):
    return f"{valor:.{decimales}f}".replace(".", ",")


class PanelReplay(base.LightFermenterPanel):
    """Panel de un fermentador con el cuadro del EKF."""

    def _build_ui(self):
        super()._build_ui()
        for w in self.grid_slaves():             # hueco para el EKF bajo la medición
            fila = int(w.grid_info()["row"])
            if fila >= 2:
                w.grid(row=fila + 1)
        self.caja_ekf = caja = ttk.LabelFrame(self, text="EKF")
        caja.grid(row=2, column=0, sticky="ew", padx=4, pady=(0, 6))
        caja.columnconfigure((1, 3), weight=1)
        self.ekf_estado = tk.StringVar(value="Iniciando el EKF…")
        ttk.Label(caja, textvariable=self.ekf_estado).grid(row=0, column=0, columnspan=4, sticky="w", padx=4)
        self.ekf_valores = {}
        for i, (etiqueta, columna, *_r) in enumerate(ESTIMACIONES):
            fila, col = 1 + i // 2, 2 * (i % 2)
            ttk.Label(caja, text=etiqueta).grid(row=fila, column=col, sticky="w", padx=(4, 6))
            self.ekf_valores[columna] = tk.StringVar(value="--")
            ttk.Label(caja, textvariable=self.ekf_valores[columna], font=("Segoe UI", 10, "bold")).grid(
                row=fila, column=col + 1, sticky="w")
        acciones = ttk.Frame(caja)
        acciones.grid(row=4, column=0, columnspan=4, sticky="ew", pady=(4, 0))
        acciones.columnconfigure(0, weight=1)
        self.btn_fermentacion = tk.Button(acciones, text="Nueva fermentación", bg=NEUTRO, font=("Segoe UI", 10, "bold"),
                                          command=lambda: self.app.abrir_fermentacion(self.name))
        self.btn_fermentacion.grid(row=0, column=0, sticky="ew", padx=2)
        self.btn_finalizar = tk.Button(acciones, text="Finalizar", bg=NEUTRO, font=("Segoe UI", 10),
                                       command=lambda: self.app.finalizar_fermentacion(self.name))
        self.btn_finalizar.grid(row=0, column=1, sticky="ew", padx=2)
        self._fondo_caja = ttk.Style().lookup("TFrame", "background") or NEUTRO
        self.estado_lote = tk.Label(caja, anchor="w", padx=6, font=("Segoe UI", 10))
        self.estado_lote.grid(row=5, column=0, columnspan=4, sticky="ew", padx=2, pady=(2, 0))
        self.ultima_ventana = tk.StringVar(value="Última ventana: --")
        ttk.Label(caja, textvariable=self.ultima_ventana).grid(row=6, column=0, columnspan=4, sticky="w", padx=4)
        self.volumen = tk.StringVar()
        ttk.Label(caja, textvariable=self.volumen, foreground=GRIS, font=("Segoe UI", 9), justify="left").grid(
            row=7, column=0, columnspan=4, sticky="w", padx=4)
        botones = ttk.Frame(caja)
        botones.grid(row=8, column=0, columnspan=4, sticky="ew", pady=(2, 4))
        botones.columnconfigure((0, 1, 2), weight=1)
        _, self.btn_extraccion, self.btn_nutricion = [
            ttk.Button(botones, text=texto, command=lambda a=abrir: a(self.name))
            for texto, abrir in (("Gráfico EKF", self.app.abrir_ekf), ("Registrar extracción", self.app.abrir_extraccion),
                                 ("Nutrición", self.app.abrir_nutricion))]
        for i, boton in enumerate(botones.winfo_children()):
            boton.grid(row=0, column=i, sticky="ew", padx=2)

    def update_process(self):
        """Muestra lo último que entregó el CSV; no ejecuta el control ni escribe archivos."""
        r = self.app.ultima_temperatura.get(self.name)
        if r is None:
            return
        self.t = r["T"]
        self.t_str.set(f"{self.t:.1f}")
        if r["SP"] != self.sp.get():
            self.sp.set(r["SP"])
            self.sp_entry.set(f"{r['SP']:.1f}")
        self.cold_in, self.hot_in = bool(r["cold"]), bool(r["hot"])
        self._sync_leds()
        self._nut_led_on = bool(r["nutricion_activa"])
        self.led_nut.set_on(self._nut_led_on)
        self.app._record_nut_sample(self.name, base.now(), self._nut_led_on)
        muestras = self.app.flow_samples.get(self.name)
        if muestras:
            self.flow_str.set(f"{muestras[-1][1]:.2f} SCCM")

    def mostrar_fermentacion(self, ferm):
        """Lote, inoculación, volumen y lo que falta por ingresar."""
        pendiente = ferm is not None and ferm.situacion == PENDIENTE
        self.caja_ekf.configure(text=f"EKF · {ferm.lote}" if ferm else "EKF")
        self.btn_fermentacion.configure(text="Completar condiciones" if pendiente else "Nueva fermentación",
                                        bg=AMBAR if pendiente else NEUTRO)
        self.btn_finalizar.configure(state="normal" if ferm else "disabled")
        if ferm is None:
            texto, fondo = "Sin fermentación en curso", self._fondo_caja
        elif pendiente:
            texto, fondo = "Falta: " + ", ".join(ferm.faltantes), AMBAR
        else:
            texto = f"Inoculado {replay.a_fecha(ferm.t0):%d-%m-%Y %H:%M}"
            fondo = CELESTE
        con_volumen = ferm is not None and bool(ferm.volumen_L)
        self.btn_extraccion.configure(state="normal" if con_volumen else "disabled")
        self.btn_nutricion.configure(state="normal" if ferm else "disabled")
        if con_volumen:
            actual, retirado, anadido = ferm.volumen
            self.volumen.set(f"Volumen: {numero(actual, 3)} L (inicial {numero(ferm.volumen_L, 3)} L)\n"
                             f"Retirado: {numero(retirado, 0)} mL · Añadido: {numero(anadido, 0)} mL")
        else:
            self.volumen.set("Volumen: --\nRetirado: -- · Añadido: --")
        self.estado_lote.configure(text=texto, bg=fondo, fg="#191919")

    def mostrar_ekf(self, ferm, filas, ahora, pendientes, error, iniciando):
        if error:
            self.ekf_estado.set("Error del EKF (detalle en la consola)")
        elif ferm is None:
            self.ekf_estado.set("Iniciando el EKF…" if iniciando else "EKF listo")
        elif ferm.situacion == ACTIVA and pendientes > CIERRES_EN_ESPERA + 1:
            self.ekf_estado.set(f"Reconstruyendo: faltan {pendientes} cierres")
        else:
            espera = f" · calculando {pendientes}" if pendientes else ""
            self.ekf_estado.set(f"Hora del lote: {numero(max(ferm.hora(ahora), 0.), 1)} h{espera}")
        ultima = filas[-1] if filas else None
        for _, columna, factor, decimales, unidad in ESTIMACIONES:
            self.ekf_valores[columna].set("--" if ultima is None else
                                          f"{numero(factor * ultima[columna], decimales)} ± "
                                          f"{numero(1.96 * factor * ultima[f'sd_{columna}'], decimales)} {unidad}")
        if ultima is None:
            self.ultima_ventana.set("Última ventana: --")
        else:
            texto = texto_asimilacion(ultima["valida"], ultima["asimilada"])
            self.ultima_ventana.set(f"Última ventana, {numero(ultima['t_h'], 1)} h: {texto}")


class AppReplay(base.App):
    """La GUI del tablero alimentada por los CSV y con el EKF en línea."""

    def __init__(self, experimentos, fuente, reloj, gestor, respaldos, ajustes, mediana, parametros, nutricion,
                 corrida=1, recuperar=(), descartar=(), automatico=False):
        """`experimentos`: LAB025–027 por fermentador, para precargar y mostrar sus muestras.
        `nutricion`: de `balance.cargar_nutricion`. `recuperar` y `descartar`: documentos de `respaldos.leer_estados`.
        `automatico` inicia los tres experimentos con sus condiciones reales."""
        self.experimentos, self.fuente, self.reloj, self.gestor = experimentos, fuente, reloj, gestor
        self.respaldos = respaldos
        self.op = Operacion(experimentos, fuente, gestor, respaldos, ajustes, mediana, parametros, nutricion, corrida)
        self.ultima_temperatura = {}
        self._graficos_ekf = {}
        self._dialogo = None
        self._marcas = deque(maxlen=50)          # (reloj real, hora simulada)
        self._memoria_desde = None               # tras recuperar, hora del primer caudal en memoria
        self._sesion_guardada = -float("inf")
        self.reproduciendo, self._listo, self._ultimo_paso = True, False, time.monotonic()
        base.now = reloj.ahora
        base.LightFermenterPanel = PanelReplay
        super().__init__()
        self.title("REPLAY con EKF y mediana de CO₂ – 3 Fermentadores")
        self._barra()
        self.op.evento(reloj.t, "sesion_recuperada" if recuperar or descartar else "sesion_iniciada",
                       "k_Q = {k_Q:.6g}; mediana {mediana_min:g} min; bloque {bloque_min:g} min".format(**self.op.parametros))
        if recuperar:
            self._memoria_desde = max(reloj.inicio - 1., reloj.t - 3600. * HORAS_AL_RECUPERAR)
            self._mostrar_lecturas(self._memoria_desde, reloj.t)
        for d in descartar:
            self.op.no_recuperar(d, reloj.t)
        for d in recuperar:
            self.op.recuperar(d, reloj.t)
        if automatico:
            for f, e in experimentos.items():
                t0 = replay.a_segundos(base.dt.datetime.fromisoformat(e["inoculacion"]))
                self.op.registrar(f, e["lab"], t0, e["volumen_L"], e["iniciales"], reloj.t)
        self._listo = True
        self._tick()

    # ----- barra del replay -----
    def _barra(self):
        principal = self.winfo_children()[0]
        principal.grid(row=1)
        self.grid_rowconfigure(0, weight=0)
        self.grid_rowconfigure(1, weight=1)
        barra = ttk.Frame(self, padding=(12, 8))
        barra.grid(row=0, column=0, sticky="ew")
        barra.columnconfigure(6, weight=1)
        ttk.Label(barra, text="REPLAY · MEDIANA", font=("Segoe UI", 12, "bold")).grid(row=0, column=0, padx=(0, 10))
        self.btn_pausa = ttk.Button(barra, text="Pausar", width=10, command=self.alternar_pausa)
        self.btn_pausa.grid(row=0, column=1)
        ttk.Label(barra, text="Velocidad:").grid(row=0, column=2, padx=(12, 4))
        inicial = next(k for k, v in replay.VELOCIDADES.items() if v == self.reloj.velocidad)
        self.velocidad_var = tk.StringVar(value=inicial)
        combo = ttk.Combobox(barra, textvariable=self.velocidad_var, values=list(replay.VELOCIDADES),
                             state="readonly", width=8)
        combo.grid(row=0, column=3)
        combo.bind("<<ComboboxSelected>>", self._cambiar_velocidad)
        self.hora_var, self.estado_var = tk.StringVar(), tk.StringVar()
        ttk.Label(barra, textvariable=self.hora_var, font=("Segoe UI", 11, "bold")).grid(row=0, column=4, padx=(16, 8))
        ttk.Label(barra, textvariable=self.estado_var).grid(row=0, column=5, padx=(0, 12))
        self.progreso = ttk.Progressbar(barra, maximum=1.)
        self.progreso.grid(row=0, column=6, sticky="ew")
        pie = ttk.Frame(barra)
        pie.grid(row=1, column=0, columnspan=7, sticky="ew", pady=(4, 0))
        p = self.op.parametros
        ttk.Label(pie, text="Datos grabados: los botones de control no actúan sobre equipos reales. CO₂: mediana de "
                            f"{p['mediana_min']:g} min y media de {p['bloque_min']:g} min · "
                            f"k_Q = {numero(p['k_Q'], 2)}").pack(side="left")

    def alternar_pausa(self):
        self.reproduciendo = not self.reproduciendo
        self.btn_pausa.configure(text="Pausar" if self.reproduciendo else "Continuar")
        self._marcas.clear()

    def _cambiar_velocidad(self, _evento=None):
        self.reloj.velocidad = replay.VELOCIDADES[self.velocidad_var.get()]
        self._marcas.clear()

    # ----- fermentaciones -----
    @property
    def dialogo_abierto(self):
        return self._dialogo is not None and bool(self._dialogo.winfo_exists())

    def abrir_fermentacion(self, fermentador):
        """Cuadro de datos. El reloj simulado se detiene mientras está abierto."""
        if self.dialogo_abierto:
            self._dialogo.lift()
            return
        ferm = self.op.actuales[fermentador]
        pendiente = ferm if ferm is not None and ferm.situacion == PENDIENTE else None

        def aceptar(datos):
            if ferm is not None and pendiente is None and not messagebox.askyesno(
                    "Nueva fermentación", f"{fermentador} tiene en curso {ferm.lote}. ¿Finalizarla y empezar "
                                          f"{datos['lote']}?", parent=self._dialogo):
                return "No se inició la fermentación."
            t0 = datos.pop("t0")
            datos["t0"] = float(int(self.reloj.t)) if t0 is None else t0
            try:
                (self.op.completar if pendiente else self.op.registrar)(fermentador, ahora=self.reloj.t, **datos)
            except (ValueError, OSError) as e:
                return str(e)
            self._guardar_sesion()
            return ""

        self._dialogo = DialogoFermentacion(self, fermentador, aceptar, pendiente)

    def _abrir_cuadro(self, fermentador, clase, *args, accion):
        """Cuadro de volumen o de nutrición. `accion(valor)` lo registra a la hora del reloj."""
        if self.dialogo_abierto:
            self._dialogo.lift()
            return

        def aceptar(valor):
            try:
                accion(fermentador, valor, self.reloj.t)
            except (ValueError, OSError) as e:
                return str(e)
            self._guardar_sesion()
            return ""

        self._dialogo = clase(self, self.op.actuales[fermentador], *args, aceptar)

    def abrir_extraccion(self, fermentador):
        self._abrir_cuadro(fermentador, DialogoExtraccion, accion=self.op.extraer)

    def abrir_nutricion(self, fermentador):
        self._abrir_cuadro(fermentador, DialogoNutricion, self.op.receta, accion=self.op.ajustar_nutricion)

    def finalizar_fermentacion(self, fermentador):
        ferm = self.op.actuales[fermentador]
        if ferm and messagebox.askyesno("Finalizar", f"¿Finalizar {ferm.lote} en {fermentador}?\n"
                                                     "Sus respaldos se conservan."):
            try:
                self.op.finalizar(fermentador, self.reloj.t)
            except OSError as e:
                messagebox.showerror("Finalizar", f"No se pudo guardar.\n{e}")

    # ----- ciclo -----
    def _tick(self):
        """Reemplaza el ciclo de 1 s de la GUI."""
        if self._closing or not self._listo:
            return
        real = time.monotonic()
        transcurrido, self._ultimo_paso = real - self._ultimo_paso, real
        self.op.recibir(self.reloj.t)
        iniciando = self.gestor.iniciando
        esperando = self.op.pendientes() > CIERRES_EN_ESPERA
        if (self.reproduciendo and not iniciando and not esperando and not self.reloj.terminado
                and not self.dialogo_abierto and not self.op.aviso_disco):
            desde, hasta = self.reloj.avanzar(transcurrido)
            self._mostrar_lecturas(desde, hasta)
            self.op.alimentar(hasta)
        else:
            self._marcas.clear()                 # las esperas no cuentan en la velocidad real
        self._marcas.append((real, self.reloj.t))
        self.clock_var.set(base.now_str())
        self.hora_var.set(base.now_str())
        self.progreso["value"] = (self.reloj.t - self.reloj.inicio) / (self.reloj.fin - self.reloj.inicio)
        self.estado_var.set(self._estado(iniciando, esperando))
        for panel in self.ferms:
            ferm = self.op.actuales[panel.name]
            panel.update_process()
            panel.mostrar_fermentacion(ferm)
            panel.mostrar_ekf(ferm, self.op.series[panel.name], self.reloj.t, self.op.pendientes(panel.name),
                              self.gestor.errores.get(panel.name), iniciando)
        if real - self._sesion_guardada >= GUARDAR_SESION_S:
            self._guardar_sesion()
        self._tick_job = self.after(PASO_MS, self._tick)

    def _estado(self, iniciando, esperando):
        if self.op.aviso_disco:
            return "Detenido: " + self.op.aviso_disco
        if iniciando:
            return "Iniciando el EKF…"
        if self.gestor.errores:
            return "Error del EKF en " + ", ".join(sorted(self.gestor.errores))
        if self.reloj.terminado:
            return "Terminado" if not self.op.pendientes() else "Terminando el EKF…"
        if self.dialogo_abierto:
            return "En pausa: cuadro abierto"
        if not self.reproduciendo:
            return "En pausa"
        (r0, s0), (r1, s1) = self._marcas[0], self._marcas[-1]
        efectiva = f"velocidad real x{(s1 - s0) / (r1 - r0):.0f}" if r1 - r0 > 2. else ""
        return "Esperando al EKF" if esperando else efectiva

    def _mostrar_lecturas(self, desde, hasta):
        """Pasa a la pantalla las lecturas de los tres fermentadores en (desde, hasta]."""
        for f in self.experimentos:
            co2, temperatura = self.fuente.co2(f, desde, hasta), self.fuente.temperatura(f, desde, hasta)
            for i in range(len(co2["s"])):
                ts, flujo = replay.a_fecha(co2["s"][i]), float(co2["flow_sccm"][i])
                _, filtrado, pico = self.co2_filters[f].update(flujo)
                self.flow_samples[f].append((ts, flujo, float(co2["current_ma"][i]),
                                             float(co2["voltage"][i]), co2["status"][i]))
                self.flow_samples_filt[f].append((ts, filtrado, co2["status"][i], int(pico)))
            if len(temperatura["s"]):
                self.ultima_temperatura[f] = {c: float(v[-1]) for c, v in temperatura.items()}

    def _guardar_sesion(self):
        self._sesion_guardada = time.monotonic()
        try:
            self.respaldos.guardar_sesion(dict(
                hora=sello(self.reloj.t), reloj_s=self.reloj.t, velocidad=self.reloj.velocidad,
                terminada=self.reloj.terminado and not self.op.pendientes()))
        except OSError as e:
            print(f"[SESIÓN] No se pudo guardar: {e}")

    # ----- gráficos -----
    def abrir_ekf(self, fermentador):
        existente = self._graficos_ekf.get(fermentador)
        if existente is not None and existente.top.winfo_exists():
            existente.top.lift()
            return
        self._graficos_ekf[fermentador] = VentanaEKF(self, fermentador)

    def _read_recent_backup(self, days=10, fermenter=None, path=None):
        """La ventana de temperatura lee aquí lo ya entregado, una lectura por minuto."""
        salida = {}
        for f in ([fermenter] if fermenter else self.experimentos):
            r = self.fuente.temperatura(f, max(self.reloj.inicio - 1, self.reloj.t - days * 86400.), self.reloj.t)
            paso = 20 if len(r["s"]) > 2000 else 1
            if len(r["s"]):
                salida[f] = dict(ts=[replay.a_fecha(s) for s in r["s"][::paso]], t=r["T"][::paso].tolist(),
                                 sp=r["SP"][::paso].tolist(), nut=r["nutricion_activa"][::paso].tolist())
        return salida

    def _read_recent_co2_backup(self, days=10, fermenter=None, path=None):
        """Las ventanas de caudal usan las muestras en memoria. Tras recuperar, lo anterior sale del CSV."""
        salida = {}
        if self._memoria_desde is not None:
            for f in ([fermenter] if fermenter else self.experimentos):
                r = self.fuente.co2(f, max(self.reloj.inicio - 1, self.reloj.t - days * 86400.), self._memoria_desde)
                if len(r["s"]):
                    salida[f] = dict(ts=[replay.a_fecha(s) for s in r["s"]], flow=r["flow_sccm"].tolist(),
                                     flow_filt=r["flow_filt_sccm"].tolist())
        return salida

    def on_close(self):
        self.op.recibir(self.reloj.t)
        self._guardar_sesion()
        self.op.evento(self.reloj.t, "sesion_cerrada")
        self.gestor.cerrar()
        self.respaldos.cerrar()
        super().on_close()
