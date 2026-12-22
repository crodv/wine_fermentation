"""Capa del replay sobre la GUI del tablero, sin modificar su archivo.

`GUI_Final_corrected.py` se importa tal cual. Aquí se reemplaza lo necesario:

- `now()` devuelve la hora simulada.
- Caudal, temperatura, SP y estado de válvulas salen del CSV, no de sensores.
- No se escriben respaldos ni CSV de proceso: esos datos ya existen.
- Se agregan la barra del replay, el cuadro del EKF por fermentador y su gráfico.

Los relés y las bombas no se mueven: la GUI corre con `SIMULADOR=1` (lo fija
`iniciar_replay.py` antes de importar este módulo). Los botones de control
siguen visibles, pero no cambian datos que ya están grabados.
"""
from __future__ import annotations

import csv
import time
import tkinter as tk
from collections import deque
from pathlib import Path
from tkinter import ttk

import GUI_Final_corrected as base
import replay
from ventana_ekf import VentanaEKF

PASO_MS = 200               # intervalo del ciclo del replay
VENTANAS_EN_ESPERA = 2      # el reloj espera si el EKF se atrasa más que esto
ESTIMACIONES = [            # etiqueta, columna, factor, decimales, unidad
    ("Azúcar G+F", "GF", 1., 1, "g/L"), ("Etanol", "E", 1., 1, "g/L"),
    ("Biomasa", "X", 1., 2, "g/L"), ("YAN", "N", 1000., 0, "mg N/L"),
]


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
        info = self.app.lotes[self.name]
        caja = ttk.LabelFrame(self, text=f"EKF · {info['lab']}")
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
        ttk.Button(caja, text="Gráfico EKF", command=lambda: self.app.abrir_ekf(self.name)).grid(
            row=3, column=0, columnspan=4, sticky="ew", padx=2, pady=(4, 4))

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

    def mostrar_ekf(self, serie, t_h, pendientes, error):
        horizonte = float(self.app.lotes[self.name]["horizonte_h"])
        if error:
            self.ekf_estado.set("Error del EKF (detalle en la consola)")
        elif t_h >= horizonte and not pendientes:
            self.ekf_estado.set(f"Lote terminado ({numero(horizonte, 1)} h)")
        else:
            espera = f" · calculando {pendientes}" if pendientes else ""
            self.ekf_estado.set(f"Hora del lote: {numero(max(t_h, 0.), 1)} h{espera}")
        if serie["t"]:
            for _, columna, factor, decimales, unidad in ESTIMACIONES:
                valor, sd = factor * serie[columna][-1], factor * serie[f"sd_{columna}"][-1]
                self.ekf_valores[columna].set(
                    f"{numero(valor, decimales)} ± {numero(1.96 * sd, decimales)} {unidad}")


class AppReplay(base.App):
    """La GUI del tablero alimentada por los CSV y con el EKF en línea."""

    def __init__(self, lotes, fuente, reloj, gestor, carpeta_salida):
        self.lotes, self.fuente, self.reloj, self.gestor = lotes, fuente, reloj, gestor
        self.salida = Path(carpeta_salida)
        self.t0 = {f: replay.a_segundos(base.dt.datetime.fromisoformat(i["inoculacion"])) for f, i in lotes.items()}
        self.ultima_temperatura = {}
        self.series = {f: {} for f in lotes}
        self.ventanas = {f: {} for f in lotes}
        self._graficos_ekf = {}
        self._marcas = deque(maxlen=50)          # (reloj real, hora simulada)
        self.reproduciendo, self._listo, self._ultimo_paso = True, False, time.monotonic()
        for f in lotes:
            self.series[f]["t"], self.ventanas[f]["t"] = [], []
        base.now = reloj.ahora
        base.LightFermenterPanel = PanelReplay
        super().__init__()
        self.title("REPLAY con EKF – 3 Fermentadores")
        self._barra()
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
        ttk.Label(barra, text="REPLAY", font=("Segoe UI", 12, "bold")).grid(row=0, column=0, padx=(0, 10))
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
        ttk.Label(barra, text="Datos grabados: los botones de control no actúan sobre equipos reales.").grid(
            row=1, column=0, columnspan=7, sticky="w", pady=(4, 0))

    def alternar_pausa(self):
        self.reproduciendo = not self.reproduciendo
        self.btn_pausa.configure(text="Pausar" if self.reproduciendo else "Continuar")
        self._marcas.clear()

    def _cambiar_velocidad(self, _evento=None):
        self.reloj.velocidad = replay.VELOCIDADES[self.velocidad_var.get()]
        self._marcas.clear()

    # ----- ciclo -----
    def _tick(self):
        """Reemplaza el ciclo de 1 s de la GUI."""
        if self._closing or not self._listo:
            return
        real = time.monotonic()
        transcurrido, self._ultimo_paso = real - self._ultimo_paso, real
        self._recibir()
        iniciando = len(self.gestor.listos) < len(self.lotes) and not self.gestor.errores
        esperando = self.gestor.pendientes() > VENTANAS_EN_ESPERA
        if self.gestor.errores and self.reproduciendo:
            self.alternar_pausa()
        if self.reproduciendo and not iniciando and not esperando and not self.reloj.terminado:
            self._entregar(*self.reloj.avanzar(transcurrido))
        if iniciando:
            self._marcas.clear()                 # el arranque no cuenta en la velocidad real
        self._marcas.append((real, self.reloj.t))
        self.clock_var.set(base.now_str())
        self.hora_var.set(base.now_str())
        self.progreso["value"] = (self.reloj.t - self.reloj.inicio) / (self.reloj.fin - self.reloj.inicio)
        self.estado_var.set(self._estado(iniciando, esperando))
        for panel in self.ferms:
            panel.update_process()
            panel.mostrar_ekf(self.series[panel.name], self.hora_lote(panel.name),
                              self.gestor.pendientes(panel.name), self.gestor.errores.get(panel.name))
        self._tick_job = self.after(PASO_MS, self._tick)

    def _estado(self, iniciando, esperando):
        if self.gestor.errores:
            return "Detenido: error del EKF"
        if iniciando:
            return "Iniciando el EKF…"
        if self.reloj.terminado:
            return "Terminado" if not self.gestor.pendientes() else "Terminando el EKF…"
        if not self.reproduciendo:
            return "En pausa"
        (r0, s0), (r1, s1) = self._marcas[0], self._marcas[-1]
        efectiva = f"velocidad real x{(s1 - s0) / (r1 - r0):.0f}" if r1 - r0 > 2. else ""
        return "Esperando al EKF · " + efectiva if esperando else efectiva

    def hora_lote(self, fermentador):
        return (self.reloj.t - self.t0[fermentador]) / 3600.

    def _entregar(self, desde, hasta):
        """Pasa a la GUI y al EKF todas las lecturas en (desde, hasta]."""
        for f in self.lotes:
            co2, temperatura = self.fuente.co2(f, desde, hasta), self.fuente.temperatura(f, desde, hasta)
            for i in range(len(co2["s"])):
                ts, flujo = replay.a_fecha(co2["s"][i]), float(co2["flow_sccm"][i])
                _, filtrado, pico = self.co2_filters[f].update(flujo)
                self.flow_samples[f].append((ts, flujo, float(co2["current_ma"][i]),
                                             float(co2["voltage"][i]), co2["status"][i]))
                self.flow_samples_filt[f].append((ts, filtrado, co2["status"][i], int(pico)))
            if len(temperatura["s"]):
                self.ultima_temperatura[f] = {c: float(v[-1]) for c, v in temperatura.items()}
            t0 = self.t0[f]
            self.gestor.enviar(f, (hasta - t0) / 3600., (co2["s"] - t0, co2["flow_sccm"].astype(float)),
                               (temperatura["s"] - t0, temperatura["T"].astype(float)))

    def _recibir(self):
        habia_error = bool(self.gestor.errores)
        for f, r in self.gestor.recoger():
            estados, ventana = r["estados"], r["ventana"]
            serie = self.series[f]
            serie["t"].extend(estados.index)
            for c in estados.columns:
                serie.setdefault(c, []).extend(estados[c])
            self.ventanas[f]["t"].append(ventana["fin_h"])
            for c, v in ventana.items():
                self.ventanas[f].setdefault(c, []).append(v)
            lab = self.lotes[f]["lab"]
            self._guardar(f"ekf_{lab}_estados.csv", ["t_h", *estados.columns],
                          [[t, *fila] for t, fila in zip(estados.index, estados.to_numpy())])
            self._guardar(f"ekf_{lab}_ventanas.csv", list(ventana), [list(ventana.values())])
        if self.gestor.errores and not habia_error:
            for f, detalle in self.gestor.errores.items():
                print(f"[EKF] {f}:\n{detalle}")

    def _guardar(self, nombre, columnas, filas):
        ruta = self.salida / nombre
        nuevo = not ruta.exists()
        with open(ruta, "a", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            if nuevo:
                w.writerow(columnas)
            w.writerows(filas)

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
        for f in ([fermenter] if fermenter else self.lotes):
            r = self.fuente.temperatura(f, max(self.reloj.inicio - 1, self.reloj.t - days * 86400.), self.reloj.t)
            paso = 20 if len(r["s"]) > 2000 else 1
            if len(r["s"]):
                salida[f] = dict(ts=[replay.a_fecha(s) for s in r["s"][::paso]], t=r["T"][::paso].tolist(),
                                 sp=r["SP"][::paso].tolist(), nut=r["nutricion_activa"][::paso].tolist())
        return salida

    def _read_recent_co2_backup(self, days=10, fermenter=None, path=None):
        return {}            # las ventanas de caudal usan las muestras en memoria

    def on_close(self):
        self.gestor.cerrar()
        super().on_close()
