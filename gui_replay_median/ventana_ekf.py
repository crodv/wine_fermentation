"""Gráfico del EKF de un fermentador, que crece con cada cierre de 30 min.

EKF en azul con banda del 95 % y muestras de laboratorio en negro. En el panel de
CO₂, la medición es la que recibe el EKF: mediana causal de 20 min y media del
bloque de 30 min, convertida con el volumen vigente. Se interrumpe en los bloques
no válidos, que el EKF no usa. Las muestras aparecen cuando el replay llega a su
hora; ninguna entra al EKF. Se muestran si el código del lote es el del
experimento grabado en ese fermentador.
"""
from __future__ import annotations

import tkinter as tk
from tkinter import ttk

import numpy as np

import replay

AZUL, GRIS, TINTA = "#0072B2", "#737373", "#191919"
PANELES = [                 # columna, título, factor, decimales
    ("CO2", "Flujo de CO₂ [g/(L·h)]", 1., 2), ("X", "Biomasa viable [g/L]", 1., 2),
    ("N", "YAN [mg N/L]", 1000., 0), ("G", "Glucosa [g/L]", 1., 1),
    ("F", "Fructosa [g/L]", 1., 1), ("E", "Etanol [g/L]", 1., 1),
]


class VentanaEKF:
    def __init__(self, app, fermentador):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        self.app, self.fermentador = app, fermentador
        self.top = tk.Toplevel(app)
        self.top.protocol("WM_DELETE_WINDOW", self.cerrar)
        app._plot_windows.append(self.top)
        self.lectura = tk.StringVar(value="Pasa el cursor sobre un gráfico para ver los valores.")
        ttk.Label(self.top, textvariable=self.lectura).pack(side="bottom", anchor="w", padx=8, pady=(0, 6))
        self.fig = Figure(figsize=(11, 6.2), layout="constrained")
        self.ejes = self.fig.subplots(2, 3, sharex=True).ravel()
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.top)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("motion_notify_event", self._leer)
        self._dibujado, self._trabajo = None, None
        self._ciclo()

    def cerrar(self):
        if self._trabajo is not None:
            self.top.after_cancel(self._trabajo)
        if self.top in self.app._plot_windows:
            self.app._plot_windows.remove(self.top)
        self.top.destroy()

    def _ciclo(self):
        if not self.top.winfo_exists():
            return
        ferm = self.app.op.actuales[self.fermentador]
        contenido = (ferm.corrida if ferm else None, len(self.app.op.series[self.fermentador]))
        if contenido != self._dibujado:
            self._dibujado = contenido
            self.top.title(f"EKF – {self.fermentador}" + (f" · {ferm.lote}" if ferm else ""))
            self.dibujar()
        self._trabajo = self.top.after(1000, self._ciclo)

    def _columna(self, nombre):
        return np.array([f[nombre] for f in self.app.op.series[self.fermentador]], float)

    def _muestras(self, ferm, columna, factor, ahora):
        """Mediciones del experimento grabado, en horas desde la inoculación registrada."""
        e = self.app.experimentos[self.fermentador]
        if ferm is None or ferm.lote.casefold() != e["lab"].casefold():
            return []
        desfase = (replay.a_segundos(replay.dt.datetime.fromisoformat(e["inoculacion"])) - ferm.t0) / 3600.
        return [(o["t_h"] + desfase, factor * o["valor"]) for o in e["observaciones"]
                if o["estado"] == columna and o["t_h"] + desfase <= ahora + 1e-9]

    def dibujar(self):
        op, f = self.app.op, self.fermentador
        ferm, hay = op.actuales[f], bool(op.series[f])
        ahora = op.series[f][-1]["t_h"] if hay else 0.
        for ax, (columna, titulo, factor, _d) in zip(self.ejes, PANELES):
            ax.clear()
            if hay:
                es_co2, t = columna == "CO2", self._columna("t_h")
                y = factor * self._columna("co2_predicho" if es_co2 else columna)
                sd = np.sqrt(self._columna("S")) if es_co2 else factor * self._columna(f"sd_{columna}")
                ax.fill_between(t, y - 1.96 * sd, y + 1.96 * sd, color=AZUL, alpha=.2, lw=0, label="Banda 95 %")
                if es_co2:
                    medido = np.where(self._columna("valida") > 0, self._columna("co2_medido"), np.nan)
                    ax.plot(t, medido, color=TINTA, lw=1.2, label="Medido")
                ax.plot(t, y, color=AZUL, lw=1.8, label="EKF antes de corregir" if es_co2 else "EKF")
            muestras = self._muestras(ferm, columna, factor, ahora)
            if muestras:
                ax.scatter(*zip(*muestras), color=TINTA, s=24, zorder=5, label="Muestras", clip_on=False)
            for e in ferm.nutriciones if ferm else ():
                if e["t_h"] <= ahora:
                    ax.axvline(e["t_h"], color=GRIS, ls=":", lw=1.)
            ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
            ax.grid(color="#e7e7e7", lw=.8)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#c2c2c2")
            ax.tick_params(colors="#666666", labelsize=8)
            ax.set_xlim(0., max(12., 1.04 * ahora))
            ax.set_ylim(bottom=0.)
        for ax in self.ejes[3:]:
            ax.set_xlabel("Horas desde la inoculación", fontsize=9, color="#666666")
        if hay:
            for ax in self.ejes[:2]:            # los demás paneles repiten los elementos del segundo
                ax.legend(fontsize=7, frameon=False, loc="upper left")
        self.canvas.draw_idle()

    def _leer(self, evento):
        """Valores del EKF en la hora bajo el cursor."""
        filas = self.app.op.series[self.fermentador]
        if evento.inaxes is None or evento.xdata is None or not filas:
            return
        # Mostrar el último cierre disponible en esa hora, nunca el siguiente.
        indice = int(np.searchsorted(self._columna("t_h"), evento.xdata, side="right")) - 1
        if indice < 0:
            self.lectura.set("")
            return
        fila = filas[indice]
        partes = [f"t = {fila['t_h']:.1f} h"]
        for columna, titulo, factor, decimales in PANELES[1:]:
            nombre, unidad = titulo.rstrip("]").split(" [")
            partes.append(f"{nombre}: {factor * fila[columna]:.{decimales}f} "
                          f"± {1.96 * factor * fila[f'sd_{columna}']:.{decimales}f} {unidad}")
        self.lectura.set("   ".join(partes).replace(".", ","))
