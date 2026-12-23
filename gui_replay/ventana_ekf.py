"""Gráfico del EKF de un fermentador, que crece con cada ventana de CO₂.

Mismo estilo que las figuras de `notebooks/EKF`: EKF en azul con banda del 95 %,
modelo sin EKF en gris segmentado y muestras de laboratorio en negro. Las
muestras aparecen cuando el replay llega a su hora; ninguna entra al EKF.
"""
from __future__ import annotations

import tkinter as tk
from tkinter import ttk

import numpy as np

AZUL, GRIS, TINTA, NARANJA = "#0072B2", "#737373", "#191919", "#E69F00"
PANELES = [                 # columna, título, factor, decimales
    ("CO2", "Flujo de CO₂ [g/(L·h)]", 1., 2), ("GF", "Glucosa + fructosa [g/L]", 1., 1),
    ("E", "Etanol [g/L]", 1., 1), ("X", "Biomasa viable [g/L]", 1., 2),
    ("N", "YAN [mg N/L]", 1000., 0), ("ganancia", "Ganancia del CO₂ [–]", 1., 2),
]


class VentanaEKF:
    def __init__(self, app, fermentador):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        self.app, self.fermentador = app, fermentador
        self.info = app.lotes[fermentador]
        self.top = tk.Toplevel(app)
        self.top.title(f"EKF – {fermentador} · {self.info['lab']}")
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
        cantidad = len(self.app.ventanas[self.fermentador]["t"])
        if cantidad != self._dibujado:
            self._dibujado = cantidad
            self.dibujar()
        self._trabajo = self.top.after(1000, self._ciclo)

    def _curvas(self, columna, factor):
        """(t, EKF, desviación, sin EKF) de un panel."""
        if columna == "CO2":
            v = self.app.ventanas[self.fermentador]
            return (np.array(v["t"]), np.array(v["predicho"], float), np.sqrt(np.array(v["S"], float)),
                    np.array(v["sin_ekf"], float))
        s = self.app.series[self.fermentador]
        t, y = np.array(s["t"]), factor * np.array(s[columna])
        if columna == "ganancia":
            return t, y, None, np.full(len(t), self.info["ganancia_calibrada"])
        return t, y, factor * np.array(s[f"sd_{columna}"]), factor * np.array(s[f"{columna}_sin_ekf"])

    def dibujar(self):
        v = self.app.ventanas[self.fermentador]
        ahora = v["t"][-1] if v["t"] else 0.
        for ax, (columna, titulo, factor, _d) in zip(self.ejes, PANELES):
            ax.clear()
            if v["t"]:
                t, y, sd, sin_ekf = self._curvas(columna, factor)
                if columna == "ganancia":        # incertidumbre en ln g
                    s = self.app.series[self.fermentador]
                    delta = 1.96 * np.array(s["sd_ln_g"])
                    ax.fill_between(t, y * np.exp(-delta), y * np.exp(delta), color=AZUL, alpha=.25, lw=0,
                                    label="Banda 95 %")
                else:
                    ax.fill_between(t, y - 1.96 * sd, y + 1.96 * sd, color=AZUL, alpha=.25, lw=0, label="Banda 95 %")
                ax.plot(t, sin_ekf, color=GRIS, ls="--", lw=1.2,
                        label="Calibrada" if columna == "ganancia" else "Sin EKF")
                ax.plot(t, y, color=AZUL, lw=1.8, label="EKF antes de corregir" if columna == "CO2" else "EKF")
                if columna == "CO2":
                    usada = np.array(v["asimilada"], bool)
                    tv, medido = np.array(v["t"]), np.array(v["medido"], float)
                    ax.plot(tv[usada], medido[usada], ".", color=TINTA, ms=4, label="Medido, corrige")
                    ax.plot(tv[~usada], medido[~usada], "o", mfc="white", mec=GRIS, ms=3.5, mew=.8,
                            label="Medido, sin corregir")
                    for i, (a, b) in enumerate(self.app.tramos_excluidos(self.fermentador)):
                        if a <= ahora:
                            ax.axvspan(a, min(b, ahora), color=NARANJA, alpha=.6, lw=1.,
                                       label=None if i else "Muestreo excluido")
            muestras = [(o["t_h"], factor * o["valor"]) for o in self.info["observaciones"]
                        if o["estado"] == columna and o["t_h"] <= ahora + 1e-9]
            if muestras:
                ax.scatter(*zip(*muestras), color=TINTA, s=24, zorder=5, label="Muestras", clip_on=False)
            for tp, _ in self.info["pulsos"]:
                if tp <= ahora:
                    ax.axvline(tp, color=GRIS, ls=":", lw=1.)
            ax.set_title(titulo, fontsize=10, color=TINTA, loc="left")
            ax.grid(color="#e7e7e7", lw=.8)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#c2c2c2")
            ax.tick_params(colors="#666666", labelsize=8)
            ax.set_xlim(0., max(12., 1.04 * ahora))
            if columna != "ganancia":
                ax.set_ylim(bottom=0.)
        for ax in self.ejes[3:]:
            ax.set_xlabel("Horas desde la inoculación", fontsize=9, color="#666666")
        if v["t"]:
            for ax in (self.ejes[0], self.ejes[1], self.ejes[5]):
                ax.legend(fontsize=7, frameon=False)
        self.canvas.draw_idle()

    def _leer(self, evento):
        """Valores del EKF en la hora bajo el cursor."""
        s = self.app.series[self.fermentador]
        if evento.inaxes is None or evento.xdata is None or not s["t"]:
            return
        i = min(int(np.searchsorted(s["t"], evento.xdata)), len(s["t"]) - 1)
        partes = [f"t = {s['t'][i]:.1f} h"]
        for columna, titulo, factor, decimales in PANELES[1:]:
            nombre, unidad = titulo.rstrip("]").split(" [")
            valor = f"{nombre}: {factor * s[columna][i]:.{decimales}f}"
            if columna != "ganancia":
                valor += f" ± {1.96 * factor * s[f'sd_{columna}'][i]:.{decimales}f} {unidad}"
            partes.append(valor)
        self.lectura.set("   ".join(partes).replace(".", ","))
