"""Gráfico del EKF de un fermentador, que crece con cada cierre de 30 min.

Mismo estilo que las figuras de `notebooks/EKF`: EKF en azul con banda del 95 %,
modelo sin EKF en gris segmentado y muestras de laboratorio en negro. Las
muestras aparecen cuando el replay llega a su hora; ninguna entra al EKF. Se
muestran si el código del lote es el del experimento grabado en ese fermentador.
"""
from __future__ import annotations

import tkinter as tk
from tkinter import ttk

import numpy as np

import replay

AZUL, GRIS, TINTA = "#0072B2", "#737373", "#191919"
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

    def _curvas(self, columna, factor):
        """(t, EKF, desviación, sin EKF) de un panel."""
        t = self._columna("t_h")
        if columna == "CO2":
            return t, self._columna("co2_predicho"), np.sqrt(self._columna("S")), self._columna("co2_sin_ekf")
        y = factor * self._columna(columna)
        if columna == "ganancia":
            return t, y, None, np.full(len(t), self.app.op.ajustes.gas.ganancia)
        return t, y, factor * self._columna(f"sd_{columna}"), factor * self._columna(f"{columna}_sin_ekf")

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
                t, y, sd, sin_ekf = self._curvas(columna, factor)
                if columna == "ganancia":        # incertidumbre en ln g
                    delta = 1.96 * self._columna("sd_ln_g")
                    ax.fill_between(t, y * np.exp(-delta), y * np.exp(delta), color=AZUL, alpha=.25, lw=0,
                                    label="Banda 95 %")
                else:
                    ax.fill_between(t, y - 1.96 * sd, y + 1.96 * sd, color=AZUL, alpha=.25, lw=0, label="Banda 95 %")
                ax.plot(t, sin_ekf, color=GRIS, ls="--", lw=1.2,
                        label="Calibrada" if columna == "ganancia" else "Sin EKF")
                ax.plot(t, y, color=AZUL, lw=1.8, label="EKF antes de corregir" if columna == "CO2" else "EKF")
                if columna == "CO2":
                    usada, medido = self._columna("asimilada") > 0, self._columna("co2_medido")
                    ax.plot(t[usada], medido[usada], ".", color=TINTA, ms=4, label="Medido, corrige")
                    ax.plot(t[~usada], medido[~usada], "o", mfc="white", mec=GRIS, ms=3.5, mew=.8,
                            label="Medido, sin corregir")
            muestras = self._muestras(ferm, columna, factor, ahora)
            if muestras:
                ax.scatter(*zip(*muestras), color=TINTA, s=24, zorder=5, label="Muestras", clip_on=False)
            for tp, _ in op.pulsos[f]:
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
        if hay:
            for ax in (self.ejes[0], self.ejes[1], self.ejes[5]):
                ax.legend(fontsize=7, frameon=False)
        self.canvas.draw_idle()

    def _leer(self, evento):
        """Valores del EKF en la hora bajo el cursor."""
        filas = self.app.op.series[self.fermentador]
        if evento.inaxes is None or evento.xdata is None or not filas:
            return
        fila = filas[min(int(np.searchsorted(self._columna("t_h"), evento.xdata)), len(filas) - 1)]
        partes = [f"t = {fila['t_h']:.1f} h"]
        for columna, titulo, factor, decimales in PANELES[1:]:
            nombre, unidad = titulo.rstrip("]").split(" [")
            valor = f"{nombre}: {factor * fila[columna]:.{decimales}f}"
            if columna != "ganancia":
                valor += f" ± {1.96 * factor * fila[f'sd_{columna}']:.{decimales}f} {unidad}"
            partes.append(valor)
        self.lectura.set("   ".join(partes).replace(".", ","))
