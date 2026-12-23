"""CO₂ crudo de un fermentador con los muestreos y el estado de cada ventana.

Arriba, el caudal crudo: en naranja las lecturas que no entran al EKF. El muestreo
va sombreado entre Iniciar (línea continua) y Finalizar (segmentada); más claro, la
recuperación. Abajo, una franja por ventana de 30 min con lo que hizo el EKF al cerrarla.
"""
from __future__ import annotations

import time
import tkinter as tk
from tkinter import ttk

import numpy as np

from fermentacion.intervenciones import lecturas_excluidas

AZUL, CELESTE, NARANJA, ROJO, GRIS, TINTA = "#0072B2", "#9CC9E5", "#E69F00", "#C8553D", "#737373", "#191919"
RANGOS = {"2 h": 2., "6 h": 6., "24 h": 24., "Todo": None}
MOTIVOS = {"cobertura": "poca cobertura", "hueco": "hueco > 2 min", "adquisición": "falla de adquisición",
           "pocas lecturas": "pocas lecturas", "sin lecturas": "sin lecturas"}


def estado_ventana(valida, asimilada):
    """(color, texto) de una ventana cerrada."""
    if asimilada:
        return AZUL, "Corrige"
    return (CELESTE, "Válida, sin corregir") if valida else (ROJO, "No válida")


class VentanaIntervenciones:
    def __init__(self, app, fermentador):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        self.app, self.fermentador = app, fermentador
        self.top = tk.Toplevel(app)
        self.top.title(f"CO₂ y muestreos – {fermentador} · {app.lotes[fermentador]['lab']}")
        self.top.protocol("WM_DELETE_WINDOW", self.cerrar)
        app._plot_windows.append(self.top)
        barra = ttk.Frame(self.top)
        barra.pack(side="top", fill="x", padx=8, pady=6)
        ttk.Label(barra, text="Mostrar:").pack(side="left")
        self.rango = tk.StringVar(value="6 h")
        combo = ttk.Combobox(barra, textvariable=self.rango, values=list(RANGOS), state="readonly", width=6)
        combo.pack(side="left", padx=(4, 12))
        combo.bind("<<ComboboxSelected>>", lambda _e: self.dibujar())
        self.resumen = tk.StringVar()
        ttk.Label(barra, textvariable=self.resumen).pack(side="left")
        self.fig = Figure(figsize=(11, 5), layout="constrained")
        self.ax, self.franja = self.fig.subplots(2, 1, sharex=True, height_ratios=[6, 1])
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.top)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self._trabajo, self._dibujado = None, None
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
        # Redibuja solo si avanzó el reloj, y a lo más un cuarto del tiempo: en la
        # Raspberry la ventana no debe frenar a la GUI.
        reloj = time.perf_counter()
        if self._dibujado != self.app.reloj.t:
            self._dibujado = self.app.reloj.t
            self.dibujar()
        espera = max(1000, int(4000 * (time.perf_counter() - reloj)))
        self._trabajo = self.top.after(espera, self._ciclo)

    def dibujar(self):
        from matplotlib.patches import Patch

        app, f, ax = self.app, self.fermentador, self.ax
        t0, ahora = app.t0[f], app.hora_lote(f)
        rango = RANGOS[self.rango.get()]
        desde = max(0., ahora - rango) if rango else 0.
        muestreos, tramos = app.muestreos[f].lista, app.tramos_excluidos(f)
        r = app.fuente.co2(f, t0 + desde * 3600. - 1, app.reloj.t)      # solo lo ya entregado
        h, q = (r["s"] - t0) / 3600., r["flow_sccm"]
        fuera = lecturas_excluidas(h, tramos)
        ax.clear()
        paso = max(1, len(h) // 6000)
        ax.plot(h[::paso], np.where(fuera, np.nan, q)[::paso], color=GRIS, lw=.9, label="Caudal crudo usado")
        ax.plot(h[fuera], q[fuera], ".", color=NARANJA, ms=5, label="Lectura excluida")
        for m, (a, hasta) in zip(muestreos, tramos):
            if hasta < desde:
                continue
            fin = ahora if m["fin"] is None else (m["fin"] - t0) / 3600.
            ax.axvspan(a, fin, color=NARANJA, alpha=.30, lw=0)
            ax.axvline(a, color=NARANJA, lw=1.4)
            if m["fin"] is not None:
                ax.axvline(fin, color=NARANJA, lw=1.2, ls="--")
                ax.axvspan(fin, min(hasta, ahora), color=NARANJA, alpha=.12, lw=0)
        manijas = [*ax.get_legend_handles_labels()[0], Patch(color=NARANJA, alpha=.30, label="Muestreo"),
                   Patch(color=NARANJA, alpha=.12, label="Recuperación")]
        ax.set_ylabel("Caudal [SCCM]", fontsize=9, color="#666666")
        ax.set_ylim(bottom=0.)
        ax.legend(handles=manijas, fontsize=8, frameon=False, loc="upper left", ncols=4)

        v, franja = app.ventanas[f], self.franja
        ancho = app.gestor.ventana_h
        franja.clear()
        partes_por_color = {}
        for fin, valida, asimilada, motivo in zip(v["t"], v.get("valida", ()), v.get("asimilada", ()),
                                                  v.get("motivo", ())):
            if fin <= desde:
                continue
            color, _ = estado_ventana(valida, asimilada)
            partes_por_color.setdefault(color, []).append((fin - ancho, ancho))
            if motivo and rango and rango <= 6:
                franja.text(fin - ancho / 2, 0, MOTIVOS.get(motivo, motivo).replace(" ", "\n", 1), ha="center",
                            va="center", fontsize=6.5, color="white")
        for color, partes in partes_por_color.items():
            franja.broken_barh(partes, (-.5, 1.), color=color, edgecolor="white", lw=1.)
        franja.set_yticks([])
        franja.set_ylim(-.5, .5)
        franja.set_xlabel("Horas desde la inoculación", fontsize=9, color="#666666")
        franja.legend(handles=[Patch(color=c, label=t) for c, t in
                               (estado_ventana(1, 1), estado_ventana(1, 0), estado_ventana(0, 0))],
                      fontsize=8, frameon=False, ncols=3, loc="upper left", bbox_to_anchor=(0., 1.75))
        for eje in (ax, franja):
            eje.grid(color="#e7e7e7", lw=.8, axis="x" if eje is franja else "both")
            eje.set_axisbelow(True)
            eje.spines[["top", "right"]].set_visible(False)
            eje.spines[["left", "bottom"]].set_color("#c2c2c2")
            eje.tick_params(colors="#666666", labelsize=8)
        ax.set_xlim(desde, max(ahora, desde + (rango or 1.)))
        n = len(v["t"])
        self.resumen.set(f"Muestreos: {len(muestreos)} · Lecturas excluidas: {sum(v.get('excluidas', ()))} · "
                         f"Correcciones: {sum(v.get('asimilada', ()))} en {n} ventanas · "
                         f"No válidas: {n - sum(v.get('valida', ()))}")
        self.canvas.draw()
