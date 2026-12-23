"""CO₂ de un fermentador: caudal crudo, mediana causal, media de cada bloque y su uso en el EKF.

Arriba, las tres etapas del tratamiento, todas en SCCM. Abajo, una franja por
bloque de 30 min con lo que hizo el EKF al cerrarlo.
"""
from __future__ import annotations

import time
import tkinter as tk
from tkinter import ttk

import numpy as np

AZUL, CELESTE, NARANJA, ROJO, GRIS, TINTA = "#0072B2", "#9CC9E5", "#E69F00", "#C8553D", "#737373", "#191919"
RANGOS = {"2 h": 2., "6 h": 6., "24 h": 24., "Todo": None}


def estado_ventana(valida, asimilada):
    """(color, texto) de una ventana cerrada."""
    if asimilada:
        return AZUL, "Corrige"
    return (CELESTE, "Válida, sin corregir") if valida else (ROJO, "No válida")


class VentanaCO2:
    def __init__(self, app, fermentador):
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        self.app, self.fermentador = app, fermentador
        self.top = tk.Toplevel(app)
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
        # Redibuja solo si algo cambió, y a lo más un cuarto del tiempo: en la
        # Raspberry la ventana no debe frenar a la GUI.
        reloj = time.perf_counter()
        ferm = self.app.op.actuales[self.fermentador]
        contenido = (self.app.reloj.t, ferm.corrida if ferm else None, len(self.app.op.series[self.fermentador]))
        if self._dibujado != contenido:
            self._dibujado = contenido
            self.dibujar()
        espera = max(1000, int(4000 * (time.perf_counter() - reloj)))
        self._trabajo = self.top.after(espera, self._ciclo)

    def dibujar(self):
        from matplotlib.patches import Patch

        app, f, ax, franja = self.app, self.fermentador, self.ax, self.franja
        ferm, filas, ancho = app.op.actuales[f], app.op.series[f], app.gestor.ventana_h
        self.top.title(f"CO₂ y mediana – {f}" + (f" · {ferm.lote}" if ferm else ""))
        ax.clear()
        franja.clear()
        franja.set_yticks([])
        if ferm is None:
            self.resumen.set("Sin fermentación en curso")
            self.canvas.draw()
            return
        ahora = max(ferm.hora(app.reloj.t), 0.)
        rango = RANGOS[self.rango.get()]
        desde = max(0., ahora - rango) if rango else 0.
        r = app.fuente.co2(f, ferm.t0 + desde * 3600. - 1, app.reloj.t)         # solo lo ya entregado
        paso = max(1, len(r["s"]) // 6000)
        ax.plot((r["s"][::paso] - ferm.t0) / 3600., r["flow_sccm"][::paso], color=GRIS, lw=.8, alpha=.6,
                label="Caudal crudo")
        h, mediana = app.op.curva_mediana(f, app.reloj.t)
        visible = h >= desde
        ax.plot(h[visible][::paso], mediana[visible][::paso], color=NARANJA, lw=1.8,
                label=f"Mediana de los últimos {app.op.mediana.minutos:g} min")
        # Media de cada bloque, devuelta a SCCM con el volumen del lote.
        sccm = ferm.volumen_L / app.op.ajustes.factor_masa if ferm.volumen_L else np.nan
        vistas = [x for x in filas if x["t_h"] > desde]
        if vistas:
            fines = np.array([x["t_h"] for x in vistas])
            ax.hlines([sccm * x["co2_medido"] for x in vistas], np.maximum(fines - ancho, desde), fines, color=TINTA,
                      lw=2., label=f"Media de {60 * ancho:g} min, entra al EKF")
        for tp, _ in app.op.pulsos[f]:
            if tp >= desde:
                ax.axvline(tp, color=GRIS, ls=":", lw=1.)
        ax.set_ylabel("Caudal [SCCM]", fontsize=9, color="#666666")
        ax.set_ylim(bottom=0.)
        ax.legend(fontsize=8, frameon=False, loc="upper left", ncols=3)

        partes_por_color = {}
        for x in vistas:
            partes_por_color.setdefault(estado_ventana(x["valida"], x["asimilada"])[0], []).append((x["t_h"] - ancho, ancho))
        for color, partes in partes_por_color.items():
            franja.broken_barh(partes, (-.5, 1.), color=color, edgecolor="white", lw=1.)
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
        n = len(filas)
        self.resumen.set(f"Correcciones: {sum(x['asimilada'] for x in filas)} en {n} ventanas · "
                         f"No válidas: {n - sum(x['valida'] for x in filas)}"
                         + ("" if ferm.situacion == "activa" else " · faltan condiciones iniciales"))
        self.canvas.draw()
