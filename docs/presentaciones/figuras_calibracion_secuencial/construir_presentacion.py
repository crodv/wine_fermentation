"""Construye `docs/presentaciones/modelo_gf_calibracion_secuencial.pptx`.

Parte de una copia de `modeloykalman_16_3_gf_sinumbral.pptx` (que no se
modifica) y reemplaza los resultados de la calibración 16_3 y del EKF por la
calibración secuencial y la simulación en lazo abierto:

1. Reproduce las simulaciones, muestras y RMSE de
   `notebooks/calibraciones/calibracion_secuencial.source.ipynb` con
   `src/fermentacion` y los parámetros de `configs/` (no lee salidas del
   notebook). Comprueba que los RMSE coinciden con los guardados en
   `configs/parametros_calibracion_secuencial.json`.
2. Dibuja un PNG por lote y variable, con el estilo de los paneles originales.
3. Arma la presentación ordenada por etapa. La calibración cinética va por
   variable (los seis lotes juntos); el holdout va por lote (todas sus
   variables en una grilla fija de 2×4).

Uso, desde la raíz del repositorio y con el entorno `fermentation`:

    python docs/presentaciones/figuras_calibracion_secuencial/construir_presentacion.py
"""
from __future__ import annotations

import io
import json
import re
import sys
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.dont_write_bytecode = True
RAIZ = next(p for p in (Path(__file__).resolve(), *Path(__file__).resolve().parents)
            if (p / "src/fermentacion").is_dir())
sys.path.insert(0, str(RAIZ / "src"))
from fermentacion import modelo, gas, recalibracion as rc                  # noqa: E402
from fermentacion.datos import (cargar_config, lotes_calibracion,         # noqa: E402
                                lotes_validacion, lote_de_calibracion)
from fermentacion.datos_lab025_027 import lotes_lab025_027                 # noqa: E402

CARPETA = Path(__file__).resolve().parent
ORIGINAL = RAIZ / "docs/presentaciones/modeloykalman_16_3_gf_sinumbral.pptx"
SALIDA = RAIZ / "docs/presentaciones/modelo_gf_calibracion_secuencial_v2.pptx"

# ---------------------------------------------------------------------------
# 1. Simulaciones, muestras y RMSE (misma lógica que calibracion_secuencial)
# ---------------------------------------------------------------------------
A = cargar_config(RAIZ, "ajustes_calibracion_secuencial.json")
CQ = json.loads((RAIZ / A["quimica"]["config"]).read_text(encoding="utf-8"))
CG = json.loads((RAIZ / A["gas"]["config"]).read_text(encoding="utf-8"))
P = json.loads((RAIZ / A["parametros"]).read_text(encoding="utf-8"))
theta, REGLA = modelo.cargar_parametros(RAIZ / A["parametros"])
GAS = gas.cargar_gas(RAIZ / A["parametros"])
LIBRES = CQ["ajuste"]["libres"]
assert REGLA == "alguno" and A["quimica"]["yan_tratado"]

lotes_q, _ = lotes_calibracion(RAIZ, CQ, yan_tratado=True)
validacion = lotes_validacion(RAIZ)
validacion.update(lotes_lab025_027(RAIZ))
Q = {l.nombre: l for l in lotes_q}
V = {lab: lote_de_calibracion(lv) for lab, lv in validacion.items()}
LOTES = {**Q, **V}
SIM = {lab: modelo.simular(l, theta, REGLA) for lab, l in Q.items()}
SIM.update({lab: gas.simular(l, theta, GAS, REGLA) for lab, l in V.items()})

VARIABLES = {"X": ("Biomasa viable", "g/L", 1.), "N": ("YAN", "mg N/L", 1000.),
             "G": ("Glucosa", "g/L", 1.), "F": ("Fructosa", "g/L", 1.),
             "GF": ("Azúcar total G+F", "g/L", 1.), "E": ("Etanol", "g/L", 1.),
             "CO2": ("Flujo de CO₂", "g/(L·h)", 1.)}
ENCABEZADO = {"X": "Biomasa viable X [g/L]", "N": "YAN N [mg N/L]", "GF": "Azúcar total G+F [g/L]",
              "E": "Etanol E [g/L]", "G": "Glucosa G [g/L]", "F": "Fructosa F [g/L]",
              "CO2": "Flujo de CO₂ [g/(L·h)]"}
MEDIANAS_HORARIAS = ("LAB016", "LAB017", "LAB018", "LAB019", "LAB020", "LAB021")
consecutivas = cargar_config(RAIZ, "ekf.json")["ventanas_validas_consecutivas"]

MUESTRAS, PREDICCIONES, METRICAS = {}, {}, []
for lab, l in LOTES.items():
    for e, (titulo, unidad, escala) in VARIABLES.items():
        if lab in Q:
            if e == "CO2":
                continue
            y = l.observaciones["G"] + l.observaciones["F"] if e == "GF" else l.observaciones[e]
            m = np.isfinite(y)
            obs = pd.Series(escala * y[m], index=l.tiempo[m])
        elif e == "CO2":
            lv = validacion[lab]
            if lab in MEDIANAS_HORARIAS:
                obs = lv.co2.loc[lambda s: (s.index >= l.tiempo[0]) & (s.index <= lv.horizonte)].dropna()
            else:
                obs = rc.ventanas_ajuste(lv, consecutivas, .5)
        else:
            tabla = validacion[lab].observaciones
            # La medición inicial se grafica aunque la simulación parta después (LAB022–024: química de t = 0,
            # simulación desde 0,25 h); el RMSE la excluye más abajo (`despues`).
            q = tabla.loc[tabla.estado.eq(e) & tabla.t_h.le(l.tiempo[-1] + 1e-9)]
            obs = pd.Series(escala * q.valor.to_numpy(float), index=q.t_h.to_numpy(float))
        MUESTRAS[lab, e] = obs
        if e == "CO2" and lab not in MEDIANAS_HORARIAS:
            pred = gas.medias_ventana(SIM[lab], GAS, obs.index.to_numpy(float), .5)
        else:
            frame = modelo.con_saltos(SIM[lab]) if e != "CO2" else SIM[lab]
            pred = escala * (frame.q_pred if e == "CO2" else frame[e])
        PREDICCIONES[lab, e] = pred
        despues = obs if e == "CO2" else obs.loc[obs.index > l.tiempo[0] + 1e-9]
        residuo = np.interp(despues.index, pred.index, pred.to_numpy()) - despues.to_numpy()
        assert np.isfinite(residuo).all()
        METRICAS.append(dict(lote=lab, variable=e, n=len(residuo), unidad=unidad,
                             RMSE=float(np.sqrt(np.mean(residuo**2))) if len(residuo) else None))
METRICAS = pd.DataFrame(METRICAS)

# Los RMSE reproducidos deben coincidir con los guardados junto a los parámetros.
_guardados = {(r["lote"], r["variable"]): r["RMSE"] for r in P["evaluacion"]["rmse"]}
for r in METRICAS.itertuples():
    ref = _guardados.get((r.lote, r.variable))
    if ref is not None and r.RMSE is not None:
        assert np.isclose(r.RMSE, ref, rtol=1e-6), (r.lote, r.variable, r.RMSE, ref)


def rmse(lab, e):
    fila = METRICAS.loc[(METRICAS.lote == lab) & (METRICAS.variable == e)]
    return None if fila.empty or not fila.n.iloc[0] else float(fila.RMSE.iloc[0])


# ---------------------------------------------------------------------------
# 2. Paneles PNG (uno por lote y variable), estilo de la presentación original
# ---------------------------------------------------------------------------
ESCALA_FIG = 1.9      # pulgadas de figura por pulgada en la diapositiva
DPI = 190
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 10,
                     "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})


def _linea_con_huecos(ax, serie, **estilo):
    serie = serie.sort_index()
    if not len(serie):
        return
    t, y = serie.index.to_numpy(float), serie.to_numpy(float)
    pasos = np.diff(t)
    tipico = float(np.median(pasos[pasos > 0])) if np.any(pasos > 0) else np.inf
    cortes = np.flatnonzero(pasos > 1.5 * tipico) + 1
    for i, idx in enumerate(np.split(np.arange(len(t)), cortes)):
        ax.plot(t[idx], y[idx], **{**estilo, "label": estilo.get("label") if i == 0 else "_nolegend_"})


def panel_png(lab, e, ancho, alto, titulo_panel=None):
    """PNG de un lote y una variable; `ancho` y `alto` en pulgadas de diapositiva."""
    sufijo = "_porlote" if titulo_panel else ""
    ruta = CARPETA / f"{lab}_{e}_{ancho:.2f}x{alto:.2f}{sufijo}.png"
    titulo, unidad, _ = VARIABLES[e]
    l, pred, obs = LOTES[lab], PREDICCIONES[lab, e], MUESTRAS[lab, e]
    fig, ax = plt.subplots(figsize=(ancho * ESCALA_FIG, alto * ESCALA_FIG), layout="constrained")
    if e == "CO2":
        _linea_con_huecos(ax, pred, color="#0072B2", lw=1.5, label="Predicción")
        _linea_con_huecos(ax, obs, color="black", lw=.8, label="Medido")
    else:
        ax.plot(pred.index, pred.to_numpy(), c="#0072B2", lw=1.5, label="Predicción")
        if len(obs):
            if lab in ("LAB016", "LAB017", "LAB018") and e == "GF":
                ax.scatter(obs.index, obs, marker="D", facecolors="none", edgecolors=".3", s=16,
                           label="Densidad convertida", zorder=5, clip_on=False)
            else:
                ax.scatter(obs.index, obs, c="black", s=14, label="Muestras", zorder=5, clip_on=False)
    for t, _ in l.pulsos:
        ax.axvline(t, c="gray", ls=":", lw=.8)
    valor = rmse(lab, e)
    if valor is None:
        texto = "Sin muestras posteriores"
    elif lab in ("LAB016", "LAB017", "LAB018") and e == "GF":
        texto = f"RMSE densidad = {valor:.3f} {unidad}"
    else:
        texto = f"RMSE = {valor:.3f} {unidad}"
    ax.legend(loc="best", fontsize=7, title=texto, title_fontsize=7, framealpha=.9)
    ylabel = f"{SIMBOLO[e]} [{unidad}]" if titulo_panel else f"{titulo} [{unidad}]"
    ax.set(title=titulo_panel or lab, xlabel="Tiempo [h]", ylabel=ylabel, xlim=(min(0., l.tiempo[0]), l.tiempo[-1]))
    ax.grid(alpha=.25)
    fig.savefig(ruta, dpi=DPI)
    plt.close(fig)
    return ruta


SIMBOLO = {"X": "X", "N": "N", "G": "G", "F": "F", "GF": "G+F", "E": "E", "CO2": "CO₂"}


def panel_cd(lab, ancho, alto):
    ruta = CARPETA / f"{lab}_Cd_{ancho:.2f}x{alto:.2f}.png"
    l, sim = LOTES[lab], SIM[lab]
    fig, ax = plt.subplots(figsize=(ancho * ESCALA_FIG, alto * ESCALA_FIG), layout="constrained")
    ax.plot(sim.index, sim["Cd"].to_numpy(), c="#0072B2", lw=1.5, label="Predicción")
    for t, _ in l.pulsos:
        ax.axvline(t, c="gray", ls=":", lw=.8)
    ax.legend(loc="lower right", fontsize=7, title="Estado interno · sin medición", title_fontsize=7, framealpha=.9)
    ax.set(title=lab, xlabel="Tiempo [h]", ylabel="CO₂ disuelto [g/L]", xlim=(l.tiempo[0], l.tiempo[-1]))
    ax.grid(alpha=.25)
    fig.savefig(ruta, dpi=DPI)
    plt.close(fig)
    return ruta


# ---------------------------------------------------------------------------
# 3. Presentación
# ---------------------------------------------------------------------------
EMU = 914400
NARANJA, OSCURO, GRIS, FOLIO = "FF7900", "333333", "555555", "777777"
RELLENO_1, RELLENO_2 = "FFF0E5", "FFF8F2"
NS = ('xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
      'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
      'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main"')
TIPO_IMAGEN = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/image"
TIPO_LAYOUT = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout"
TIPO_SLIDE = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide"
CT_SLIDE = "application/vnd.openxmlformats-officedocument.presentationml.slide+xml"


def emu(v):
    return int(round(v * EMU))


def run(texto, sz, color=OSCURO, negrita=False, fuente="Lato"):
    b = ' b="1"' if negrita else ""
    return (f'<a:r><a:rPr lang="es-CL" sz="{sz}"{b}><a:solidFill><a:srgbClr val="{color}"/></a:solidFill>'
            f'<a:latin typeface="{fuente}" panose="020F0502020204030203" pitchFamily="34" charset="0"/>'
            f'</a:rPr><a:t>{escape(texto)}</a:t></a:r>')


def parrafo(runs, alineacion="l"):
    return f'<a:p><a:pPr algn="{alineacion}"/>{"".join(runs)}</a:p>'


class Diapositiva:
    """Diapositiva nueva con el marco de las diapositivas de figuras originales."""

    def __init__(self, logos):
        self.formas, self.imagenes, self._id = [], [], 10
        self.logos = logos

    def _nuevo_id(self):
        self._id += 1
        return self._id

    def texto(self, x, y, w, h, parrafos, autoajuste=False):
        i = self._nuevo_id()
        ajuste = "<a:spAutoFit/>" if autoajuste else "<a:noAutofit/>"
        self.formas.append(
            f'<p:sp><p:nvSpPr><p:cNvPr id="{i}" name="Texto {i}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>'
            f'<p:spPr><a:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/><a:ext cx="{emu(w)}" cy="{emu(h)}"/></a:xfrm>'
            f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/></p:spPr>'
            f'<p:txBody><a:bodyPr vert="horz" wrap="square" lIns="0" tIns="0" rIns="0" bIns="0" rtlCol="0">'
            f'{ajuste}</a:bodyPr><a:lstStyle/>{"".join(parrafos)}</p:txBody></p:sp>')

    def titulo(self, texto):
        self.texto(0.444, 0.264, 8.944, 0.347, [parrafo([run(texto, 1700, NARANJA, True, "Lato Black")])])

    def subtitulo(self, texto):
        self.texto(0.448, 0.677, 8.854, 0.19, [parrafo([run(texto, 1100, GRIS)])])

    def encabezado(self, y, lotes, papel, detalle=""):
        runs = [run(lotes + " · ", 1125, OSCURO, True, "Lato Black"), run(papel, 1125, NARANJA, True, "Lato Black")]
        if detalle:
            runs.append(run("  " + detalle, 1000, GRIS))
        self.texto(0.45, y, 8.75, 0.19, [parrafo(runs)])

    def nota(self, y, texto, h=0.6, sz=1100):
        self.texto(0.45, y, 8.75, h, [parrafo([run(t, sz, OSCURO)]) for t in texto.split("\n")])

    def caja(self, x, y, w, h, texto, relleno, alinear="ctr"):
        """Celda de la grilla sin figura: fondo suave y texto."""
        i = self._nuevo_id()
        lineas = texto.split("\n")
        parrafos = [parrafo([run(lineas[0], 1000, OSCURO, True)] if alinear == "ctr" else [run(lineas[0], 950, OSCURO)],
                            alinear)]
        parrafos += [parrafo([run(t, 950, GRIS if alinear == "ctr" else OSCURO)] if t else [], alinear)
                     for t in lineas[1:]]
        self.formas.append(
            f'<p:sp><p:nvSpPr><p:cNvPr id="{i}" name="Celda {i}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>'
            f'<p:spPr><a:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/><a:ext cx="{emu(w)}" cy="{emu(h)}"/></a:xfrm>'
            f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:solidFill><a:srgbClr val="{relleno}"/></a:solidFill>'
            f'<a:ln><a:noFill/></a:ln></p:spPr><p:txBody><a:bodyPr wrap="square" lIns="91440" tIns="91440" '
            f'rIns="91440" bIns="91440" anchor="{"ctr" if alinear == "ctr" else "t"}"><a:normAutofit/></a:bodyPr>'
            f'<a:lstStyle/>{"".join(parrafos)}</p:txBody></p:sp>')

    def imagen(self, ruta, x, y, w, h):
        rid = f"rId{100 + len(self.imagenes)}"
        self.imagenes.append((rid, ruta))
        i = self._nuevo_id()
        self.formas.append(
            f'<p:pic><p:nvPicPr><p:cNvPr id="{i}" name="Imagen {i}" descr="{escape(Path(ruta).stem)}"/>'
            f'<p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr>'
            f'<p:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>'
            f'<p:spPr><a:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/><a:ext cx="{emu(w)}" cy="{emu(h)}"/></a:xfrm>'
            f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>')

    def tabla(self, x, y, anchos, filas, sz=1000, alto_fila=0.3):
        """`filas[0]` es el encabezado; cada celda es texto o lista de runs."""
        borde = "".join(f'<a:ln{s} w="6350" cmpd="sng"><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill></a:ln{s}>'
                        for s in "LRTB")
        xml_filas = []
        for k, fila in enumerate(filas):
            relleno = NARANJA if k == 0 else (RELLENO_1 if k % 2 else RELLENO_2)
            celdas = []
            for celda in fila:
                if isinstance(celda, str):
                    celda = [run(celda, sz, "FFFFFF" if k == 0 else OSCURO, k == 0)]
                celdas.append(f'<a:tc><a:txBody><a:bodyPr/><a:lstStyle/>{parrafo(celda)}</a:txBody>'
                              f'<a:tcPr marL="76200" marR="63500" marT="38100" marB="38100" anchor="ctr">{borde}'
                              f'<a:solidFill><a:srgbClr val="{relleno}"/></a:solidFill></a:tcPr></a:tc>')
            xml_filas.append(f'<a:tr h="{emu(alto_fila)}">{"".join(celdas)}</a:tr>')
        rejilla = "".join(f'<a:gridCol w="{emu(a)}"/>' for a in anchos)
        i = self._nuevo_id()
        self.formas.append(
            f'<p:graphicFrame><p:nvGraphicFramePr><p:cNvPr id="{i}" name="Tabla {i}"/>'
            f'<p:cNvGraphicFramePr><a:graphicFrameLocks noGrp="1"/></p:cNvGraphicFramePr><p:nvPr/></p:nvGraphicFramePr>'
            f'<p:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/><a:ext cx="{emu(sum(anchos))}" cy="{emu(alto_fila * len(filas))}"/></p:xfrm>'
            f'<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/table"><a:tbl>'
            f'<a:tblPr firstRow="1" bandRow="1"/><a:tblGrid>{rejilla}</a:tblGrid>{"".join(xml_filas)}</a:tbl>'
            f'</a:graphicData></a:graphic></p:graphicFrame>')

    def xml(self, numero):
        folio = (f'<p:sp><p:nvSpPr><p:cNvPr id="3" name="Folio"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>'
                 f'<p:spPr><a:xfrm><a:off x="4445000" y="4851400"/><a:ext cx="317500" cy="152400"/></a:xfrm>'
                 f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/></p:spPr><p:txBody>'
                 f'<a:bodyPr vert="horz" wrap="square" lIns="0" tIns="0" rIns="0" bIns="0" rtlCol="0"><a:noAutofit/>'
                 f'</a:bodyPr><a:lstStyle/>{parrafo([run(str(numero), 800, FOLIO)])}</p:txBody></p:sp>')
        return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                f'<p:sld {NS}><p:cSld><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/>'
                '</p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/>'
                f'<a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>{self.logos}{folio}{"".join(self.formas)}'
                '</p:spTree></p:cSld><p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>')


# Disposiciones (pulgadas). Todas las figuras empiezan en y = 0,98 bajo el subtítulo.
X_TRES, W_TRES = (0.45, 3.43, 6.41), 2.76                 # tres columnas
X_CUATRO, W_CUATRO = (0.45, 2.66, 4.87, 7.08), 2.12       # cuatro columnas
Y_FILAS, H_FILA = (0.98, 2.98), 1.90


def grilla_lotes(d, e, labs, una_fila=False):
    """Seis lotes en 2×3 (o tres en 1×3, más altos) con el lote como título de panel."""
    if una_fila:
        for x, lab in zip(X_TRES, labs):
            d.imagen(panel_png(lab, e, W_TRES, 2.25), x, Y_FILAS[0], W_TRES, 2.25)
        return
    for k, lab in enumerate(labs):
        x, y = X_TRES[k % 3], Y_FILAS[k // 3]
        d.imagen(panel_png(lab, e, W_TRES, H_FILA), x, y, W_TRES, H_FILA)


# Posición fija de cada variable en las diapositivas de holdout por lote.
ORDEN_LOTE = ("X", "N", "E", "CO2", "G", "F", "GF")
TITULO_PANEL = {"X": "Biomasa viable", "N": "YAN", "E": "Etanol", "CO2": "Flujo de CO₂",
                "G": "Glucosa", "F": "Fructosa", "GF": "Azúcar total G+F"}


def grilla_variables(d, lab, co2_calibra=False):
    """Las siete variables de un lote en una grilla 2×4 (la octava celda queda libre)."""
    for k, e in enumerate(ORDEN_LOTE):
        x, y = X_CUATRO[k % 4], Y_FILAS[k // 4]
        titulo = TITULO_PANEL[e] + (" · calibración de gas" if e == "CO2" and co2_calibra else "")
        d.imagen(panel_png(lab, e, W_CUATRO, H_FILA, titulo), x, y, W_CUATRO, H_FILA)


def grilla_medidas(d, lab, variables):
    """Solo las variables medidas: seis en 2×3, tres en una fila más alta."""
    if len(variables) <= 3:
        for x, e in zip(X_TRES, variables):
            d.imagen(panel_png(lab, e, W_TRES, 2.25, TITULO_PANEL[e]), x, Y_FILAS[0], W_TRES, 2.25)
        return
    for k, e in enumerate(variables):
        x, y = X_TRES[k % 3], Y_FILAS[k // 3]
        d.imagen(panel_png(lab, e, W_TRES, H_FILA, TITULO_PANEL[e]), x, y, W_TRES, H_FILA)


L19 = ("LAB019", "LAB020", "LAB021")
L16 = ("LAB016", "LAB017", "LAB018")
L22 = ("LAB022", "LAB023", "LAB024")
L25 = ("LAB025", "LAB026", "LAB027")


def fmt(v, dec=3):
    return f"{v:.{dec}f}".replace(".", ",")


def plan_nuevas(logos):
    """Diapositivas nuevas, en orden, agrupadas por bloque."""
    nuevas = {}

    # --- Etapas -----------------------------------------------------------
    d = Diapositiva(logos)
    d.titulo("Etapas de calibración y evaluación")
    d.subtitulo("Calibración secuencial: primero la cinética, después la capa de gas con la química fija")
    o = lambda t: [run(t, 1000, NARANJA, True)]
    d.tabla(0.45, 1.0, [2.05, 1.05, 2.75, 2.9], [
        ["Etapa", "Lotes", "Qué se ajusta", "Qué se compara"],
        [o("Calibración cinética"), "LAB004–009",
         "8 libres: μ₀, βG₀, βF₀, KiG₀, KiE₀, YX/N, YE/G, YE/F. El resto, fijo de 16_3",
         "X, N, G, F y E en el objetivo J"],
        [o("Holdout químico + calibración de gas"), "LAB019–021",
         "kLa y ganancia g, con la química fija",
         "Química: solo evaluación. CO₂: medianas horarias para el ajuste"],
        [o("Holdout"), "LAB016–018", "Nada", "X, G+F desde densidad y CO₂ (medianas horarias)"],
        [o("Holdout"), "LAB022–024", "Nada", "X, N, G, F y CO₂ (ventanas válidas de 30 min). Sin etanol medido"],
        [o("Holdout"), "LAB025–027", "Nada", "X, N, G, F y CO₂ (ventanas válidas de 30 min). Sin etanol medido"],
    ], sz=1000, alto_fila=0.5)
    d.nota(4.12, "YAN de calibración: lecturas ≤ 20 mg N/L se llevan a cero y se excluye lo posterior al agotamiento + 12 h "
                 "(LAB006: agotamiento manual a 122 h). Las iniciales heredadas sin medición son entradas del modelo: "
                 "no se grafican ni entran al RMSE.", h=0.6, sz=1000)
    nuevas["etapas"] = [d]

    # --- Calibración cinética: una variable por diapositiva, seis lotes ----
    bloque = []
    for e in ("X", "N", "GF", "E", "G", "F"):
        d = Diapositiva(logos)
        d.titulo(f"Calibración cinética · {ENCABEZADO[e]}")
        d.subtitulo("LAB004–009 · muestras usadas para ajustar los ocho parámetros químicos")
        grilla_lotes(d, e, tuple(Q))
        bloque.append(d)
    nuevas["calibracion"] = bloque

    # --- Calibración de gas -----------------------------------------------
    d = Diapositiva(logos)
    d.titulo("Calibración de gas · Flujo de CO₂ [g/(L·h)]")
    d.subtitulo("LAB019–021 · medianas horarias del flujo medido; química fija")
    grilla_lotes(d, "CO2", L19, una_fila=True)
    g = P["gas_modelo"]
    d.nota(3.45, "Solo se ajustaron kLa y la ganancia g; toda la química queda fija en la calibración cinética. "
                 "El objetivo es la media, con igual peso por lote, del MSE frente a las medianas horarias.\n"
                 f"kLa = {fmt(g['kLa'], 4)} h⁻¹ · g = {fmt(g['ganancia'], 4)} · "
                 f"MSE medio = {fmt(g['mse_entrenamiento'], 4)} [g/(L·h)]²", h=1.0, sz=1200)
    nuevas["gas"] = [d]

    # --- Holdout: un lote por diapositiva, todas sus variables -------------
    bloque = []
    for lab in L19:
        d = Diapositiva(logos)
        d.titulo(f"Holdout químico · {lab}")
        d.subtitulo("LAB019–021 · la química no se ajustó con estos lotes; su CO₂ calibra kLa y g")
        grilla_variables(d, lab, co2_calibra=True)
        bloque.append(d)
    # Los demás lotes muestran solo lo medido; lo que falta se nombra en el subtítulo.
    seis = ("X", "N", "CO2", "G", "F", "GF")
    grupos = [
        (L16, "LAB016–018 · sin reajuste · sin YAN posterior al inicio, glucosa, fructosa ni etanol medidos",
         ("X", "GF", "CO2")),
        (L22, "LAB022–024 · sin reajuste · sin etanol medido", seis),
        (L25, "LAB025–027 · lotes posteriores, sin reajuste · sin etanol medido", seis),
    ]
    for labs, subtitulo, variables in grupos:
        for lab in labs:
            d = Diapositiva(logos)
            d.titulo(f"Holdout · {lab}")
            d.subtitulo(subtitulo)
            grilla_medidas(d, lab, variables)
            bloque.append(d)
    nuevas["holdout"] = bloque

    # --- Resumen de RMSE ----------------------------------------------------
    grupos = [("Calibración cinética", "LAB004–009", tuple(Q)),
              ("Holdout químico", "LAB019–021", L19),
              ("Holdout", "LAB016–018", L16),
              ("Holdout", "LAB022–024", L22),
              ("Holdout", "LAB025–027", L25)]
    columnas = ("X", "N", "GF", "E", "CO2")

    def celda(labs, e):
        valores = [v for v in (rmse(lab, e) for lab in labs) if v is not None]
        if not valores:
            return "—"
        dec = {"X": 2, "N": 0, "GF": 1, "E": 1, "CO2": 3}[e]
        texto = f"{fmt(np.mean(valores), dec)} ({fmt(min(valores), dec)}–{fmt(max(valores), dec)})"
        if e == "CO2" and labs == L19:
            texto += " ᵃ"
        if e == "GF" and labs == L16:
            texto += " ᵇ"
        return texto

    filas = [["Etapa · lotes", "X [g/L]", "N [mg N/L]", "G+F [g/L]", "E [g/L]", "CO₂ [g/(L·h)]"]]
    for papel, lotes, labs in grupos:
        filas.append([[run(papel, 950, NARANJA, True), run(" · " + lotes, 950, OSCURO)]]
                     + [celda(labs, e) for e in columnas])
    d = Diapositiva(logos)
    d.titulo("Resumen de errores · RMSE por etapa")
    d.subtitulo("Media de los RMSE por lote (mínimo–máximo), en unidades físicas; sin las iniciales químicas")
    d.tabla(0.45, 1.05, [2.3, 1.3, 1.2, 1.25, 1.15, 1.55], filas, sz=950, alto_fila=0.42)
    d.nota(3.75, "ᵃ RMSE de ajuste: estas medianas horarias calibran kLa y g.\n"
                 "ᵇ Referencia indirecta: azúcar convertido desde densidad.\n"
                 "Los valores por lote están en cada panel.", h=0.7, sz=1000)
    nuevas["resumen"] = [d]

    return nuevas


def reemplazar(xml, viejo, nuevo, veces=1):
    assert xml.count(viejo) == veces, (viejo, xml.count(viejo))
    return xml.replace(viejo, nuevo)


def negrita_en_valor(xml, valor):
    """Pone en negrita el run cuyo texto es exactamente `valor`."""
    patron = re.compile(r'<a:rPr([^>]*?)(/?)>((?:(?!</a:r>).)*?)<a:t>' + re.escape(valor) + '</a:t>', re.S)
    m = list(patron.finditer(xml))
    assert len(m) == 1, (valor, len(m))
    attrs = re.sub(r'\s*b="[01]"', "", m[0].group(1)) + ' b="1"'
    return xml[:m[0].start()] + f'<a:rPr{attrs}{m[0].group(2)}>{m[0].group(3)}<a:t>{valor}</a:t>' + xml[m[0].end():]


def construir():
    for viejo in CARPETA.glob("*.png"):          # solo paneles de esta presentación
        viejo.unlink()
    with zipfile.ZipFile(ORIGINAL) as z:
        partes = {n: z.read(n) for n in z.namelist()}
        orden_zip = z.namelist()
    txt = lambda n: partes[n].decode("utf-8")
    pres, pres_rels = txt("ppt/presentation.xml"), txt("ppt/_rels/presentation.xml.rels")
    rid_a_slide = {rid: "ppt/" + t for t, rid in re.findall(r'Target="(slides/slide\d+\.xml)"[^>]*Id="(rId\d+)"', pres_rels)}
    rid_a_slide.update({rid: "ppt/" + t for rid, t in re.findall(r'Id="(rId\d+)"[^>]*Target="(slides/slide\d+\.xml)"', pres_rels)})
    orden = [rid_a_slide[r] for r in re.findall(r'<p:sldId id="\d+" r:id="(rId\d+)"', pres)]
    original = lambda k: orden[k - 1]                 # número de diapositiva original -> parte

    # Logos de las diapositivas de figuras originales (rId3, rId4, rId5 -> image2, image3, image4).
    s11 = txt(original(11))
    logos = "".join(re.findall(r"<p:pic>.*?</p:pic>", s11, re.S)[:3])
    assert all(f'r:embed="rId{k}"' in logos for k in (3, 4, 5))
    rels11 = txt(original(11).replace("slides/", "slides/_rels/") + ".rels")
    media_logo = {rid: t for rid, t in re.findall(r'Id="(rId[345])"[^>]*Target="([^"]+)"', rels11)}
    media_logo.update({rid: t for t, rid in re.findall(r'Target="([^"]+)"[^>]*Id="(rId[345])"', rels11)})

    # --- Ediciones de diapositivas conservadas -------------------------------
    s = txt(original(1))
    s = reemplazar(s, "Modelo G/F y estimación de estados con CO₂\r\nCalibración 16_3 · EKF y holdout LAB016–024",
                   "Modelo G/F · calibración secuencial\r\nSimulación en lazo abierto y holdout")
    partes[original(1)] = s.encode()

    s = txt(original(6))
    s = reemplazar(s, "Calibración química 16_3 · parámetros conservados en esta presentación",
                   "Calibración secuencial · en negrita, los ocho parámetros ajustados en LAB004–009; el resto, fijos de 16_3")
    nombres = {"mu0": "0,0867219", "betaG0": "0,4282910", "betaF0": "0,5935206", "Kn0": "0,008257860",
               "Kg0": "4,4007754", "Kf0": "19,2960835", "Kig0": "80,4907985", "Kie0": "168,1204118",
               "Yxn": "5,2723680", "Yxg": "0,9660936", "Yxf": "1,1098959", "Yeg": "0,4595467",
               "Yef": "0,5105977", "Kd0": "0,0004400", "m0": "0,0183386"}
    for k, viejo in nombres.items():
        decimales = len(viejo.split(",")[1])
        nuevo = f"{theta[k]:.{decimales}f}".replace(".", ",")
        s = reemplazar(s, f"<a:t>{viejo}</a:t>", f"<a:t>{nuevo}</a:t>")
        if k in LIBRES:
            s = negrita_en_valor(s, nuevo)
    partes[original(6)] = s.encode()

    s = txt(original(7))
    s = reemplazar(s, "Regla vigente aplicada a las trayectorias G/F",
                   "Regla vigente («alguno») usada en la calibración secuencial")
    s = reemplazar(s, "<a:t>El término de G se anula</a:t>", "<a:t>F paga todo el requerimiento</a:t>")
    s = reemplazar(s, "<a:t>El término de F se anula</a:t>", "<a:t>G paga todo el requerimiento</a:t>")
    s = reemplazar(s, "La desaparición de un azúcar no cancela automáticamente la captación de YAN. "
                      "La demanda del azúcar ausente se anula y no se reasigna íntegramente al restante.",
                   "Si se agota un azúcar, el restante paga todo el requerimiento de crecimiento, "
                   "μ·(1/YX/G + 1/YX/F): el rendimiento de biomasa sobre azúcar no cambia.")
    partes[original(7)] = s.encode()

    g = P["gas_modelo"]
    s = txt(original(8))
    s = reemplazar(s, "<a:t>0,1530018</a:t>", f"<a:t>{g['kLa']:.7f}</a:t>".replace(".", ","))
    s = reemplazar(s, "<a:t>0,6441209</a:t>", f"<a:t>{g['ganancia']:.7f}</a:t>".replace(".", ","))
    partes[original(8)] = s.encode()

    s = txt(original(37))
    s = reemplazar(s, "en el modelo y el EKF", "en el modelo")
    s = reemplazar(s, "Parámetro del EKF", "Parámetro del modelo")
    s = reemplazar(s, "<a:t>0,1500799 h⁻¹</a:t>", f"<a:t>{g['kLa']:.7f} h⁻¹</a:t>".replace(".", ","))
    s = reemplazar(s, "<a:t>0,6460644</a:t>", f"<a:t>{g['ganancia']:.7f}</a:t>".replace(".", ","))
    partes[original(37)] = s.encode()

    # Inventario disuelto de la diapositiva 9 con la calibración secuencial.
    rels9 = original(9).replace("slides/", "slides/_rels/") + ".rels"
    r9 = txt(rels9)
    for k, lab in zip((22, 23, 24), L19):
        nombre = f"media/cs_{lab}_Cd.png"
        partes["ppt/" + nombre] = panel_cd(lab, 2.29, 1.70).read_bytes()
        r9 = reemplazar(r9, f'Target="../media/image{k}.png"', f'Target="../{nombre}"')
    partes[rels9] = r9.encode()

    # --- Orden final -----------------------------------------------------------
    nuevas = plan_nuevas(logos)
    secuencia = ([("orig", k) for k in range(1, 11)]
                 + [("nueva", d) for b in ("etapas", "calibracion", "gas", "holdout", "resumen")
                    for d in nuevas[b]]
                 + [("orig", 37)])

    conservadas = {original(k) for t, k in secuencia if t == "orig"}
    eliminadas = [p for p in orden if p not in conservadas]
    tipos = txt("[Content_Types].xml")
    for p in eliminadas:
        rels = p.replace("slides/", "slides/_rels/") + ".rels"
        for nota in re.findall(r'Target="\.\./notesSlides/(notesSlide\d+\.xml)"', txt(rels)):
            n = "ppt/notesSlides/" + nota
            partes.pop(n, None)
            partes.pop("ppt/notesSlides/_rels/" + nota + ".rels", None)
            tipos = tipos.replace(f'<Override PartName="/{n}" ContentType="application/vnd.openxmlformats-officedocument.presentationml.notesSlide+xml"/>', "")
        partes.pop(p), partes.pop(rels)
        tipos = reemplazar(tipos, f'<Override PartName="/{p}" ContentType="{CT_SLIDE}"/>', "")

    rels_pres = re.sub(r'<Relationship [^>]*Target="slides/slide\d+\.xml"/>', "", pres_rels)
    ids, rid_siguiente, sld_id = [], 1000, 1000
    numero = 0
    for tipo, cosa in secuencia:
        numero += 1
        if tipo == "orig":
            parte = original(cosa)
            s = txt(parte)
            if 'name="Folio"' in s:
                s = re.sub(r'(name="Folio".*?<a:t>)\d+(</a:t>)', rf"\g<1>{numero}\g<2>", s, count=1, flags=re.S)
            partes[parte] = s.encode()
        else:
            parte = f"ppt/slides/slide{100 + numero}.xml"
            partes[parte] = cosa.xml(numero).encode()
            rels = [f'<Relationship Id="rId1" Type="{TIPO_LAYOUT}" Target="../slideLayouts/slideLayout1.xml"/>']
            rels += [f'<Relationship Id="{rid}" Type="{TIPO_IMAGEN}" Target="{t}"/>' for rid, t in media_logo.items()]
            for rid, ruta in cosa.imagenes:
                nombre = f"media/cs_{Path(ruta).name}"
                partes["ppt/" + nombre] = Path(ruta).read_bytes()
                rels.append(f'<Relationship Id="{rid}" Type="{TIPO_IMAGEN}" Target="../{nombre}"/>')
            partes[parte.replace("slides/", "slides/_rels/") + ".rels"] = (
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                + "".join(rels) + "</Relationships>").encode()
            tipos = tipos.replace("</Types>", f'<Override PartName="/{parte}" ContentType="{CT_SLIDE}"/></Types>')
        rid_siguiente += 1
        sld_id += 1
        rid = f"rId{rid_siguiente}"
        rels_pres = rels_pres.replace("</Relationships>",
                                      f'<Relationship Id="{rid}" Type="{TIPO_SLIDE}" Target="{parte[4:]}"/></Relationships>')
        ids.append(f'<p:sldId id="{sld_id}" r:id="{rid}"/>')
    pres = re.sub(r"<p:sldIdLst>.*?</p:sldIdLst>", "<p:sldIdLst>" + "".join(ids) + "</p:sldIdLst>", pres, flags=re.S)
    partes["ppt/presentation.xml"] = pres.encode()
    partes["ppt/_rels/presentation.xml.rels"] = rels_pres.encode()

    # Medios que ya nadie referencia.
    todas_rels = "".join(v.decode("utf-8") for n, v in partes.items() if n.endswith(".rels"))
    for n in [n for n in partes if n.startswith("ppt/media/")]:
        if f"media/{Path(n).name}\"" not in todas_rels:
            partes.pop(n)
    partes["[Content_Types].xml"] = tipos.encode()
    app = txt("docProps/app.xml")
    app = re.sub(r"<Slides>\d+</Slides>", f"<Slides>{numero}</Slides>", app)
    notas = sum(1 for n in partes if re.fullmatch(r"ppt/notesSlides/notesSlide\d+\.xml", n))
    app = re.sub(r"<Notes>\d+</Notes>", f"<Notes>{notas}</Notes>", app)
    partes["docProps/app.xml"] = app.encode()

    primero = ["[Content_Types].xml"]
    nombres = primero + [n for n in orden_zip if n in partes and n not in primero] + \
        sorted(n for n in partes if n not in orden_zip)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        for n in nombres:
            z.writestr(n, partes[n])
    SALIDA.write_bytes(buffer.getvalue())
    METRICAS.to_csv(CARPETA / "rmse.csv", index=False)
    print(f"{SALIDA.relative_to(RAIZ)}: {numero} diapositivas")


if __name__ == "__main__":
    construir()
