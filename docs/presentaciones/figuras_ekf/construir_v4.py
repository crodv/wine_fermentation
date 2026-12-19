"""Construye `docs/presentaciones/modelo_gf_calibracion_secuencial_v4.pptx`.

Parte de una copia de `modelo_gf_calibracion_secuencial_v3.pptx` (que no se
modifica y conserva las ediciones manuales hechas sobre ella) e inserta, antes
del anexo, la sección del EKF de la variante `ekf-ganancia` (ln g en el estado).
Usa el mismo marco y estilo de las diapositivas de la v3
(`figuras_calibracion_secuencial/construir_presentacion.py`).

- Figuras: las guardadas en `comparacion_modelo_ekf.executed.ipynb` y en
  `ekf_k_q.executed.ipynb` (no se ejecutan ni se editan los notebooks), y el
  diagrama `docs/figuras/diagrama_ekf_explicito.png`. Se extraen como PNG en
  esta carpeta.
- Números: los de `configs/` y las tablas que `comparacion_modelo_ekf` guarda en
  esta carpeta (`metricas_estados.csv`, `metricas_co2.csv`, `ganancia.csv`); no
  se copian valores de las salidas impresas de los notebooks.

Uso, desde la raíz del repositorio y con el entorno `fermentation`:

    python docs/presentaciones/figuras_ekf/construir_v4.py
"""
from __future__ import annotations

import base64
import io
import json
import re
import shutil
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from scipy import stats

sys.dont_write_bytecode = True
CARPETA = Path(__file__).resolve().parent
RAIZ = next(p for p in CARPETA.parents if (p / "src/fermentacion").is_dir())
sys.path.insert(0, str(RAIZ / "src"))
from fermentacion import gas  # noqa: E402

# Marco y estilo de las diapositivas: se toman tal cual de `construir_presentacion.py` (sección 3 y la escala de
# figuras de la sección 2). No se importa el módulo completo porque al cargarse reproduce y comprueba los RMSE
# de la v2, que ya no coinciden desde que el YAN de validación se trata como en la calibración (2026-12-12).
_BASE = (CARPETA.parent / "figuras_calibracion_secuencial/construir_presentacion.py").read_text(encoding="utf-8")
_escala = re.search(r"^ESCALA_FIG = .*?^plt\.rcParams\.update\(.*?\)\n", _BASE, re.S | re.M).group(0)
_marco = re.search(r"^# 3\. Presentación\n# -+\n(.*?)^# Disposiciones", _BASE, re.S | re.M).group(1)
exec("from xml.sax.saxutils import escape\n" + _escala + _marco, globals())
ENTRADA = RAIZ / "docs/presentaciones/modelo_gf_calibracion_secuencial_v3.pptx"
SALIDA = RAIZ / "docs/presentaciones/modelo_gf_calibracion_secuencial_v4.pptx"
NOTEBOOKS = RAIZ / "notebooks/EKF"
DIAGRAMA = RAIZ / "docs/figuras/diagrama_ekf_explicito.png"

EKF = json.loads((RAIZ / "configs/ekf.json").read_text(encoding="utf-8"))
CQ = json.loads((RAIZ / "configs/calibracion_quimica.json").read_text(encoding="utf-8"))
CD = json.loads((RAIZ / "configs/d_theta.json").read_text(encoding="utf-8"))
G_CAL = gas.cargar_gas(RAIZ / CD["parametros"]).ganancia
SINTONIA = EKF["sintonia_k_Q"]
K_Q, R = EKF["k_Q"], EKF["R"]
SD_LN_G = EKF["ganancia_incierta"]["sd_ln"]
PASO_MIN = 60 * EKF["paso_prediccion_h"]
VENTANA_MIN = 60 * EKF["ventana_h"]
POND = CQ["ponderacion"]

# Figuras de los notebooks ejecutados: notebook -> celda (por su primera línea) -> nombres, en orden de salida.
FIGURAS = {
    "comparacion_modelo_ekf": {
        "def titulo_panel(lab,s):": ["ekf_X", "ekf_N", "ekf_G", "ekf_F", "ekf_GF", "ekf_E"],
        "CO2=[];MEDIAS_AB={}": ["ekf_CO2"],
        "fig,axes=plt.subplots(4,3,figsize=(14,13.6),layout='constrained')\nGANANCIA=[]": ["ekf_ganancia"],
    },
    "ekf_k_q": {"objetivo = SINTONIA['nis_objetivo']": ["nis_k_q"]},
}


def extraer_figuras():
    rutas = {}
    for nombre_nb, celdas_fig in FIGURAS.items():
        ejecutado = json.loads((NOTEBOOKS / f"{nombre_nb}.executed.ipynb").read_text(encoding="utf-8"))
        fuente = json.loads((NOTEBOOKS / f"{nombre_nb}.source.ipynb").read_text(encoding="utf-8"))
        codigo = lambda nb: ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"]
        assert codigo(ejecutado) == codigo(fuente), f"{nombre_nb}: el ejecutado no coincide con el source"
        for prefijo, nombres in celdas_fig.items():
            celdas = [c for c in ejecutado["cells"]
                      if c["cell_type"] == "code" and "".join(c["source"]).startswith(prefijo)]
            assert len(celdas) == 1, prefijo
            imagenes = [o["data"]["image/png"] for o in celdas[0]["outputs"] if "image/png" in o.get("data", {})]
            assert len(imagenes) == len(nombres), (prefijo, len(imagenes))
            for nombre, datos in zip(nombres, imagenes):
                ruta = CARPETA / f"{nombre}.png"
                ruta.write_bytes(base64.b64decode(datos))
                rutas[nombre] = ruta
    rutas["diagrama"] = CARPETA / "diagrama_ekf_explicito.png"
    shutil.copyfile(DIAGRAMA, rutas["diagrama"])
    return rutas


def aspecto(ruta):
    with Image.open(ruta) as im:
        return im.size[0] / im.size[1]


def coma(v, dec=2):
    return f"{v:.{dec}f}".replace(".", ",").replace("-", "−")


# ---------------------------------------------------------------------------
# Ecuaciones como objetos de ecuación de PowerPoint (OMML), igual que las de la diapositiva 10
# ---------------------------------------------------------------------------
NS_M = "http://schemas.openxmlformats.org/officeDocument/2006/math"
_SIMBOLOS = {"theta": "θ", "sigma": "σ", "Sigma": "Σ", "Delta": "Δ", "partial": "∂", "top": "⊤", "to": "→",
             "leq": "≤", "sim": "∼", "pm": "±", "cdot": "·", "ldots": "…", "approx": "≈", "in": "∈", "sum": "∑",
             "#": "#", "%": "%", "{": "{", "}": "}", "qquad": "  ", "quad": " ", ",": " ",
             " ": " "}
_RECTAS = {"Sigma", "Delta", "max", "ln", "exp"}     # griegas mayúsculas y funciones: rectas, como en LaTeX
_NOMBRES = {"max": "max", "ln": "ln\u2009", "exp": "exp\u2009"}
_TOKENS = re.compile(r"\\[A-Za-z]+|\\.|\S")


class _Omml:
    """LaTeX (el subconjunto usado en estas diapositivas) a OMML."""

    def __init__(self, latex, sz):
        self.t, self.k, self.estilo = _TOKENS.findall(latex), 0, [None]
        self.rpr = (f'<a:rPr lang="es-CL" sz="{sz}"><a:solidFill><a:srgbClr val="{OSCURO}"/></a:solidFill>'
                    '<a:latin typeface="Cambria Math"/></a:rPr>')

    def _ctrl(self):
        return f"<m:ctrlPr>{self.rpr}</m:ctrlPr>"

    def _run(self, texto, sty=None):
        m_rpr = ('<m:rPr><m:scr m:val="script"/><m:sty m:val="p"/></m:rPr>' if sty == "script"
                 else f'<m:rPr><m:sty m:val="{sty}"/></m:rPr>' if sty else "")
        return f"<m:r>{m_rpr}{self.rpr}<m:t>{escape(texto)}</m:t></m:r>"

    def xml(self, items):
        """Une los caracteres seguidos del mismo estilo en un solo run."""
        salida, texto, sty = [], "", None
        for it in items + [("x", "")]:
            if it[0] == "t" and (not texto or it[2] == sty):
                texto, sty = texto + it[1], it[2]
                continue
            if texto:
                salida.append(self._run(texto, sty))
                texto = ""
            if it[0] == "t":
                texto, sty = it[1], it[2]
            else:
                salida.append(it[1])
        return "".join(salida)

    def lista(self, fin=None):
        items = []
        while self.k < len(self.t) and self.t[self.k] != fin:
            items += self.elemento()
        if fin is not None:
            self.k += 1
        return items

    def grupo(self):
        if self.t[self.k] == "{":
            self.k += 1
            return self.lista("}")
        return self.atomo()

    def elemento(self):
        base, sub, sup = self.atomo(), None, None
        while self.k < len(self.t) and self.t[self.k] in "_^":
            marca = self.t[self.k]
            self.k += 1
            if marca == "_":
                sub = self.grupo()
            else:
                sup = self.grupo()
        if sub is None and sup is None:
            return base
        e, c = self.xml(base), self._ctrl()
        if sup is None:
            return [("x", f"<m:sSub><m:sSubPr>{c}</m:sSubPr><m:e>{e}</m:e><m:sub>{self.xml(sub)}</m:sub></m:sSub>")]
        if sub is None:
            return [("x", f"<m:sSup><m:sSupPr>{c}</m:sSupPr><m:e>{e}</m:e><m:sup>{self.xml(sup)}</m:sup></m:sSup>")]
        return [("x", f"<m:sSubSup><m:sSubSupPr>{c}</m:sSubSupPr><m:e>{e}</m:e><m:sub>{self.xml(sub)}</m:sub>"
                      f"<m:sup>{self.xml(sup)}</m:sup></m:sSubSup>")]

    def _con_estilo(self, sty):
        self.estilo.append(sty)
        items = self.grupo()
        self.estilo.pop()
        return items

    def _delimitador(self):
        d = self.t[self.k]
        self.k += 1
        return {"\\{": "{", "\\}": "}", ".": ""}.get(d, d)

    def atomo(self):
        tok, c = self.t[self.k], self._ctrl()
        self.k += 1
        if tok == "{":
            return self.lista("}")
        if tok in ("\\frac", "\\dfrac"):
            num, den = self.xml(self.grupo()), self.xml(self.grupo())
            return [("x", f"<m:f><m:fPr>{c}</m:fPr><m:num>{num}</m:num><m:den>{den}</m:den></m:f>")]
        if tok == "\\sqrt":
            e = self.xml(self.grupo())
            return [("x", f'<m:rad><m:radPr><m:degHide m:val="1"/>{c}</m:radPr><m:deg/><m:e>{e}</m:e></m:rad>')]
        if tok == "\\hat":
            e = self.xml(self.grupo())
            return [("x", f'<m:acc><m:accPr><m:chr m:val="̂"/>{c}</m:accPr><m:e>{e}</m:e></m:acc>')]
        if tok == "\\overline":
            e = self.xml(self.grupo())
            return [("x", f'<m:bar><m:barPr><m:pos m:val="top"/>{c}</m:barPr><m:e>{e}</m:e></m:bar>')]
        if tok in ("\\mathbf", "\\boldsymbol", "\\mathrm"):
            return self._con_estilo({"\\mathbf": "b", "\\boldsymbol": "bi", "\\mathrm": "p"}[tok])
        if tok == "\\mathcal":
            return self._con_estilo("script")
        if tok == "\\left":
            abre = self._delimitador()
            e = self.xml(self.lista("\\right"))
            cierra = self._delimitador()
            return [("x", f'<m:d><m:dPr><m:begChr m:val="{escape(abre)}"/><m:endChr m:val="{escape(cierra)}"/>'
                          f"{c}</m:dPr><m:e>{e}</m:e></m:d>")]
        if tok.startswith("\\"):
            nombre = tok[1:]
            texto = _NOMBRES.get(nombre) or _SIMBOLOS[nombre]
            return [("t", texto, "p" if nombre in _RECTAS and self.estilo[-1] is None else self.estilo[-1])]
        return [("t", "−" if tok == "-" else tok, self.estilo[-1])]


def forma_ecuacion(i, x, y, w, h, latex, sz):
    """Cuadro con una ecuación de PowerPoint, alineada a la izquierda y centrada en vertical."""
    o = _Omml(latex, sz)
    omml = o.xml(o.lista())
    assert o.k == len(o.t), latex
    nombre = (f'<p:cNvPr id="{i}" name="Ecuación {i}" descr="{escape("LaTeX: " + latex, {chr(34): "&quot;"})}"/>')
    marco = (f'<a:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/><a:ext cx="{emu(w)}" cy="{emu(h)}"/></a:xfrm>'
             '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/>')
    cuerpo = ('<a:bodyPr vert="horz" wrap="square" lIns="0" tIns="0" rIns="0" bIns="0" rtlCol="0" anchor="ctr">'
              '<a:noAutofit/></a:bodyPr><a:lstStyle/>')
    ecuacion = (f'<a:p><a:pPr algn="l"/><a14:m><m:oMathPara xmlns:m="{NS_M}"><m:oMathParaPr><m:jc m:val="left"/>'
                f'</m:oMathParaPr><m:oMath>{omml}</m:oMath></m:oMathPara></a14:m>'
                f'<a:endParaRPr lang="es-CL" sz="{sz}"/></a:p>')
    return ('<mc:AlternateContent xmlns:mc="http://schemas.openxmlformats.org/markup-compatibility/2006" '
            'xmlns:a14="http://schemas.microsoft.com/office/drawing/2010/main"><mc:Choice Requires="a14">'
            f'<p:sp><p:nvSpPr>{nombre}<p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr><p:spPr>{marco}</p:spPr>'
            f'<p:txBody>{cuerpo}{ecuacion}</p:txBody></p:sp></mc:Choice><mc:Fallback>'
            f'<p:sp><p:nvSpPr>{nombre}<p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr><p:spPr>{marco}</p:spPr>'
            f'<p:txBody>{cuerpo}{parrafo([run(latex, sz, OSCURO, fuente="Cambria Math")])}</p:txBody></p:sp>'
            '</mc:Fallback></mc:AlternateContent>')


def formas_ecuaciones(ids, lineas, x, y, w, h, sz):
    """Una ecuación por línea, repartidas en el alto como en las antiguas imágenes de ecuaciones."""
    alto = h / len(lineas)
    return "".join(forma_ecuacion(i, x, y + k * alto, w, alto, linea, int(round(sz * 100)))
                   for k, (i, linea) in enumerate(zip(ids, lineas)))


def ecuacion(d, lineas, x, y, w, h, sz=12):
    d.formas.append(formas_ecuaciones([d._nuevo_id() for _ in lineas], lineas, x, y, w, h, sz))


def ecuaciones_v3():
    """Las ecuaciones que `figuras_montecarlo/construir_v3.py` dejó como imagen (`descr` -> líneas, tamaño)."""
    z = float(stats.norm.ppf(.5 + CD["prior"]["nivel"] / 2))
    n_mc, maximo = CD["montecarlo"]["muestras"], CD["maximos_fisicos"]["Yeg"]
    return {
        "ec_d_theta": ([
            r"r_i = \dfrac{\hat y_i(\theta) - y_i}{\sigma_i}",
            r"J_{ij} = \dfrac{\partial r_i}{\partial \ln\theta_j} \approx "
            r"\dfrac{r_i(\ln\hat\theta + h\,e_j) - r_i(\ln\hat\theta - h\,e_j)}{2h}",
            r"s_e^2 = \dfrac{\sum_{i \in e} r_i^2}{n_e - p\,n_e/n}, \qquad W = \mathrm{diag}(s_{e(i)}^2)",
            r"D_\theta = \left(J^\top W^{-1} J + \Sigma_{prior}^{-1}\right)^{-1}, \qquad "
            r"\Sigma_{prior} = \sigma_{prior}^2\, I",
        ], 12.5),
        "ec_intervalo": ([
            r"\sigma_j = \sqrt{(D_\theta)_{jj}}",
            r"\mathrm{IC}_{95} = \hat\theta_j\, e^{\pm %s\,\sigma_j}" % coma(z).replace(",", "{,}"),
            r"\mathrm{Aporte} = 1 - \sigma_j^2/\sigma_{prior}^2",
        ], 12.5),
        "ec_muestreo": ([
            r"\ln\theta^{(m)} = \ln\hat\theta + L\,z^{(m)},\qquad L L^\top = D_\theta,\qquad "
            r"z^{(m)} \sim \mathcal{N}(0, I)",
            r"m = 1,\ldots,%d,\qquad Y_{E/G},\ Y_{E/F} \leq %s" % (n_mc, coma(maximo, 4).replace(",", "{,}")),
            r"x^{(m)}(t) = \mathrm{simulación}\left(\theta^{(m)}\right),\qquad "
            r"\mathrm{banda} = [\,q_{2{,}5\%}(t),\ q_{97{,}5\%}(t)\,]",
        ], 12.5),
        "ec_lineal": ([r"\mathrm{Var}(x) \approx S\, D_\theta\, S^\top,\qquad "
                       r"S = \dfrac{\partial x}{\partial \ln\theta}"], 12.5),
        "ec_indices": ([
            r"S_j = \dfrac{\mathrm{Var}(E[y\,|\,\theta_j])}{\mathrm{Var}(y)} \approx "
            r"\dfrac{\mathrm{Cov}(y, \ln\theta_j)^2}{\mathrm{Var}(\ln\theta_j)\,\mathrm{Var}(y)}"], 12),
    }


def reemplazar_ecuaciones_v3(partes, orden, rels_de):
    """Cambia las imágenes de ecuaciones de las diapositivas de la v3 por ecuaciones de PowerPoint, en el
    mismo lugar."""
    pendientes = ecuaciones_v3()
    for parte in orden:
        s = partes[parte].decode("utf-8")
        for foto in re.findall(r"<p:pic>(?:(?!</p:pic>).)*</p:pic>", s, re.S):
            descr = re.search(r'descr="(ec_\w+)"', foto)
            if not descr:
                continue
            lineas, sz = pendientes.pop(descr.group(1))
            x, y, w, h = (int(v) / EMU for v in re.search(
                r'<a:off x="(\d+)" y="(\d+)"/><a:ext cx="(\d+)" cy="(\d+)"/>', foto).groups())
            ids = [int(i) for i in re.findall(r'<p:cNvPr id="(\d+)"', s)]
            s = s.replace(foto, formas_ecuaciones(range(max(ids) + 1, max(ids) + 1 + len(lineas)), lineas,
                                                  x, y, w, h, sz))
            rid = re.search(r'r:embed="(rId\d+)"', foto).group(1)
            rels = partes[rels_de(parte)].decode("utf-8")
            rel = re.search(rf'<Relationship Id="{rid}" [^>]*Target="\.\./(media/[^"]+)"/>', rels)
            partes[rels_de(parte)] = rels.replace(rel.group(0), "").encode()
            media = rel.group(1)
            if not any(media in v.decode("utf-8") for k, v in partes.items() if k.endswith(".rels")):
                del partes["ppt/" + media]
        partes[parte] = s.encode()
    assert not pendientes, pendientes


def texto_libre(d, x, y, w, h, lineas, sz=1050):
    """Párrafos; una línea que empieza con '**' va en negrita."""
    d.texto(x, y, w, h, [parrafo([run(t[2:], sz, OSCURO, True)]) if t.startswith("**")
                         else parrafo([run(t, sz, OSCURO)] if t else []) for t in lineas])


# ---------------------------------------------------------------------------
# Métricas guardadas por comparacion_modelo_ekf
# ---------------------------------------------------------------------------
M = pd.read_csv(CARPETA / "metricas_estados.csv").set_index(["rol", "estado"])
CO2 = pd.read_csv(CARPETA / "metricas_co2.csv").set_index("lote")
GAN = pd.read_csv(CARPETA / "ganancia.csv").set_index("lote")


def co2_grupo(rol):
    d = CO2.loc[CO2.rol.eq(rol)]
    n = d.n.sum()
    return dict(n=int(n), NIS=float((d.n * d.NIS).sum() / n),
                RMSE_sin=float(np.sqrt((d.n * d.RMSE_sin ** 2).sum() / n)),
                RMSE_con=float(np.sqrt((d.n * d.RMSE_con ** 2).sum() / n)))


C_SIN, C_HOLD = co2_grupo("sintonía"), co2_grupo("holdout")
N_SINT = C_SIN["n"]
BANDA_NIS = (stats.chi2.ppf(.025, N_SINT) / N_SINT, stats.chi2.ppf(.975, N_SINT) / N_SINT)

VARIABLES = [("X", "Biomasa viable X", "g/L", 2), ("N", "YAN N", "mg N/L", 0), ("G", "Glucosa G", "g/L", 1),
             ("F", "Fructosa F", "g/L", 1), ("GF", "Azúcar total G+F", "g/L", 1), ("E", "Etanol E", "g/L", 1)]
DEC = {e: dec for e, _, _, dec in VARIABLES}


def m(rol, e, col):
    return float(M.loc[(rol, e), col])


def rmse_par(rol, e):
    return f"{coma(m(rol, e, 'RMSE_sin'), DEC[e])} → {coma(m(rol, e, 'RMSE_con'), DEC[e])}"


BANDAS = [("X", "Biomasa viable X"), ("N", "YAN N"), ("GF", "Azúcar total G+F"), ("E", "Etanol E"),
          ("G", "Glucosa G"), ("F", "Fructosa F")]


def diapositivas(logos, figs):
    lista = []
    lotes_s = f"{SINTONIA['lotes'][0]}–{SINTONIA['lotes'][-1][3:]}"

    # 1. Qué estima el EKF
    d = Diapositiva(logos)
    d.titulo("Filtro de Kalman extendido · estimar el estado con el CO₂")
    d.subtitulo("Variante ekf-ganancia: la ganancia g del CO₂ se estima junto con el estado químico")
    o = lambda t: [run(t, 1000, "FF7900", True)]
    d.tabla(0.45, 0.98, [1.75, 3.65, 3.35], [
        ["Elemento", "Qué es", "En este EKF"],
        [o("Medición z"), f"Flujo medio de CO₂ medido en una ventana de {VENTANA_MIN:g} min",
         f"Se asimila si esa ventana y la anterior son válidas"],
        [o("Estado x"), "Variables del modelo, ganancia del CO₂ y CO₂ liberado en la ventana",
         "X, N, G, F, E, C_d, ln g, C_v"],
        [o("Modelo f"), "Mismas ecuaciones, parámetros e integrador que la simulación",
         f"Paso de predicción de {PASO_MIN:g} min"],
        [o("Ruido de medición R"), f"Varianza del flujo medio de {VENTANA_MIN:g} min",
         f"{coma(R, 5)} (g/(L·h))², heredado del EKF anterior"],
        [o("Ruido de proceso Q"), "Incertidumbre de los 15 parámetros químicos (D_θ)",
         f"Q = G·(k_Q·D_θ)·Gᵀ, k_Q = {coma(K_Q, 1)}"],
        [o("Validación"), "Muestras de X, N, G, F y E", "No entran al filtro: solo se comparan"],
    ], sz=1000, alto_fila=0.36)
    texto_libre(d, 0.45, 3.65, 8.75, 1.2, [
        f"Sintonía de k_Q: {lotes_s}, los mismos lotes cuyo CO₂ calibró kLa y g. Holdout: LAB016–018 y LAB022–027, "
        "que no participan en ninguna calibración (química, gas ni k_Q).",
        "",
        "El EKF corrige el estado completo solo con el CO₂; la química medida fuera de línea mide si esa corrección "
        "acerca el modelo a la realidad.",
    ], sz=1000)
    lista.append(d)

    # 2. Diagrama
    d = Diapositiva(logos)
    d.titulo("Diagrama del EKF")
    d.subtitulo(f"Un ciclo por paso de predicción de {PASO_MIN:g} min; la corrección ocurre al cerrar cada ventana "
                "de CO₂ válida")
    alto = 4.05
    ancho = alto * aspecto(figs["diagrama"])
    d.imagen(figs["diagrama"], 0.45, 0.95, ancho, alto)
    x = 0.45 + ancho + 0.35
    texto_libre(d, x, 1.05, 9.25 - x, 3.8, [
        "**Medición e innovación",
        f"z: flujo medio medido en la ventana. ĝ⁻·Ĉ_v⁻/Δ: flujo que predice el filtro antes de corregir, con "
        f"Δ = {VENTANA_MIN:g} min. y: innovación, la diferencia entre ambos.",
        "",
        "**CO₂ de la ventana",
        "C_v es el CO₂ liberado (g/L) desde que abrió la ventana. Al abrir la siguiente vuelve a cero, sin "
        "incertidumbre propia.",
        "",
        "**Entradas",
        "u_k: temperatura y pulsos de YAN. θ: parámetros calibrados.",
        "",
        "**Paso 7",
        "Los seis estados físicos (X, N, G, F, E, C_d) se recortan a cero si la corrección los deja negativos "
        "(Simon, 2010).",
    ], sz=950)
    lista.append(d)

    # 3. Estado aumentado y medición
    d = Diapositiva(logos)
    d.titulo("Estado aumentado y medición")
    d.subtitulo("La ganancia entra al estado en escala logarítmica; la medición es no lineal en el estado")
    ecuacion(d, [
        r"\mathbf{x} = (X,\ N,\ G,\ F,\ E,\ C_d,\ \ln g,\ C_v)^\top",
        r"h(\mathbf{x}) = g\,C_v/\Delta,\qquad g = e^{\ln g}",
        r"\dfrac{\partial h}{\partial \ln g} = h,\qquad \dfrac{\partial h}{\partial C_v} = \dfrac{g}{\Delta}",
        r"\ln g_{k+1} = \ln g_k,\qquad \ln\hat g_0 = \ln g_{\mathrm{cal}},\qquad \sigma_{\ln g,0} = %s"
        % coma(SD_LN_G, 1).replace(",", "{,}"),
    ], 0.45, 1.05, 4.6, 3.3, sz=12.5)
    texto_libre(d, 5.4, 1.05, 3.85, 3.8, [
        "**Ganancia g",
        f"Convierte el CO₂ que produce el modelo en el flujo que registra el instrumento. Calibrada con {lotes_s}: "
        f"g_cal = {coma(G_CAL, 3)}. El filtro parte de ese valor con σ = {coma(SD_LN_G, 1)} en ln g "
        f"(factor ≈ {coma(np.exp(1.96 * SD_LN_G), 1)} al 95 %).",
        "",
        "**Constante en cada LAB",
        "ln g no tiene ruido de proceso: solo cambia cuando una ventana de CO₂ la corrige. Trabajar en ln g "
        "mantiene g > 0 y hace relativa su incertidumbre.",
        "",
        "**Medición no lineal",
        "h depende del producto g·C_v, así que H se evalúa en la predicción de cada ventana.",
    ], sz=950)
    lista.append(d)

    # 4. Ruido de proceso
    d = Diapositiva(logos)
    d.titulo("Ruido de proceso desde D_θ")
    d.subtitulo("La incertidumbre de los parámetros de la sección anterior se traduce al estado en cada paso")
    ecuacion(d, [
        r"\mathbf{Q}_k = \mathbf{G}_k\,(k_Q\,\mathbf{D}_{\boldsymbol{\theta}})\,\mathbf{G}_k^\top,\qquad "
        r"\mathbf{G}_k = \dfrac{\partial \mathbf{f}}{\partial \ln\boldsymbol{\theta}}",
    ], 0.45, 1.05, 8.75, 0.85, sz=13)
    texto_libre(d, 0.45, 2.1, 4.2, 2.75, [
        "**Qué representa",
        f"En cada paso de {PASO_MIN:g} min, ln θ recibe una perturbación independiente con covarianza k_Q·D_θ, y "
        "G_k la lleva al estado. D_θ es la misma de la sección anterior: 15 parámetros, con sus correlaciones.",
        "",
        "Q depende del paso: si cambia el paso de predicción, hay que volver a sintonizar k_Q.",
    ], sz=1000)
    texto_libre(d, 5.0, 2.1, 4.25, 2.75, [
        "**Por qué k_Q",
        "D_θ solo describe la incertidumbre de los parámetros. k_Q la escala para cubrir también la discrepancia "
        "del modelo, que D_θ no incluye; se elige con el NIS del CO₂.",
        "",
        "G_k propaga D_θ de forma lineal. Según la comparación con Monte Carlo, esa aproximación sigue bien a X, N, "
        "E y CO₂, y subestima la incertidumbre de G y F.",
    ], sz=1000)
    lista.append(d)

    # 5. Sintonía de k_Q
    ruta = figs["nis_k_q"]
    d = Diapositiva(logos)
    d.titulo("Sintonía de k_Q con el NIS del CO₂")
    d.subtitulo(f"{lotes_s} · {N_SINT} ventanas asimiladas · R fija · rejilla de k_Q de "
                f"{coma(min(SINTONIA['rejilla']), 1)} a {max(SINTONIA['rejilla']):g}")
    ancho = 5.2
    alto = ancho / aspecto(ruta)
    d.imagen(ruta, 0.45, 0.98, ancho, alto)
    y = 0.98 + alto + 0.1
    ecuacion(d, [
        r"\mathrm{NIS}_k = \dfrac{y_k^2}{S_k},\qquad \overline{\mathrm{NIS}} = \dfrac{1}{N}\sum_k \mathrm{NIS}_k"
        r"\ \to\ 1",
    ], 0.45, y, 5.2, 0.7, sz=12)
    x = 6.0
    texto_libre(d, x, 1.05, 9.25 - x, 3.8, [
        "**Criterio",
        "Si el filtro es consistente, cada NIS sigue una χ² con 1 grado de libertad y su media es 1. Con NIS > 1, "
        "las innovaciones son mayores que lo que el filtro cree (S muy chica); con NIS < 1, al revés.",
        "",
        "**Resultado",
        f"k_Q = {coma(K_Q, 1)}, interpolado donde el NIS medio de los tres LAB de sintonía vale 1. Banda gris: "
        f"95 % de χ²_N/N, [{coma(BANDA_NIS[0], 3)}; {coma(BANDA_NIS[1], 3)}].",
        "",
        f"NIS medio en sintonía: {coma(C_SIN['NIS'], 2)}. En holdout ({C_HOLD['n']} ventanas): "
        f"{coma(C_HOLD['NIS'], 2)}.",
        "",
        "Bar-Shalom, Li y Kirubarajan (2001), sec. 5.4.",
    ], sz=950)
    lista.append(d)

    # 6. Innovaciones del CO₂
    ruta = figs["ekf_CO2"]
    d = Diapositiva(logos)
    d.titulo("CO₂ · predicción del EKF antes de corregir")
    d.subtitulo("LAB016–027 · medias de 30 min; la banda ±1,96·√S incluye R · títulos: NIS medio y RMSE sin "
                "EKF → con EKF")
    alto = 4.05
    ancho = alto * aspecto(ruta)
    d.imagen(ruta, (10 - ancho) / 2, 0.95, ancho, alto)
    lista.append(d)

    # 7–12. Trayectorias con banda
    for clave, nombre in BANDAS:
        ruta = figs[f"ekf_{clave}"]
        d = Diapositiva(logos)
        d.titulo(f"EKF con banda del 95 % · {nombre}")
        d.subtitulo("LAB016–027 · gris: sin EKF; azul: EKF y banda del estado · títulos: RMSE sin EKF → con EKF y "
                    "cobertura")
        alto = 4.05
        ancho = alto * aspecto(ruta)
        d.imagen(ruta, (10 - ancho) / 2, 0.95, ancho, alto)
        lista.append(d)

    # 13. Ganancia por LAB
    ruta = figs["ekf_ganancia"]
    d = Diapositiva(logos)
    d.titulo("Ganancia del CO₂ estimada por LAB")
    d.subtitulo(f"LAB016–027 · g = exp(ln g) con banda del 95 % · discontinua: g calibrada con {lotes_s}")
    alto = 4.05
    ancho = alto * aspecto(ruta)
    d.imagen(ruta, (10 - ancho) / 2, 0.95, ancho, alto)
    lista.append(d)

    # 14. Cómo se mide el error
    d = Diapositiva(logos)
    d.titulo("Cómo se mide el error del EKF")
    d.subtitulo("Las mismas muestras para el modelo sin EKF y con EKF, interpoladas a su hora · sin las iniciales")
    ecuacion(d, [
        r"\mathrm{RMSE} = \sqrt{\dfrac{1}{n}\sum_i \left(\hat x(t_i) - x_i\right)^2}",
        r"\mathrm{Cobertura} = \dfrac{100}{n}\,\#\left\{\,|\hat x(t_i) - x_i| \leq "
        r"1{,}96\sqrt{\sigma_x^2(t_i) + \sigma_i^2}\,\right\}",
        r"\mathrm{Ancho} = \dfrac{1}{n}\sum_i 2 \cdot 1{,}96\,\sigma_x(t_i),\qquad "
        r"\sigma_i = \max(\mathrm{piso},\ \mathrm{relativo}\cdot|x_i|)",
    ], 0.45, 1.0, 5.3, 2.4, sz=12)
    filas = [["Variable", "Piso", "Relativo"]]
    for e, nombre, unidad, _ in VARIABLES:
        if e in POND["piso"]:
            esc = 1000 if e == "N" else 1
            filas.append([f"{nombre} [{unidad}]", f"{POND['piso'][e] * esc:g}".replace(".", ","),
                          f"{100 * POND['relativo'][e]:g} %".replace(".", ",")])
    d.tabla(6.1, 1.0, [1.75, 0.65, 0.75], filas, sz=900, alto_fila=0.27)
    texto_libre(d, 0.45, 3.55, 8.8, 1.35, [
        "La banda del EKF es del estado verdadero; cada muestra suma su propio error de análisis. Para comparar con "
        "95 %, la banda se ensancha con σ_i, la ponderación de la calibración química (tabla). Ese ensanchamiento solo "
        "se usa para contar: las figuras muestran la banda del estado. No se usa σ_i·s_e, porque s_e incluye la "
        "discrepancia del modelo, que ya cubre k_Q.",
        "",
        "Una banda útil cubre cerca de 95 % con el menor ancho posible (Gneiting, Balabdaoui y Raftery, 2007). "
        "G+F no tiene σ_i: se informa sin cobertura.",
    ], sz=950)
    lista.append(d)

    # 15. Tabla de métricas
    d = Diapositiva(logos)
    d.titulo("Error del EKF frente al modelo sin EKF")
    d.subtitulo("Muestras ponderadas por igual dentro de cada grupo · en negrita, el RMSE que baja con el EKF")
    filas = [["Variable", "Grupo", "n", "RMSE sin EKF", "RMSE con EKF", "Cobertura 95 %", "Ancho medio de banda"]]
    for e, nombre, unidad, dec in VARIABLES:
        for rol in ("sintonía", "holdout"):
            if (rol, e) not in M.index:
                continue
            baja = m(rol, e, "RMSE_con") < m(rol, e, "RMSE_sin")
            cob = m(rol, e, "cobertura")
            filas.append([f"{nombre} [{unidad}]", rol.capitalize(), f"{int(m(rol, e, 'n'))}",
                          coma(m(rol, e, "RMSE_sin"), dec),
                          [run(coma(m(rol, e, "RMSE_con"), dec), 950, OSCURO, baja)],
                          "—" if not np.isfinite(cob) else f"{cob:.0f} %",
                          coma(m(rol, e, "ancho_banda"), dec)])
    d.tabla(0.45, 0.98, [2.05, 1.0, 0.5, 1.2, 1.2, 1.3, 1.5], filas, sz=950, alto_fila=0.27)
    y = 0.98 + 0.27 * len(filas) + 0.12
    texto_libre(d, 0.45, y, 8.75, 4.95 - y, [
        f"Sintonía: {lotes_s}. Holdout: LAB016–018 y LAB022–027. Etanol solo medido en {lotes_s}; LAB016–018 sin YAN, "
        "glucosa ni fructosa posteriores al inicio y con G+F desde la densidad.",
    ], sz=900)
    lista.append(d)

    # 16. Lectura y limitaciones
    h = lambda e, c: m("holdout", e, c)
    s = lambda e, c: m("sintonía", e, c)
    for e in ("N", "G", "F", "GF"):
        assert h(e, "RMSE_con") < h(e, "RMSE_sin"), e
    assert s("G", "RMSE_con") > s("G", "RMSE_sin") and s("GF", "RMSE_con") > s("GF", "RMSE_sin")
    assert h("X", "cobertura") < 90 and h("N", "cobertura") < 90 and C_HOLD["NIS"] > BANDA_NIS[1]
    rel = GAN.final_sobre_calibrada
    acf = CO2.acf1
    d = Diapositiva(logos)
    d.titulo("Lectura de resultados y limitaciones")
    d.subtitulo("EKF de la variante ekf-ganancia · solo CO₂ asimilado · muestras químicas como validación")
    texto_libre(d, 0.45, 1.05, 4.2, 3.85, [
        "**Lo que aporta el EKF",
        f"En holdout baja el RMSE de N ({rmse_par('holdout', 'N')} mg N/L), G ({rmse_par('holdout', 'G')} g/L), "
        f"F ({rmse_par('holdout', 'F')} g/L) y G+F ({rmse_par('holdout', 'GF')} g/L). X casi no cambia "
        f"({rmse_par('holdout', 'X')} g/L).",
        "",
        "Lo logra solo con el CO₂: ninguna muestra química entra al filtro.",
        "",
        f"La ganancia final va de {coma(rel.min(), 2)} a {coma(rel.max(), 2)} veces la calibrada según el LAB: "
        "la escala del CO₂ medido no es la misma en todas las fermentaciones.",
    ], sz=1000)
    texto_libre(d, 5.0, 1.05, 4.25, 3.85, [
        "**Limitaciones",
        f"En sintonía, G y G+F empeoran con el EKF ({rmse_par('sintonía', 'G')} y {rmse_par('sintonía', 'GF')} g/L): "
        "una posible causa es que el CO₂ corrija los azúcares cuando el error está en otra parte del modelo.",
        "",
        f"En holdout, la cobertura de X ({h('X', 'cobertura'):.0f} %) y N ({h('N', 'cobertura'):.0f} %) queda bajo "
        f"95 %, y el NIS medio sube a {coma(C_HOLD['NIS'], 2)}: el k_Q sintonizado en tres LAB no alcanza para los "
        "otros nueve.",
        "",
        f"Las innovaciones del CO₂ están autocorrelacionadas (lag 1 entre {coma(acf.min(), 2)} y "
        f"{coma(acf.max(), 2)}): hay error sistemático del modelo, que un ruido de proceso independiente entre "
        "pasos no representa.",
    ], sz=1000)
    lista.append(d)
    return lista


# ---------------------------------------------------------------------------
# Inserción en la copia de la v3
# ---------------------------------------------------------------------------
def construir():
    for viejo in CARPETA.glob("*.png"):
        viejo.unlink()
    figs = extraer_figuras()
    with zipfile.ZipFile(ENTRADA) as z:
        partes = {n: z.read(n) for n in z.namelist()}
        orden_zip = z.namelist()
    txt = lambda n: partes[n].decode("utf-8")
    pres, pres_rels = txt("ppt/presentation.xml"), txt("ppt/_rels/presentation.xml.rels")
    rid_a_slide = {}
    for rel in re.findall(r"<Relationship [^>]*>", pres_rels):
        m_id, m_t = re.search(r'Id="(rId\d+)"', rel), re.search(r'Target="(slides/slide\d+\.xml)"', rel)
        if m_t:
            rid_a_slide[m_id.group(1)] = "ppt/" + m_t.group(1)
    ids = re.findall(r'<p:sldId id="(\d+)" r:id="(rId\d+)"/>', pres)
    orden = [rid_a_slide[r] for _, r in ids]
    rels_de = lambda p: p.replace("slides/", "slides/_rels/") + ".rels"

    # Logos: los tres primeros <p:pic> de la diapositiva del resumen de RMSE (generada con el mismo marco).
    resumen = [p for p in orden if "Resumen de errores" in txt(p)]
    assert len(resumen) == 1
    resumen = resumen[0]
    s = txt(resumen)
    fotos = re.findall(r"<p:pic>.*?</p:pic>", s, re.S)[:3]
    assert all("Google Shape" in f for f in fotos)
    logos = "".join(fotos)
    usados = set(re.findall(r'r:embed="(rId\d+)"', logos))
    media_logo = {}
    for rel in re.findall(r"<Relationship [^>]*>", txt(rels_de(resumen))):
        m_id, m_t = re.search(r'Id="(rId\d+)"', rel), re.search(r'Target="([^"]+)"', rel)
        if m_id.group(1) in usados:
            media_logo[m_id.group(1)] = m_t.group(1)
    assert len(media_logo) == 3 and all(int(r[3:]) < 100 and r != "rId1" for r in media_logo)
    assert "Anexo" in txt(orden[-1])
    reemplazar_ecuaciones_v3(partes, orden, rels_de)

    nuevas = diapositivas(logos, figs)
    inicio = len(orden)                      # la primera nueva ocupa el lugar del anexo
    tipos = txt("[Content_Types].xml")
    rid_max = max(int(x) for x in re.findall(r'Id="rId(\d+)"', pres_rels))
    sld_max = max(int(i) for i, _ in ids)
    nuevos_ids = []
    for k, d in enumerate(nuevas):
        parte = f"ppt/slides/slide{400 + k}.xml"
        assert parte not in partes
        partes[parte] = d.xml(inicio + k).encode()
        rels = [f'<Relationship Id="rId1" Type="{TIPO_LAYOUT}" Target="../slideLayouts/slideLayout1.xml"/>']
        rels += [f'<Relationship Id="{rid}" Type="{TIPO_IMAGEN}" Target="{t}"/>' for rid, t in media_logo.items()]
        for rid, ruta in d.imagenes:
            nombre = f"media/ekf_{Path(ruta).name}"
            partes["ppt/" + nombre] = Path(ruta).read_bytes()
            rels.append(f'<Relationship Id="{rid}" Type="{TIPO_IMAGEN}" Target="../{nombre}"/>')
        partes[rels_de(parte)] = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                                  '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                                  + "".join(rels) + "</Relationships>").encode()
        tipos = tipos.replace("</Types>", f'<Override PartName="/{parte}" ContentType="{CT_SLIDE}"/></Types>')
        rid = f"rId{rid_max + 1 + k}"
        pres_rels = pres_rels.replace("</Relationships>",
                                      f'<Relationship Id="{rid}" Type="{TIPO_SLIDE}" Target="{parte[4:]}"/></Relationships>')
        nuevos_ids.append(f'<p:sldId id="{sld_max + 1 + k}" r:id="{rid}"/>')

    ultimo = f'<p:sldId id="{ids[-1][0]}" r:id="{ids[-1][1]}"/>'
    assert pres.count(ultimo) == 1
    pres = pres.replace(ultimo, "".join(nuevos_ids) + ultimo)
    total = len(orden) + len(nuevas)
    anexo = orden[-1]
    s = txt(anexo)
    if 'name="Folio"' in s:
        partes[anexo] = re.sub(r'(name="Folio".*?<a:t>)\d+(</a:t>)', rf"\g<1>{total}\g<2>", s, count=1,
                               flags=re.S).encode()
    partes["ppt/presentation.xml"] = pres.encode()
    partes["ppt/_rels/presentation.xml.rels"] = pres_rels.encode()
    partes["[Content_Types].xml"] = tipos.encode()
    partes["docProps/app.xml"] = re.sub(r"<Slides>\d+</Slides>", f"<Slides>{total}</Slides>",
                                        txt("docProps/app.xml")).encode()

    nombres = ["[Content_Types].xml"] + [n for n in orden_zip if n != "[Content_Types].xml" and n in partes] + \
        sorted(n for n in partes if n not in orden_zip)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        for n in nombres:
            z.writestr(n, partes[n])
    SALIDA.write_bytes(buffer.getvalue())
    print(f"{SALIDA.relative_to(RAIZ)}: {total} diapositivas ({len(nuevas)} nuevas, de la {inicio} a la "
          f"{inicio + len(nuevas) - 1})")


if __name__ == "__main__":
    construir()
