"""Construye `docs/presentaciones/modelo_gf_calibracion_secuencial_v3.pptx`.

Parte de una copia de `modelo_gf_calibracion_secuencial_v2.pptx` (que no se
modifica y conserva las ediciones manuales hechas sobre ella) e inserta, antes
del anexo, la sección de D_θ y Monte Carlo de los 15 parámetros de
`notebooks/EKF/d_theta_montecarlo`.

- Figuras: las guardadas en `d_theta_montecarlo.executed.ipynb` (no se ejecuta
  ni se edita el notebook). Se extraen como PNG en esta carpeta.
- Números: solo los que salen de `configs/` (D_θ guardada en el archivo de
  parámetros y los ajustes de `configs/d_theta.json`); no se copian valores de
  las tablas impresas del notebook.

Uso, desde la raíz del repositorio y con el entorno `fermentation`:

    python docs/presentaciones/figuras_montecarlo/construir_v3.py
"""
from __future__ import annotations

import base64
import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from scipy import stats

sys.dont_write_bytecode = True
CARPETA = Path(__file__).resolve().parent
sys.path.insert(0, str(CARPETA.parent / "figuras_calibracion_secuencial"))
from construir_presentacion import (Diapositiva, run, parrafo, OSCURO, CT_SLIDE, TIPO_IMAGEN,  # noqa: E402
                                    TIPO_LAYOUT, TIPO_SLIDE, ESCALA_FIG, DPI)

RAIZ = next(p for p in CARPETA.parents if (p / "src/fermentacion").is_dir())
ENTRADA = RAIZ / "docs/presentaciones/modelo_gf_calibracion_secuencial_v2.pptx"
SALIDA = RAIZ / "docs/presentaciones/modelo_gf_calibracion_secuencial_v3.pptx"
NOTEBOOK = RAIZ / "notebooks/EKF/d_theta_montecarlo.executed.ipynb"
FUENTE = RAIZ / "notebooks/EKF/d_theta_montecarlo.source.ipynb"

C = json.loads((RAIZ / "configs/d_theta.json").read_text(encoding="utf-8"))
P = json.loads((RAIZ / C["parametros"]).read_text(encoding="utf-8"))
NOMBRES = P["ekf"]["D_theta_orden"]
assert NOMBRES == C["incluidos"]
D = np.array(P["ekf"]["D_theta"], float)
THETA = np.array([P["quimica"][k] for k in NOMBRES], float)
LIBRES = P["quimica"]["_libres_en_el_ajuste"]
N_RESIDUOS = P["quimica"]["_ajuste"]["n_residuos"]
PRIOR, MC = C["prior"], C["montecarlo"]
Z = float(stats.norm.ppf(.5 + PRIOR["nivel"] / 2))
SP = float(np.log(PRIOR["factor_95"]) / Z)
SD = np.sqrt(np.diag(D))
CORR = D / np.outer(SD, SD)

SIMBOLO_P = {"mu0": "μ₀", "betaG0": "βG₀", "betaF0": "βF₀", "Kn0": "KN₀", "Kg0": "KG₀", "Kf0": "KF₀",
             "Kig0": "KiG₀", "Kie0": "KiE₀", "Kd0": "kd₀", "Yxn": "YX/N", "Yxg": "YX/G", "Yxf": "YX/F",
             "Yeg": "YE/G", "Yef": "YE/F", "m0": "m₀"}

# Figuras del notebook ejecutado: celda (por su primera línea de código) -> nombres, en orden de salida.
FIGURAS = {"CORR = inc.correlacion(D, NOMBRES)": ["correlacion_d_theta"],
           "VARIABLES = {'X': ('Biomasa viable'": ["banda_X", "banda_N", "banda_GF", "banda_G", "banda_F",
                                                    "banda_E", "banda_CO2"],
           "filas = []\nfor lab in LABS:\n    for var in VARIABLES:": ["lineal_frente_mc"],
           "def indices(R, nombres):": ["indices_primer_orden"]}


def extraer_figuras():
    ejecutado = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    fuente = json.loads(FUENTE.read_text(encoding="utf-8"))
    codigo = lambda nb: ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"]
    assert codigo(ejecutado) == codigo(fuente), "El notebook ejecutado no coincide con el source"
    rutas = {}
    for prefijo, nombres in FIGURAS.items():
        celdas = [c for c in ejecutado["cells"] if c["cell_type"] == "code" and "".join(c["source"]).startswith(prefijo)]
        assert len(celdas) == 1, prefijo
        imagenes = [o["data"]["image/png"] for o in celdas[0]["outputs"] if "image/png" in o.get("data", {})]
        assert len(imagenes) == len(nombres), (prefijo, len(imagenes))
        for nombre, datos in zip(nombres, imagenes):
            ruta = CARPETA / f"{nombre}.png"
            ruta.write_bytes(base64.b64decode(datos))
            rutas[nombre] = ruta
    return rutas


def aspecto(ruta):
    with Image.open(ruta) as im:
        return im.size[0] / im.size[1]


def coma(v, dec=2):
    return f"{v:.{dec}f}".replace(".", ",").replace("-", "−")


def ecuacion(nombre, lineas, ancho, alto, sz=12):
    """Bloque de ecuaciones (mathtext) alineado a la izquierda; tamaño en pulgadas de diapositiva."""
    fig = plt.figure(figsize=(ancho * ESCALA_FIG, alto * ESCALA_FIG))
    for k, linea in enumerate(lineas):
        fig.text(0.0, 1 - (k + .5) / len(lineas), linea, fontsize=sz * ESCALA_FIG, color="#333333",
                 va="center", ha="left")
    ruta = CARPETA / f"{nombre}.png"
    fig.savefig(ruta, dpi=DPI)
    plt.close(fig)
    return ruta


def texto_libre(d, x, y, w, h, lineas, sz=1050):
    """Párrafos; una línea que empieza con '**' va en negrita."""
    d.texto(x, y, w, h, [parrafo([run(t[2:], sz, OSCURO, True)]) if t.startswith("**")
                         else parrafo([run(t, sz, OSCURO)] if t else []) for t in lineas])


def celda_param(k):
    return [run(SIMBOLO_P[k], 950, OSCURO, k in LIBRES)]


BANDAS = [("X", "Biomasa viable X", ""),
          ("N", "YAN N", "LAB016–018 no tienen YAN medido después del inicio."),
          ("GF", "Azúcar total G+F", "En LAB016–018, G+F es la conversión de densidad 2,5·(ρ − 1000)."),
          ("E", "Etanol E", "Solo LAB019–021 tienen etanol medido."),
          ("G", "Glucosa G", "LAB016–018 no tienen glucosa medida."),
          ("F", "Fructosa F", "LAB016–018 no tienen fructosa medida."),
          ("CO2", "Flujo de CO₂", "La banda es del flujo instantáneo predicho; la línea negra son las medias "
                                  "medidas de 30 min que asimila el EKF.")]


def diapositivas(logos, figs):
    lista = []
    n_mc = MC["muestras"]

    # 1. Qué se calcula
    d = Diapositiva(logos)
    d.titulo("Incertidumbre de los parámetros · D_θ y Monte Carlo")
    d.subtitulo("Cuánto cambian las predicciones en lazo abierto si los 15 parámetros químicos varían "
                "según lo que permiten los datos de calibración")
    d.tabla(0.45, 0.98, [1.75, 4.15, 2.85], [
        ["Paso", "Cálculo", "Resultado"],
        ["1 · Sensibilidad", "J = ∂r/∂ln θ con los residuos químicos de LAB004–009", f"J de {N_RESIDUOS} × 15"],
        ["2 · Escala", "s_e²: dispersión real de los residuos de cada estado", "W = diag(s_e²)"],
        ["3 · Covarianza", "D_θ = (Jᵀ·W⁻¹·J + Σ_prior⁻¹)⁻¹", "D_θ de 15 × 15, completa, en ln θ"],
        ["4 · Muestreo", f"{n_mc} vectores θ sorteados a la vez desde N(ln θ calibrado, D_θ)", "Parámetros con sus correlaciones"],
        ["5 · Propagación", "Cada θ se simula en LAB016–027 con la capa de CO₂", "Bandas del 95 % por variable"],
    ], sz=1000, alto_fila=0.34)
    texto_libre(d, 0.45, 3.2, 8.75, 1.6, [
        "D_θ es la covarianza de los parámetros que usa el EKF en Q = k_Q·G·D_θ·Gᵀ. Aquí solo se muestra su "
        "efecto en la simulación en lazo abierto; no se recalibra la química.",
        "",
        "Entran los 15 parámetros químicos, no solo los 8 ajustados: un parámetro que los datos no informan "
        "conserva la varianza del prior. Quedan fuera las constantes térmicas (los lotes están dentro del rango "
        "térmico de la calibración) y kLa y g (capa de CO₂).",
    ])
    lista.append(d)

    # 2. Cómo se calcula D_θ
    d = Diapositiva(logos)
    d.titulo("Cómo se calcula D_θ")
    d.subtitulo(f"LAB004–009 · los mismos {N_RESIDUOS} residuos ponderados del ajuste químico · "
                "aproximación de Laplace con prior gaussiano en ln θ")
    ec = ecuacion("ec_d_theta", [
        r"$r_i = \dfrac{\hat y_i(\theta) - y_i}{\sigma_i}$",
        r"$J_{ij} = \dfrac{\partial r_i}{\partial \ln\theta_j} \approx "
        r"\dfrac{r_i(\ln\hat\theta + h\,e_j) - r_i(\ln\hat\theta - h\,e_j)}{2h}$",
        r"$s_e^2 = \dfrac{\sum_{i \in e} r_i^2}{n_e - p\,n_e/n}, \qquad W = \mathrm{diag}(s_{e(i)}^2)$",
        r"$D_\theta = \left(J^\top W^{-1} J + \Sigma_{prior}^{-1}\right)^{-1}, \qquad "
        r"\Sigma_{prior} = \sigma_{prior}^2\, I$",
    ], 5.0, 3.6, sz=12.5)
    d.imagen(ec, 0.45, 1.05, 5.0, 3.6)
    texto_libre(d, 5.8, 1.05, 3.45, 3.8, [
        "**Residuos y sensibilidad",
        f"σ_i: desviación de cada muestra según la ponderación de la calibración. J por diferencias centrales con "
        f"h = {coma(C['jacobiano']['paso_log'], 3)} en ln θ.",
        "",
        "**Escala W",
        f"s_e² corrige σ_i por estado (X, N, G, F, E) con p = {len(LIBRES)} parámetros ajustados y n = {N_RESIDUOS}. "
        "Si s_e² > 1, los residuos son mayores que lo supuesto y D_θ crece en la misma proporción.",
        "",
        "**Prior",
        f"Lognormal centrado en el valor calibrado: cada parámetro dentro de un factor {PRIOR['factor_95']:g} de su valor con "
        f"{100 * PRIOR['nivel']:g} % de probabilidad, σ_prior = ln {PRIOR['factor_95']:g}/{coma(Z)} = {coma(SP, 3)}.",
        "",
        "Bishop (2006), ec. 3.51.",
    ], sz=950)
    lista.append(d)

    # 3. Tabla de D_θ
    d = Diapositiva(logos)
    d.titulo("D_θ · incertidumbre de cada parámetro")
    d.subtitulo("Diagonal de D_θ guardada en configs/parametros_calibracion_secuencial.json · "
                "en negrita, los 8 ajustados en LAB004–009")
    filas = [["Parámetro", "Calibrado", "σ ln θ", "Intervalo 95 %", "Aporte datos"]]
    for k, v, s in zip(NOMBRES, THETA, SD):
        filas.append([celda_param(k), f"{v:.4g}".replace(".", ","), coma(s, 3),
                      f"{v * np.exp(-Z * s):.3g} – {v * np.exp(Z * s):.3g}".replace(".", ","),
                      f"{100 * (1 - s ** 2 / SP ** 2):.0f} %"])
    d.tabla(0.45, 0.98, [0.95, 0.95, 0.7, 1.55, 0.95], filas, sz=900, alto_fila=0.226)
    ec = ecuacion("ec_intervalo", [
        r"$\sigma_j = \sqrt{(D_\theta)_{jj}}$",
        r"$\mathrm{IC}_{95} = \hat\theta_j\, e^{\pm %s\,\sigma_j}$" % coma(Z).replace(",", "{,}"),
        r"$\mathrm{Aporte} = 1 - \sigma_j^2/\sigma_{prior}^2$",
    ], 3.4, 1.6, sz=12.5)
    d.imagen(ec, 5.85, 1.0, 3.4, 1.6)
    texto_libre(d, 5.85, 2.8, 3.4, 2.0, [
        "σ ln θ es aproximadamente la desviación relativa del parámetro cuando es pequeña.",
        "",
        "Aporte 0 %: el parámetro conserva la varianza del prior; los datos no lo informan. "
        "Aporte 100 %: lo determinan los datos.",
    ], sz=1000)
    lista.append(d)

    # 4. Correlaciones
    d = Diapositiva(logos)
    d.titulo("Correlaciones entre parámetros en D_θ")
    d.subtitulo("ρ_ij = D_ij / √(D_ii·D_jj) · en la figura se anotan |ρ| ≥ 0,3")
    alto = 3.95
    ancho = alto * aspecto(figs["correlacion_d_theta"])
    d.imagen(figs["correlacion_d_theta"], 0.45, 0.98, ancho, alto)
    x = 0.45 + ancho + 0.35
    pares = sorted(((abs(CORR[i, j]), i, j) for i in range(15) for j in range(i + 1, 15)), reverse=True)[:6]
    d.tabla(x, 0.98, [2.2, 0.9], [["Pares más correlacionados", "ρ"]]
            + [[f"{SIMBOLO_P[NOMBRES[i]]} · {SIMBOLO_P[NOMBRES[j]]}", coma(CORR[i, j])] for _, i, j in pares],
            sz=1000, alto_fila=0.3)
    texto_libre(d, x, 3.3, 9.25 - x, 1.6, [
        "Una correlación alta indica que los datos fijan una combinación de los dos parámetros mejor que cada "
        "uno por separado.",
        "",
        "Por eso se sortean los 15 a la vez: sortearlos por separado rompería esas combinaciones y exageraría "
        "la incertidumbre de las predicciones.",
    ], sz=1000)
    lista.append(d)

    # 5. Muestreo y simulación
    maximo = C["maximos_fisicos"]["Yeg"]
    d = Diapositiva(logos)
    d.titulo("Monte Carlo · muestreo y propagación")
    d.subtitulo("Propagación de distribuciones por Monte Carlo (JCGM 101:2008), en escala logarítmica")
    ec = ecuacion("ec_muestreo", [
        r"$\ln\theta^{(m)} = \ln\hat\theta + L\,z^{(m)},\qquad L L^\top = D_\theta,\qquad "
        r"z^{(m)} \sim \mathcal{N}(0, I)$",
        r"$m = 1,\ldots,%d,\qquad Y_{E/G},\ Y_{E/F} \leq %s$" % (n_mc, coma(maximo, 4).replace(",", "{,}")),
        r"$x^{(m)}(t) = \mathrm{simulación}\left(\theta^{(m)}\right),\qquad "
        r"\mathrm{banda} = [\,q_{2{,}5\%}(t),\ q_{97{,}5\%}(t)\,]$",
    ], 8.75, 1.65, sz=12.5)
    d.imagen(ec, 0.45, 1.05, 8.75, 1.65)
    texto_libre(d, 0.45, 2.95, 4.2, 1.9, [
        "**Muestreo",
        "Los 15 parámetros se sortean juntos con la factorización de Cholesky de D_θ, así que cada vector "
        "respeta las correlaciones.",
        f"Se rechazan las muestras con YE/G o YE/F sobre el rendimiento estequiométrico de etanol "
        f"(2·46,07/180,16 = {coma(maximo, 4)} g/g). YE/F calibrado está cerca de ese máximo, así que la "
        "truncación desplaza su distribución hacia abajo.",
    ], sz=1000)
    texto_libre(d, 5.0, 2.95, 4.25, 1.9, [
        "**Propagación",
        f"Cada θ⁽ᵐ⁾ se simula en LAB016–027 con la capa de CO₂ (kLa y g de la calibración): {n_mc} × 12 "
        "simulaciones.",
        f"Banda: cuantiles 2,5 y 97,5 % en una malla de {coma(MC['malla_h'], 1)} h. Línea: simulación con θ calibrado.",
        "La banda representa solo la incertidumbre de los parámetros, no el error de medición.",
    ], sz=1000)
    lista.append(d)

    # 6–12. Bandas por variable
    for clave, nombre, nota in BANDAS:
        ruta = figs[f"banda_{clave}"]
        d = Diapositiva(logos)
        d.titulo(f"Banda del 95 % por parámetros · {nombre}")
        d.subtitulo(f"LAB016–027 · {n_mc} simulaciones con los 15 parámetros sorteados desde D_θ")
        alto = 4.05
        ancho = alto * aspecto(ruta)
        d.imagen(ruta, (10 - ancho) / 2, 0.95, ancho, alto)      # centrada en la diapositiva de 10″
        lista.append(d)

    # 13. Lineal frente a Monte Carlo
    ruta = figs["lineal_frente_mc"]
    d = Diapositiva(logos)
    d.titulo("Aproximación lineal del EKF frente a Monte Carlo")
    d.subtitulo("Desviación estándar de la predicción por parámetros en LAB019 y LAB025")
    ancho = 8.2
    alto = ancho / aspecto(ruta)
    d.imagen(ruta, 0.45 + (8.75 - ancho) / 2, 0.92, ancho, alto)
    y = 0.92 + alto + 0.08
    ec = ecuacion("ec_lineal", [r"$\mathrm{Var}(x) \approx S\, D_\theta\, S^\top,\qquad "
                                r"S = \dfrac{\partial x}{\partial \ln\theta}$"], 3.3, 0.7, sz=12.5)
    d.imagen(ec, 0.45, y, 3.3, 0.7)
    texto_libre(d, 4.0, y, 5.25, 4.95 - y, [
        "El EKF propaga la incertidumbre de los parámetros linealizando. Si la curva lineal sigue a la del "
        "Monte Carlo, la linealización es adecuada para D_θ; si queda por debajo, el EKF subestimaría esa "
        "incertidumbre, y si queda por encima, la sobrestimaría.",
    ], sz=950)
    lista.append(d)

    # 14. Índices de primer orden
    ruta = figs["indices_primer_orden"]
    d = Diapositiva(logos)
    d.titulo("Qué parámetros explican la incertidumbre de cada predicción")
    d.subtitulo("Índice de primer orden (Saltelli et al., 2008): varianza sumada en cada lote y promediada en "
                "LAB016–027")
    ancho = 8.75
    alto = ancho / aspecto(ruta)
    d.imagen(ruta, 0.45, 0.95, ancho, alto)
    y = 0.95 + alto + 0.12
    ec = ecuacion("ec_indices", [
        r"$S_j = \dfrac{\mathrm{Var}(E[y\,|\,\theta_j])}{\mathrm{Var}(y)} \approx "
        r"\dfrac{\mathrm{Cov}(y, \ln\theta_j)^2}{\mathrm{Var}(\ln\theta_j)\,\mathrm{Var}(y)}$"], 4.3, 0.75, sz=12)
    d.imagen(ec, 0.45, y, 4.3, 0.75)
    texto_libre(d, 5.0, y, 4.25, 4.95 - y, [
        "Fracción de la varianza de la predicción que desaparecería si θ_j se conociera exactamente. Incluye la "
        "parte que comparte con los parámetros correlacionados, así que las filas no suman 100 %. La "
        "aproximación supone y casi lineal en ln θ (derivación propia del notebook).",
    ], sz=950)
    lista.append(d)
    return lista


# ---------------------------------------------------------------------------
# Inserción en la copia de la v2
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
    resumen = orden[-2]
    s = txt(resumen)
    assert "Resumen de errores" in s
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

    nuevas = diapositivas(logos, figs)
    inicio = len(orden)                      # la primera nueva ocupa el lugar del anexo
    tipos = txt("[Content_Types].xml")
    rid_max = max(int(x) for x in re.findall(r'Id="rId(\d+)"', pres_rels))
    sld_max = max(int(i) for i, _ in ids)
    nuevos_ids = []
    for k, d in enumerate(nuevas):
        parte = f"ppt/slides/slide{300 + k}.xml"
        assert parte not in partes
        partes[parte] = d.xml(inicio + k).encode()
        rels = [f'<Relationship Id="rId1" Type="{TIPO_LAYOUT}" Target="../slideLayouts/slideLayout1.xml"/>']
        rels += [f'<Relationship Id="{rid}" Type="{TIPO_IMAGEN}" Target="{t}"/>' for rid, t in media_logo.items()]
        for rid, ruta in d.imagenes:
            nombre = f"media/mc_{Path(ruta).name}"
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

    nombres = ["[Content_Types].xml"] + [n for n in orden_zip if n != "[Content_Types].xml"] + \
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
