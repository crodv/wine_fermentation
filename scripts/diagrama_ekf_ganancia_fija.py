"""Diagrama de flujo del EKF de `src/fermentacion/ekf.py`.

Describe el EKF con ganancia del CO₂ fija (g constante, sin ln g en el estado):
el de `main` hasta la etiqueta `main-antes-ganancia`. Se conserva como registro
junto a `scripts/diagrama_ekf.py`, que describe la variante con ln g en el estado.

Mismo estilo y notación que el diagrama genérico del repositorio anterior
(`notebooks/EKF/diagrams/ekf_general_block_diagram`, figura con decisión de
medición). Cambia solo lo que el código hace distinto: Q_k desde D_θ, forma de
Joseph y recorte a cero de los estados físicos. C_v, el CO₂ liberado en la
ventana abierta (`emision` en el código), va como una componente más de x (es el mismo cálculo que hace
`_Ventana`), así que la corrección conserva H = ∂h/∂x y h(x̂⁻).

Uso: python scripts/diagrama_ekf_ganancia_fija.py
     →  docs/figuras/diagrama_ekf_ganancia_fija.{pdf,svg,png}
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

RAIZ = Path(__file__).resolve().parents[1]
SALIDA = RAIZ / "docs/figuras"
NOMBRE = "diagrama_ekf_ganancia_fija"

PIE = [
    r"EKF discreto de primer orden con ruido de proceso en $\ln\boldsymbol{\theta}$, independiente entre pasos.",
    r"$\mathbf{x}=(X,N,G,F,E,C_d,C_v)$; $C_v$: CO$_2$ liberado en la ventana de medición abierta ($\Delta=30$ min); "
    r"$\mathbf{h}(\mathbf{x})=g\,C_v/\Delta$; $\mathbf{u}_k$: temperatura y pulsos de YAN.",
]

plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                     "svg.fonttype": "none", "font.size": 11})
fig, ax = plt.subplots(figsize=(8.4, 8.1))
fig.subplots_adjust(left=0.02, right=0.985, bottom=0.018, top=0.985)
ax.set(xlim=(0, 200), ylim=(-14, 176))
ax.axis("off")
etiquetas = []
LW = 0.9


def caja(x0, y0, x1, y1):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="white", edgecolor="black",
                           linewidth=LW, zorder=2))


def texto(x, y, s, size=11, ha="left", weight="normal", limites=None):
    artista = ax.text(x, y, s, fontsize=size, color="black", ha=ha, va="center",
                      fontweight=weight, zorder=5)
    if limites is not None:
        etiquetas.append((artista, limites))
    return artista


def flecha(a, b):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=11, linewidth=LW,
                                 color="black", shrinkA=0, shrinkB=0, zorder=3))


def ruta(puntos):
    ax.plot(*zip(*puntos), color="black", linewidth=LW, zorder=1)
    flecha(puntos[-2], puntos[-1])


def encabezado(x0, x1, y_titulo, y_linea, titulo, limites):
    texto((x0 + x1) / 2, y_titulo, titulo, size=13, ha="center", weight="bold", limites=limites)
    ax.plot([x0, x1], [y_linea, y_linea], color="black", linewidth=0.65, zorder=3)


X = r"\hat{\mathbf{x}}"
P = r"\mathbf{P}"
K = r"\mathbf{K}_{k+1}"
H = r"\mathbf{H}_{k+1}"
TH = r"\boldsymbol{\theta}"

# Inicialización
B = (8, 160, 92, 173)
caja(*B)
texto(50, 166.5, rf"Inicialización: ${X}_0^+,\ {P}_0^+$", size=12, ha="center", limites=B)
flecha((50, 160), (50, 155))

# Predicción
B = (8, 87, 92, 155)
caja(*B)
encabezado(8, 92, 150.3, 146, "Predicción", B)
texto(12, 141.5, rf"Entradas: $\mathbf{{u}}_k,\ {TH},\ k_Q\mathbf{{D}}_{{{TH}}}$", size=10.5, limites=B)
for y, eq in [
    (134, rf"(1) ${X}_{{k+1}}^{{-}}=\mathbf{{f}}({X}_k^+,\mathbf{{u}}_k,{TH})$"),
    (124, rf"(2) $\mathbf{{F}}_k=\left.\frac{{\partial\mathbf{{f}}}}{{\partial\mathbf{{x}}}}\right|_{{{X}_k^+,\mathbf{{u}}_k}}$"),
    (113, rf"(3) $\mathbf{{G}}_k=\left.\frac{{\partial\mathbf{{f}}}}{{\partial\ln{TH}}}\right|_{{{X}_k^+,\mathbf{{u}}_k}}$"),
    (102.5, rf"(4) $\mathbf{{Q}}_k=\mathbf{{G}}_k\,(k_Q\mathbf{{D}}_{{{TH}}})\,\mathbf{{G}}_k^\top$"),
    (93, rf"(5) ${P}_{{k+1}}^{{-}}=\mathbf{{F}}_k{P}_k^+\mathbf{{F}}_k^\top+\mathbf{{Q}}_k$"),
]:
    texto(12, y, eq, size=12, limites=B)
flecha((50, 87), (50, 79))

# Decisión
ax.add_patch(Polygon([(26, 69), (50, 79), (74, 69), (50, 59)], closed=True, facecolor="white",
                     edgecolor="black", linewidth=LW, zorder=2))
texto(50, 72, "¿Hay medición", ha="center")
texto(50, 66, r"$\mathbf{z}_{k+1}$ en $t_{k+1}$?", ha="center")

# Corrección
flecha((74, 69), (110, 69))
texto(91, 72.5, "Sí", ha="center")
texto(152, 125, r"$\mathbf{z}_{k+1},\ \mathbf{R}_{k+1}$", size=12, ha="center")
flecha((152, 120), (152, 115))
B = (110, 32, 194, 115)
caja(*B)
encabezado(110, 194, 110.5, 106.5, "Corrección", B)
for y, eq in [
    (100, rf"(1) ${H}=\left.\frac{{\partial\mathbf{{h}}}}{{\partial\mathbf{{x}}}}\right|_{{{X}_{{k+1}}^{{-}}}}$"),
    (90.5, rf"(2) $\mathbf{{y}}_{{k+1}}=\mathbf{{z}}_{{k+1}}-\mathbf{{h}}({X}_{{k+1}}^-)$"),
    (81.5, rf"(3) $\mathbf{{S}}_{{k+1}}={H}{P}_{{k+1}}^{{-}}{H}^{{\top}}+\mathbf{{R}}_{{k+1}}$"),
    (72.5, rf"(4) ${K}={P}_{{k+1}}^{{-}}{H}^{{\top}}\mathbf{{S}}_{{k+1}}^{{-1}}$"),
    (63.5, rf"(5) ${X}_{{k+1}}^{{+}}={X}_{{k+1}}^{{-}}+{K}\mathbf{{y}}_{{k+1}}$"),
    (54.5, rf"(6) ${P}_{{k+1}}^{{+}}=(\mathbf{{I}}-{K}{H})\,{P}_{{k+1}}^{{-}}(\mathbf{{I}}-{K}{H})^\top$"),
    (46.5, rf"$+\,{K}\mathbf{{R}}_{{k+1}}{K}^\top$"),
    (38, rf"(7) ${X}_{{k+1,i}}^{{+}}\leftarrow\max({X}_{{k+1,i}}^{{+}},\,0),\quad i=1,\ldots,6$"),
]:
    texto(132 if eq.startswith("$+") else 114, y, eq, size=11.4, limites=B)

# Sin corrección
flecha((50, 59), (50, 54))
texto(54, 56.5, "No")
B = (8, 32, 92, 54)
caja(*B)
texto(50, 49.5, "Sin corrección", size=11.5, ha="center", weight="bold", limites=B)
texto(50, 43.5, rf"${X}_{{k+1}}^{{+}}={X}_{{k+1}}^{{-}}$", size=12, ha="center", limites=B)
texto(50, 37.2, rf"${P}_{{k+1}}^{{+}}={P}_{{k+1}}^{{-}}$", size=12, ha="center", limites=B)

# Salida y ciclo
ruta([(50, 32), (50, 16), (64, 16)])
ruta([(152, 32), (152, 16), (141, 16)])
B = (64, 9, 141, 24)
caja(*B)
texto(102.5, 20, r"Salida en $t_{k+1}$", size=10.5, ha="center", limites=B)
texto(102.5, 13.8, rf"${X}_{{k+1}}^{{+}},\ {P}_{{k+1}}^{{+}}$", size=13, ha="center", limites=B)
ruta([(102.5, 9), (102.5, 4), (3, 4), (3, 149), (8, 149)])
texto(40, 7, r"$k\leftarrow k+1$", size=10.5, ha="center")
for i, linea in enumerate(PIE):
    texto(100, -3.8 - 5.2 * i, linea, size=10.5, ha="center")

# Las ecuaciones deben caber en sus recuadros.
fig.canvas.draw()
render = fig.canvas.get_renderer()
fuera = []
for artista, (x0, y0, x1, y1) in etiquetas:
    a, b = ax.transData.transform((x0, y0)), ax.transData.transform((x1, y1))
    e = artista.get_window_extent(render)
    if e.x0 < a[0] - 1 or e.x1 > b[0] + 1 or e.y0 < a[1] - 1 or e.y1 > b[1] + 1:
        fuera.append(artista.get_text())
if fuera:
    raise RuntimeError("Texto fuera de los recuadros: " + repr(fuera))

SALIDA.mkdir(parents=True, exist_ok=True)
for ext in ("pdf", "svg", "png"):
    fig.savefig(SALIDA / f"{NOMBRE}.{ext}", dpi=200, facecolor="white", bbox_inches="tight")
print("guardado en", SALIDA / NOMBRE)
