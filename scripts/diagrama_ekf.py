"""Diagrama de flujo del EKF de `src/fermentacion/ekf.py`.

Mismo formato que el diagrama genérico anterior (cajas, rombo, Times), con
los pasos que hace el código: Q_k desde D_θ, observación lineal de la emisión
de la ventana, forma de Joseph, recorte a cero, cierre de ventana y pulsos de
YAN después de registrar la salida.

Uso: python scripts/diagrama_ekf.py  →  docs/figuras/diagrama_ekf.{pdf,svg,png}
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix",
                     "font.size": 12.5, "svg.fonttype": "none"})
RAIZ = Path(__file__).resolve().parents[1]
SALIDA = RAIZ / "docs/figuras"

fig = plt.figure(figsize=(11.6, 12.6))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 116)
ax.set_ylim(0, 126)
ax.axis("off")
LW = 1.1


def caja(x, y, w, h):
    ax.add_patch(Rectangle((x, y), w, h, fill=False, lw=LW, ec="k"))


def flecha(*puntos):
    for (x0, y0), (x1, y1) in zip(puntos[:-2], puntos[1:-1]):
        ax.plot([x0, x1], [y0, y1], color="k", lw=LW, solid_capstyle="butt")
    ax.add_patch(FancyArrowPatch(puntos[-2], puntos[-1], arrowstyle="-|>", mutation_scale=13,
                                 lw=LW, color="k", shrinkA=0, shrinkB=0))


def texto(x, y, s, **k):
    ax.text(x, y, s, va="center", **k)


def lineas(x, y, filas, paso=3.55, **k):
    for i, s in enumerate(filas):
        texto(x, y - i * paso, s, **k)


X = r"\hat{\mathbf{x}}"
P = r"\mathbf{P}"

# --- Inicialización -----------------------------------------------------------
caja(4, 112.5, 52, 12)
texto(30, 121.2, r"Inicialización en $t_0$", ha="center", fontsize=13.5)
texto(30, 117.6, rf"${X}_0^+=(X_0,\,N_0,\,G_0,\,F_0,\,E_0,\,0)$,   $\hat e_0=0$", ha="center")
texto(30, 114.4, rf"${P}_0^+$ de configs/ekf.json (varianza 0 en $C_d$)", ha="center", fontsize=11.5)
flecha((30, 112.5), (30, 108.5))

# --- Predicción ---------------------------------------------------------------
caja(4, 66, 52, 42.5)
texto(30, 105, r"$\mathbf{Predicción}$", ha="center", fontsize=15)
texto(6.5, 100.6, r"Entradas: $T(t)$, $\theta$, $k_Q\,\mathbf{D}_\theta$", fontsize=12)
lineas(6.5, 96.3, [
    rf"(1) $({X}_{{k+1}}^-,\ \Delta e_k)=\mathbf{{f}}({X}_k^+,\,T,\,\theta)$",
    r"      integración de $[t_k,\,t_{k+1}]$, recorte a $\geq 0$",
    rf"(2) $\mathbf{{F}}_k=\left.\frac{{\partial\mathbf{{f}}}}{{\partial\mathbf{{x}}}}\right|_{{{X}_k^+}}$,   "
    rf"$\mathbf{{G}}_k=\left.\frac{{\partial\mathbf{{f}}}}{{\partial\ln\theta}}\right|_{{{X}_k^+}}$",
    r"      (diferencias finitas)",
    r"(3) $\mathbf{Q}_k=\mathbf{G}_k\,(k_Q\mathbf{D}_\theta)\,\mathbf{G}_k^{\top}$",
    rf"(4) ${P}_{{k+1}}^-=\mathbf{{F}}_k{P}_k^+\mathbf{{F}}_k^{{\top}}+\mathbf{{Q}}_k$",
    r"(5) $\hat e_{k+1}^-=\hat e_k+\Delta e_k$",
], paso=4.0)
texto(6.5, 68.2, rf"${P}$ incluye $\hat e$: covarianza de $({X},\,\hat e)$", fontsize=11)
flecha((30, 66), (30, 61.5))

# --- Rombo --------------------------------------------------------------------
ax.add_patch(Polygon([(30, 61.5), (44.5, 53), (30, 44.5), (15.5, 53)], closed=True, fill=False,
                     lw=LW, ec="k"))
texto(30, 55.4, r"¿$t_{k+1}$ es fin de", ha="center")
texto(30, 51.4, r"ventana de CO$_2$?", ha="center")
texto(51, 55.2, "Sí", ha="center")
flecha((44.5, 53), (60, 53))
flecha((30, 44.5), (30, 39.5))
texto(32.5, 42.2, "No", ha="left")

# --- Sin corrección -----------------------------------------------------------
caja(4, 27.5, 52, 12)
texto(30, 36.6, r"$\mathbf{Sin\ corrección}$", ha="center", fontsize=13.5)
texto(30, 32.9, rf"${X}_{{k+1}}^+={X}_{{k+1}}^-$,   $\hat e_{{k+1}}=\hat e_{{k+1}}^-$", ha="center")
texto(30, 29.4, rf"${P}_{{k+1}}^+={P}_{{k+1}}^-$", ha="center")

# --- Corrección ---------------------------------------------------------------
texto(86, 120, r"$z_{k+1}$: flujo medio medido en", ha="center")
texto(86, 116.5, r"$(t_{k+1}-\Delta,\ t_{k+1}]$, $\Delta=30$ min;   $R$", ha="center")
flecha((86, 114), (86, 108.5))
caja(60, 27.5, 52, 81)
texto(86, 105, r"$\mathbf{Corrección}$", ha="center", fontsize=15)
lineas(62.5, 100.3, [
    r"(1) $\mathbf{H}=[\,0\ \cdots\ 0,\ g/\Delta\,]$   (lineal, sobre $\hat e$)",
    r"(2) $y_{k+1}=z_{k+1}-g\,\hat e_{k+1}^-/\Delta$",
    rf"(3) $S_{{k+1}}=\mathbf{{H}}{P}_{{k+1}}^-\mathbf{{H}}^{{\top}}+R$",
    r"      ($y$, $S$ y NIS se guardan aunque no se corrija)",
], paso=4.3)
ax.plot([62, 110], [83.3, 83.3], color="k", lw=.6, ls=(0, (4, 3)))
lineas(62.5, 80.2, [
    r"Solo si la ventana es asimilable (completa,",
    r"válida y con la anterior también válida):",
], paso=3.5, fontsize=11.5, style="italic")
lineas(62.5, 72.4, [
    rf"(4) $\mathbf{{K}}_{{k+1}}={P}_{{k+1}}^-\mathbf{{H}}^{{\top}}S_{{k+1}}^{{-1}}$",
    rf"(5) $({X},\hat e)_{{k+1}}^+=({X},\hat e)_{{k+1}}^-+\mathbf{{K}}_{{k+1}}y_{{k+1}}$",
    rf"(6) ${P}_{{k+1}}^+=\mathbf{{A}}{P}_{{k+1}}^-\mathbf{{A}}^{{\top}}+\mathbf{{K}}_{{k+1}}R\,\mathbf{{K}}_{{k+1}}^{{\top}}$,",
    r"      $\mathbf{A}=\mathbf{I}-\mathbf{K}_{k+1}\mathbf{H}$   (forma de Joseph)",
    rf"(7) ${X}_{{k+1}}^+\leftarrow\max({X}_{{k+1}}^+,\,0)$",
], paso=4.6)
ax.plot([62, 110], [47.8, 47.8], color="k", lw=.6, ls=(0, (4, 3)))
lineas(62.5, 44.6, [
    "Cierre de ventana (siempre):",
], fontsize=11.5, style="italic")
lineas(62.5, 39.6, [
    r"(8) $\hat e_{k+1}\leftarrow 0$;  fila y columna de $\hat e$ en $\mathbf{P}\leftarrow 0$",
    "      (se abre la ventana siguiente)",
], paso=4.2)

# --- Salida y pulso -----------------------------------------------------------
flecha((30, 27.5), (30, 19.5), (38, 19.5))
flecha((86, 27.5), (86, 19.5), (78, 19.5))
caja(38, 11, 40, 14)
texto(58, 22, rf"Salida en $t_{{k+1}}$:  ${X}_{{k+1}}^+$,  ${P}_{{k+1}}^+$", ha="center")
ax.plot([38, 78], [18.3, 18.3], color="k", lw=.6, ls=(0, (4, 3)))
texto(58, 15.3, r"Si hay pulso de YAN en $t_{k+1}$:", ha="center", fontsize=11.5, style="italic")
texto(58, 12.6, r"$\hat N_{k+1}^+\leftarrow\hat N_{k+1}^++$ dosis   ($\mathbf{P}$ sin cambio)", ha="center",
      fontsize=12)
ax.plot([58, 58, 1.5, 1.5], [11, 6.5, 6.5, 87], color="k", lw=LW)
flecha((1.5, 87), (4, 87))
texto(20, 8.6, r"$k\leftarrow k+1$", ha="center")

texto(58, 2.2, r"EKF discreto de primer orden; ruido de proceso en $\ln\theta$, independiente por paso "
               r"($\mathbf{Q}_k=\mathbf{G}_k\,k_Q\mathbf{D}_\theta\,\mathbf{G}_k^{\top}$). "
               r"$\mathbf{x}=(X,N,G,F,E,C_d)$; $\hat e$: CO$_2$ emitido en la ventana abierta.",
      ha="center", fontsize=10.8)

SALIDA.mkdir(parents=True, exist_ok=True)
for ext in ("pdf", "svg", "png"):
    fig.savefig(SALIDA / f"diagrama_ekf.{ext}", dpi=200)
print("guardado en", SALIDA)
