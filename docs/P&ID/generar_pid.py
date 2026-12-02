"""Genera el P&ID de F1-F3 como SVG.

Desde la raíz del repositorio:
    python "docs/P&ID/generar_pid.py" "docs/P&ID/PID-001_F1-F3.svg"                    # versión de trabajo
    python "docs/P&ID/generar_pid.py" "docs/P&ID/PID-001_F1-F3_memoria.svg" --formal   # versión para la memoria
    python "docs/P&ID/generar_pid.py" "docs/P&ID/PID-001_F1-F3_paralela.svg" --paralela
    python "docs/P&ID/generar_pid.py" "docs/P&ID/PID-001_F1-F3_paralela_memoria.svg" --paralela --formal
    python "docs/P&ID/generar_pid.py" "docs/P&ID/PID-001_F1_memoria.svg" --formal --un-fermentador

La versión formal es monocroma y no incluye simbología, notas, arquitectura de
control, cajetín ni rótulos de hardware (GPIO, drivers).
"""
import html
import math
import sys
from pathlib import Path

OUT = Path(sys.argv[1])
W, H = 2030, 1400
HOT, COLD, MIX, INK, SOFT = "#c62828", "#1565c0", "#5f5f5f", "#1a1a1a", "#6f6f6f"
HOT_FILL, COLD_FILL = "#fbe9e9", "#e6eefa"
Y_HR, Y_HS, Y_CR, Y_CS = 100, 140, 190, 230
ELBOW_X, PURGE_X = 60, 92
SINGLE = "--un-fermentador" in sys.argv[2:]  # solo F1, con derivaciones a F2 y F3 indicadas
COLS = [130] if SINGLE else [130, 610, 1090]
DX = -960 if SINGLE else 0  # desplazamiento horizontal de la zona de baños
RELAY = {1: (7, 8), 2: (24, 23), 3: (18, 15)}  # (frío, caliente)
PARALELA = "--paralela" in sys.argv[2:]  # numeración paralela: una secuencia por primera letra en cada área
# número de lazo dentro de cada fermentador (serie: T=01, F=02, K=03; paralela: todos 01)
LOOP_T, LOOP_F, LOOP_K = (1, 1, 1) if PARALELA else (1, 2, 3)
HV_OFF = 0 if PARALELA else 10          # válvulas manuales: n01–n04 (paralela) o n11–n14 (serie)
PURGE_HOT, PURGE_COLD = ("HV-402", "HV-401") if PARALELA else ("HV-404", "HV-403")
FORMAL = "--formal" in sys.argv[2:]  # versión para la memoria: monocroma, sin cuadros auxiliares
if FORMAL:
    HOT = COLD = MIX = SOFT = INK
    HOT_FILL = COLD_FILL = "#fff"
HDR_W = 2.8 if FORMAL else 3.5
BOUNDARY = "16 4 2 4"  # línea de trazo y punto: límite de caja o paquete (no es señal)
P = []


def add(s):
    P.append(s)


def esc(s):
    return html.escape(str(s), quote=False)


def g(v):
    return f"{v:.1f}".rstrip("0").rstrip(".")


def text(x, y, s, size=10, anchor="start", weight="normal", fill=INK, italic=False):
    it = ' font-style="italic"' if italic else ""
    add(f'<text x="{g(x)}" y="{g(y)}" font-size="{size}" text-anchor="{anchor}" '
        f'font-weight="{weight}" fill="{fill}"{it}>{esc(s)}</text>')


def pl(pts, stroke=INK, w=1.2, dash=None, halo=0):
    d = "M" + " L".join(f"{g(x)} {g(y)}" for x, y in pts)
    if halo:
        add(f'<path d="{d}" fill="none" stroke="#fff" stroke-width="{g(w + halo)}" stroke-linejoin="round"/>')
    da = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{g(w)}" stroke-linejoin="round"{da}/>')


def rect(x, y, w, h, stroke=INK, sw=1.2, fill="none", rx=0, dash=None):
    da = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<rect x="{g(x)}" y="{g(y)}" width="{g(w)}" height="{g(h)}" rx="{g(rx)}" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="{g(sw)}"{da}/>')


def circle(x, y, r, fill="#fff", stroke=INK, sw=1.2):
    add(f'<circle cx="{g(x)}" cy="{g(y)}" r="{g(r)}" fill="{fill}" stroke="{stroke}" stroke-width="{g(sw)}"/>')


def poly(pts, fill="#fff", stroke=INK, sw=1.2):
    s = " ".join(f"{g(x)},{g(y)}" for x, y in pts)
    add(f'<polygon points="{s}" fill="{fill}" stroke="{stroke}" stroke-width="{g(sw)}" stroke-linejoin="miter"/>')


def sig(pts):
    pl(pts, w=1.1, dash="7 4")


def conn(pts):
    pl(pts, w=1.0)


def datalink(pts, step=13):
    pl(pts, w=1.0)
    carry = step / 2
    for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
        length = math.hypot(x2 - x1, y2 - y1)
        t = carry
        while t <= length - 3:
            circle(x1 + (x2 - x1) * t / length, y1 + (y2 - y1) * t / length, 2.3, sw=1.0)
            t += step
        carry = max(t - length, 3)


def dot(x, y, color=INK):
    circle(x, y, 3.2, fill=color, stroke=color, sw=0.5)


def arrow(x, y, d, color=INK, s=6):
    k = 0.75 * s
    pts = {"right": [(x + s, y), (x - s, y - k), (x - s, y + k)],
           "left": [(x - s, y), (x + s, y - k), (x + s, y + k)],
           "up": [(x, y - s), (x - k, y + s), (x + k, y + s)],
           "down": [(x, y + s), (x - k, y - s), (x + k, y - s)]}[d]
    poly(pts, fill=color, stroke=color, sw=0.5)


def valve(x, y, orient="v", closed=False, ball=True, s=6.5, l=10):
    if orient == "v":
        d = f"M{g(x - s)} {g(y - l)} L{g(x + s)} {g(y - l)} L{g(x - s)} {g(y + l)} L{g(x + s)} {g(y + l)} Z"
    else:
        d = f"M{g(x - l)} {g(y - s)} L{g(x - l)} {g(y + s)} L{g(x + l)} {g(y - s)} L{g(x + l)} {g(y + s)} Z"
    add(f'<path d="{d}" fill="{INK if closed else "#fff"}" stroke="{INK}" stroke-width="1.2"/>')
    if ball:
        circle(x, y, 3, fill="#fff" if closed else INK, sw=1.0)


def solenoid_v(x, y, side):
    """Válvula solenoide en línea vertical; el actuador sale hacia side (-1 izq., +1 der.)."""
    valve(x, y, "v", ball=False)
    bx = x + side * 27
    pl([(x, y), (x + side * 20, y)], w=1.1)
    rect(bx - 7, y - 7, 14, 14, fill="#fff", sw=1.1)
    text(bx, y + 3.6, "S", 9.5, "middle", "bold")
    return bx


def bubble(x, y, letters="", num="", kind="field", r=19):
    if kind == "computer":
        pts = [(x - 1.15 * r, y), (x - 0.58 * r, y - r), (x + 0.58 * r, y - r),
               (x + 1.15 * r, y), (x + 0.58 * r, y + r), (x - 0.58 * r, y + r)]
        poly(pts, sw=1.3)
        pl([(x - 1.15 * r, y), (x + 1.15 * r, y)], w=1.0)
    elif kind == "plc":
        rect(x - r * 0.8, y - r * 0.8, r * 1.6, r * 1.6, fill="#fff", sw=1.3)
        poly([(x, y - r * 0.8), (x + r * 0.8, y), (x, y + r * 0.8), (x - r * 0.8, y)], sw=1.0)
    else:
        circle(x, y, r, sw=1.3)
        if kind == "panel":
            pl([(x - r, y), (x + r, y)], w=1.0, dash="3 2.5")
    if letters:
        if kind == "plc":
            text(x, y + 0.5, letters, 8.5, "middle", "bold")
            text(x, y + 9.5, num, 7.5, "middle")
        else:
            text(x, y - 4.5, letters, 10.5, "middle", "bold")
            text(x, y + 12, num, 9.5, "middle")


def pump_c(x, y, r=13, color=INK):
    circle(x, y, r, sw=1.4)
    poly([(x, y - r + 2.5), (x - r * 0.62, y + r * 0.55), (x + r * 0.62, y + r * 0.55)], fill=color, stroke=color, sw=0.8)


def pump_peri(x, y, r=15):
    circle(x, y, r, sw=1.4)
    circle(x, y, r * 0.4, sw=1.0)
    for a in (math.radians(45), math.radians(225)):
        circle(x + r * 0.7 * math.cos(a), y - r * 0.7 * math.sin(a), r * 0.16, fill=INK, sw=0.6)


def motor(x, y, r=11):
    circle(x, y, r, sw=1.2)
    text(x, y + 3.8, "M", 10, "middle", "bold")


def tank_open(x0, y0, x1, y1, water_y, fill):
    rect(x0, water_y, x1 - x0, y1 - water_y, stroke="none", sw=0, fill=fill)
    pl([(x0, y0), (x0, y1), (x1, y1), (x1, y0)], w=1.6)
    pl([(x0 + 4, water_y), (x1 - 4, water_y)], stroke=SOFT, w=1.0, dash="5 3")


# ---------------------------------------------------------------- marco y título
add(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#fff"/>')
if not FORMAL:
    rect(8, 8, W - 16, H - 16, sw=1.6)
    text(30, 44, "P&ID — Fermentadores F1–F3: temperatura, CO₂ y nutrición", 20, weight="bold")
    text(30, 66, "PID-001 · Rev. A (borrador para revisión) · simbología ANSI/ISA-5.1 · numeración " + ("paralela" if PARALELA else "serie"), 11.5, fill=SOFT)

# ---------------------------------------------------------------- recuadros de fondo
for n, L in enumerate(COLS, 1):
    rect(L + 60, 300, 380, 205, stroke=SOFT, sw=0.9, dash=BOUNDARY)
add(f'<g transform="translate({DX},0)">')
rect(1585, 250, 205, 350, stroke=SOFT, sw=0.9, dash=BOUNDARY)   # paquete baño frío
rect(1800, 250, 210, 350, stroke=SOFT, sw=0.9, dash=BOUNDARY)   # paquete baño caliente
rect(1590, 625, 420, 330, stroke=SOFT, sw=0.9, dash=BOUNDARY)   # caja de trasvase
add("</g>")

# ---------------------------------------------------------------- mangueras desde las T (antes de los cabezales)
DROP = {"hs": 130, "cs": 210, "cr": 310, "hr": 390}
DROP_Y = {"hs": Y_HS, "cs": Y_CS, "cr": Y_CR, "hr": Y_HR}
DROP_C = {"hs": HOT, "hr": HOT, "cs": COLD, "cr": COLD}
for L in COLS:
    for k, dx in DROP.items():
        pl([(L + dx, DROP_Y[k]), (L + dx, 485)], stroke=DROP_C[k], w=2.2)

# ---------------------------------------------------------------- anillos de PVC (con corte blanco en los cruces)
pl([(1867 + DX, 332), (1867 + DX, Y_HS), (ELBOW_X, Y_HS), (ELBOW_X, Y_HR), (1940 + DX, Y_HR), (1940 + DX, 450)], stroke=HOT, w=HDR_W, halo=6)
pl([(1667 + DX, 332), (1667 + DX, Y_CS), (ELBOW_X, Y_CS), (ELBOW_X, Y_CR), (1740 + DX, Y_CR), (1740 + DX, 450)], stroke=COLD, w=HDR_W, halo=6)
for L in COLS:
    for k, dx in DROP.items():
        dot(L + dx, DROP_Y[k], DROP_C[k])
if SINGLE:  # derivaciones hacia F2 y F3
    for x, y, c, d in ((548, Y_HR, HOT, "up"), (563, Y_HS, HOT, "down"), (578, Y_CR, COLD, "up"), (593, Y_CS, COLD, "down")):
        pl([(x, y), (x, y + 17)], stroke=c, w=2.2)
        dot(x, y, c)
        arrow(x, y + 13 if d == "down" else y + 10, d, c, 4.5)
    text(540, 91, "derivaciones a F2 y F3", 9, fill=SOFT)
for x in ((640,) if SINGLE else (630, 1110, 1590)):
    arrow(x, Y_HS, "left", HOT)
    arrow(x, Y_CS, "left", COLD)
    arrow(x, Y_HR, "right", HOT)
    arrow(x, Y_CR, "right", COLD)
arrow(1667 + DX, 290, "up", COLD)
arrow(1867 + DX, 290, "up", HOT)
arrow(1740 + DX, 290, "down", COLD)
arrow(1940 + DX, 290, "down", HOT)

# purgas (normalmente cerradas)
valve(PURGE_X, Y_HS, "h", closed=True)
valve(PURGE_X, Y_CS, "h", closed=True)
text(PURGE_X, Y_HS + 22, PURGE_HOT, 9.5, "middle", "bold")
text(PURGE_X, Y_HS + 34, "purga · NC", 9, "middle", fill=SOFT)
text(PURGE_X, Y_CS + 22, PURGE_COLD, 9.5, "middle", "bold")
text(PURGE_X, Y_CS + 34, "purga · NC", 9, "middle", fill=SOFT)
text(108, Y_HR - 6, "AC-R retorno caliente", 10, fill=HOT, weight="bold")
text(108, Y_HS - 6, "AC-S suministro caliente", 10, fill=HOT, weight="bold")
text(108, Y_CR - 6, "AF-R retorno frío", 10, fill=COLD, weight="bold")
text(108, Y_CS - 6, "AF-S suministro frío", 10, fill=COLD, weight="bold")

# ---------------------------------------------------------------- fermentadores
for n, L in enumerate(COLS, 1):
    lp = n * 100
    cx = L + 260
    cold_pin, hot_pin = RELAY[n]

    # reactor con chaqueta
    rect(L + 205, 640, 110, 155, rx=26, fill="#fff", sw=1.4)
    rect(L + 215, 600, 90, 185, rx=22, fill="#fff", sw=1.6)
    pl([(L + 219, 628), (L + 301, 628)], stroke=SOFT, w=1.0, dash="4 3")
    text(cx, 712, "mosto", 9.5, "middle", fill=SOFT)
    text(cx, 818, f"R-{lp} · Fermentador F{n}", 11, "middle", "bold")
    text(cx, 832, "vidrio borosilicato · 2 L", 9.5, "middle", fill=SOFT)

    # colectores de la caja y líneas a la chaqueta
    pl([(L + 130, 485), (L + 210, 485)], stroke=MIX, w=2.2)
    pl([(L + 310, 485), (L + 390, 485)], stroke=MIX, w=2.2)
    pl([(L + 170, 485), (L + 170, 765), (L + 205, 765)], stroke=MIX, w=2.2)
    pl([(L + 315, 655), (L + 350, 655), (L + 350, 485)], stroke=MIX, w=2.2)
    dot(L + 170, 485, MIX)
    dot(L + 350, 485, MIX)
    arrow(L + 170, 700, "down", MIX)
    arrow(L + 350, 610, "up", MIX)
    for k in ("hs", "cs"):
        arrow(L + DROP[k], 468, "down", DROP_C[k], 5)
    for k in ("cr", "hr"):
        arrow(L + DROP[k], 468, "up", DROP_C[k], 5)
    text(cx, 499, f"Caja de solenoides F{n}", 9.5, "middle", fill=SOFT, italic=not FORMAL)

    # válvulas manuales en las mangueras
    for k, sfx in (("hs", 11), ("hr", 12), ("cs", 13), ("cr", 14)):
        valve(L + DROP[k], 275, "v")
        text(L + DROP[k] + 11, 279, f"HV-{lp + sfx - 10 + HV_OFF}", 9.5)

    # solenoides
    a_hs = solenoid_v(L + 130, 355, -1)
    a_hr = solenoid_v(L + 390, 355, +1)
    a_cs = solenoid_v(L + 210, 435, +1)
    a_cr = solenoid_v(L + 310, 435, -1)
    text(L + 141, 359, f"TV-{lp + LOOP_T}C1", 9.5)
    text(L + 379, 359, f"TV-{lp + LOOP_T}C2", 9.5, "end")
    text(L + 199, 439, f"TV-{lp + LOOP_T}F1", 9.5, "end")
    text(L + 321, 439, f"TV-{lp + LOOP_T}F2", 9.5)

    # nutrientes (con corte sobre la línea de entrada a la chaqueta)
    rect(L + 28, 770, 36, 56, rx=6, fill="#fff", sw=1.3)
    text(L + 46, 842, f"TK-{lp + 4}", 9.5, "middle", "bold")
    text(L + 46, 854, "nutrientes", 9, "middle", fill=SOFT)
    pl([(L + 64, 800), (L + 105, 800)], w=1.6)
    pl([(L + 120, 785), (L + 120, 575), (L + 235, 575), (L + 235, 600)], w=1.6, halo=5)
    arrow(L + 200, 575, "right")
    pump_peri(L + 120, 800)
    text(L + 100, 781, f"P-{lp + 3}", 9.5, "end", "bold")
    pl([(L + 120, 815), (L + 120, 835)], w=1.2)
    motor(L + 120, 846)

    # gas de salida y caudalímetro de CO2
    pl([(L + 280, 600), (L + 280, 516)], w=1.6)
    arrow(L + 280, 514, "up")
    text(L + 272, 524, "CO₂ → atm.", 9.5, "end", fill=SOFT)
    rect(L + 276, 537, 8, 16, fill="#fff", sw=1.1)

    # señales
    sig([(L + 436, 325), (L + 103, 325), (a_hs, 348)])
    sig([(a_hr, 325), (a_hr, 348)])
    dot(a_hr, 325)
    sig([(L + 436, 405), (a_cs, 405), (a_cs, 428)])
    sig([(a_cr, 405), (a_cr, 428)])
    dot(a_cr, 405)
    sig([(L + 455, 601), (L + 455, 424)])                                    # TIC -> TY frío
    sig([(L + 477, 620), (L + 485, 620), (L + 485, 325), (L + 474, 325)])   # TIC -> TY caliente
    if not FORMAL:
        text(L + 430, 316, f"GPIO {hot_pin}", 9, "end", fill=SOFT)
        text(L + 430, 398, f"GPIO {cold_pin}", 9, "end", fill=SOFT)
    conn([(L + 297, 545), (L + 284, 545)])
    sig([(L + 335, 545), (L + 378, 545)])                                    # FIT -> FI (4-20 mA)
    conn([(L + 436, 700), (L + 300, 700)])                                   # TT al mosto
    datalink([(L + 455, 681), (L + 455, 639)])                               # TT -> TIC (1-Wire)
    sig([(L + 120, 886), (L + 120, 857)])                                    # KY -> motor
    sig([(L + 139, 905), (L + 193, 905)])                                    # KC -> KY

    # instrumentos
    bubble(L + 455, 325, "TY", f"{lp + LOOP_T}C", "panel")
    bubble(L + 455, 405, "TY", f"{lp + LOOP_T}F", "panel")
    bubble(L + 455, 620, "TIC", f"{lp + LOOP_T}", "computer")
    bubble(L + 455, 700, "TT", f"{lp + LOOP_T}")
    bubble(L + 316, 545, "FIT", f"{lp + LOOP_F}")
    bubble(L + 400, 545, "FI", f"{lp + LOOP_F}", "computer")
    bubble(L + 120, 905, "KY", f"{lp + LOOP_K}", "panel")
    if not FORMAL:
        text(L + 97, 909, "TB6600", 9, "end", fill=SOFT)
    bubble(L + 215, 905, "KC", f"{lp + LOOP_K}", "computer")
    if not FORMAL:
        text(L + 215, 938, "calendario / manual (GUI)", 9, "middle", fill=SOFT)

# ---------------------------------------------------------------- baños
add(f'<g transform="translate({DX},0)">')
tank_open(1650, 390, 1760, 520, 405, COLD_FILL)
tank_open(1850, 390, 1955, 520, 405, HOT_FILL)
pl([(1667, 358), (1667, 470)], stroke=COLD, w=1.8)
pl([(1867, 358), (1867, 470)], stroke=HOT, w=1.8)
pump_c(1667, 345, color=COLD)
pump_c(1867, 345, color=HOT)
text(1686, 349, "P-401", 9.5, weight="bold")
text(1886, 349, "P-402", 9.5, weight="bold")
for cx, lines in ((1695, ("E-401 · Baño frío", "JeioTech RW-1025G · 10 L", "SP 10 °C" if FORMAL else "SP 10 °C · control propio")),
                  (1902, ("E-402 · Baño caliente", "JeioTech RW-1025G · 10 L", "SP 27 °C" if FORMAL else "SP 27 °C · control propio"))):
    text(cx, 548, lines[0], 11, "middle", "bold")
    text(cx, 562, lines[1], 9.5, "middle", fill=SOFT)
    text(cx, 576, lines[2], 9.5, "middle", fill=SOFT)
conn([(1629, 425), (1660, 425)])
conn([(1629, 485), (1656, 485)])
circle(1660, 485, 3.5, sw=1.0)
conn([(1963, 425), (1950, 425)])
conn([(1963, 485), (1952, 485)])
circle(1948, 485, 3.5, sw=1.0)

# trasvase entre baños
pl([(1760, 505), (1775, 505), (1775, 745), (1784, 745)], stroke=MIX, w=1.6)
pl([(1850, 505), (1825, 505), (1825, 745), (1816, 745)], stroke=MIX, w=1.6)
text(1800, 722, "reversible", 9, "middle", fill=SOFT)
pump_peri(1800, 745)
text(1832, 768, "P-501", 9.5, weight="bold")
pl([(1800, 761), (1800, 779)], w=1.2)
motor(1800, 790)
sig([(1800, 826), (1800, 801)])
sig([(1800, 893), (1800, 864)])
sig([(1610, 504), (1610, 908), (1785, 908)])
sig([(1982, 504), (1982, 908), (1815, 908)])
bubble(1610, 425, "TIC", "401")
bubble(1610, 485, "LSL", "501A")
bubble(1982, 425, "TIC", "402")
bubble(1982, 485, "LSL", "501B")
bubble(1800, 845, "LY", "501", "panel")
if not FORMAL:
    text(1824, 849, "DRV8825", 9, fill=SOFT)
bubble(1800, 908, "LC", "501", "plc")
if not FORMAL:
    text(1822, 898, "ESP32 + TFT", 9, fill=SOFT)
text(1602, 945, "Caja de trasvase entre baños" if FORMAL else "Caja de trasvase entre baños (ESP32) · independiente de la RPi", 10, weight="bold", fill=SOFT)
add("</g>")

if not FORMAL:
    # ---------------------------------------------------------------- simbología
    rect(20, 970, 630, 415, sw=1.0)
    text(32, 992, "Simbología", 12, weight="bold")
    y0, dy = 1018, 29
    rows_a = [
        ("hot", "Agua caliente (AC): PVC 20 × 2,8 mm PN16"),
        ("cold", "Agua fría (AF): PVC 20 × 2,8 mm PN16"),
        ("hose", "Manguera desde la T de PVC a la caja (≈10 mm)"),
        ("mix", "Agua hacia o desde la chaqueta (fría o caliente)"),
        ("proc", "Proceso: CO₂, nutrientes, trasvase entre baños"),
        ("sig", "Señal eléctrica (GPIO, 4–20 mA, pulsos)"),
        ("data", "Enlace digital (1-Wire, I²C)"),
        ("conn", "Conexión del instrumento al proceso"),
        ("cross", "Cruce sin conexión (corte) · unión (punto)"),
        ("box", "Límite de caja o paquete de equipo"),
    ]
    for i, (kind, label) in enumerate(rows_a):
        y = y0 + i * dy
        if kind == "hot":
            pl([(32, y), (100, y)], stroke=HOT, w=3.5)
        elif kind == "cold":
            pl([(32, y), (100, y)], stroke=COLD, w=3.5)
        elif kind == "hose":
            pl([(32, y), (100, y)], stroke=HOT, w=2.2)
        elif kind == "mix":
            pl([(32, y), (100, y)], stroke=MIX, w=2.2)
        elif kind == "proc":
            pl([(32, y), (100, y)], w=1.6)
        elif kind == "sig":
            sig([(32, y), (100, y)])
        elif kind == "data":
            datalink([(32, y), (100, y)])
        elif kind == "conn":
            conn([(32, y), (100, y)])
        elif kind == "box":
            pl([(32, y), (100, y)], stroke=SOFT, w=0.9, dash=BOUNDARY)
        else:
            pl([(52, y - 11), (52, y + 11)], stroke=COLD, w=2.2)
            pl([(32, y), (100, y)], stroke=HOT, w=3.5, halo=6)
            pl([(84, y - 11), (84, y)], stroke=HOT, w=2.2)
            dot(84, y, HOT)
        text(112, y + 3.5, label, 10)

    rows_b = [
        ("hv", "Válvula manual de bola (HV), abierta en operación"),
        ("hvnc", "Válvula manual normalmente cerrada (purga)"),
        ("sol", "Válvula solenoide on/off (TV), por relé SSR"),
        ("pc", "Bomba centrífuga interna del baño"),
        ("pp", "Bomba peristáltica con motor paso a paso (M)"),
        ("field", "Instrumento en campo"),
        ("computer", "Función de la GUI en la Raspberry Pi"),
        ("panel", "Dispositivo en tablero: relé SSR (TY), driver (KY, LY)"),
        ("plc", "Controlador local programable (ESP32)"),
    ]
    for i, (kind, label) in enumerate(rows_b):
        y = y0 + i * dy
        if kind in ("hv", "hvnc"):
            pl([(345, y), (415, y)], w=1.6)
            valve(380, y, "h", closed=(kind == "hvnc"))
        elif kind == "sol":
            pl([(368, y - 13), (368, y + 13)], w=1.6)
            solenoid_v(368, y, +1)
        elif kind == "pc":
            pl([(345, y), (415, y)], w=1.6)
            pump_c(380, y, r=11)
        elif kind == "pp":
            pump_peri(368, y, r=12)
            pl([(380, y), (394, y)], w=1.2)
            motor(403, y, r=9)
        else:
            bubble(380, y, kind=kind, r=12.5)
        text(428, y + 3.5, label, 10)

    text(32, 1302, "Letras (ISA-5.1)", 11, weight="bold")
    text(32, 1318, "Primera: T temperatura · F caudal · L nivel · K tiempo", 9.5)
    text(32, 1332, "Siguientes: T transmisor · I indicador · C controlador · Y relé o driver · V válvula · S interruptor · L bajo", 9.5)
    text(32, 1346, "Sufijos: TV-…C1/C2 entrada/salida caliente · TV-…F1/F2 entrada/salida fría", 9.5)
    text(32, 1360, "TY-…C / TY-…F: canal SSR de la pareja caliente / fría", 9.5)
    text(32, 1374, ("Numeración paralela" if PARALELA else "Numeración serie") + " con área: F1 = 1xx, F2 = 2xx, F3 = 3xx; baños = 4xx; trasvase = 5xx", 9.5)

    # ---------------------------------------------------------------- arquitectura de control
    rect(665, 970, 760, 415, sw=1.0)
    text(677, 992, "Arquitectura de control", 12, weight="bold")


    def block(x, y, w, h, title, lines, size=9.5):
        rect(x, y, w, h, fill="#fff", sw=1.2, rx=4)
        text(x + 10, y + 17, title, 10.5, weight="bold")
        for i, s in enumerate(lines):
            text(x + 10, y + 33 + i * 13.5, s, size)


    block(680, 1010, 225, 52, "Bus 1-Wire", ["3× DS18B20 → TT-101, 201, 301"])
    block(680, 1078, 225, 78, "ADS1115 · I²C 0x48", ["AIN0–2 ← 4–20 mA (R ≈ 148 Ω)", "3× OMEGA FMA-A2000 → FIT-" + ("101, 201, 301" if PARALELA else "102, 202, 302"),
                                                     "0–50 SCCM, aire, factor CO₂ 0,74"])
    rect(955, 1010, 180, 224, fill="#fff", sw=1.6, rx=6)
    text(1045, 1100, "Raspberry Pi", 13, "middle", "bold")
    text(1045, 1119, "GUI Python (Tkinter)", 10, "middle")
    text(1045, 1134, "ciclo de 1 s", 10, "middle", fill=SOFT)
    text(1045, 1149, "registro en CSV", 10, "middle", fill=SOFT)
    block(1185, 1010, 228, 146, "Módulo 8 relés SSR (activo en bajo)", [
        "TY-101F · GPIO 7 → TV-101F1/F2",
        "TY-101C · GPIO 8 → TV-101C1/C2",
        "TY-201F · GPIO 24 → TV-201F1/F2",
        "TY-201C · GPIO 23 → TV-201C1/C2",
        "TY-301F · GPIO 18 → TV-301F1/F2",
        "TY-301C · GPIO 15 → TV-301C1/C2",
        "6 canales en uso · 2 de reserva",
    ], size=9.3)
    block(1185, 1172, 228, 62, "3× driver TB6600 (KY)", ["PUL/DIR: F1 13/26 · F2 21/20 · F3 12/16",
                                                          "→ motor paso a paso → P-103, 203, 303"], size=9.3)
    for yy, lab in ((1036, "1-Wire"), (1117, "I²C")):
        datalink([(905, yy), (955, yy)], step=12)
        text(930, yy - 7, lab, 8.5, "middle", fill=SOFT)
    for yy in (1083, 1203):
        sig([(1135, yy), (1185, yy)])
        text(1160, yy - 7, "GPIO", 8.5, "middle", fill=SOFT)
    text(680, 1262, "Cada canal SSR energiza dos solenoides en paralelo: la entrada y la salida del mismo lado.", 10)
    text(680, 1280, "Los baños (TIC-401/402) y la caja de trasvase (LC-501) no se comunican con la RPi.", 10)
    text(680, 1298, "Pines GPIO en numeración BCM, según RELAY_PINS y STEPPER_PINS de la GUI.", 10)

    # ---------------------------------------------------------------- notas
    rect(1440, 970, 570, 270, sw=1.0)
    text(1452, 992, "Notas", 12, weight="bold")
    notes = [
        "1. Las funciones en hexágono corren en la GUI de la Raspberry Pi y se registran en CSV.",
        "2. TIC-n01: on/off con banda SP ± 0,5 °C; todo cerrado dentro de la banda; bloqueo de 20 s",
        "    al cambiar de lado y permanencia mínima de 60 s. Nunca abre las dos parejas a la vez.",
        "3. Se asumen solenoides normalmente cerrados: sin señal, la chaqueta queda aislada.",
        ("4. HV-n01 a n04" if PARALELA else "4. HV-n11 a n14") + " abiertas en operación; se cierran solo para purgar. " + ("HV-401/402" if PARALELA else "HV-403/404") + " cerradas",
        "    en operación, por lo que cada suministro queda en punta muerta.",
        "5. Nutrición: velocidad fija (Hz) en la GUI; se activa por calendario durante un tiempo fijo",
        "    o a mano. Motor (M) y driver TB6600 (KY): su cableado va en el plano eléctrico.",
        "6. Cada baño tiene su propio control de temperatura (TIC-401/402), sin enlace a la RPi.",
        "7. Trasvase: si un flotador marca nivel bajo, P-501 llena ese baño con agua del otro.",
        "8. Por confirmar: tipo de solenoide (NC), número de botellas de nutrientes y qué",
        "    flotador (1 o 2) va en cada baño.",
    ]
    for i, s in enumerate(notes):
        cont = s.startswith("    ")
        text(1466 if cont else 1452, 1014 + i * 17, s.strip(), 10)

    # ---------------------------------------------------------------- cajetín
    rect(1440, 1250, 570, 135, sw=1.4)
    text(1452, 1274, "P&ID — Fermentadores F1–F3", 14, weight="bold")
    text(1452, 1292, "Agua fría y caliente, CO₂ y nutrición · control en Raspberry Pi", 10, fill=SOFT)
    pl([(1440, 1302), (2010, 1302)], w=1.0)
    pl([(1440, 1344), (2010, 1344)], w=1.0)
    cells = [("Plano", "PID-001"), ("Revisión", "A · borrador"), ("Fecha", "2026-12-01"), ("Escala", "sin escala")]
    for i, (k, v) in enumerate(cells):
        x = 1440 + i * 142.5
        if i:
            pl([(x, 1302), (x, 1344)], w=1.0)
        text(x + 10, 1316, k, 8.5, fill=SOFT)
        text(x + 10, 1335, v, 11, weight="bold")
    pl([(1640, 1344), (1640, 1385)], w=1.0)
    text(1452, 1358, "Simbología", 8.5, fill=SOFT)
    text(1452, 1377, "ANSI/ISA-5.1-2009", 11, weight="bold")
    text(1652, 1358, "Base", 8.5, fill=SOFT)
    text(1652, 1377, "GUI vCTORREALBA_EZO_USB · gemelo digital", 10.5, weight="bold")

VB = (0, 72, W + DX - 10 if SINGLE else W, 895) if FORMAL else (0, 0, W, H)
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{VB[0]} {VB[1]} {VB[2]} {VB[3]}" width="{VB[2]}" height="{VB[3]}" '
       f'font-family="Arial, Helvetica, sans-serif">\n<title>P&amp;ID — Fermentadores F1–F3</title>\n'
       + "\n".join(P) + "\n</svg>\n")
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(svg, encoding="utf-8")
print(f"{OUT} · {len(P)} elementos · {OUT.stat().st_size / 1024:.0f} KiB")
