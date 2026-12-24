"""Balance de volumen de un fermentador y sus eventos: extracciones y nutriciones.

El volumen es conocido y no lo estima el EKF. Parte en el volumen inicial y
cambia solo con los eventos:

    V(t) = V0 − Σ extraído + Σ añadido

- Extracción: baja el volumen. Las concentraciones no cambian (mosto homogéneo).
- Nutrición directa: suma m_N/V a N, sin cambiar el volumen.
- Nutrición líquida: suma además el volumen de la solución, que diluye todo.

Un evento es un diccionario que se guarda tal cual en los respaldos. Aquí no hay
ecuaciones del EKF: el salto de los estados está en `ekf_en_linea.py`.
"""
from __future__ import annotations

import json
from pathlib import Path

import replay

EXTRACCION, NUTRICION = "extraccion", "nutricion"
DIRECTA, LIQUIDA = "directa", "liquida"
NOMBRES = {DIRECTA: "Directa", LIQUIDA: "Solución líquida"}


def cargar_nutricion(carpeta_configs, ruta_propia=None):
    """(ajustes por omisión de la nutrición, receta con las fracciones de N)."""
    carpeta = Path(carpeta_configs)
    propio = json.loads(Path(ruta_propia or carpeta / "nutricion.json").read_text(encoding="utf-8"))
    receta = json.loads((carpeta / "datos_validacion.json").read_text(encoding="utf-8"))["lab022_024"]["pulso"]
    return dict(modalidad=propio["modalidad"], fda_g=float(receta["fda_g"]), sfx_g=float(receta["sfx_g"]),
                volumen_mL=float(propio["volumen_solucion_mL"])), receta


def masa_nitrogeno(fda_g, sfx_g, receta):
    """N aportado [g]. Misma fórmula y mismo orden de operaciones que `datos_lab025_027.lotes_lab025_027`."""
    return (sfx_g * receta["sfx_fraccion_yan"]
            + fda_g * 2 * receta["n_masa_molar_g_mol"] / receta["fda_masa_molar_g_mol"])


def describir(ajustes, receta):
    """Texto corto de los ajustes, por ejemplo «Directa · 0,4 g FDA + 1 g SFX · 184,8 mg N»."""
    volumen = f" {ajustes['volumen_mL']:g} mL" if ajustes["modalidad"] == LIQUIDA else ""
    masa = 1000. * masa_nitrogeno(ajustes["fda_g"], ajustes["sfx_g"], receta)
    return (f"{NOMBRES[ajustes['modalidad']]}{volumen} · {ajustes['fda_g']:g} g FDA + {ajustes['sfx_g']:g} g SFX · "
            f"{masa:.1f} mg N").replace(".", ",")


def extraccion(segundo, volumen_mL):
    return dict(tipo=EXTRACCION, s=float(segundo), volumen_mL=float(volumen_mL))


def nutricion(segundo, ajustes, receta):
    """Pulso con los `ajustes` elegidos: modalidad, FDA y SFX por reactor, y volumen de solución."""
    liquida = ajustes["modalidad"] == LIQUIDA
    return dict(tipo=NUTRICION, s=float(segundo), volumen_mL=float(ajustes["volumen_mL"]) if liquida else 0.,
                modalidad=ajustes["modalidad"], fda_g=ajustes["fda_g"], sfx_g=ajustes["sfx_g"],
                n_g=masa_nitrogeno(ajustes["fda_g"], ajustes["sfx_g"], receta))


def ordenar(volumen_inicial_L, t0, eventos):
    """Numera los eventos por hora y calcula el volumen antes y después de cada uno.

    Los simultáneos quedan en el orden en que se registraron. `ValueError` si un
    evento no es posterior a la inoculación o si se retira más de lo que hay."""
    volumen, salida = volumen_inicial_L, []
    for numero, e in enumerate(sorted(eventos, key=lambda e: e["s"]), start=1):
        momento = f"{replay.a_fecha(e['s']):%Y-%m-%d %H:%M:%S}"
        if e["s"] < t0 or (e["s"] == t0 and e["tipo"] == NUTRICION):
            raise ValueError(f"El evento de {momento} es anterior a la inoculación.")
        signo = -1. if e["tipo"] == EXTRACCION else 1.
        despues = volumen + signo * e["volumen_mL"] / 1000. if e["volumen_mL"] else volumen
        if e["tipo"] == EXTRACCION:
            if not 0. < e["volumen_mL"] < float("inf"):
                raise ValueError("El volumen retirado debe ser mayor que cero.")
            if despues <= 1e-9:
                raise ValueError(f"No se pueden retirar {e['volumen_mL']:g} mL el {momento}: "
                                 f"hay {1000. * volumen:g} mL.")
        salida.append({**e, "numero": numero, "fecha_hora": momento, "t_h": (e["s"] - t0) / 3600.,
                       "volumen_antes_L": volumen, "volumen_despues_L": despues})
        volumen = despues
    return salida


def resumen(volumen_inicial_L, eventos):
    """(volumen actual en L, retirado en mL, añadido en mL)."""
    total = {t: sum(e["volumen_mL"] for e in eventos if e["tipo"] == t) for t in (EXTRACCION, NUTRICION)}
    actual = eventos[-1]["volumen_despues_L"] if eventos else volumen_inicial_L
    return actual, total[EXTRACCION], total[NUTRICION]
