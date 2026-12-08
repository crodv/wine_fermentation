"""Piezas comunes de los notebooks de recalibración.

Todo se lee de `configs/ajustes_recalibracion.json`: variantes (tratamiento del
YAN y esquema), lotes de cada esquema, ponderación, parámetros libres, cotas,
inicios y optimizador. Cada variante escribe su propio archivo de parámetros
(`variantes.<nombre>.parametros`) con el formato de `configs/parametros_16_3.json`.
Una variante puede sacar del objetivo las muestras de algunos estados y lotes
(`excluir_del_ajuste`); las condiciones iniciales no cambian.
"""
from __future__ import annotations

import json
from dataclasses import replace
from datetime import date
from pathlib import Path

import numpy as np

from . import ekf, gas, modelo
from .datos import cargar_config, lote_de_calibracion, lotes_calibracion, lotes_validacion

ARCHIVO_AJUSTES = "ajustes_recalibracion.json"
REFERENCIA = "configs/parametros_16_3.json"

# Color y trazo fijos por calibración en todas las figuras (paleta categórica
# validada; línea continua = secuencial, segmentada = conjunta).
ESTILOS = {
    "16_3": dict(color="#666666", ls=":", etiqueta="16_3 (referencia)"),
    "yan_tratado_secuencial": dict(color="#257de0", ls="-", etiqueta="YAN tratado · secuencial"),
    "yan_crudo_secuencial": dict(color="#f47230", ls="-", etiqueta="YAN crudo · secuencial"),
    "yan_tratado_conjunta": dict(color="#00b894", ls="--", etiqueta="YAN tratado · conjunta"),
    "yan_crudo_conjunta": dict(color="#f2a600", ls="--", etiqueta="YAN crudo · conjunta"),
    "yan_tratado_conjunta_sin_x019_021": dict(color="#ee7fac", ls="-.",
                                              etiqueta="YAN tratado · conjunta sin X de LAB019–021"),
    "yan_crudo_conjunta_sin_x019_021": dict(color="#008a17", ls="-.",
                                            etiqueta="YAN crudo · conjunta sin X de LAB019–021"),
}


def cargar_ajustes(raiz):
    return cargar_config(raiz, ARCHIVO_AJUSTES)


def ponderacion(ajustes):
    return {k: v for k, v in ajustes["ponderacion"].items() if not k.startswith("_")}


def ventanas_ajuste(lv, consecutivas, ancho=.5):
    """Medias de CO₂ de 30 min que entran a un ajuste.

    Las que asimila el EKF (`ekf.ventanas_asimilables`), completas dentro de
    [inicio del lote, horizonte]. Índice: fin de la ventana [h].
    """
    w = lv.ventanas_co2
    ok = (ekf.ventanas_asimilables(w, consecutivas) & (w.index - ancho >= lv.lote.tiempo[0] - 1e-9)
          & (w.index <= lv.horizonte + 1e-9))
    return w.flujo[ok]


def datos_variante(raiz, ajustes, variante, validacion=None):
    """Lotes de una variante: química (en el orden del esquema) y CO₂ de ajuste.

    Devuelve un dict con `quimica` ({lote: Lote}), `co2` ({lote: Series de
    medias de ventana}), `gas` ({lote: Lote con muestras, cortado en el
    horizonte}), `validacion` (LAB016–024 completos), `excluidas` ({lote: [estados]}
    que `excluir_del_ajuste` saca del objetivo) y `sin_excluir` ({lote: Lote con
    todas sus muestras}, solo de esos lotes, para graficarlas). Una muestra
    excluida queda en NaN en `quimica`; las condiciones iniciales no cambian.
    """
    raiz = Path(raiz)
    v = ajustes["variantes"][variante]
    esquema = ajustes["esquemas"][v["esquema"]]
    cq = cargar_config(raiz)
    validacion = validacion if validacion is not None else lotes_validacion(raiz)
    regla_yan = cq["tratamiento_yan"] if v["yan_tratado"] else None
    base = {l.nombre: l for l in lotes_calibracion(raiz, cq, yan_tratado=v["yan_tratado"])[0]}
    quimica = {lab: base[lab] if lab in base else lote_de_calibracion(validacion[lab], regla_yan)
               for lab in esquema["quimica"]}
    excluidas, sin_excluir = {}, {}
    for estado, labs in v.get("excluir_del_ajuste", {}).items():
        if estado.startswith("_"):
            continue
        for lab in labs:
            if lab not in quimica or estado not in quimica[lab].observaciones:
                raise ValueError(f"{variante}: no se puede excluir {estado} de {lab}")
            sin_excluir.setdefault(lab, quimica[lab])
            lote = quimica[lab]
            obs = {**lote.observaciones, estado: np.full(len(lote.tiempo), np.nan)}
            quimica[lab] = replace(lote, observaciones=obs)
            excluidas.setdefault(lab, []).append(estado)
    consecutivas = cargar_config(raiz, "ekf.json")["ventanas_validas_consecutivas"]
    co2 = {lab: ventanas_ajuste(validacion[lab], consecutivas, ajustes["co2"]["ventana_h"])
           for lab in esquema["co2"]}
    lotes_gas = {lab: quimica[lab] if lab in quimica else lote_de_calibracion(validacion[lab], regla_yan)
                 for lab in esquema["co2"]}
    return dict(variante=v, esquema=esquema, quimica=quimica, co2=co2, gas=lotes_gas, validacion=validacion,
                excluidas=excluidas, sin_excluir=sin_excluir)


def _leer(raiz, ruta):
    theta, _ = modelo.cargar_parametros(Path(raiz) / ruta)
    datos = json.loads((Path(raiz) / ruta).read_text(encoding="utf-8"))
    g = gas.cargar_gas(Path(raiz) / ruta) if "gas_modelo" in datos else None
    return theta, g


def inicios(raiz, ajustes, espacio, adicionales=None):
    """Vectores de partida en el orden de `espacio.nombres` (valores físicos).

    Los de `ajustes["inicios"]` y, primero, los de `adicionales`
    ({etiqueta: ruta de un archivo de parámetros}). Un archivo sin gas usa el
    gas de `espacio`.
    """
    salida = {}
    fuentes = dict(adicionales or {})
    for etiqueta, regla in ajustes["inicios"].items():
        fuentes.setdefault(etiqueta, regla)
    for etiqueta, regla in fuentes.items():
        ruta = regla if isinstance(regla, str) else regla["desde"]
        theta, g = _leer(raiz, ruta)
        valores = espacio.valores(theta, g or espacio.gas)
        if isinstance(regla, dict) and "sigma_log" in regla:
            rng = np.random.default_rng(regla["semilla"])
            valores = valores * np.exp(rng.normal(0., regla["sigma_log"], len(valores)))
        salida[etiqueta] = valores
    return salida


def archivo_parametros(raiz, ajustes, variante, theta, g, ajuste_quimica, ajuste_gas, notas=()):
    """Escribe el archivo de parámetros de la variante y devuelve su ruta."""
    raiz = Path(raiz)
    v = ajustes["variantes"][variante]
    referencia = json.loads((raiz / REFERENCIA).read_text(encoding="utf-8"))
    libres = ajustes["libres"]["quimica"]
    contenido = {
        "calibracion": variante,
        "descripcion": (f"Recalibración {variante}: YAN {'tratado' if v['yan_tratado'] else 'crudo'}, "
                        f"esquema {v['esquema']}"
                        + "".join(f"; sin {e} de {', '.join(labs)} en el objetivo"
                                  for e, labs in v.get("excluir_del_ajuste", {}).items() if not e.startswith("_"))
                        + ". Generado por el notebook indicado; no editar a mano."),
        "notebook": v["notebook"],
        "ajustes": f"configs/{ARCHIVO_AJUSTES} (variantes.{variante})",
        "fecha": date.today().isoformat(),
        "quimica": {
            **{k: float(theta[k]) for k in modelo.PARAMETROS},
            "_libres_en_el_ajuste": list(libres),
            "_fijos_desde": REFERENCIA,
            "_unidades_referencia": referencia["quimica"]["_unidades_referencia"],
            "_ajuste": ajuste_quimica,
        },
        "constantes_fijas": referencia["constantes_fijas"],
        "regla_crecimiento": {"valor": ajustes["regla_crecimiento"],
                              "_descripcion": "Regla vigente de modelo.py: al agotarse un azúcar, el otro paga todo el crecimiento."},
        "gas_modelo": {"kLa": float(g.kla), "ganancia": float(g.ganancia), **ajuste_gas},
        "pendientes": ["Sin sección ekf: D_theta debe calcularse para esta calibración antes de usarla en el EKF.",
                       *notas],
    }
    ruta = raiz / v["parametros"]
    ruta.write_text(json.dumps(contenido, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return ruta
