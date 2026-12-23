"""Exclusión del CO₂ afectado por intervenciones registradas con un botón.

EXPERIMENTAL: solo lo usa el replay (`gui_replay/`). El EKF vigente
(`ekf.filtrar`) no cambia. Ajustes en `configs/experimentales/intervenciones_co2.json`.

Una intervención es un tramo (inicio, fin] del que no se usan las lecturas de
CO₂. Se conoce desde que se pulsa el botón y dura un tiempo fijo, así que nada
depende de mediciones futuras. La adquisición y la predicción siguen igual.

Validez de una ventana con intervenciones:

- La regla de huecos y la de lecturas mínimas de `configs/datos_validacion.json`
  se aplican solo a los tramos donde debía haber mediciones utilizables. El
  tramo excluido no cuenta como hueco.
- Además se exige una cobertura mínima: tiempo con mediciones utilizables
  dividido por el ancho de la ventana.

Observación, dos estrategias:

- "simple": media de las lecturas utilizables frente a la media predicha en los
  30 min completos.
- "mismos_intervalos": la emisión predicha se acumula solo en los tramos
  utilizables y se divide por su duración. Todos los estados siguen
  evolucionando durante la exclusión; solo se enmascara la contribución a la
  emisión observada.

No hay ecuaciones propias: `PrediccionEnmascarada` encadena
`ekf._Prediccion.propagar`. Si una exclusión empieza o termina dentro de un paso
de predicción, el paso se integra por partes con los mismos parámetros. Los
jacobianos se calculan sobre el paso completo, por lo que cada paso sigue
recibiendo una sola perturbación de D_θ y Q no cambia.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import ekf

OBSERVACIONES = ("simple", "mismos_intervalos")
_MINIMO_H = 1e-7                # tramos más cortos (0,4 ms) son redondeo


@dataclass(frozen=True)
class AjustesIntervenciones:
    """`cobertura_min` en fracción de la ventana; `observacion`, una de OBSERVACIONES."""
    cobertura_min: float
    observacion: str

    def __post_init__(self):
        if self.observacion not in OBSERVACIONES:
            raise ValueError(f"observacion debe ser una de {OBSERVACIONES}: {self.observacion!r}")
        if not 0. < self.cobertura_min <= 1.:
            raise ValueError("cobertura_min debe estar en (0, 1]")


def cargar_ajustes(ruta):
    c = json.loads(Path(ruta).read_text(encoding="utf-8"))
    return AjustesIntervenciones(float(c["cobertura_min"]), c["observacion"])


@dataclass
class Ventana:
    """Una ventana de CO₂ tras aplicar las exclusiones."""
    flujo: float                # media de las lecturas utilizables
    lecturas: int
    valida: bool
    excluidas: int              # lecturas descartadas por intervenciones
    cobertura: float            # fracción de la ventana con mediciones utilizables
    minutos_excluidos: float
    motivo: str                 # por qué no es válida ("" si lo es)
    utiles: list = field(default_factory=list)      # tramos observados (h)


def unir_tramos(tramos):
    """Une tramos superpuestos o contiguos y los ordena."""
    unidos = []
    for a, b in sorted(tramos):
        if unidos and a <= unidos[-1][1]:
            unidos[-1][1] = max(unidos[-1][1], b)
        elif b > a:
            unidos.append([a, b])
    return [tuple(t) for t in unidos]


def tramos_utiles(inicio, fin, exclusiones):
    """Partes de (inicio, fin] que no están excluidas."""
    utiles, desde = [], inicio
    for a, b in unir_tramos(exclusiones):
        if b <= inicio or a >= fin:
            continue
        if a - desde > _MINIMO_H:
            utiles.append((desde, a))
        desde = max(desde, b)
    if fin - desde > _MINIMO_H:
        utiles.append((desde, fin))
    return utiles


def lecturas_excluidas(horas, exclusiones):
    """Máscara de las lecturas dentro de algún tramo (inicio, fin]."""
    horas = np.asarray(horas, float)
    fuera = np.zeros(len(horas), bool)
    for a, b in exclusiones:
        fuera |= (horas > a) & (horas <= b)
    return fuera


def evaluar_ventana(horas, flujo, fin, exclusiones, cc, cobertura_min):
    """Media, cobertura y validez de la ventana (fin − ancho, fin].

    `cc` es la sección `co2_ventanas` de `configs/datos_validacion.json`. Los
    huecos se miden entre sellos de tiempo consecutivos dentro de cada tramo
    utilizable, incluidos sus bordes, como en `datos._ventanas_co2`. La
    cobertura suma los intervalos que cumplen la regla de huecos.
    """
    ancho, hueco_max = cc["ventana_h"], cc["hueco_max_h"] + 1e-10
    h, q = np.asarray(horas, float), np.asarray(flujo, float)
    usar = ~lecturas_excluidas(h, exclusiones)
    excluidas = int((~usar).sum())
    h, q = h[usar], q[usar]
    cubierto, hueco, observados = 0., 0., []
    utiles = tramos_utiles(fin - ancho, fin, exclusiones)
    for a, b in utiles:
        dentro = h[(h > a) & (h <= b)]
        intervalos = np.diff(np.r_[a, dentro, b])
        hueco = max(hueco, intervalos.max())
        if len(dentro):
            cubierto += intervalos[intervalos <= hueco_max].sum()
            observados.append((a, b))
    cobertura = float(cubierto / ancho)
    motivo = ("sin lecturas" if not len(h) else "hueco" if hueco > hueco_max
              else "pocas lecturas" if len(h) < cc["lecturas_min"]
              else "cobertura" if cobertura < cobertura_min - 1e-9 else "")
    return Ventana(float(q.mean()) if len(h) else np.nan, len(h), not motivo, excluidas, cobertura,
                   60. * (ancho - sum(b - a for a, b in utiles)), motivo, observados)


class PrediccionEnmascarada(ekf._Prediccion):
    """`ekf._Prediccion` cuya emisión del paso suma solo los tramos de `utiles`.

    Con `utiles = None` es idéntica a la original.
    """
    utiles = None

    def propagar(self, z, inicio, fin, theta=None):
        if self.utiles is None:
            return super().propagar(z, inicio, fin, theta)
        cortes = sorted({t for tramo in self.utiles for t in tramo
                         if inicio + _MINIMO_H < t < fin - _MINIMO_H})
        emision = 0.
        for a, b in zip([inicio, *cortes], [*cortes, fin]):
            y = super().propagar(z, a, b, theta)
            z, medio = y[:-1], (a + b) / 2
            if any(desde < medio < hasta for desde, hasta in self.utiles):
                emision += y[-1]
        y[-1] = emision
        return y


def normalizar_emision(ventana, factor):
    """Reescala la emisión acumulada (media y sensibilidades) antes de corregir.

    Con factor = ancho / tiempo observado, `ekf.corregir_co2` compara g·e/T con
    T el tiempo observado, sin cambiar su fórmula. Es un cambio lineal de
    variable, así que la varianza y la covarianza con el estado son coherentes.
    """
    for arreglo in (ventana.media, ventana.mapa, ventana.ruido):
        arreglo[ekf._N] *= factor
