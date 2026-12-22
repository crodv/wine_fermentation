"""Medias de CO₂ de 30 min que entran a una comparación con el modelo.

Lo usan la calibración secuencial (gráficos y RMSE del CO₂ de LAB022–027), el
Monte Carlo de D_θ y las figuras de la presentación.
"""
from __future__ import annotations

from . import ekf


def ventanas_ajuste(lv, consecutivas, ancho=.5):
    """Medias de CO₂ de 30 min que entran a un ajuste.

    Las que asimila el EKF (`ekf.ventanas_asimilables`), completas dentro de
    [inicio del lote, horizonte]. Índice: fin de la ventana [h].
    """
    w = lv.ventanas_co2
    ok = (ekf.ventanas_asimilables(w, consecutivas) & (w.index - ancho >= lv.lote.tiempo[0] - 1e-9)
          & (w.index <= lv.horizonte + 1e-9))
    return w.flujo[ok]
