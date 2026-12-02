"""Ajuste químico de LAB004–009: residuos ponderados y optimizador.

La configuración (parámetros libres, cotas, ponderación y optimizador) está en
`configs/calibracion_quimica.json`.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from .modelo import ESTADOS, simular


def sigma(estado, observado, ponderacion):
    observado = np.asarray(observado, float)
    piso, rel = ponderacion["piso"][estado], ponderacion["relativo"][estado]
    return np.maximum(piso, rel * np.maximum(np.abs(observado), piso))


def soporte(lotes):
    """Muestras que entran al objetivo: finitas y posteriores a la inicial."""
    return [(lote, e, np.isfinite(lote.observaciones[e]) & (lote.tiempo > 0))
            for lote in lotes for e in ESTADOS]


def residuos(theta, lotes, ponderacion, regla):
    """Residuos estandarizados (predicción − observación)/σ de todos los lotes."""
    simulaciones = {lote.nombre: simular(lote, theta, regla) for lote in lotes}
    partes = []
    for lote, e, m in soporte(lotes):
        obs = lote.observaciones[e][m]
        pred = simulaciones[lote.nombre][e].to_numpy()[m]
        partes.append((pred - obs) / sigma(e, obs, ponderacion))
    return np.concatenate(partes)


def ajustar(lotes, inicio, config, regla, verbose=True):
    """Ajusta los parámetros libres partiendo de `inicio`.

    Devuelve (theta, corridas): el mejor vector completo y el resultado de
    `least_squares` de cada inicio.
    """
    ajuste, ponderacion = config["ajuste"], config["ponderacion"]
    nombres = list(ajuste["libres"])
    lo, hi = np.array([ajuste["cotas"][k] for k in nombres], float).T
    n_res = sum(int(m.sum()) for _, _, m in soporte(lotes))
    contador = dict(llamadas=0, rechazos=0)

    def funcion(logp):
        contador["llamadas"] += 1
        theta = {**inicio, **dict(zip(nombres, np.exp(logp)))}
        try:
            r = residuos(theta, lotes, ponderacion, regla)
        except (RuntimeError, ValueError, FloatingPointError):
            contador["rechazos"] += 1
            return np.full(n_res, 1e4)
        if verbose and contador["llamadas"] % 50 == 0:
            print("Evaluaciones", contador["llamadas"], "MSE", float(np.mean(r * r)),
                  "rechazos", contador["rechazos"], flush=True)
        return r

    rng = np.random.default_rng(ajuste["semilla"])
    x0 = np.array([inicio[k] for k in nombres])
    semillas = [x0, x0 * np.exp(rng.normal(0, ajuste["perturbacion_log"], len(nombres)))]
    corridas = []
    for semilla in semillas:
        sol = least_squares(funcion, np.log(np.clip(semilla, lo + 1e-10, hi - 1e-10)),
                            bounds=(np.log(lo), np.log(hi)), max_nfev=ajuste["max_nfev"],
                            diff_step=ajuste["diff_step"], ftol=ajuste["ftol"],
                            xtol=ajuste["xtol"], gtol=ajuste["gtol"])
        corridas.append(sol)
        if verbose:
            print(dict(success=sol.success, nfev=sol.nfev, MSE=float(np.mean(sol.fun**2)),
                       mensaje=sol.message), flush=True)
    mejor = min(corridas, key=lambda s: s.fun @ s.fun)
    return {**inicio, **dict(zip(nombres, np.exp(mejor.x)))}, corridas
