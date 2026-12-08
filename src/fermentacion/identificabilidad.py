"""Medidas locales de identificabilidad a partir de un Jacobiano de residuos.

J tiene una fila por residuo estandarizado y una columna por parámetro, con
derivadas respecto de ln(parámetro) (`calibracion.jacobiano`). Así cada
columna es la sensibilidad a un cambio relativo del parámetro, medida en
unidades de la desviación de cada observación.

- `delta_msqr`: importancia de cada parámetro, raíz de la media de los
  cuadrados de su columna (Brun, Reichert y Künsch, 2001).
- `colinealidad`: índice γ de un subconjunto, 1/√λ_min de la matriz de
  sensibilidades con columnas normalizadas (Brun et al., 2001). Un γ alto
  indica que un cambio de unos parámetros se compensa con otros.
- `orden_ortogonalizacion`: ranking de estimabilidad por ortogonalización
  (Yao et al., 2003): se elige la columna de mayor norma y se proyectan las
  demás sobre el complemento ortogonal de las elegidas.
- `seleccion_con_descarte`: el mismo orden, pero un parámetro que incumple el
  criterio se descarta y se sigue con los restantes, ortogonalizados solo
  respecto de los aceptados.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd


def delta_msqr(J):
    return np.sqrt(np.mean(np.asarray(J, float) ** 2, axis=0))


def _normalizar(J):
    J = np.asarray(J, float)
    normas = np.linalg.norm(J, axis=0)
    return J / np.where(normas > 0, normas, 1.)


def colinealidad(J, columnas=None):
    """Índice de colinealidad γ de las columnas indicadas (todas por defecto)."""
    S = _normalizar(J)
    if columnas is not None:
        S = S[:, list(columnas)]
    lam = np.linalg.eigvalsh(S.T @ S)
    return float(1. / np.sqrt(max(lam[0], 1e-300)))


def orden_ortogonalizacion(J, nombres):
    """Ranking por ortogonalización. Devuelve un DataFrame con el orden y la
    norma de la parte de cada columna no explicada por las ya elegidas."""
    Z = np.asarray(J, float)
    elegidos, filas = [], []
    restantes = list(range(Z.shape[1]))
    while restantes:
        if elegidos:
            X = Z[:, elegidos]
            R = Z - X @ np.linalg.lstsq(X, Z, rcond=None)[0]
        else:
            R = Z
        normas = np.linalg.norm(R, axis=0)
        k = max(restantes, key=lambda j: normas[j])
        filas.append(dict(orden=len(elegidos) + 1, parametro=nombres[k],
                          norma_residual=float(normas[k]),
                          norma_relativa=float(normas[k] / max(np.linalg.norm(Z[:, k]), 1e-300))))
        elegidos.append(k)
        restantes.remove(k)
    return pd.DataFrame(filas).set_index("orden")


def subconjuntos(J, nombres, tamanos):
    """γ de todos los subconjuntos de los tamaños pedidos."""
    S = _normalizar(J)
    G = S.T @ S
    filas = []
    for k in tamanos:
        for comb in combinations(range(len(nombres)), k):
            lam = np.linalg.eigvalsh(G[np.ix_(comb, comb)])[0]
            filas.append(dict(k=k, parametros=tuple(nombres[i] for i in comb),
                              gamma=float(1. / np.sqrt(max(lam, 1e-300)))))
    return pd.DataFrame(filas)


def seleccion_con_descarte(J, nombres, errores_estandar, umbral_gamma, umbral_se):
    """Selección por ortogonalización que descarta y sigue.

    En cada paso se prueba, entre los parámetros aún no probados, el de mayor
    norma residual respecto de los ya **aceptados**. Se acepta si el conjunto
    aceptado más el candidato tiene γ < `umbral_gamma` y todos sus errores
    estándar `errores_estandar(columnas)` (un vector, en el orden de las
    columnas) son < `umbral_se`; si no, se descarta y no se vuelve a probar.
    Devuelve un DataFrame con un paso por fila.
    """
    Z = np.asarray(J, float)
    aceptados, filas = [], []
    pendientes = list(range(Z.shape[1]))
    while pendientes:
        if aceptados:
            X = Z[:, aceptados]
            R = Z - X @ np.linalg.lstsq(X, Z, rcond=None)[0]
        else:
            R = Z
        normas = np.linalg.norm(R, axis=0)
        k = max(pendientes, key=lambda j: normas[j])
        pendientes.remove(k)
        cols = aceptados + [k]
        gamma = colinealidad(Z, cols)
        se = np.asarray(errores_estandar(cols), float)
        ok = bool(gamma < umbral_gamma and np.all(se < umbral_se))
        filas.append(dict(paso=len(filas) + 1, candidato=nombres[k], norma_residual=float(normas[k]),
                          gamma=gamma, se_max=float(se.max()), peor=nombres[cols[int(np.argmax(se))]],
                          aceptado=ok))
        if ok:
            aceptados.append(k)
    return pd.DataFrame(filas).set_index("paso")
