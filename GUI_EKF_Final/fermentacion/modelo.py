"""Modelo G/F de Zenteno (2010), con cinco estados físicos.

El crecimiento consume glucosa y fructosa mientras quede al menos un azúcar.
Si uno se agota, el otro cubre el requerimiento completo de crecimiento.
Los estados adicionales de la capa de gas se integran con la química.
Los parámetros se leen desde la configuración de producción.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ESTADOS = ("X", "N", "G", "F", "E")
PARAMETROS = ("mu0", "betaG0", "betaF0", "Kn0", "Kg0", "Kf0", "Kig0", "Kie0",
              "Kd0", "Yxn", "Yxg", "Yxf", "Yeg", "Yef", "m0")
REGLAS = ("alguno",)

# Energías de activación [J/mol] y constantes de muerte, de Zenteno (2010) y
# Boulton (1979). Son parte de la estructura del modelo, no de la calibración.
R_GAS = 8.314
EAC = 59453.        # crecimiento, referencia 300 K
EAFE = 11000.       # producción de etanol, referencia 296,15 K
EAK = 46055.        # constantes de saturación e inhibición, referencia 293,15 K
EAM = 37681.        # mantención, referencia 293,3 K
CDE = .0415         # efecto del etanol en la muerte [L/g]
ETD = 130000.       # muerte térmica, referencia 305,65 K
CORTE_AZUCAR_MANTENCION = 1.   # g/L
_EPS = 1e-8

# Tolerancias predeterminadas del integrador.
TOLERANCIAS = dict(method="LSODA", rtol=2e-6, atol=2e-8, max_step=.5)
_MINIMOS_ADMITIDOS = np.array([1e-6, 1e-6, 1e-4, 1e-4, 1e-6])
# Un azúcar por debajo de este valor al comenzar un tramo se considera agotado.
# Sin crecimiento, G y F decaen exponencialmente y nunca cruzan cero; valores
# como 1e-140 g/L harían fallar la detección del evento.
AZUCAR_AGOTADO = 1e-12     # g/L
_POSITIVO_MINIMO = np.finfo(float).tiny


@dataclass(frozen=True)
class Lote:
    """Entradas de un lote: tiempos, temperatura, pulsos de YAN e iniciales.

    `pulsos` es una tupla de pares (hora, dosis en g N/L). `observaciones`
    guarda las mediciones en la malla `tiempo` (NaN donde no hay muestra).
    """
    medio: str
    nombre: str
    tiempo: np.ndarray
    temperatura_c: np.ndarray
    pulsos: tuple
    observaciones: dict
    iniciales: dict

    def temperatura(self, t):
        return float(np.interp(float(t), self.tiempo, self.temperatura_c))


def cargar_parametros(ruta):
    """Lee la química y la regla de crecimiento de un archivo de `configs/`.

    Devuelve los parámetros y la regla de crecimiento.
    """
    datos = json.loads(Path(ruta).read_text(encoding="utf-8"))
    theta = {k: float(datos["quimica"][k]) for k in PARAMETROS}
    return theta, datos.get("regla_crecimiento", {}).get("valor")


def tasas(theta, temperatura_c, x, n, g, f, e):
    """Tasas específicas a una temperatura y un estado dados."""
    x, n, g, f, e = (max(float(v), 0.) for v in (x, n, g, f, e))
    tk = float(temperatura_c) + 273.15
    a_mu = math.exp(EAC * (tk - 300.) / (300. * R_GAS * tk))
    a_beta = math.exp(EAFE * (tk - 296.15) / (296.15 * R_GAS * tk))
    a_k = math.exp(EAK * (tk - 293.15) / (293.15 * R_GAS * tk))
    kn, kg, kf = theta["Kn0"] * a_k, theta["Kg0"] * a_k, theta["Kf0"] * a_k
    # Regularización numérica de las constantes de inhibición.
    kig, kie = theta["Kig0"] * (a_k + _EPS), theta["Kie0"] * (a_k + _EPS)
    mu = theta["mu0"] * a_mu * n / (n + kn + _EPS)
    beta_g = theta["betaG0"] * a_beta * g / (g + kg + _EPS) * (kie / (e + kie))
    beta_f = (theta["betaF0"] * a_beta * f / (f + kf + _EPS)
              * (kig / (g + kig)) * (kie / (e + kie)))
    mantencion = theta["m0"] * math.exp(EAM * (tk - 293.3) / (293.3 * R_GAS * tk))
    t_muerte = -.0001 * e**3 + .0049 * e**2 - .1279 * e + 315.89
    kd = (theta["Kd0"] * math.exp(CDE * e + ETD * (tk - 305.65) / (305.65 * R_GAS * tk))
          if tk >= t_muerte else 0.)
    azucar = g + f + _EPS
    return dict(mu=mu, beta_g=beta_g, beta_f=beta_f, kd=kd, mantencion=mantencion,
                disponibilidad_mantencion=azucar / (azucar + CORTE_AZUCAR_MANTENCION),
                azucar=azucar)


def hay_azucar(y):
    """Hay crecimiento posible mientras quede glucosa o fructosa."""
    return y[2] > 0 or y[3] > 0


def derivadas(t, y, theta, lote, regla="alguno"):
    """Lado derecho del modelo con la regla de crecimiento indicada.

    Un azúcar en cero se considera agotado: su derivada es cero.
    """
    if regla not in REGLAS:
        raise ValueError(f"Regla desconocida: {regla}")
    x, n, g, f, e = (max(float(v), 0.) for v in y)
    q = tasas(theta, lote.temperatura(t), x, n, g, f, e)
    mu, bg, bf = q["mu"], q["beta_g"], q["beta_f"]
    m = q["mantencion"] * q["disponibilidad_mantencion"]
    # Balance base de Zenteno: el crecimiento consume los dos azúcares.
    d = np.array([(mu - q["kd"]) * x, -mu / theta["Yxn"] * x,
                  -(mu / theta["Yxg"] + bg / theta["Yeg"] + m * g / q["azucar"]) * x,
                  -(mu / theta["Yxf"] + bf / theta["Yef"] + m * f / q["azucar"]) * x,
                  (bg + bf) * x])
    hay_g, hay_f = y[2] > 0, y[3] > 0
    crecimiento = mu * x
    if not hay_azucar(y):                # sin azúcar no hay crecimiento
        d[0] -= crecimiento
        d[1] += crecimiento / theta["Yxn"]
    else:                               # un azúcar agotado: el otro paga todo
        if not hay_g:
            d[3] -= crecimiento / theta["Yxg"]
        if not hay_f:
            d[2] -= crecimiento / theta["Yxf"]
    if not hay_g:
        d[2] = 0.
    if not hay_f:
        d[3] = 0.
    return d


def integrar(theta, lote, regla, inicio, fin, estado, t_eval, extra=None, tolerancias=None):
    """Integra entre pulsos, deteniéndose cada vez que un azúcar llega a cero.

    `estado` tiene X, N, G, F, E y, si se da `extra`, estados adicionales.
    `extra(t, y)` recibe el estado completo (con los azúcares agotados en cero)
    y devuelve las derivadas de los estados adicionales. Devuelve una matriz
    (estados × len(t_eval)).
    """
    tolerancias = TOLERANCIAS if tolerancias is None else {**TOLERANCIAS, **tolerancias}
    estado = np.array(estado, float)
    if extra is None and len(estado) != 5:
        raise ValueError("Estados adicionales requieren `extra`")
    activos = [i for i in (2, 3) if estado[i] > AZUCAR_AGOTADO]
    for i in (2, 3):
        if i not in activos:
            estado[i] = 0.
    tiempos, valores = [], []
    pendientes = np.asarray(t_eval)
    while inicio < fin:
        congelados = [i for i in (2, 3) if i not in activos]

        def rhs(t, y, congelados=congelados, activos=tuple(activos)):
            fisico = y.copy()
            # Solo hay dos azucares: evitar indices avanzados y arrays temporales
            # en cada evaluacion del integrador conserva los mismos valores.
            for i in activos:
                fisico[i] = max(fisico[i], _POSITIVO_MINIMO)
            fisico[congelados] = 0.
            if extra is None:
                d = derivadas(t, fisico, theta, lote, regla)
            else:
                d = np.concatenate((derivadas(t, fisico[:5], theta, lote, regla),
                                    np.atleast_1d(extra(t, fisico))))
            d[congelados] = 0.
            return d

        eventos = []
        for i in activos:
            def agotado(t, y, i=i):
                return y[i]
            agotado.terminal, agotado.direction = True, -1
            eventos.append(agotado)
        sol = solve_ivp(rhs, (inicio, fin), estado, t_eval=pendientes,
                        events=eventos or None, **tolerancias)
        if not sol.success:
            raise RuntimeError(f"Integración fallida en {lote.nombre}: {sol.message}")
        tiempos.append(np.asarray(sol.t))
        valores.append(np.asarray(sol.y).reshape(len(estado), -1))
        if sol.status != 1:
            break
        [k] = [j for j, te in enumerate(sol.t_events) if len(te)]
        inicio = sol.t_events[k][0]
        estado = sol.y_events[k][0].copy()
        estado[activos.pop(k)] = 0.
        pendientes = pendientes[pendientes > inicio]
    t = np.concatenate(tiempos)
    v = np.concatenate(valores, axis=1)
    if not np.array_equal(t, t_eval):
        np.testing.assert_array_equal(t, t_eval)
    return v
