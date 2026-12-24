"""Capa de CO₂: producción, CO₂ disuelto y flujo de gas.

Ecuaciones (memoria, cap. 4):

    q_prod = (μ_ef / Y_X/CO₂ + (β_G + β_F) / Y_E/CO₂) · X
    q_ef   = A · q_prod,   A = 3z² − 2z³,   z = clip((S₀ − (G+F) − 5) / 5, 0, 1)
    dCd/dt = min(q_ef, kLa·max(C_sat − Cd, 0)) − kLa·max(Cd − C_sat, 0)
    q_gas  = q_ef − dCd/dt,     q̂ = ganancia · q_gas

μ_ef es el crecimiento que realmente ocurre: μ mientras quede glucosa o
fructosa (`modelo.hay_azucar`), cero si no. C_sat es la correlación de
solubilidad reproducida por Liger-Belair et al. (2023), con p_CO₂ = 1 bar.
Cd(0) = 0.

El CO₂ disuelto y la emisión acumulada se integran junto con la química, con
el mismo integrador y los mismos eventos de `modelo.py`. No modifican la
química. kLa y la ganancia se leen de un archivo de `configs/`.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import modelo

# Rendimientos de Zenteno et al. (2010), tabla de parámetros: estimados
# estequiométricamente (Pascal et al., 1995).
Y_X_CO2 = 12.72        # kg X / kg CO₂ (crecimiento)
Y_E_CO2 = 1.05         # kg E / kg CO₂ (etanol)
ETANOL_G_L_POR_PCT_VV = 7.8924
P_CO2_BAR = 1.
ACTIVACION_G_L = (5., 10.)     # azúcar consumido al inicio y al final de la activación

ESTADOS_GAS = ("Cd", "I")      # CO₂ disuelto [g/L] y CO₂ emitido acumulado [g/L]


@dataclass(frozen=True)
class ParametrosGas:
    kla: float          # 1/h
    ganancia: float


def cargar_gas(ruta):
    """Lee kLa y ganancia (`gas_modelo`) de un archivo de `configs/`."""
    datos = json.loads(Path(ruta).read_text(encoding="utf-8"))["gas_modelo"]
    return ParametrosGas(float(datos["kLa"]), float(datos["ganancia"]))


def saturacion(temperatura_c, etanol, azucar):
    """Concentración de saturación de CO₂ [g/L]."""
    a = np.maximum(etanol, 0.) / ETANOL_G_L_POR_PCT_VV
    return 3.295 * np.exp((7e-5 * a - .02905) * np.asarray(temperatura_c)
                          - .0179 * a - .00111 * np.maximum(azucar, 0.)) * P_CO2_BAR


def activacion(consumido):
    """Rampa suave de la fuente según el azúcar consumido [g/L]."""
    inicio, fin = ACTIVACION_G_L
    if np.isscalar(consumido):
        z = (float(consumido) - inicio) / (fin - inicio)
        if z < 0.:
            z = 0.
        elif z > 1.:
            z = 1.
    else:
        z = np.clip((np.asarray(consumido, float) - inicio) / (fin - inicio), 0., 1.)
    return z * z * (3. - 2. * z)


def fuente(theta, temperatura_c, y, s0):
    """Producción efectiva de CO₂, q_ef [g/(L·h)], para un estado X, N, G, F, E."""
    x, n, g, f, e = (max(float(v), 0.) for v in y[:5])
    q = modelo.tasas(theta, temperatura_c, x, n, g, f, e)
    mu = q["mu"] if modelo.hay_azucar(y) else 0.
    produccion = (mu / Y_X_CO2 + (q["beta_g"] + q["beta_f"]) / Y_E_CO2) * x
    return float(activacion(s0 - g - f)) * produccion


def intercambio(q_ef, cd, csat, kla):
    """Devuelve (dCd/dt, q_gas)."""
    absorcion = min(q_ef, kla * max(csat - cd, 0.))
    desorcion = kla * max(cd - csat, 0.)
    acumulacion = absorcion - desorcion
    return acumulacion, q_ef - acumulacion


def azucar_inicial(lote):
    return float(lote.iniciales["G"] + lote.iniciales["F"])


def derivadas_gas(theta, lote, gas, s0):
    """Función `extra` de `modelo.integrar` para los estados Cd e I."""
    def extra(t, y):
        temperatura = lote.temperatura(t)
        q_ef = fuente(theta, temperatura, y, s0)
        csat = float(saturacion(temperatura, y[4], y[2] + y[3]))
        acumulacion, q_gas = intercambio(q_ef, y[5], csat, gas.kla)
        return np.array([acumulacion, q_gas])
    return extra
