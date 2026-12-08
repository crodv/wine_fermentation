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
import pandas as pd
from scipy.optimize import minimize_scalar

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
    z = np.clip((np.asarray(consumido, float) - inicio) / (fin - inicio), 0., 1.)
    return z * z * (3. - 2. * z)


def fuente(theta, temperatura_c, y, s0, lote=None, t=None):
    """Producción efectiva de CO₂, q_ef [g/(L·h)], para un estado X, N, G, F, E.

    Con `lote` y `t` se aplican sus opciones de latencia y de YAN no
    asimilable, igual que en `modelo.derivadas`.
    """
    if lote is not None and not lote.activo(t):
        return 0.
    x, n, g, f, e = (max(float(v), 0.) for v in y[:5])
    if lote is not None:
        n = lote.yan_asimilable(n)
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
        q_ef = fuente(theta, temperatura, y, s0, lote, t)
        csat = float(saturacion(temperatura, y[4], y[2] + y[3]))
        acumulacion, q_gas = intercambio(q_ef, y[5], csat, gas.kla)
        return np.array([acumulacion, q_gas])
    return extra


def simular(lote, theta, gas, regla="alguno", tolerancias=None):
    """Simula química y CO₂ en la malla del lote.

    Devuelve las columnas de `modelo.simular` más Cd, I (emisión acumulada sin
    ganancia), Csat, q_ef, q_gas y q_pred = ganancia · q_gas [g/(L·h)].
    `tolerancias`: como en `modelo.simular`.
    """
    s0 = azucar_inicial(lote)
    tabla = modelo.simular(lote, theta, regla, derivadas_gas(theta, lote, gas, s0), (0., 0.), tolerancias)
    tabla = tabla.rename(columns={"extra_0": "Cd", "extra_1": "I"})
    filas = []
    for t, y in zip(tabla.index, tabla[list(modelo.ESTADOS) + ["Cd"]].to_numpy()):
        temperatura = lote.temperatura(t)
        q_ef = fuente(theta, temperatura, y, s0, lote, t)
        csat = float(saturacion(temperatura, y[4], y[2] + y[3]))
        filas.append((csat, q_ef, intercambio(q_ef, y[5], csat, gas.kla)[1]))
    tabla[["Csat", "q_ef", "q_gas"]] = np.array(filas)
    tabla["q_pred"] = gas.ganancia * tabla.q_gas
    return tabla


def medias_ventana(tabla, gas, fines, ancho=.5):
    """Flujo predicho medio en ventanas (fin − ancho, fin] [g/(L·h)].

    Usa la emisión acumulada I. Las ventanas que no caben en la simulación
    quedan en NaN.
    """
    fines = np.asarray(fines, float)
    t, emision = tabla.index.to_numpy(float), tabla.I.to_numpy(float)
    dentro = (fines - ancho >= t[0] - 1e-9) & (fines <= t[-1] + 1e-9)
    media = np.full(len(fines), np.nan)
    media[dentro] = gas.ganancia * (np.interp(fines[dentro], t, emision)
                                    - np.interp(fines[dentro] - ancho, t, emision)) / ancho
    return pd.Series(media, index=fines, name="q_pred_media")


def _predicciones_sin_ganancia(lotes, observaciones, theta, regla, kla, ancho):
    """Flujo predicho con ganancia 1 en las horas (o ventanas) observadas, por lote."""
    gas = ParametrosGas(float(kla), 1.)
    pares = []
    for lote, obs in zip(lotes, observaciones):
        tabla = simular(lote, theta, gas, regla)
        horas = obs.index.to_numpy(float)
        if ancho is None:
            x = np.interp(horas, tabla.index, tabla.q_gas)
        else:
            x = medias_ventana(tabla, gas, horas, ancho).to_numpy()
        pares.append((x, obs.to_numpy(float)))
    return pares


def _ganancia_optima(pares, cotas_ganancia):
    """Ganancia que minimiza la media por lote del error cuadrático, recortada a sus cotas."""
    xx = sum(np.mean(x * x) for x, _ in pares)
    xy = sum(np.mean(x * y) for x, y in pares)
    ganancia = float(np.clip(xy / xx, *cotas_ganancia))
    mse = float(np.mean([np.mean((ganancia * x - y) ** 2) for x, y in pares]))
    return ganancia, mse


def perfil_kla(lotes, observaciones, theta, regla, cotas_ganancia, klas, ancho=None):
    """Perfil del objetivo de gas: para cada kLa, la ganancia óptima y su MSE."""
    filas = []
    for kla in klas:
        ganancia, mse = _ganancia_optima(
            _predicciones_sin_ganancia(lotes, observaciones, theta, regla, kla, ancho), cotas_ganancia)
        filas.append(dict(kLa=float(kla), ganancia=ganancia, mse=mse))
    return pd.DataFrame(filas)


def ajustar_gas(lotes, observaciones, theta, regla, cotas, puntos=65, verbose=True, ancho=None):
    """Ajusta kLa y ganancia con la química fija.

    Objetivo: media por lote del error cuadrático entre el flujo predicho y el
    medido. Con `ancho=None` (calibración 16_3) se compara q_pred interpolado a
    las horas observadas; con `ancho` (h), las observaciones son medias de
    ventanas (fin − ancho, fin] indexadas por su fin y se comparan con la media
    predicha en la misma ventana (`medias_ventana`). Para cada kLa la ganancia
    óptima es analítica, recortada a sus cotas. Se perfila kLa en `puntos`
    valores equiespaciados en logaritmo y se refinan los mínimos locales.

    `lotes` es una lista de `Lote`; `observaciones` una lista de Series
    (hora → flujo medido) en el mismo orden. Devuelve (ParametrosGas, mse).
    """
    cotas_kla, cotas_ganancia = cotas["kLa"], cotas["ganancia"]

    def perfil(log_kla, detalle=False):
        pares = _predicciones_sin_ganancia(lotes, observaciones, theta, regla, np.exp(log_kla), ancho)
        ganancia, mse = _ganancia_optima(pares, cotas_ganancia)
        return (mse, float(np.exp(log_kla)), ganancia) if detalle else mse

    malla = np.linspace(*np.log(cotas_kla), puntos)
    candidatos = [perfil(k, True) for k in malla]
    valores = np.array([c[0] for c in candidatos])
    for i in range(1, len(malla) - 1):
        if valores[i] <= valores[i - 1] and valores[i] <= valores[i + 1]:
            sol = minimize_scalar(perfil, bounds=(malla[i - 1], malla[i + 1]),
                                  method="bounded", options={"xatol": 1e-7})
            candidatos.append(perfil(sol.x, True))
    mse, kla, ganancia = min(candidatos)
    if verbose:
        print(f"kLa = {kla:.6g} 1/h, ganancia = {ganancia:.6g}, MSE = {mse:.6g}")
    return ParametrosGas(kla, ganancia), mse
