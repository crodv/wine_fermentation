"""Filtro de Kalman extendido (EKF) que asimila el flujo de CO₂.

El filtro no tiene ecuaciones propias: predice con `modelo.integrar` y la capa
de CO₂ de `gas.py`, con el mismo integrador y los mismos eventos de azúcar
agotado que la simulación en lazo abierto.

Estado: X, N, G, F, E, Cd y un acumulador I (CO₂ emitido desde que se abrió la
ventana de medición, sin ganancia). La observación de una ventana de ancho Δ es
el flujo medio ganancia · I / Δ; al cerrar cada ventana I vuelve a cero.

- Predicción en pasos de `paso_prediccion_h`. Jacobianos del estado (F) y de
  ln θ de los parámetros de D_θ (G) por diferencias finitas hacia adelante del
  mismo integrador. Q = k_Q · G · D_θ · Gᵀ: una perturbación independiente de
  esos parámetros por paso, con D_θ en ln θ (matriz completa) y k_Q, factor de
  sintonía de `ekf.json` (Valappil y Georgakis, 2000; Schneider y Georgakis,
  2013).
- D_θ se lee de la sección `ekf` del archivo de parámetros: `D_theta` (matriz
  en ln θ) o, en archivos antiguos, `D_theta_diagonal` (varianzas absolutas,
  que se pasan a ln θ dividiendo por θ²).
- Corrección solo con el flujo medio de CO₂, con varianza R, en ventanas que
  cumplen la regla de ventanas válidas consecutivas. Forma de Joseph.
- Tras corregir, los estados físicos negativos se recortan a cero.
- Los pulsos de YAN se suman a N después de corregir en ese instante (una
  medición que coincide con un pulso se evalúa antes de la dosis).
"""
from __future__ import annotations

import json
import os
import re
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd

from . import gas as capa_gas
from . import modelo

ESTADOS_EKF = modelo.ESTADOS + ("Cd",)
_N = len(ESTADOS_EKF) + 1          # más el acumulador I
_I = _N - 1


@dataclass(frozen=True)
class ConfigEKF:
    R: float
    P0: dict
    ventana_h: float
    ventanas_validas_consecutivas: int
    paso_h: float
    paso_relativo: float
    escalas: np.ndarray
    tolerancias: dict
    parametros_ruido: tuple
    d_theta: np.ndarray
    k_q: float = 1.


def cargar_configuracion(ruta_ekf, ruta_parametros):
    """Ajustes del filtro (`configs/ekf.json`) y D_θ (en ln θ) de la calibración."""
    ekf = json.loads(Path(ruta_ekf).read_text(encoding="utf-8"))
    par = json.loads(Path(ruta_parametros).read_text(encoding="utf-8"))["ekf"]
    dif = ekf["diferencias_finitas"]
    orden = tuple(par["D_theta_orden"])
    if "D_theta" in par:
        d_theta = np.asarray(par["D_theta"], float)
    else:
        theta, _ = modelo.cargar_parametros(ruta_parametros)
        d_theta = np.diag(np.asarray(par["D_theta_diagonal"], float)
                          / np.array([theta[k] for k in orden]) ** 2)
    if d_theta.shape != (len(orden), len(orden)) or not np.allclose(d_theta, d_theta.T):
        raise ValueError("D_theta debe ser una matriz simétrica del tamaño de D_theta_orden")
    return ConfigEKF(
        R=float(ekf["R"]), P0={k: v for k, v in ekf["P0"].items() if not k.startswith("_")},
        ventana_h=float(ekf["ventana_h"]),
        ventanas_validas_consecutivas=int(ekf["ventanas_validas_consecutivas"]),
        paso_h=float(ekf["paso_prediccion_h"]), paso_relativo=float(dif["paso_relativo"]),
        escalas=np.asarray(dif["escalas"], float),
        tolerancias={k: v for k, v in ekf["tolerancias"].items() if not k.startswith("_")},
        parametros_ruido=orden, d_theta=d_theta, k_q=float(ekf["k_Q"]))


def covarianza_inicial(x0, p0):
    """P0 (incluye el acumulador, sin incertidumbre)."""
    P = np.zeros((_N, _N))
    P[0, 0] = max(p0["X_sd_min"], p0["X_sd_relativa"] * x0) ** 2
    P[1, 1] = p0["N_sd"] ** 2
    P[2, 2], P[3, 3], P[2, 3] = p0["G_var"], p0["F_var"], p0["GF_cov"]
    P[3, 2] = P[2, 3]
    P[4, 4], P[5, 5] = p0["E_var"], p0["Cd_var"]
    return P


def ventanas_asimilables(ventanas, consecutivas):
    """Ventana válida y las `consecutivas − 1` anteriores también válidas."""
    valida = ventanas.valida.to_numpy(bool)
    regla = valida.copy()
    for k in range(1, consecutivas):
        regla &= np.r_[np.zeros(k, bool), valida[:-k]]
    return regla


class _Prediccion:
    """Propaga el estado del EKF con el modelo y la capa de CO₂."""

    def __init__(self, lote, theta, gas, regla, config):
        self.lote, self.theta, self.gas, self.regla, self.config = lote, theta, gas, regla, config
        self.s0 = capa_gas.azucar_inicial(lote)

    def propagar(self, z, inicio, fin, theta=None):
        theta = self.theta if theta is None else theta
        extra = capa_gas.derivadas_gas(theta, self.lote, self.gas, self.s0)
        y = modelo.integrar(theta, self.lote, self.regla, inicio, fin, z, np.array([fin]),
                            extra, self.config.tolerancias)[:, -1]
        y[:_I] = np.maximum(y[:_I], 0.)
        return y

    def con_jacobianos(self, z, inicio, fin):
        base = self.propagar(z, inicio, fin)
        F = np.eye(_N)
        for j in range(_I):                 # I no afecta la dinámica: su columna es exacta
            h = self.config.paso_relativo * self.config.escalas[j]
            zp = z.copy()
            zp[j] += h
            F[:, j] = (self.propagar(zp, inicio, fin) - base) / h
        G = np.zeros((_N, len(self.config.parametros_ruido)))
        h = self.config.paso_relativo              # paso en ln θ
        for k, nombre in enumerate(self.config.parametros_ruido):
            perturbado = {**self.theta, nombre: self.theta[nombre] * np.exp(h)}
            G[:, k] = (self.propagar(z, inicio, fin, perturbado) - base) / h
        return base, F, G


@dataclass
class ResultadoEKF:
    """`estados`: estado corregido y su desviación estándar en cada instante de
    la malla (antes de sumar un pulso), más G + F y su desviación estándar
    (con la covarianza G–F). `ventanas`: medición, predicción previa
    a la corrección, innovación, su varianza S y NIS por ventana."""
    estados: pd.DataFrame
    ventanas: pd.DataFrame


def filtrar(lote, ventanas, horizonte, theta, gas, config, regla="alguno"):
    """Corre el EKF en un lote.

    `ventanas` es un DataFrame indexado por el fin de ventana [h] con las
    columnas `flujo` (media medida, g/(L·h)) y `valida`, como
    `LoteValidacion.ventanas_co2`.
    """
    inicio = float(lote.tiempo[0])
    ancho = config.ventana_h
    ventanas = ventanas.loc[ventanas.index <= horizonte + 1e-9].copy()
    ventanas["asimilable"] = (ventanas_asimilables(ventanas, config.ventanas_validas_consecutivas)
                              & (ventanas.index.to_numpy() - ancho >= inicio - 1e-9))
    fines = ventanas.index.to_numpy(float)
    pulsos = {}
    for t, dosis in lote.pulsos:
        if inicio < t <= horizonte:
            pulsos[round(float(t), 10)] = pulsos.get(round(float(t), 10), 0.) + float(dosis)
    malla = np.unique(np.round(np.r_[np.arange(inicio, horizonte, config.paso_h), horizonte,
                                     fines[fines > inicio], list(pulsos)], 10))
    por_fin = {round(float(f), 10): fila for f, fila in ventanas.iterrows()}

    prediccion = _Prediccion(lote, theta, gas, regla, config)
    z = np.r_[[lote.iniciales[s] for s in modelo.ESTADOS], 0., 0.].astype(float)
    P = covarianza_inicial(z[0], config.P0)
    H = np.zeros(_N)
    H[_I] = gas.ganancia / ancho
    D = config.k_q * config.d_theta
    estados, sd, sd_gf, filas = [], [], [], []
    for i, t in enumerate(malla):
        if i:
            z, F, G = prediccion.con_jacobianos(z, malla[i - 1], t)
            P = F @ P @ F.T + G @ D @ G.T
            P = (P + P.T) / 2
        if t in por_fin:
            fila = por_fin[t]
            completa = t - ancho >= inicio - 1e-9
            predicho = H @ z if completa else np.nan
            S = H @ P @ H + config.R
            innovacion = fila.flujo - predicho
            if fila.asimilable:
                K = P @ H / S
                A = np.eye(_N) - np.outer(K, H)
                z = z + K * innovacion
                P = A @ P @ A.T + config.R * np.outer(K, K)
                P = (P + P.T) / 2
                z[:_I] = np.maximum(z[:_I], 0.)
            filas.append(dict(fin_h=t, medido=fila.flujo, valida=bool(fila.valida),
                              asimilada=bool(fila.asimilable), predicho=predicho,
                              innovacion=innovacion, S=S,
                              NIS=innovacion ** 2 / S if completa else np.nan))
            z[_I] = 0.
            P[_I, :] = P[:, _I] = 0.
        estados.append(z[:_I].copy())
        sd.append(np.sqrt(np.maximum(np.diag(P)[:_I], 0.)))
        sd_gf.append(np.sqrt(max(P[2, 2] + P[3, 3] + 2 * P[2, 3], 0.)))
        if t in pulsos:
            z[1] += pulsos[t]
    tabla = pd.DataFrame(np.array(estados), index=malla, columns=ESTADOS_EKF)
    tabla[[f"sd_{s}" for s in ESTADOS_EKF]] = np.array(sd)
    tabla["GF"] = tabla.G + tabla.F
    tabla["sd_GF"] = sd_gf
    return ResultadoEKF(tabla, pd.DataFrame(filas).set_index("fin_h"))


def _filtrar(args):
    lote, ventanas, horizonte, theta, gas, config, regla = args
    return filtrar(lote, ventanas, horizonte, theta, gas, config, regla)


def filtrar_lotes(trabajos, theta, gas, config, regla="alguno", procesos=None):
    """Corre el EKF en varios lotes (o varios k_Q) en paralelo.

    `trabajos`: {clave: (lote, ventanas, horizonte)} o
    {clave: (lote, ventanas, horizonte, k_q)}; el k_q de un trabajo
    reemplaza el de `config`. Devuelve {clave: ResultadoEKF}.
    """
    nombres = list(trabajos)
    args = []
    for n in nombres:
        lote, ventanas, horizonte, *k_q = trabajos[n]
        c = replace(config, k_q=float(k_q[0])) if k_q else config
        args.append((lote, ventanas, horizonte, theta, gas, c, regla))
    procesos = min(procesos or os.cpu_count() or 1, len(args))
    if procesos == 1:
        return {n: _filtrar(a) for n, a in zip(nombres, args)}
    with ProcessPoolExecutor(procesos) as pool:
        return dict(zip(nombres, pool.map(_filtrar, args)))


def nis_medio(resultados):
    """NIS medio de las ventanas asimiladas de uno o varios `ResultadoEKF`.

    Devuelve (media, número de ventanas). Con un filtro consistente y una
    medición escalar, NIS ~ χ²₁ y su media esperada es 1 (Bar-Shalom, Li y
    Kirubarajan, 2001).
    """
    if isinstance(resultados, ResultadoEKF):
        resultados = [resultados]
    nis = np.concatenate([r.ventanas.loc[r.ventanas.asimilada, "NIS"].to_numpy(float) for r in resultados])
    nis = nis[np.isfinite(nis)]
    return float(nis.mean()), len(nis)


def guardar_k_q(ruta_ekf, k_q, origen):
    """Escribe k_Q y su origen en `configs/ekf.json`.

    Solo reemplaza las líneas de `k_Q` y `_origen_k_Q`, para no cambiar el
    formato del resto del archivo.
    """
    ruta_ekf = Path(ruta_ekf)
    texto = ruta_ekf.read_text(encoding="utf-8")
    for clave, valor in (("k_Q", float(k_q)), ("_origen_k_Q", origen)):
        linea = re.compile(rf'^(\s*)"{clave}": .*?(,?)$', re.MULTILINE)
        if len(linea.findall(texto)) != 1:
            raise ValueError(f"{ruta_ekf} debe tener una línea \"{clave}\"")
        nuevo = json.dumps(valor, ensure_ascii=False)
        texto = linea.sub(lambda m: f'{m.group(1)}"{clave}": {nuevo}{m.group(2)}', texto)
    json.loads(texto)
    ruta_ekf.write_text(texto, encoding="utf-8")
    return ruta_ekf
