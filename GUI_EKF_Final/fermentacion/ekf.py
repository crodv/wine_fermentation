"""Núcleo del filtro de Kalman extendido con la observación de flujo medio de CO₂.
La predicción usa el modelo químico, la capa de gas y los jacobianos del integrador.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import gas as capa_gas
from . import modelo

ESTADOS_EKF = modelo.ESTADOS + ("Cd",)     # estados físicos
AUMENTADOS = ("ln_g",)                     # parámetros en el estado
COLUMNAS = ESTADOS_EKF + AUMENTADOS
_NF = len(ESTADOS_EKF)
_N = len(COLUMNAS)
_LN_G = _NF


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
    sd_ln_ganancia: float = 0.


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
        parametros_ruido=orden, d_theta=d_theta, k_q=float(ekf["k_Q"]),
        sd_ln_ganancia=float(ekf["ganancia_incierta"]["sd_ln"]))


def estado_inicial(lote, gas, config):
    """(z0, P0) del estado completo: físicos y ln g."""
    z = np.r_[[lote.iniciales[s] for s in modelo.ESTADOS], 0., np.log(gas.ganancia)]
    P = np.zeros((_N, _N))
    P[:_NF, :_NF] = covarianza_inicial(z[0], config.P0)
    P[_LN_G, _LN_G] = config.sd_ln_ganancia ** 2
    return z.astype(float), P


def covarianza_inicial(x0, p0):
    """P0 de los seis estados físicos."""
    P = np.zeros((_NF, _NF))
    P[0, 0] = max(p0["X_sd_min"], p0["X_sd_relativa"] * x0) ** 2
    P[1, 1] = p0["N_sd"] ** 2
    P[2, 2], P[3, 3], P[2, 3] = p0["G_var"], p0["F_var"], p0["GF_cov"]
    P[3, 2] = P[2, 3]
    P[4, 4], P[5, 5] = p0["E_var"], p0["Cd_var"]
    return P




class _Prediccion:
    """Propaga el estado del EKF con el modelo y la capa de CO₂."""

    def __init__(self, lote, theta, gas, regla, config):
        self.lote, self.theta, self.gas, self.regla, self.config = lote, theta, gas, regla, config
        self.s0 = capa_gas.azucar_inicial(lote)

    def propagar(self, z, inicio, fin, theta=None):
        """Estado al final del intervalo y, al final, el CO₂ emitido en el
        intervalo (sin ganancia): un vector de largo `_N + 1`. ln g no cambia."""
        theta = self.theta if theta is None else theta
        extra = capa_gas.derivadas_gas(theta, self.lote, self.gas, self.s0)
        y = modelo.integrar(theta, self.lote, self.regla, inicio, fin, np.r_[z[:_NF], 0.],
                            np.array([fin]), extra, self.config.tolerancias)[:, -1]
        return np.r_[np.maximum(y[:_NF], 0.), z[_NF:], y[_NF]]

    def con_jacobianos(self, z, inicio, fin):
        """(estado y emisión del intervalo, F, G); F y G tienen `_N + 1` filas:
        las del estado y la de la emisión del intervalo."""
        base = self.propagar(z, inicio, fin)
        F = np.zeros((_N + 1, _N))
        F[_LN_G, _LN_G] = 1.                       # ln g no afecta la dinámica
        for j in range(_NF):
            h = self.config.paso_relativo * self.config.escalas[j]
            zp = z.copy()
            zp[j] += h
            F[:, j] = (self.propagar(zp, inicio, fin) - base) / h
        G = np.zeros((_N + 1, len(self.config.parametros_ruido)))
        h = self.config.paso_relativo              # paso en ln θ
        for k, nombre in enumerate(self.config.parametros_ruido):
            perturbado = {**self.theta, nombre: self.theta[nombre] * np.exp(h)}
            G[:, k] = (self.propagar(z, inicio, fin, perturbado) - base) / h
        return base, F, G


def raiz_ruido(config):
    """L con L·Lᵀ = k_Q·D_θ (por valores propios; admite D_θ semidefinida)."""
    w, V = np.linalg.eigh(config.k_q * config.d_theta)
    return V * np.sqrt(np.maximum(w, 0.))


class _Ventana:
    """Estado del filtro y CO₂ emitido en la ventana abierta, con su covarianza.

    El estado tiene seis componentes; la emisión e de la ventana se lleva
    aparte, solo mientras la ventana está abierta. Para ambos se guarda la
    media y una representación lineal del error,

        [x; e] − media ≈ mapa · ε₀ + ruido · w,

    con ε₀ el error del estado al abrir la ventana (covarianza P₀) y w
    perturbaciones independientes de varianza unitaria: las de parámetros de
    cada paso (G·L, con L·Lᵀ = k_Q·D_θ) y las de mediciones ya asimiladas en la
    ventana. Así P, la varianza de la media predicha de CO₂ y su covarianza con
    el estado salen de las mismas sensibilidades (equivalente a propagar la emisión como un estado adicional).
    """

    def __init__(self, z, P, raiz):
        self.raiz = raiz
        self.abrir(z, P)

    def abrir(self, z, P):
        """Abre una ventana nueva: e = 0, sin incertidumbre propia."""
        self.media = np.r_[z, 0.]
        self.P0 = P
        self.mapa = np.vstack([np.eye(_N), np.zeros((1, _N))])
        self.ruido = np.zeros((_N + 1, 0))

    @property
    def z(self):
        return self.media[:_N]

    @property
    def emision(self):
        return self.media[_N]

    def covarianza(self):
        """Covarianza conjunta de [x; e]."""
        C = self.mapa @ self.P0 @ self.mapa.T + self.ruido @ self.ruido.T
        return (C + C.T) / 2

    @property
    def P(self):
        return self.covarianza()[:_N, :_N]

    def avanzar(self, base, F, G):
        """Un paso de predicción: x ← f(x), e ← e + emisión del paso."""
        T = np.eye(_N + 1)
        T[:, :_N] = F
        self.media = np.r_[base[:_N], self.emision + base[_N]]
        self.mapa = T @ self.mapa
        self.ruido = np.hstack([T @ self.ruido, G @ self.raiz])

    def corregir(self, H, R, observado, predicho=None):
        """Corrección de [x; e] con H (q × (_N + 1)) y R (q × q).

        Forma de Joseph sobre la representación lineal: la medición agrega sus
        propias columnas de ruido. `predicho` es h(media) si la observación no
        es lineal (H es entonces su jacobiano); por omisión, H·media.
        Devuelve (innovación, S)."""
        H, R = np.atleast_2d(H), np.atleast_2d(R)
        C = self.covarianza()
        S = H @ C @ H.T + R
        K = np.linalg.solve(S, H @ C).T
        predicho = H @ self.media if predicho is None else np.atleast_1d(predicho)
        innovacion = np.atleast_1d(observado) - predicho
        self.media = self.media + K @ innovacion
        A = np.eye(_N + 1) - K @ H
        self.mapa = A @ self.mapa
        self.ruido = np.hstack([A @ self.ruido, -K @ np.linalg.cholesky(R)])
        self.media[:_NF] = np.maximum(self.media[:_NF], 0.)
        return innovacion, S


def corregir_co2(ventana, fila, t, inicio, gas, config):
    """Compara la media medida de la ventana que cierra en t con la predicha
    (g · e / Δ, con g = exp(ln g) del estado) y, si la ventana es asimilable,
    corrige. Devuelve la fila de diagnóstico."""
    g = float(np.exp(ventana.media[_LN_G]))
    h = g * ventana.emision / config.ventana_h
    H = np.zeros(_N + 1)
    H[_N] = g / config.ventana_h               # ∂h/∂e
    H[_LN_G] = h                               # ∂h/∂ln g
    completa = t - config.ventana_h >= inicio - 1e-9
    predicho = h if completa else np.nan
    S = float(H @ ventana.covarianza() @ H + config.R)
    innovacion = fila.flujo - predicho
    if fila.asimilable:
        ventana.corregir(H, config.R, fila.flujo, h)
    return dict(fin_h=t, medido=fila.flujo, valida=bool(fila.valida),
                asimilada=bool(fila.asimilable), predicho=predicho,
                innovacion=innovacion, S=S,
                NIS=innovacion ** 2 / S if completa else np.nan)


def registrar(ventana, estados, sd, sd_gf):
    P = ventana.P
    estados.append(ventana.z.copy())
    sd.append(np.sqrt(np.maximum(np.diag(P), 0.)))
    sd_gf.append(np.sqrt(max(P[2, 2] + P[3, 3] + 2 * P[2, 3], 0.)))


def tabla_estados(malla, estados, sd, sd_gf):
    tabla = pd.DataFrame(np.array(estados), index=malla, columns=COLUMNAS)
    tabla[[f"sd_{s}" for s in COLUMNAS]] = np.array(sd)
    tabla["GF"] = tabla.G + tabla.F
    tabla["sd_GF"] = sd_gf
    tabla["ganancia"] = np.exp(tabla.ln_g)
    return tabla
