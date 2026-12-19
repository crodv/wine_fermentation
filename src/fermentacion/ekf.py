"""Filtro de Kalman extendido (EKF) que asimila el flujo de CO₂.

El filtro no tiene ecuaciones propias: predice con `modelo.integrar` y la capa
de CO₂ de `gas.py`, con el mismo integrador y los mismos eventos de azúcar
agotado que la simulación en lazo abierto.

Estado: las seis variables físicas X, N, G, F, E y Cd, más ln g, el logaritmo
de la ganancia del CO₂ (variante del branch `ekf-ganancia`). ln g es constante
en cada lote (sin ruido de proceso): parte de la ganancia calibrada con
LAB019–021 y desviación estándar `ganancia_incierta.sd_ln` de `ekf.json`, y
cada ventana de CO₂ la corrige junto con el resto del estado (estimación
conjunta de estado y parámetro con estado aumentado; Ljung, 1979, IEEE Trans.
Automatic Control 24(1):36–50; Dochain, 2003, J. Process Control
13(8):801–818). La observación g·e/Δ es no lineal en (ln g, e): se usa su
linealización en la media.

Observación: el sensor entrega la media del flujo de CO₂ en ventanas de ancho
Δ = 30 min, así que se compara con la media predicha en la misma ventana,
ganancia · e / Δ, donde e es el CO₂ emitido desde que se abrió la ventana
(integral de q_gas). e no es un estado: se calcula fuera del vector de estado,
como en el EKF de la ppt 16_3 (notebook 11 del repositorio anterior). Mientras
la ventana está abierta se guarda, para el estado y para e, su sensibilidad
lineal al error del estado al abrir la ventana y a cada perturbación de
parámetros de cada paso (`_Ventana`). Con eso se obtienen la varianza de la
media predicha y su covarianza con el estado al cerrar la ventana. Al cerrarla
se descarta todo y se abre la siguiente.

- Predicción en pasos de `paso_prediccion_h`. Jacobianos del estado (F) y de
  ln θ de los parámetros de D_θ (G) por diferencias finitas hacia adelante del
  mismo integrador, para el estado al final del paso y para el CO₂ emitido en
  el paso. Q = k_Q · G · D_θ · Gᵀ: una perturbación independiente de esos
  parámetros por paso, con D_θ en ln θ (matriz completa) y k_Q, factor de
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
    el estado salen de las mismas sensibilidades (cuadratura de observación del
    notebook 11 del repositorio anterior; es el mismo cálculo que propagar e
    como un estado más).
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


@dataclass
class ResultadoEKF:
    """`estados`: estado corregido y su desviación estándar en cada instante de
    la malla (antes de sumar un pulso), más G + F y su desviación estándar
    (con la covarianza G–F). `ventanas`: medición, predicción previa
    a la corrección, innovación, su varianza S y NIS por ventana."""
    estados: pd.DataFrame
    ventanas: pd.DataFrame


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
    ventana = _Ventana(*estado_inicial(lote, gas, config), raiz_ruido(config))
    estados, sd, sd_gf, filas = [], [], [], []
    for i, t in enumerate(malla):
        if i:
            ventana.avanzar(*prediccion.con_jacobianos(ventana.z, malla[i - 1], t))
        if t in por_fin:
            filas.append(corregir_co2(ventana, por_fin[t], t, inicio, gas, config))
            ventana.abrir(ventana.z, ventana.P)
        registrar(ventana, estados, sd, sd_gf)
        if t in pulsos:
            ventana.media[1] += pulsos[t]
    return ResultadoEKF(tabla_estados(malla, estados, sd, sd_gf),
                        pd.DataFrame(filas).set_index("fin_h"))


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
