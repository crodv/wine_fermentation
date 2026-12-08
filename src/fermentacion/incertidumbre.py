"""Incertidumbre local de parámetros con residuos ponderados y autocorrelados.

El ajuste minimiza Σ rᵢ(θ)², con rᵢ ya ponderados: residuos químicos
estandarizados (predicción − observación)/σᵢ y residuos de CO₂ multiplicados
por el peso de su lote (`calibracion.pesos_co2`). Alrededor del óptimo, en
la aproximación lineal (Gauss–Newton),

    θ̂ − θ ≈ −(JᵀJ)⁻¹ Jᵀ r   ⇒   Cov(θ̂) ≈ (JᵀJ)⁻¹ Jᵀ Ω J (JᵀJ)⁻¹,

con Ω = Cov(r) la covarianza de los residuos *ya ponderados* (estimador
"sandwich"; White, 1980, para errores heterocedásticos; Newey y West, 1987, y
Andrews, 1991, para errores autocorrelados). Los pesos del ajuste quedan en J
y en r: Ω se estima de los mismos r, así que no se vuelven a aplicar. Si los
pesos fueran exactos y los errores independientes, Ω = I y la fórmula se
reduce a (JᵀJ)⁻¹.

Supuestos de Ω que implementa este módulo (`carne`):

- Química: residuos independientes entre muestras, con una escala por estado
  medido, s_e² = Σ r² / (n_e − p·n_e/n). La escala mide cuánto se aparta la
  dispersión real del σ supuesto (piso y relativo de la ponderación), e
  incluye la discrepancia del modelo. Como alternativa exploratoria, una
  correlación AR(1) común entre muestras sucesivas del mismo lote y estado.
- CO₂: por lote, un proceso autorregresivo AR(p) en la malla de ventanas
  (orden por BIC, Schwarz 1978), estimado con Yule–Walker sobre los residuos
  ponderados; o un estimador de Bartlett (Newey–West) con ancho de banda de
  Andrews (1991). Los huecos de la malla se respetan: el rezago entre dos
  ventanas es su diferencia de tiempo dividida por el ancho de ventana.
- Química y CO₂ independientes entre sí y entre lotes.

Todo es local y condicionado al modelo: la discrepancia sistemática del modelo
aparece como residuo correlacionado, no como incertidumbre de parámetros.
"""
from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy import stats


# ---------------------------------------------------------------------------
# Series de residuos en una malla regular con huecos
# ---------------------------------------------------------------------------

def rezagos(t, ancho):
    """Índice entero de cada ventana en la malla de paso `ancho`."""
    k = np.asarray(t, float) / ancho
    i = np.round(k).astype(int)
    if not np.allclose(k, i, atol=1e-6):
        raise ValueError("Los tiempos no están en una malla regular")
    return i - i[0]


def autocovarianzas(e, t, ancho, max_lag):
    """γ̂(k) = Σ e_i e_j / n sobre los pares separados exactamente k ventanas.

    Estimador sesgado (divide por n), sin restar la media: los residuos se
    tratan como errores de media cero respecto del modelo.
    """
    e = np.asarray(e, float)
    idx = rezagos(t, ancho)
    serie = np.full(idx[-1] + 1, np.nan)
    serie[idx] = e
    n = len(e)
    gam = np.zeros(max_lag + 1)
    for k in range(max_lag + 1):
        a, b = serie[:len(serie) - k], serie[k:]
        ok = np.isfinite(a) & np.isfinite(b)
        gam[k] = float(np.sum(a[ok] * b[ok])) / n
    return gam


def levinson(gam, p):
    """Recursión de Levinson–Durbin: coeficientes AR(p) y varianzas de innovación
    de los órdenes 0..p."""
    phi = np.zeros(0)
    varianzas = [gam[0]]
    v = gam[0]
    for m in range(1, p + 1):
        k = (gam[m] - phi @ gam[1:m][::-1]) / v if m > 1 else gam[1] / v
        phi = np.r_[phi - k * phi[::-1], k]
        v = v * (1 - k * k)
        varianzas.append(v)
    return phi, np.array(varianzas)


def ajustar_ar(e, t, ancho, p):
    """AR(p) de Yule–Walker. Devuelve (φ, varianza de innovación)."""
    gam = autocovarianzas(e, t, ancho, p)
    phi, v = levinson(gam, p)
    return phi, float(v[-1])


def orden_bic(e, t, ancho, p_max=12):
    """BIC = n·ln σ²_p + p·ln n para p = 0..p_max (Schwarz, 1978)."""
    gam = autocovarianzas(e, t, ancho, p_max)
    _, v = levinson(gam, p_max)
    n = len(e)
    return pd.DataFrame(dict(p=np.arange(p_max + 1), varianza=v,
                             bic=n * np.log(v) + np.arange(p_max + 1) * np.log(n))).set_index("p")


def autocov_modelo(phi, sigma2, max_lag):
    """Autocovarianzas γ(0..max_lag) del AR(p) estacionario φ con innovación σ²."""
    phi = np.asarray(phi, float)
    p = len(phi)
    if p == 0:
        return np.r_[sigma2, np.zeros(max_lag)]
    # γ(k) − Σ_j φ_j γ(|k − j|) = σ² δ_k0, k = 0..p
    A = np.eye(p + 1)
    for k in range(p + 1):
        for j in range(1, p + 1):
            A[k, abs(k - j)] -= phi[j - 1]
    g = np.linalg.solve(A, np.r_[sigma2, np.zeros(p)])
    gam = np.zeros(max(max_lag, p) + 1)
    gam[:p + 1] = g
    for k in range(p + 1, len(gam)):
        gam[k] = phi @ gam[k - p:k][::-1]
    return gam[:max_lag + 1]


def innovaciones(e, t, ancho, phi):
    """a_t = e_t − Σ φ_k e_{t−k}, solo donde los p rezagos anteriores existen.

    Devuelve (a, t_a).
    """
    e = np.asarray(e, float)
    idx = rezagos(t, ancho)
    serie = np.full(idx[-1] + 1, np.nan)
    serie[idx] = e
    p = len(phi)
    a = serie.copy()
    for k in range(1, p + 1):
        a[k:] = a[k:] - phi[k - 1] * serie[:-k]
        a[:k] = np.nan
    ok = np.isfinite(a)
    return a[ok], float(np.asarray(t, float)[0]) + np.flatnonzero(ok) * ancho


def ljung_box(a, t, ancho, h=24, ajustados=0):
    """Estadístico de Ljung y Box (1978) de las innovaciones, con h rezagos.

    Q = n(n+2) Σ_{k=1..h} ρ̂_k²/(n − k), comparado con χ²(h − ajustados).
    Devuelve (Q, valor p).
    """
    gam = autocovarianzas(a, t, ancho, h)
    rho = gam[1:] / gam[0]
    n = len(a)
    q = float(n * (n + 2) * np.sum(rho ** 2 / (n - np.arange(1, h + 1))))
    return q, float(stats.chi2.sf(q, h - ajustados))


def omega_ar(t, ancho, phi, sigma2):
    """Covarianza de la serie en los tiempos t según el AR(p) (con huecos)."""
    idx = rezagos(t, ancho)
    gam = autocov_modelo(phi, sigma2, int(idx[-1]))
    return gam[np.abs(idx[:, None] - idx[None, :])]


def ancho_andrews_ar1(rho, n):
    """Ancho de banda del núcleo de Bartlett por la regla AR(1) de Andrews (1991):
    S = 1,1447·(α n)^{1/3}, α = 4ρ²/((1 − ρ)²(1 + ρ)²)."""
    alfa = 4 * rho ** 2 / ((1 - rho) ** 2 * (1 + rho) ** 2)
    return 1.1447 * (alfa * n) ** (1 / 3)


def carne_bartlett(G, e, t, ancho, banda):
    """Σ_ij w(k_ij) e_i e_j g_i g_jᵀ con w(k) = max(0, 1 − k/(banda + 1)) (Newey y West,
    1987); k es el rezago en ventanas, con huecos."""
    idx = rezagos(t, ancho)
    w = np.clip(1 - np.abs(idx[:, None] - idx[None, :]) / (banda + 1), 0, None)
    e = np.asarray(e, float)
    return G.T @ ((w * np.outer(e, e)) @ G)


# ---------------------------------------------------------------------------
# Covarianza de parámetros
# ---------------------------------------------------------------------------

def sandwich(J, carne):
    """(JᵀJ)⁻¹ M (JᵀJ)⁻¹."""
    B = np.linalg.pinv(J.T @ J)
    return B @ carne @ B


def covarianza_clasica(J, r, n=None):
    """s²(JᵀJ)⁻¹ con s² = rᵀr/(n − p). `n` reemplaza el número de filas (por ejemplo
    n_química + Σ n_eff: aproximación exploratoria)."""
    n_filas, p = J.shape
    n = n_filas if n is None else n
    s2 = float(r @ r) / max(n - p, 1)
    return s2 * np.linalg.pinv(J.T @ J), s2


def escalas_quimicas(r, estados, p):
    """s_e² = Σ_e r² / (n_e − p·n_e/n): escala de los residuos estandarizados de cada
    estado, con los grados de libertad repartidos en proporción al número de filas."""
    r, estados = np.asarray(r, float), np.asarray(estados)
    n = len(r)
    salida = {}
    for e in pd.unique(estados):
        m = estados == e
        salida[e] = float(np.sum(r[m] ** 2) / max(m.sum() * (1 - p / n), 1.))
    return salida


def rho_quimico(r, filas):
    """Correlación de rezago 1 entre residuos químicos sucesivos del mismo lote y estado
    (agrupada sobre todos los pares)."""
    a, b = [], []
    for _, g in filas.assign(r=r).groupby(["lote", "estado"], sort=False):
        v = g.sort_values("t").r.to_numpy()
        a.append(v[:-1])
        b.append(v[1:])
    a, b = np.concatenate(a), np.concatenate(b)
    return float(np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b)))


def modelos_co2(r, filas, ancho=.5, p_max=12, metodo="ar_bic"):
    """Modelo de la covarianza temporal del CO₂ de cada lote.

    `metodo`: "ar1", "ar_bic" (orden por BIC hasta p_max) o "bartlett" (Newey–West
    con ancho de Andrews calculado del ρ de rezago 1). Devuelve {lote: dict}.
    """
    salida = {}
    co2 = filas.tipo.eq("co2").to_numpy()
    for lab in pd.unique(filas.lote[co2]):
        m = co2 & filas.lote.eq(lab).to_numpy()
        e, t = np.asarray(r)[m], filas.t.to_numpy(float)[m]
        if metodo == "bartlett":
            phi, _ = ajustar_ar(e, t, ancho, 1)
            salida[lab] = dict(metodo="bartlett", banda=ancho_andrews_ar1(float(phi[0]), len(e)))
            continue
        p = 1 if metodo == "ar1" else int(orden_bic(e, t, ancho, p_max).bic.idxmin())
        phi, s2 = ajustar_ar(e, t, ancho, p)
        salida[lab] = dict(metodo="ar", p=p, phi=phi, sigma2=s2)
    return salida


def carne(J, r, filas, p, co2="ar_bic", ancho=.5, rho_q=None, p_max=12):
    """Matriz Jᵀ Ω J para el sandwich.

    `filas`: DataFrame con una fila por residuo y columnas tipo ("quimica" o
    "co2"), lote, estado y t. Química: escala s_e² por estado (independientes
    o, con `rho_q`, AR(1) en el orden de muestreo de cada lote y estado).
    CO₂: `co2` es un método de `modelos_co2` o el dict que devuelve.
    """
    J, r = np.asarray(J, float), np.asarray(r, float)
    quimica = filas.tipo.eq("quimica").to_numpy()
    M = np.zeros((J.shape[1], J.shape[1]))
    escalas = escalas_quimicas(r[quimica], filas.estado.to_numpy()[quimica], p)
    if rho_q is None:
        s2 = np.array([escalas[e] for e in filas.estado.to_numpy()[quimica]])
        Jq = J[quimica]
        M += Jq.T @ (s2[:, None] * Jq)
    else:
        sub = filas.loc[quimica].assign(i=np.flatnonzero(quimica))
        for (_, estado), g in sub.groupby(["lote", "estado"], sort=False):
            i = g.sort_values("t").i.to_numpy()
            k = np.arange(len(i))
            omega = escalas[estado] * rho_q ** np.abs(k[:, None] - k[None, :])
            M += J[i].T @ omega @ J[i]
    modelos = modelos_co2(r, filas, ancho, p_max, co2) if isinstance(co2, str) else co2
    for lab, mod in modelos.items():
        m = filas.tipo.eq("co2").to_numpy() & filas.lote.eq(lab).to_numpy()
        if not m.any():
            continue
        t = filas.t.to_numpy(float)[m]
        if mod["metodo"] == "bartlett":
            M += carne_bartlett(J[m], r[m], t, ancho, mod["banda"])
        else:
            M += J[m].T @ omega_ar(t, ancho, mod["phi"], mod["sigma2"]) @ J[m]
    return M


def errores(cov, nombres):
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    return pd.Series(se, index=nombres)


def correlacion(cov, nombres):
    se = np.sqrt(np.clip(np.diag(cov), 1e-300, None))
    return pd.DataFrame(cov / np.outer(se, se), index=nombres, columns=nombres)


# ---------------------------------------------------------------------------
# Reajuste del gas con otras químicas, en paralelo
# ---------------------------------------------------------------------------

def _reajuste_gas(args):
    from . import gas
    lotes, observaciones, theta, regla, cotas, puntos, ancho = args
    try:
        g, mse = gas.ajustar_gas(lotes, observaciones, theta, regla, cotas, puntos, verbose=False, ancho=ancho)
        return g.kla, g.ganancia, mse
    except (RuntimeError, ValueError, FloatingPointError):
        return np.nan, np.nan, np.nan


def reajustes_gas(lotes, observaciones, thetas, regla, cotas, puntos=65, ancho=.5, procesos=None):
    """`gas.ajustar_gas` con cada vector químico de `thetas`, en paralelo.

    Devuelve un DataFrame con kLa, ganancia y MSE por vector.
    """
    args = [(lotes, observaciones, th, regla, cotas, puntos, ancho) for th in thetas]
    with ProcessPoolExecutor(procesos or os.cpu_count() or 1) as pool:
        filas = list(pool.map(_reajuste_gas, args))
    return pd.DataFrame(filas, columns=["kLa", "ganancia", "mse"])
