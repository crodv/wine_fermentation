"""Ajuste de parámetros: residuos ponderados, Jacobiano y optimizador.

- `residuos` y `ajustar`: ajuste químico de LAB004–009 tal como el 16_2/16_3
  (`configs/calibracion_quimica.json`), evaluado en serie.
- `Bloque`, `Evaluador` y `ajustar_bloques`: ajuste por bloques, evaluado en
  paralelo. Un bloque es un lote con sus muestras químicas y, opcionalmente,
  su CO₂ medido (medias de ventana). Los parámetros pueden ser químicos y de
  gas (kLa, ganancia). Lo usan las recalibraciones
  (`configs/ajustes_recalibracion.json`) y el análisis de identificabilidad.
"""
from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from . import gas as capa_gas
from .modelo import ESTADOS, PARAMETROS, Lote, simular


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


# ---------------------------------------------------------------------------
# Ajuste por bloques, en paralelo
# ---------------------------------------------------------------------------

PARAMETROS_GAS = ("kLa", "ganancia")
_FALLA = 1e4        # residuo asignado a un bloque cuya simulación falla


@dataclass(frozen=True)
class Bloque:
    """Un lote del ajuste.

    `lote.observaciones` tiene X, N, G, F, E y, opcionalmente, GF (NaN donde
    no hay muestra). GF entra solo donde falta G o F, para no contar dos veces
    la misma muestra. `co2` son medias medidas de ventanas de `ancho_co2`
    horas, indexadas por el fin de la ventana; su residuo es
    `peso_co2 · (media predicha − media medida)`.
    """
    lote: Lote
    co2: pd.Series | None = None
    peso_co2: float = 1.
    ancho_co2: float = .5

    @property
    def nombre(self):
        return self.lote.nombre


def mascaras_quimicas(lote):
    """(estado, máscara) de las muestras químicas que entran al objetivo."""
    obs, t = lote.observaciones, lote.tiempo
    despues = t > t[0]
    salida = [(e, np.isfinite(obs[e]) & despues) for e in ESTADOS]
    if "GF" in obs:
        falta = ~(np.isfinite(obs["G"]) & np.isfinite(obs["F"]))
        salida.append(("GF", np.isfinite(obs["GF"]) & falta & despues))
    return salida


def tamanos(bloque):
    """(número de residuos químicos, número de residuos de CO₂)."""
    n_q = sum(int(m.sum()) for _, m in mascaras_quimicas(bloque.lote))
    return n_q, 0 if bloque.co2 is None else len(bloque.co2)


def filas_bloques(bloques):
    """Una fila por residuo, en el orden de `residuos_bloque`: tipo ("quimica" o
    "co2"), lote, estado ("CO2" en el gas) y t [h] (fin de ventana en el CO₂)."""
    partes = []
    for b in bloques:
        for e, m in mascaras_quimicas(b.lote):
            partes.append(pd.DataFrame(dict(tipo="quimica", lote=b.nombre, estado=e, t=b.lote.tiempo[m])))
        if b.co2 is not None:
            partes.append(pd.DataFrame(dict(tipo="co2", lote=b.nombre, estado="CO2",
                                            t=b.co2.index.to_numpy(float))))
    return pd.concat(partes, ignore_index=True)


def simular_bloque(bloque, theta, gas, regla, tolerancias=None):
    """Simulación del lote: solo química, o química y CO₂ si el bloque tiene CO₂."""
    if bloque.co2 is None:
        return simular(bloque.lote, theta, regla, tolerancias=tolerancias)
    return capa_gas.simular(bloque.lote, theta, gas, regla, tolerancias)


def residuos_bloque(bloque, theta, gas, ponderacion, regla, tabla=None, tolerancias=None):
    """Residuos (química estandarizada, CO₂ ponderado) de un bloque."""
    tabla = simular_bloque(bloque, theta, gas, regla, tolerancias) if tabla is None else tabla
    partes = []
    for e, m in mascaras_quimicas(bloque.lote):
        obs = bloque.lote.observaciones[e][m]
        pred = tabla[e].to_numpy()[m]
        partes.append((pred - obs) / sigma(e, obs, ponderacion))
    quimica = np.concatenate(partes) if partes else np.zeros(0)
    if bloque.co2 is None:
        return quimica, np.zeros(0)
    pred = capa_gas.medias_ventana(tabla, gas, bloque.co2.index.to_numpy(float), bloque.ancho_co2)
    return quimica, bloque.peso_co2 * (pred.to_numpy() - bloque.co2.to_numpy(float))


# Estado de cada proceso de trabajo: los bloques se envían una sola vez.
_TRABAJO = {}


def _iniciar_trabajo(bloques, ponderacion, regla, tolerancias=None):
    _TRABAJO.update(bloques=bloques, ponderacion=ponderacion, regla=regla, tolerancias=tolerancias)


def _tarea(args):
    i, theta, kla, ganancia = args
    b = _TRABAJO["bloques"][i]
    try:
        q, c = residuos_bloque(b, theta, capa_gas.ParametrosGas(kla, ganancia),
                               _TRABAJO["ponderacion"], _TRABAJO["regla"],
                               tolerancias=_TRABAJO.get("tolerancias"))
        r = np.r_[q, c]
        return r if np.isfinite(r).all() else None
    except (RuntimeError, ValueError, FloatingPointError):
        return None


class Evaluador:
    """Evalúa residuos de varios bloques y varios vectores de parámetros en paralelo.

    `procesos=1` evalúa en serie, en este proceso. Usar como contexto
    (`with Evaluador(...) as ev:`) o llamar a `cerrar()`. `tolerancias`
    reemplaza entradas de `modelo.TOLERANCIAS` en todas las simulaciones (por
    defecto, las de la calibración).
    """

    def __init__(self, bloques, ponderacion, regla, procesos=None, tolerancias=None):
        self.bloques, self.ponderacion, self.regla = list(bloques), ponderacion, regla
        self.tolerancias = tolerancias
        self.tamanos = [sum(tamanos(b)) for b in self.bloques]
        self.procesos = procesos or os.cpu_count() or 1
        self._pool = None
        if self.procesos > 1:
            self._pool = ProcessPoolExecutor(self.procesos, initializer=_iniciar_trabajo,
                                             initargs=(self.bloques, ponderacion, regla, tolerancias))
        else:
            _iniciar_trabajo(self.bloques, ponderacion, regla, tolerancias)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.cerrar()

    def cerrar(self):
        if self._pool is not None:
            self._pool.shutdown()
            self._pool = None

    def evaluar(self, pedidos):
        """`pedidos`: lista de (índice de bloque, theta, ParametrosGas).

        Devuelve la lista de residuos de cada pedido (None si la simulación falla).
        """
        args = [(i, theta, gas.kla, gas.ganancia) for i, theta, gas in pedidos]
        if self._pool is None:
            return [_tarea(a) for a in args]
        return list(self._pool.map(_tarea, args, chunksize=1))

    def residuos(self, theta, gas, por_bloque=False):
        r = self.evaluar([(i, theta, gas) for i in range(len(self.bloques))])
        r = [x if x is not None else np.full(n, _FALLA) for x, n in zip(r, self.tamanos)]
        return r if por_bloque else np.concatenate(r)


class Espacio:
    """Parámetros libres en escala logarítmica sobre un vector base.

    `nombres` puede mezclar parámetros químicos (`modelo.PARAMETROS`) y de gas
    (`kLa`, `ganancia`). Los demás quedan fijos en `theta` y `gas`.
    """

    def __init__(self, nombres, theta, gas):
        desconocidos = set(nombres) - set(PARAMETROS) - set(PARAMETROS_GAS)
        if desconocidos:
            raise ValueError(f"Parámetros desconocidos: {sorted(desconocidos)}")
        self.nombres, self.theta, self.gas = list(nombres), dict(theta), gas

    def valores(self, theta=None, gas=None):
        theta, gas = theta or self.theta, gas or self.gas
        todo = {**theta, "kLa": gas.kla, "ganancia": gas.ganancia}
        return np.array([todo[k] for k in self.nombres], float)

    def armar(self, x):
        v = dict(zip(self.nombres, np.exp(np.asarray(x, float))))
        theta = {**self.theta, **{k: v[k] for k in self.nombres if k in PARAMETROS}}
        gas = capa_gas.ParametrosGas(v.get("kLa", self.gas.kla), v.get("ganancia", self.gas.ganancia))
        return theta, gas

    def afecta(self, j, bloque):
        """Un parámetro de gas no cambia un bloque sin CO₂."""
        return self.nombres[j] in PARAMETROS or bloque.co2 is not None


def jacobiano(evaluador, espacio, x, base=None, paso=1e-3, cotas=None, centrado=False,
              gas_estructural=False):
    """Jacobiano de los residuos respecto de ln(parámetro), por diferencias finitas.

    Paso h_j = paso · max(1, |x_j|), como `least_squares(diff_step=paso)`.
    Por defecto, diferencias hacia adelante (hacia atrás si x_j + h_j supera la
    cota superior), como en el optimizador de las calibraciones. Con
    `centrado=True`, diferencias centrales [r(x + h) − r(x − h)]/(2h), de error
    O(h²); si un lado sale de las cotas se usa el otro lado. Con
    `gas_estructural=True`, las filas químicas de las columnas de kLa y ganancia
    son cero exacto: el CO₂ disuelto y la emisión se integran junto con la
    química pero no la modifican (`modelo.integrar`), así que una diferencia ahí
    es solo ruido del integrador. Las filas de CO₂ se siguen calculando con la
    integración completa, que recalcula la química en cada evaluación.

    Todas las evaluaciones (parámetros × bloques × lados) se reparten entre los
    procesos. Devuelve (J, base, fallas), con `base` los residuos por bloque en x.
    """
    x = np.asarray(x, float)
    theta, gas = espacio.armar(x)
    if base is None:
        base = evaluador.residuos(theta, gas, por_bloque=True)
    pasos = paso * np.maximum(1., np.abs(x))
    lo, hi = (np.full(len(x), -np.inf), np.full(len(x), np.inf)) if cotas is None else cotas
    if centrado:
        arriba = np.where(x + pasos <= hi, pasos, 0.)
        abajo = np.where(x - pasos >= lo, -pasos, 0.)
    else:
        arriba = np.where(x + pasos > hi, -pasos, pasos)
        abajo = np.zeros(len(x))
    pedidos, destino = [], []
    for j in range(len(x)):
        for lado, h in (("+", arriba[j]), ("-", abajo[j])):
            if h == 0.:
                continue
            xj = x.copy()
            xj[j] += h
            tj, gj = espacio.armar(xj)
            for i, b in enumerate(evaluador.bloques):
                if espacio.afecta(j, b):
                    pedidos.append((i, tj, gj))
                    destino.append((i, j, lado))
    resultados = evaluador.evaluar(pedidos)
    bordes = np.r_[0, np.cumsum(evaluador.tamanos)]
    evaluado = {}
    fallas = 0
    for (i, j, lado), r in zip(destino, resultados):
        if r is None:
            fallas += 1
        evaluado[i, j, lado] = r
    J = np.zeros((bordes[-1], len(x)))
    for i, b in enumerate(evaluador.bloques):
        for j in range(len(x)):
            if not espacio.afecta(j, b) or arriba[j] == abajo[j]:
                continue
            mas = evaluado.get((i, j, "+"), base[i]) if arriba[j] != 0. else base[i]
            menos = evaluado.get((i, j, "-"), base[i]) if abajo[j] != 0. else base[i]
            if mas is None or menos is None:
                continue
            d = (mas - menos) / (arriba[j] - abajo[j])
            if gas_estructural and espacio.nombres[j] in PARAMETROS_GAS:
                d[:tamanos(b)[0]] = 0.
            J[bordes[i]:bordes[i + 1], j] = d
    return J, base, fallas


def ajustar_bloques(evaluador, espacio, cotas, inicios, opciones, verbose=True):
    """Mínimos cuadrados acotados en ln(parámetro), con Jacobiano en paralelo.

    `cotas`: {nombre: (mínimo, máximo)}. `inicios`: {etiqueta: vector de
    valores físicos en el orden de `espacio.nombres`}; cada inicio se recorta a
    las cotas. `opciones`: max_nfev, diff_step, ftol, xtol, gtol.

    Devuelve un dict con `theta`, `gas`, `x` (ln del óptimo), `J` y `r` en el
    óptimo y `corridas` (una fila por inicio).
    """
    lo, hi = np.log(np.array([cotas[k] for k in espacio.nombres], float)).T
    cache = {}

    def evaluar(x):
        clave = np.asarray(x, float).tobytes()
        if clave not in cache:
            cache.clear()
            cache[clave] = evaluador.residuos(*espacio.armar(x), por_bloque=True)
        return cache[clave]

    contador = dict(fun=0, jac=0)

    def fun(x):
        contador["fun"] += 1
        return np.concatenate(evaluar(x))

    def jac(x):
        contador["jac"] += 1
        J, _, fallas = jacobiano(evaluador, espacio, x, evaluar(x), opciones["diff_step"], (lo, hi))
        if verbose and contador["jac"] % 10 == 0:
            r = fun(x)
            print(f"  iteración {contador['jac']}: objetivo = {float(r @ r):.6g}"
                  + (f", fallas en el Jacobiano = {fallas}" if fallas else ""), flush=True)
        return J

    corridas, mejores = [], []
    for etiqueta, valores in inicios.items():
        x0 = np.clip(np.log(np.asarray(valores, float)), lo + 1e-9, hi - 1e-9)
        contador.update(fun=0, jac=0)
        sol = least_squares(fun, x0, jac=jac, bounds=(lo, hi), max_nfev=opciones["max_nfev"],
                            ftol=opciones["ftol"], xtol=opciones["xtol"], gtol=opciones["gtol"])
        en_cota = [k for k, v, a, b in zip(espacio.nombres, sol.x, lo, hi)
                   if np.isclose(v, a, atol=1e-6) or np.isclose(v, b, atol=1e-6)]
        corridas.append(dict(inicio=etiqueta, objetivo=float(sol.fun @ sol.fun), evaluaciones=contador["fun"],
                             jacobianos=contador["jac"], estado=sol.status, mensaje=sol.message,
                             en_cota=", ".join(en_cota)))
        mejores.append(sol)
        if verbose:
            print(f"Inicio {etiqueta}: objetivo = {corridas[-1]['objetivo']:.6g}, "
                  f"{contador['jac']} iteraciones, {sol.message}", flush=True)
    k = int(np.argmin([c["objetivo"] for c in corridas]))
    sol = mejores[k]
    theta, gas = espacio.armar(sol.x)
    J, base, _ = jacobiano(evaluador, espacio, sol.x, evaluar(sol.x), opciones["diff_step"], (lo, hi))
    return dict(theta=theta, gas=gas, x=sol.x, J=J, r=np.concatenate(base),
                corridas=pd.DataFrame(corridas), mejor=corridas[k]["inicio"])


def covarianza_log(J, r):
    """Covarianza aproximada de ln(parámetro): s²·(JᵀJ)⁻¹, con s² = rᵀr/(n − p).

    Aproximación lineal local (matriz de información de Fisher). Devuelve
    (covarianza, s²).
    """
    n, p = J.shape
    s2 = float(r @ r) / max(n - p, 1)
    return s2 * np.linalg.pinv(J.T @ J), s2


def pesos_co2(residuos, ancho=.5):
    """Peso de cada serie de CO₂ con residuos autocorrelacionados.

    `residuos`: {lote: Series de (predicho − medido) indexada por el fin de
    ventana}. Por lote: σ = raíz del error cuadrático medio; ρ = autocorrelación
    de rezago 1 entre ventanas contiguas; n_eff = n·(1 − ρ)/(1 + ρ) (modelo
    AR(1), Zięba 2010, ec. 15), acotado a [1, n]. El peso
    √(n_eff/n)/σ hace que la serie aporte del orden de n_eff residuos
    estandarizados al objetivo.
    """
    filas = {}
    for lab, e in residuos.items():
        e = e.dropna()
        t, v = e.index.to_numpy(float), e.to_numpy(float)
        contiguas = np.isclose(np.diff(t), ancho)
        a, b = v[:-1][contiguas], v[1:][contiguas]
        rho = float(np.corrcoef(a, b)[0, 1]) if len(a) > 2 else 0.
        n = len(v)
        n_eff = float(np.clip(n * (1 - rho) / (1 + rho), 1., n)) if rho > 0 else float(n)
        sigma_ = float(np.sqrt(np.mean(v * v)))
        filas[lab] = dict(n=n, sigma=sigma_, rho=rho, n_eff=n_eff, peso=np.sqrt(n_eff / n) / sigma_)
    return pd.DataFrame(filas).T
