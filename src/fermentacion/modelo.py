"""Modelo G/F de Zenteno (2010) con cinco estados: X, N, G, F, E.

X es biomasa viable [g/L], N es YAN [g N/L], G y F son glucosa y fructosa [g/L]
y E es etanol [g/L]. Los parámetros se leen de un archivo de `configs/`; este
módulo no contiene valores calibrados.

Regla de crecimiento
--------------------
En la ecuación de Zenteno, la tasa de crecimiento depende solo del nitrógeno.
Sin una regla adicional, la levadura seguiría creciendo sin azúcar. El
crecimiento consume los dos azúcares a la vez: μ/Y_XG de glucosa y μ/Y_XF de
fructosa por unidad de biomasa.

- ``"alguno"`` (regla vigente): el crecimiento sigue mientras quede glucosa o
  fructosa. Si se agota uno, el azúcar restante paga todo el requerimiento,
  μ·(1/Y_XG + 1/Y_XF), de modo que el rendimiento de biomasa sobre azúcar no
  cambia.
- ``"alguno_16_3"``: la implementación de la calibración 16_3. El crecimiento
  sigue mientras quede algún azúcar, pero al agotarse uno solo se descuenta la
  parte del otro (μ/Y_XF o μ/Y_XG). Se conserva para reproducir y comparar la
  calibración 16_3.

En las dos reglas, cada azúcar se integra hasta que llega exactamente a cero
(detección de eventos) y desde ahí queda fijo en cero.

Estados adicionales
-------------------
`integrar` y `simular` aceptan estados adicionales que dependen de la química
pero no la modifican (por ejemplo, el CO₂ disuelto de `gas.py`). Se integran
junto con X, N, G, F y E, con el mismo integrador y los mismos eventos.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

ESTADOS = ("X", "N", "G", "F", "E")
PARAMETROS = ("mu0", "betaG0", "betaF0", "Kn0", "Kg0", "Kf0", "Kig0", "Kie0",
              "Kd0", "Yxn", "Yxg", "Yxf", "Yeg", "Yef", "m0")
REGLAS = ("alguno", "alguno_16_3")

# Energías de activación [J/mol] y constantes de muerte, de Zenteno (2010) y
# Boulton (1979). Son los valores por omisión: si el archivo de parámetros trae
# `constantes_fijas`, `cargar_parametros` los agrega a theta y `tasas` usa esos.
R_GAS = 8.314
EAC = 59453.        # crecimiento, referencia 300 K
EAFE = 11000.       # producción de etanol, referencia 296,15 K
EAK = 46055.        # constantes de saturación e inhibición, referencia 293,15 K
EAM = 37681.        # mantención, referencia 293,3 K
CDE = .0415         # efecto del etanol en la muerte [L/g]
ETD = 130000.       # muerte térmica, referencia 305,65 K
CONSTANTES_TERMICAS = dict(Eac=EAC, Eafe=EAFE, EaKn=EAK, EaKg=EAK, EaKf=EAK, EaKig=EAK,
                           EaKie=EAK, Eam=EAM, Cde=CDE, Etd=ETD)
CORTE_AZUCAR_MANTENCION = 1.   # g/L
_EPS = 1e-8

# Tolerancias de la integración de la calibración 16_3.
TOLERANCIAS = dict(method="LSODA", rtol=2e-6, atol=2e-8, max_step=.5)
_MINIMOS_ADMITIDOS = np.array([1e-6, 1e-6, 1e-4, 1e-4, 1e-6])
# Un azúcar por debajo de este valor al comenzar un tramo se considera agotado.
# Sin crecimiento, G y F decaen exponencialmente y nunca cruzan cero; valores
# como 1e-140 g/L harían fallar la detección del evento.
AZUCAR_AGOTADO = 1e-12     # g/L


@dataclass(frozen=True)
class Lote:
    """Entradas de un lote: tiempos, temperatura, pulsos de YAN e iniciales.

    `pulsos` es una tupla de pares (hora, dosis en g N/L). `observaciones`
    guarda las mediciones en la malla `tiempo` (NaN donde no hay muestra).

    Opciones exploratorias, apagadas por omisión (el modelo vigente no cambia):

    - `latencia_h`: horas desde el inicio durante las que la levadura no
      crece, no consume ni produce (todas las tasas en cero).
    - `yan_no_asimilable`: YAN [g N/L] que la levadura no puede usar; el
      crecimiento ve max(N − yan_no_asimilable, 0).
    """
    medio: str
    nombre: str
    tiempo: np.ndarray
    temperatura_c: np.ndarray
    pulsos: tuple
    observaciones: dict
    iniciales: dict
    latencia_h: float = 0.
    yan_no_asimilable: float = 0.

    def temperatura(self, t):
        return float(np.interp(float(t), self.tiempo, self.temperatura_c))

    @property
    def fin_latencia(self):
        return float(self.tiempo[0]) + float(self.latencia_h)

    def activo(self, t):
        """La levadura está activa desde el fin de la latencia."""
        return self.latencia_h <= 0. or float(t) >= self.fin_latencia

    def yan_asimilable(self, n):
        return max(float(n) - float(self.yan_no_asimilable), 0.)


def cargar_parametros(ruta):
    """Lee la química y la regla de crecimiento de un archivo de `configs/`.

    Devuelve (theta, regla). Un vector de inicio sin regla devuelve regla None.
    Las constantes térmicas de `constantes_fijas` (claves de
    `CONSTANTES_TERMICAS`) se agregan a theta; las que falten toman el valor
    por omisión del módulo.
    """
    datos = json.loads(Path(ruta).read_text(encoding="utf-8"))
    theta = {k: float(datos["quimica"][k]) for k in PARAMETROS}
    fijas = datos.get("constantes_fijas", {})
    theta.update({k: float(fijas[k]) for k in CONSTANTES_TERMICAS if k in fijas})
    return theta, datos.get("regla_crecimiento", {}).get("valor")


def _arrhenius(ea, tk, referencia):
    return math.exp(ea * (tk - referencia) / (referencia * R_GAS * tk))


def tasas(theta, temperatura_c, x, n, g, f, e):
    """Tasas específicas a una temperatura y un estado dados."""
    x, n, g, f, e = (max(float(v), 0.) for v in (x, n, g, f, e))
    tk = float(temperatura_c) + 273.15
    c = {k: theta.get(k, v) for k, v in CONSTANTES_TERMICAS.items()}
    a_mu = _arrhenius(c["Eac"], tk, 300.)
    a_beta = _arrhenius(c["Eafe"], tk, 296.15)
    a_k = {k: _arrhenius(c["Ea" + k], tk, 293.15) for k in ("Kn", "Kg", "Kf", "Kig", "Kie")}
    kn, kg, kf = theta["Kn0"] * a_k["Kn"], theta["Kg0"] * a_k["Kg"], theta["Kf0"] * a_k["Kf"]
    # El +_EPS dentro de las inhibiciones se conserva para reproducir la 16_3.
    kig, kie = theta["Kig0"] * (a_k["Kig"] + _EPS), theta["Kie0"] * (a_k["Kie"] + _EPS)
    mu = theta["mu0"] * a_mu * n / (n + kn + _EPS)
    beta_g = theta["betaG0"] * a_beta * g / (g + kg + _EPS) * (kie / (e + kie))
    beta_f = (theta["betaF0"] * a_beta * f / (f + kf + _EPS)
              * (kig / (g + kig)) * (kie / (e + kie)))
    mantencion = theta["m0"] * _arrhenius(c["Eam"], tk, 293.3)
    t_muerte = -.0001 * e**3 + .0049 * e**2 - .1279 * e + 315.89
    kd = (theta["Kd0"] * math.exp(c["Cde"] * e + c["Etd"] * (tk - 305.65) / (305.65 * R_GAS * tk))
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
    if not lote.activo(t):
        return np.zeros(5)
    x, n, g, f, e = (max(float(v), 0.) for v in y)
    q = tasas(theta, lote.temperatura(t), x, lote.yan_asimilable(n), g, f, e)
    mu, bg, bf = q["mu"], q["beta_g"], q["beta_f"]
    m = q["mantencion"] * q["disponibilidad_mantencion"]
    # Balance base de Zenteno: el crecimiento consume los dos azúcares.
    # El orden de las operaciones es el de la implementación 16_3, para
    # reproducirla bit a bit.
    d = np.array([(mu - q["kd"]) * x, -mu / theta["Yxn"] * x,
                  -(mu / theta["Yxg"] + bg / theta["Yeg"] + m * g / q["azucar"]) * x,
                  -(mu / theta["Yxf"] + bf / theta["Yef"] + m * f / q["azucar"]) * x,
                  (bg + bf) * x])
    hay_g, hay_f = y[2] > 0, y[3] > 0
    crecimiento = mu * x
    if not hay_azucar(y):                # sin azúcar no hay crecimiento
        d[0] -= crecimiento
        d[1] += crecimiento / theta["Yxn"]
    elif regla == "alguno":              # un azúcar agotado: el otro paga todo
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
            fisico[list(activos)] = np.maximum(fisico[list(activos)], np.finfo(float).tiny)
            fisico[congelados] = 0.
            if extra is None:
                d = derivadas(t, fisico, theta, lote, regla)
            else:
                d = np.r_[derivadas(t, fisico[:5], theta, lote, regla), extra(t, fisico)]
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
    np.testing.assert_array_equal(t, t_eval)
    return v


def simular(lote, theta, regla="alguno", extra=None, iniciales_extra=(), tolerancias=None):
    """Simula un lote en su malla `tiempo`, con los pulsos de YAN como saltos.

    Una muestra que coincide con un pulso se evalúa antes de añadir la dosis.
    Devuelve un DataFrame con X, N, G, F, E y GF. `attrs["saltos"]` guarda el
    estado antes y después de cada pulso. Con `extra` (ver `integrar`), los
    estados adicionales parten de `iniciales_extra` y se devuelven como
    columnas `extra_0`, `extra_1`, ... `tolerancias` reemplaza entradas de
    `TOLERANCIAS` (por ejemplo rtol y atol más estrictos para derivadas
    numéricas); por defecto se usan las de la calibración.
    """
    tiempos = np.asarray(lote.tiempo, float)
    eventos = {}
    for tp, dosis in lote.pulsos:
        if not (tp > tiempos[0] and dosis >= 0):
            raise ValueError("Los pulsos deben ser posteriores al inicio y no negativos")
        if tp <= tiempos[-1]:
            eventos[float(tp)] = eventos.get(float(tp), 0.) + float(dosis)
    estado = np.r_[[lote.iniciales[s] for s in ESTADOS], iniciales_extra].astype(float)
    columnas = list(ESTADOS) + [f"extra_{i}" for i in range(len(iniciales_extra))]
    registros = {float(tiempos[0]): estado.copy()}
    ahora = float(tiempos[0])
    saltos = []
    # El fin de la latencia es una discontinuidad de las tasas: se integra por tramos.
    cortes = {lote.fin_latencia} if tiempos[0] < lote.fin_latencia < tiempos[-1] else set()
    for fin in sorted({float(tiempos[-1]), *eventos, *cortes}):
        pedidos = np.unique(np.r_[tiempos[(tiempos > ahora) & (tiempos <= fin)], fin])
        v = integrar(theta, lote, regla, ahora, fin, estado, pedidos, extra, tolerancias)
        if not np.isfinite(v).all() or np.any(v[:5].min(axis=1) < -_MINIMOS_ADMITIDOS):
            raise RuntimeError(f"Integración química inválida en {lote.nombre}")
        registros.update({float(t): y.copy() for t, y in zip(pedidos, v.T)})
        estado = v[:, -1].copy()
        ahora = fin
        if fin in eventos:
            antes = estado.copy()
            estado[1] += eventos[fin]
            saltos.append(dict(t=fin, dosis=eventos[fin], antes=antes, despues=estado.copy()))
    tabla = pd.DataFrame(np.maximum(np.vstack([registros[float(t)] for t in tiempos]), 0),
                         index=tiempos, columns=columnas)
    tabla["GF"] = tabla.G + tabla.F
    tabla.attrs["saltos"] = saltos
    return tabla


def con_saltos(tabla):
    """Agrega los puntos antes y después de cada pulso, para graficar el escalón."""
    filas, tiempos = [], []
    for s in tabla.attrs["saltos"]:
        if s["t"] not in tabla.index:
            filas.append(s["antes"])
            tiempos.append(s["t"])
        filas.append(s["despues"])
        tiempos.append(s["t"])
    if not filas:
        return tabla
    columnas = [c for c in tabla.columns if c != "GF"][:len(filas[0])]
    puntos = pd.DataFrame(filas, index=tiempos, columns=columnas)
    puntos["GF"] = puntos.G + puntos.F
    return pd.concat([tabla, puntos.reindex(columns=tabla.columns)]).sort_index(kind="stable")
