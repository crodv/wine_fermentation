"""Procesamiento de temperatura y caudal para el filtro en línea."""
from collections import deque
from statistics import median

import numpy as np
import pandas as pd


class MedianaCausal:
    """Mediana de lecturas en (t-ancho, t], reiniciada después de un hueco."""

    def __init__(self, minutos, hueco_min):
        self.ancho = 60 * minutos
        self.hueco = 60 * hueco_min
        self.historial = deque()

    def leer(self, t, q):
        if self.historial and t <= self.historial[-1][0]:
            raise ValueError("Las lecturas deben llegar en orden cronológico.")
        if self.historial and t - self.historial[-1][0] > self.hueco:
            self.historial.clear()
        while self.historial and self.historial[0][0] <= t - self.ancho:
            self.historial.popleft()
        self.historial.append((t, q))
        return median(valor for _, valor in self.historial)


def _tramos(mascara):
    bordes = np.diff(np.r_[False, np.asarray(mascara, bool), False].astype(int))
    return list(zip(np.flatnonzero(bordes == 1), np.flatnonzero(bordes == -1)))


def _rellenar_huecos_cortos(serie, max_muestras):
    resultado = serie.copy()
    candidato = serie.interpolate(method="time", limit_area="inside")
    for a, b in _tramos(serie.isna().to_numpy()):
        if b - a <= max_muestras and a > 0 and b < len(serie):
            resultado.iloc[a:b] = candidato.iloc[a:b]
    return resultado


def temperatura_filtrada(registro, t0, cfg):
    """Temperatura de entrada del modelo.

    `registro` tiene `timestamp` (UTC), `T` y `SP`. Mediana por minuto, huecos
    cortos interpolados y, por tramo continuo, mediana y media centradas.
    """
    minuto = registro.set_index("timestamp")[["T", "SP"]].resample("1min").median()
    minuto["T"] = _rellenar_huecos_cortos(minuto["T"], cfg["huecos_max_min"])
    salida = pd.DataFrame(index=minuto.index)
    salida["cruda_1min"] = minuto["T"]
    salida["filtrada"] = np.nan
    for a, b in _tramos(minuto["T"].notna()):
        tramo = minuto["T"].iloc[a:b]
        filtrado = (tramo.rolling(cfg["mediana"], center=True, min_periods=1).median()
                    .rolling(cfg["media"], center=True, min_periods=1).mean())
        salida.iloc[a:b, salida.columns.get_loc("filtrada")] = filtrado.to_numpy()
    salida["SP"] = minuto.SP
    salida["time_h"] = (salida.index - t0).total_seconds() / 3600.
    return salida


def _factor_masa_co2(cc, instrumento):
    """SCCM → g CO₂/h."""
    return 44.0095 * 60 * instrumento["co2_correction_factor"] / (1000 * cc["volumen_molar_L_mol"])


def _ventanas_co2(horas, flujo, horizonte, cc):
    """Medias de ventanas (fin − ancho, fin] hasta el horizonte, con su validez."""
    ancho = cc["ventana_h"]
    datos = pd.DataFrame(dict(h=np.asarray(horas, float), flujo=np.asarray(flujo, float)))
    datos = datos.loc[datos.h.gt(0)].sort_values("h", kind="stable")
    datos["ventana"] = np.ceil(datos.h / ancho - 1e-10).astype(int)
    grupos = dict(tuple(datos.groupby("ventana")))
    fines = np.arange(ancho, horizonte + 1e-9, ancho)
    filas = []
    for fin in fines:
        ventana = grupos.get(int(round(fin / ancho)))
        if ventana is None:
            filas.append((np.nan, 0, False))
            continue
        huecos = np.diff(np.r_[fin - ancho, ventana.h, fin])
        valida = len(ventana) >= cc["lecturas_min"] and huecos.max() <= cc["hueco_max_h"] + 1e-10
        filas.append((ventana.flujo.mean(), len(ventana), bool(valida)))
    return pd.DataFrame(filas, columns=["flujo", "lecturas", "valida"], index=pd.Index(fines, name="fin_h"))
