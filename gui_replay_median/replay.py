"""Reloj simulado y lector de los respaldos CSV de la GUI.

El tiempo se maneja en segundos desde 1970 de la hora local, sin zona, igual que
los sellos de los respaldos. En cada paso, el replay entrega todas las filas
entre la hora anterior y la nueva, así que no se pierden lecturas a ninguna
velocidad.
"""
from __future__ import annotations

import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd

ORIGEN = dt.datetime(1970, 1, 1)
VELOCIDADES = {"x1": 1., "x2": 2., "x4": 4., "x6": 6., "x10": 10., "x60": 60.,
               "x300": 300., "x600": 600., "Máxima": None}
PASO_MAXIMA_S = 1800.       # avance por paso a velocidad máxima: una ventana de CO₂
SALTO_REAL_MAX_S = 2.       # si la pantalla se detiene, el replay se atrasa en vez de saltar


def a_segundos(momento):
    return (momento - ORIGEN).total_seconds()


def a_fecha(segundos):
    return ORIGEN + dt.timedelta(seconds=float(segundos))


class Reloj:
    """Hora simulada. `velocidad=None` avanza tanto como permita el EKF."""

    def __init__(self, inicio, fin, velocidad=60.):
        self.inicio, self.fin = a_segundos(inicio), a_segundos(fin)
        self.t = self.inicio
        self.velocidad = velocidad

    def ahora(self):
        return a_fecha(self.t)

    @property
    def terminado(self):
        return self.t >= self.fin

    def avanzar(self, segundos_reales):
        """Avanza y devuelve el intervalo (desde, hasta] recorrido."""
        desde = self.t
        paso = (PASO_MAXIMA_S if self.velocidad is None
                else self.velocidad * min(max(segundos_reales, 0.), SALTO_REAL_MAX_S))
        self.t = min(self.t + paso, self.fin)
        return desde, self.t


class FuenteCSV:
    """Respaldos `backup_global_co2.csv` y `backup_global_temperatura.csv` en memoria.

    `nutriciones`: {fermentador: [segundo, ...]}, la hora de cada una. Los
    respaldos no las registran; vienen de `lotes_replay.json`.
    """

    COLUMNAS = {
        "backup_global_co2.csv": ["flow_sccm", "flow_filt_sccm", "current_ma", "voltage", "status"],
        "backup_global_temperatura.csv": ["T", "SP", "banda", "cold", "hot", "nutricion_activa"],
    }

    def __init__(self, carpeta, nutriciones=None):
        carpeta, self._nutriciones = Path(carpeta), nutriciones or {}
        self._co2, self._temperatura = (self._leer(carpeta / n, c) for n, c in self.COLUMNAS.items())

    @staticmethod
    def _leer(ruta, columnas):
        tabla = pd.read_csv(ruta, usecols=["timestamp", "fermentador", *columnas])
        sello = pd.to_datetime(tabla.timestamp, format="%Y-%m-%d %H:%M:%S")
        tabla["s"] = (sello - pd.Timestamp(ORIGEN)).dt.total_seconds()
        salida = {}
        for fermentador, grupo in tabla.groupby("fermentador"):
            grupo = grupo.sort_values("s", kind="stable")
            salida[fermentador] = {c: grupo[c].to_numpy() for c in ["s", *columnas]}
        return salida

    @staticmethod
    def _tramo(serie, desde, hasta):
        i, j = np.searchsorted(serie["s"], [desde, hasta], side="right")
        return {c: v[i:j] for c, v in serie.items()}

    def co2(self, fermentador, desde, hasta):
        """Lecturas de CO₂ en (desde, hasta]."""
        return self._tramo(self._co2[fermentador], desde, hasta)

    def temperatura(self, fermentador, desde, hasta):
        """Lecturas de temperatura y del control en (desde, hasta]."""
        return self._tramo(self._temperatura[fermentador], desde, hasta)

    def nutriciones(self, fermentador, desde, hasta):
        """Hora de las nutriciones programadas en (desde, hasta]."""
        return [s for s in self._nutriciones.get(fermentador, ()) if desde < s <= hasta]
