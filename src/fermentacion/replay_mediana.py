"""Lecturas históricas para ensayar el EKF en línea con mediana causal de CO₂.

El notebook inyecta la clase del replay. No hay ecuaciones del EKF en este módulo.
"""
from collections import deque
from dataclasses import dataclass
from statistics import median

import numpy as np
import pandas as pd

from . import datos, ekf
from .datos_lab025_027 import preparar_lab025_027


class MedianaCausal:
    """Mediana de (t − ancho, t] en segundos, con memoria entre cierres."""

    def __init__(self, minutos, hueco_min):
        self.ancho = 60 * minutos
        self.hueco = 60 * hueco_min
        self.historial = deque()

    def leer(self, t, q):
        h = self.historial
        if h and t <= h[-1][0]:
            raise ValueError("La hora de cada lectura debe aumentar")
        if h and t - h[-1][0] > self.hueco:
            h.clear()
        while h and h[0][0] <= t - self.ancho:
            h.popleft()
        h.append((t, q))
        return median(x[1] for x in h)


@dataclass
class Registro:
    info: dict
    co2: tuple             # segundos, SCCM, volumen vigente en litros
    temperatura: tuple     # segundos, °C
    pulsos: tuple


def _respaldos(carpeta, mapa, origen, zona):
    canales = {}
    for nombre, valor in (("co2", "flow_sccm"), ("temperatura", "T")):
        tabla = pd.read_csv(carpeta / f"backup_global_{nombre}.csv",
                            usecols=["timestamp", "fermentador", valor]).dropna(subset=["timestamp"])
        tabla["timestamp"] = datos._a_utc(tabla.timestamp, zona)
        canales[nombre] = {k: g.sort_values("timestamp") for k, g in tabla.groupby("fermentador")}
    for lab, reactor in mapa.items():
        yield lab, origen[lab], canales["co2"][reactor], canales["temperatura"][reactor]


def _canales(raiz, cfg):
    zona = cfg["zona_horaria"]
    for lab, r in datos._registros_lab016_021(raiz, cfg["lab016_021"], zona).items():
        yield lab, r["t0"], r["co2"], r["temperatura"]
    m = datos._mediciones_lab022_024(raiz, cfg["lab022_024"])
    origen = {lab: datos._a_utc([t], zona)[0] for lab, t in m["inoculacion"].items()}
    yield from _respaldos(m["carpeta"], m["experimentos"].Fermentador, origen, zona)
    p = preparar_lab025_027(raiz)
    c = p["config"]
    carpeta = raiz / c["carpeta"] / c["carpeta_respaldos"]
    mapa = p["offline"].query("sample == 0").set_index("lab").Fermentador
    origen = {lab: p["inoculacion"][lab].tz_convert("UTC") for lab in c["lotes"]}
    yield from _respaldos(carpeta, mapa, origen, c["zona_horaria"])


def _serie(tabla, columna, t0, fin):
    s = (tabla.timestamp - t0).dt.total_seconds().to_numpy()
    x = tabla[columna].to_numpy(float)
    usar = (s >= 0) & (s <= fin * 3600) & np.isfinite(x)
    s, x = s[usar], x[usar]
    if not len(s) or np.any(np.diff(s) <= 0):
        raise ValueError(f"Registro vacío o fuera de orden en {columna} desde {t0}")
    return s, x


def registros(raiz, lotes):
    """Separar el archivo de reproducción de las observaciones de validación."""
    cfg = datos.cargar_config(raiz, "datos_validacion.json")
    resultado = {}
    for lab, t0, co2, temp in _canales(raiz, cfg):
        lv = lotes[lab]
        s, q = _serie(co2, "flow_sccm", t0, lv.horizonte)
        info = dict(lab=lab, inoculacion=t0, inicio_h=float(lv.lote.tiempo[0]),
                    horizonte_h=lv.horizonte, iniciales=dict(lv.lote.iniciales),
                    volumen_L=float(lv.volumen(0.)))
        resultado[lab] = Registro(info, (s, q, lv.volumen(s / 3600)),
                                  _serie(temp, "T", t0, lv.horizonte), lv.lote.pulsos)
    return resultado


def ejecutar(motor, ajustes, registro, minutos, hueco_min):
    """Entregar las lecturas hasta cada cierre y publicar una fila por cierre."""
    info = registro.info
    filtro = motor(info, ajustes)
    med = MedianaCausal(minutos, hueco_min) if minutos else None
    s, q, volumen = registro.co2
    st, temp = registro.temperatura
    i = j = 0
    ancho = ajustes.config.ventana_h
    estados, filas = [], []
    for numero in range(filtro.cierres + 1, int(np.floor(info["horizonte_h"] / ancho)) + 1):
        fin = numero * ancho
        k = np.searchsorted(s, fin * 3600, side="right")
        l = np.searchsorted(st, fin * 3600, side="right")
        filtro.agregar_temperatura(st[j:l], temp[j:l])
        # El volumen puede cambiar durante un mismo bloque. La mediana se toma
        # en SCCM y cada salida se convierte con el volumen de esa lectura.
        if k > i:
            limites = np.r_[i, i + 1 + np.flatnonzero(np.diff(volumen[i:k])), k]
            for a, b in zip(limites[:-1], limites[1:]):
                filtro.volumen = volumen[a]
                valores = q[a:b] if med is None else np.fromiter(
                    (med.leer(t, x) for t, x in zip(s[a:b], q[a:b])), float)
                filtro.agregar_co2(s[a:b], valores)
        i, j = k, l
        for hora, dosis in registro.pulsos:
            if filtro.t < hora <= fin:
                filtro.agregar_pulso(hora, dosis)
        cierre, = filtro.avanzar(fin)
        estados.append(cierre["estados"].iloc[[-1]])
        filas.append(cierre["ventana"])
    tabla = pd.DataFrame(filas).set_index("fin_h").drop(columns="segundos_calculo")
    return ekf.ResultadoEKF(pd.concat(estados), tabla)
