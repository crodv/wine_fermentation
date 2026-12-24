"""EKF en línea con mediana móvil causal del CO₂ y estado que se puede guardar.

Hereda de `EKFEnLinea` sin cambiar ecuaciones. Cada lectura de caudal pasa por
`fermentacion.replay_mediana.MedianaCausal` (20 min) y el motor promedia la
salida en bloques de 30 min. Es el tratamiento de
`notebooks/EKF/ekf_mediana_co2_en_linea.source.ipynb`.

El motor solo recibe lecturas y eventos de volumen hasta el cierre que está
calculando y entrega una fila por cierre, como `replay_mediana.ejecutar`. Por eso
el estado guardado en un cierre no contiene nada posterior: para reanudar basta
volver a entregar las lecturas siguientes a ese cierre y la lista de eventos. Los
eventos van numerados y los que ya cambiaron el estado se descartan.
"""
from __future__ import annotations

import hashlib
import json
from collections import deque
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from ekf_en_linea import EKFEnLinea, cargar_ajustes
from fermentacion.replay_mediana import MedianaCausal


@dataclass(frozen=True)
class AjustesMediana:
    minutos: float
    hueco_min: float


def cargar_variante(carpeta_configs, parametros, ruta_variante=None):
    """(ajustes del EKF con el k_Q de esta variante, ajustes de la mediana)."""
    carpeta = Path(carpeta_configs)
    ajustes = cargar_ajustes(carpeta, parametros)
    variante = json.loads(Path(ruta_variante or carpeta / "ekf_mediana.json").read_text(encoding="utf-8"))
    tratamiento = json.loads((carpeta / variante["tratamiento_co2"]).read_text(encoding="utf-8"))
    if variante["k_Q"] is not None:
        ajustes = replace(ajustes, config=replace(ajustes.config, k_q=float(variante["k_Q"])))
    return ajustes, AjustesMediana(tratamiento["mediana_min"], tratamiento["reiniciar_hueco_min"])


def huella(ajustes, mediana):
    """Identifica todos los parámetros del cálculo, para no reanudar un estado con otros."""
    contenido = json.dumps([asdict(ajustes), asdict(mediana)], sort_keys=True, default=lambda x: np.asarray(x).tolist())
    return hashlib.sha256(contenido.encode()).hexdigest()[:16]


class EKFConMediana(EKFEnLinea):
    def __init__(self, info, ajustes, mediana):
        super().__init__(info, ajustes)
        self.mediana = MedianaCausal(mediana.minutos, mediana.hueco_min)
        self._ultima = dict(co2=-np.inf, temperatura=-np.inf)   # hora de la última lectura, s
        vacio = (np.zeros(0), np.zeros(0))
        self._espera = dict(co2=vacio, temperatura=vacio)       # recibidas, posteriores al último cierre
        self._eventos_en_espera = []

    def _nuevas(self, canal, segundos, valores):
        """Lecturas desde la inoculación, finitas y posteriores a la última usada."""
        s, x = np.asarray(segundos, float), np.asarray(valores, float)
        usar = (s >= 0.) & np.isfinite(x)
        s, x = s[usar], x[usar]
        if len(s):
            previo = np.maximum.accumulate(np.r_[self._ultima[canal], s])
            nueva = s > previo[:-1]
            s, x, self._ultima[canal] = s[nueva], x[nueva], float(previo[-1])
        return s, x

    def agregar_co2(self, segundos, flujo_sccm):
        """Caudal crudo en SCCM. La mediana se toma en SCCM y conserva su historial entre bloques."""
        s, q = self._nuevas("co2", segundos, flujo_sccm)
        super().agregar_co2(s, np.fromiter((self.mediana.leer(t, x) for t, x in zip(s.tolist(), q.tolist())), float))

    def agregar_temperatura(self, segundos, temperatura_c):
        super().agregar_temperatura(*self._nuevas("temperatura", segundos, temperatura_c))

    def procesar(self, t_h, co2, temperatura, eventos=()):
        """Recibe lo ocurrido hasta `t_h` y entrega un resultado por cada bloque que cierra.

        `eventos`: extracciones y nutriciones de `balance.ordenar`, en orden. Se pueden repetir
        los ya entregados. Lo posterior al último cierre queda en espera."""
        for canal, (s, x) in dict(co2=co2, temperatura=temperatura).items():
            a, b = self._espera[canal]
            self._espera[canal] = (np.r_[a, np.asarray(s, float)], np.r_[b, np.asarray(x, float)])
        conocidos = len(self.eventos) + len(self._eventos_en_espera)
        for e in eventos:
            if e["numero"] <= conocidos:
                continue
            if e["numero"] != conocidos + 1:
                raise ValueError(f"Falta el evento de volumen número {conocidos + 1}")
            self._eventos_en_espera.append(e)
            conocidos += 1
        while True:
            fin = (self.cierres + 1) * self.ajustes.config.ventana_h
            if fin > min(float(t_h), self.horizonte) + 1e-9:
                return
            while self._eventos_en_espera and self._eventos_en_espera[0]["t_h"] <= fin:
                self.agregar_evento(self._eventos_en_espera.pop(0))     # antes que el CO₂: definen su volumen
            for canal, agregar in (("temperatura", self.agregar_temperatura), ("co2", self.agregar_co2)):
                s, x = self._espera[canal]
                k = int(np.searchsorted(s, fin * 3600., side="right"))
                self._espera[canal] = (s[k:], x[k:])
                agregar(s[:k], x[:k])
            [resultado] = self.avanzar(fin)
            yield self._fila(resultado)

    def _fila(self, resultado):
        """Una fila por cierre: estado corregido, desviaciones y diagnóstico del CO₂."""
        estado, ventana = resultado["estados"].iloc[-1].to_dict(), resultado["ventana"]
        numero = {k: float(v) for k, v in estado.items()}
        numero.update(co2_medido=float(ventana["medido"]), co2_predicho=float(ventana["predicho"]),
                      co2_sin_ekf=float(ventana["sin_ekf"]), innovacion=float(ventana["innovacion"]),
                      S=float(ventana["S"]), NIS=float(ventana["NIS"]), volumen_L=float(ventana["volumen"]),
                      segundos_calculo=float(ventana["segundos_calculo"]))
        return dict(cierre=self.cierres, t_h=float(ventana["fin_h"]), lecturas=int(ventana["lecturas"]),
                    valida=int(ventana["valida"]), asimilada=int(ventana["asimilada"]), **numero)

    # ----- estado completo -----
    def estado(self):
        """Todo lo que el filtro recuerda entre cierres, en tipos de JSON (que conserva los float exactos)."""
        v = self.ventana
        return dict(
            t_h=float(self.t), cierres=self.cierres, ventanas_validas=[bool(x) for x in self.validas],
            media=v.media.tolist(), covarianza=v.P0.tolist(), mapa=v.mapa.tolist(), ruido=v.ruido.tolist(),
            modelo_sin_ekf=dict(z=self.z_modelo.tolist(), emision=float(self.emision_modelo)),
            eventos=list(self.eventos), azucar_inicial=float(self.prediccion.s0),
            mediana_co2=[[float(t), float(q)] for t, q in self.mediana.historial],
            co2_en_ventana=[x.tolist() for x in self._co2],
            temperatura=dict(segundos=self._temp[0].tolist(), grados=self._temp[1].tolist(),
                             ultima_filtrada=self._ultima_temperatura),
            ultima_lectura_s={k: x if np.isfinite(x) else None for k, x in self._ultima.items()})

    def restaurar(self, e):
        """Continúa desde `estado()`. La configuración del lote debe ser la misma."""
        v = self.ventana
        v.media, v.P0, v.mapa, v.ruido = (np.array(e[k], float) for k in ("media", "covarianza", "mapa", "ruido"))
        self.t, self.cierres = float(e["t_h"]), int(e["cierres"])
        self.validas = deque(e["ventanas_validas"], maxlen=self.validas.maxlen)
        self.z_modelo, self.emision_modelo = np.array(e["modelo_sin_ekf"]["z"], float), e["modelo_sin_ekf"]["emision"]
        self.eventos, self.prediccion.s0 = list(e["eventos"]), float(e["azucar_inicial"])
        self.aplicados = len(self.eventos)              # el estado se guarda con todos aplicados
        self.mediana.historial = deque((t, q) for t, q in e["mediana_co2"])
        self._co2 = [np.array(x, float) for x in e["co2_en_ventana"]]
        temperatura = e["temperatura"]
        self._temp = [np.array(temperatura[k], float) for k in ("segundos", "grados")]
        self._ultima_temperatura = temperatura["ultima_filtrada"]
        self._ultima = {k: -np.inf if x is None else x for k, x in e["ultima_lectura_s"].items()}
