"""Datos y gestor de apoyo para las pruebas."""
import json
from pathlib import Path

import numpy as np

import armar_paquete
import balance
import replay
from ekf_mediana import EKFConMediana, cargar_variante

REPLAY = Path(__file__).resolve().parents[1]
RAIZ = REPLAY.parent
CONFIGS = dict(carpeta_configs=RAIZ / "configs", parametros=armar_paquete.parametros_calibracion().name,
               ruta_variante=REPLAY / "configs/ekf_mediana.json")
AJUSTES, MEDIANA = cargar_variante(**CONFIGS)
NUTRICION = AJUSTES_NUTRICION, RECETA = balance.cargar_nutricion(RAIZ / "configs", REPLAY / "configs/nutricion.json")
LIQUIDA = {**AJUSTES_NUTRICION, "modalidad": balance.LIQUIDA}
INICIALES = dict(X=5., N=.252, G=77.5, F=75.83, E=11.917524)
T0 = replay.a_segundos(replay.dt.datetime(2026, 11, 23, 17, 12))


class FuenteSimulada:
    """Mismas consultas que `replay.FuenteCSV`, con datos sintéticos en tres fermentadores."""

    def __init__(self, horas=6., nutricion_h=2.7, hueco=(3.6, 3.7)):
        self.datos = {}
        for i, f in enumerate(("F1", "F2", "F3")):
            azar = np.random.default_rng(i)
            s = T0 + np.arange(-1800., horas * 3600., 10.)
            h = (s - T0) / 3600.
            s = s[(h < hueco[0]) | (h > hueco[1])]
            q = np.round(6. + i + (s - T0) / 3600. + azar.normal(0., .5, len(s)), 4)
            st = T0 + np.arange(-1795., horas * 3600., 3.)
            t = np.round(16. + .8 * np.sin((st - T0) / 3000.) + azar.normal(0., .1, len(st)), 1)
            self.datos[f] = dict(co2=dict(s=s, flow_sccm=q), temperatura=dict(s=st, T=t))
        self.programadas = [T0 + round(3600. * nutricion_h)]

    def _tramo(self, serie, desde, hasta):
        i, j = np.searchsorted(serie["s"], [desde, hasta], side="right")
        return {c: v[i:j] for c, v in serie.items()}

    def co2(self, f, desde, hasta):
        return self._tramo(self.datos[f]["co2"], desde, hasta)

    def temperatura(self, f, desde, hasta):
        return self._tramo(self.datos[f]["temperatura"], desde, hasta)

    def nutriciones(self, f, desde, hasta):
        return [s for s in self.programadas if desde < s <= hasta]


class GestorDirecto:
    """Igual que `GestorEKF`, pero calcula en este proceso y al momento.

    `perder` simula un corte: los últimos cierres calculados no alcanzan a volver."""
    ventana_h = .5

    def __init__(self):
        self.motores, self.corridas, self.salida, self.errores = {}, {}, [], {}
        self.perder = False

    def iniciar(self, f, corrida, info, estado=None):
        self.corridas[f] = corrida
        self.motores[f] = EKFConMediana(info, AJUSTES, MEDIANA)
        if estado is not None:
            self.motores[f].restaurar(estado)

    def detener(self, f):
        self.motores.pop(f, None)
        self.salida = [x for x in self.salida if x[0] != f]     # el gestor real descarta por número de corrida

    def enviar(self, f, t_h, co2, temperatura, eventos=()):
        motor = self.motores[f]
        for fila in motor.procesar(t_h, co2, temperatura, eventos):
            self.salida.append((f, "cierre", (fila, json.dumps(motor.estado(), allow_nan=False))))

    def recoger(self):
        salida, self.salida = self.salida, []
        return [] if self.perder else salida

    def pendientes(self, f=None):
        return 0
