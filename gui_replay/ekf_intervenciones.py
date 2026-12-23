"""EKF en línea que excluye el CO₂ de las intervenciones registradas. EXPERIMENTAL.

Hereda de `EKFEnLinea`, que queda como referencia. Solo cambia qué lecturas
entran a la media de cada ventana, cuándo esa ventana es válida y, con la
estrategia "mismos_intervalos", en qué tramos se acumula la emisión predicha
(`fermentacion.intervenciones`). Sin intervenciones el resultado es idéntico.
"""
from __future__ import annotations

import numpy as np

from ekf_en_linea import EKFEnLinea
from fermentacion import intervenciones as iv


class EKFConIntervenciones(EKFEnLinea):
    def __init__(self, info, ajustes, opciones):
        super().__init__(info, ajustes)
        self.opciones = opciones
        self.exclusiones = []               # tramos (inicio, fin] en h
        original = self.prediccion
        self.prediccion = iv.PrediccionEnmascarada(original.lote, original.theta, original.gas,
                                                   original.regla, original.config)
        self._factor = 1.

    def agregar_intervencion(self, inicio_s, duracion_s):
        """Pulsación del botón, cuando ocurre. No altera ventanas ya cerradas: si
        llegara tarde, solo vale desde la última ventana calculada."""
        inicio, fin = max(float(inicio_s) / 3600., self.t), (float(inicio_s) + float(duracion_s)) / 3600.
        if fin > inicio:
            self.exclusiones = iv.unir_tramos([*self.exclusiones, (inicio, fin)])

    def flujo_medio(self, fin):
        cc = self.ajustes.co2_ventanas
        inicio = fin - cc["ventana_h"]
        activas = [(a, b) for a, b in self.exclusiones if a < fin and b > inicio]
        self.exclusiones = [(a, b) for a, b in self.exclusiones if b > fin]
        self.prediccion.utiles, self._factor = None, 1.
        h, q = self._co2                    # antes de que la clase base descarte la ventana
        flujo, lecturas, valida = super().flujo_medio(fin)
        self.detalle_ventana = dict(cobertura=1., excluidas=0, minutos_excluidos=0.,
                                    motivo="" if valida else "adquisición")
        if activas:
            # Misma asignación de lecturas a ventanas que `datos._ventanas_co2`.
            dentro = np.ceil(h / cc["ventana_h"] - 1e-10) == round(fin / cc["ventana_h"])
            v = iv.evaluar_ventana(h[dentro], q[dentro], fin, activas, cc, self.opciones.cobertura_min)
            flujo, lecturas, valida = v.flujo, v.lecturas, v.valida
            self.detalle_ventana = dict(cobertura=v.cobertura, excluidas=v.excluidas,
                                        minutos_excluidos=v.minutos_excluidos, motivo=v.motivo)
            if self.opciones.observacion == "mismos_intervalos" and v.utiles:
                self.prediccion.utiles = v.utiles
                self._factor = cc["ventana_h"] / sum(b - a for a, b in v.utiles)
        return flujo, lecturas, valida

    def _antes_de_corregir(self):
        if self._factor != 1.:
            iv.normalizar_emision(self.ventana, self._factor)
            self.emision_modelo *= self._factor
