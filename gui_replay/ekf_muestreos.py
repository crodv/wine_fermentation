"""EKF del replay con muestreos de duración libre (Iniciar / Finalizar).

Usa `EKFConIntervenciones` tal cual; solo convierte pulsaciones en exclusiones.
Al cerrar cada ventana aplica las pulsaciones ocurridas hasta ese cierre. Si el
muestreo sigue activo, la exclusión está abierta: el filtro no sabe cuándo
terminará. Los estados se siguen propagando igual, haya o no corrección.
"""
from __future__ import annotations

from ekf_intervenciones import EKFConIntervenciones
from fermentacion import intervenciones as iv
from muestreos import RegistroMuestreos


class EKFConMuestreos(EKFConIntervenciones):
    def __init__(self, info, ajustes, muestreo):
        super().__init__(info, ajustes, muestreo.ekf)
        self.registro = RegistroMuestreos(muestreo.recuperacion_s)
        self._eventos = []              # pulsaciones recibidas y aún no aplicadas

    def agregar_evento(self, tipo, segundo):
        """Pulsación del botón, en segundos desde la inoculación."""
        self._eventos.append((float(segundo), tipo))

    def flujo_medio(self, fin):
        limite = 3600. * fin + 1e-6
        ocurridos = sorted((e for e in self._eventos if e[0] <= limite), key=lambda e: e[0])
        self._eventos = [e for e in self._eventos if e[0] > limite]
        for segundo, tipo in ocurridos:
            self.registro.anotar(tipo, segundo)
        self.exclusiones = iv.unir_tramos(self.registro.tramos_h())
        return super().flujo_medio(fin)
