"""Muestreos registrados con un botón de dos estados: Iniciar y Finalizar.

Todo aquí se arma con pulsaciones ya ocurridas. Mientras un muestreo está
activo no existe hora de término: su exclusión queda abierta. Al finalizar se
excluye además la recuperación, que es un tiempo fijo conocido.

`RegistroMuestreos` lo usan la GUI (para mostrar) y el proceso del EKF (para
excluir), cada uno con las pulsaciones que ha recibido. `OperadorSimulado` es el
único que conoce el programa del replay y entrega cada pulsación a su hora.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from fermentacion import intervenciones as iv

INICIO, FIN = "inicio", "fin"


@dataclass(frozen=True)
class AjustesMuestreo:
    ekf: iv.AjustesIntervenciones       # cobertura mínima y estrategia de observación
    recuperacion_s: float
    aviso_s: float

    def __post_init__(self):
        if self.recuperacion_s < 0. or self.aviso_s <= 0.:
            raise ValueError("recuperacion_min no puede ser negativa y aviso_min debe ser positivo")


def cargar_ajustes(ruta):
    c = json.loads(Path(ruta).read_text(encoding="utf-8"))
    return AjustesMuestreo(iv.cargar_ajustes(ruta), 60. * c["recuperacion_min"], 60. * c["aviso_min"])


class RegistroMuestreos:
    """Muestreos de un fermentador. Los tiempos van en segundos."""

    def __init__(self, recuperacion_s):
        self.recuperacion_s = float(recuperacion_s)
        self.lista = []                 # dict(inicio, fin, origen); fin = None si sigue activo

    @property
    def activo(self):
        return self.lista[-1] if self.lista and self.lista[-1]["fin"] is None else None

    def anotar(self, tipo, segundo, origen="manual"):
        """Aplica una pulsación. Devuelve False si no corresponde al estado actual.

        Una pulsación simulada no finaliza un muestreo que inició la persona.
        """
        activo = self.activo
        if tipo == INICIO:
            if activo:
                return False
            self.lista.append(dict(inicio=float(segundo), fin=None, origen=origen))
            return True
        if tipo != FIN:
            raise ValueError(f"evento desconocido: {tipo}")
        if not activo or (origen == "simulado" and activo["origen"] != "simulado"):
            return False
        activo["fin"] = max(float(segundo), activo["inicio"])
        return True

    def tramos_h(self, origen_s=0.):
        """Exclusiones (inicio, fin] en horas desde `origen_s`; abiertas si siguen activas."""
        return [((m["inicio"] - origen_s) / 3600.,
                 float("inf") if m["fin"] is None else (m["fin"] + self.recuperacion_s - origen_s) / 3600.)
                for m in self.lista]

    def estado(self, ahora):
        """(fase, segundos): "activo" y lo transcurrido, "recuperacion" y lo que falta, o "libre"."""
        if self.activo:
            return "activo", max(0., ahora - self.activo["inicio"])
        if self.lista and ahora < self.lista[-1]["fin"] + self.recuperacion_s:
            return "recuperacion", self.lista[-1]["fin"] + self.recuperacion_s - ahora
        return "libre", 0.


class OperadorSimulado:
    """Pulsa el botón durante el replay. `programa`: {fermentador: [(segundo, tipo), ...]}."""

    def __init__(self, programa):
        self._programa = {f: sorted(p, key=lambda e: e[0]) for f, p in programa.items()}

    def pulsaciones(self, fermentador, desde, hasta):
        """Las que ocurren en (desde, hasta], con el reloj ya en `hasta`."""
        return [e for e in self._programa.get(fermentador, ()) if desde < e[0] <= hasta]

    def proxima(self, desde):
        """Hora de la próxima pulsación. Solo detiene ahí el paso del reloj, para que
        la GUI muestre cada estado; no se informa ni a la GUI ni al EKF."""
        return min((s for p in self._programa.values() for s, _ in p if s > desde), default=None)
