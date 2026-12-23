"""Fermentaciones en curso: une las lecturas, el EKF y los respaldos. No usa Tkinter.

La GUI llama a `alimentar` cuando avanza el reloj y a `recibir` en cada ciclo.
Iniciar, completar condiciones y recuperar siguen el mismo camino: se arranca el
EKF en la inoculación, o en el último cierre guardado, y se le entregan las
lecturas registradas desde ahí hasta la hora actual.

Las horas van en segundos del reloj simulado, como en `replay.py`.
"""
from __future__ import annotations

import datetime as dt
import json
from collections import deque
from dataclasses import asdict, dataclass, field, replace
from functools import partial

import replay
from ekf_mediana import CurvaMediana, huella

VERSION = 1
CONDICIONES = [             # clave, etiqueta, unidad, factor a g/L, puede ser cero
    ("X", "Biomasa viable", "g/L", 1., False), ("G", "Glucosa", "g/L", 1., True),
    ("F", "Fructosa", "g/L", 1., True), ("E", "Etanol", "g/L", 1., True), ("N", "YAN", "mg N/L", 1000., True)]
PENDIENTE, ACTIVA, FINALIZADA = "pendiente", "activa", "finalizada"


def sello(segundos):
    return f"{replay.a_fecha(segundos):%Y-%m-%d %H:%M:%S}"


def texto_asimilacion(valida, asimilada):
    return "corrige" if asimilada else "válida, sin corregir" if valida else "no válida"


@dataclass
class Fermentacion:
    corrida: int            # número único dentro de la sesión
    fermentador: str
    lote: str
    t0: float               # s
    volumen_L: float | None
    iniciales: dict         # X, N, G, F, E en g/L; None si falta
    situacion: str = PENDIENTE
    parametros: dict = field(default_factory=dict)      # los del EKF con que se calculó

    @property
    def faltantes(self):
        nombres = [] if self.volumen_L else ["volumen"]
        return nombres + [n.lower() if k != "N" else n for k, n, *_ in CONDICIONES if self.iniciales.get(k) is None]

    def hora(self, segundos):
        return (segundos - self.t0) / 3600.

    @classmethod
    def desde_documento(cls, d):
        return cls(d["corrida"], d["fermentador"], d["lote"], replay.a_segundos(dt.datetime.fromisoformat(d["inoculacion"])),
                   d["volumen_L"], dict(d["iniciales"]), d["situacion"], d["parametros"])


class Operacion:
    def __init__(self, fermentadores, fuente, gestor, respaldos, ajustes, mediana, parametros, corrida=1):
        self.fermentadores = list(fermentadores)
        self.fuente, self.gestor, self.respaldos = fuente, gestor, respaldos
        self.ajustes, self.mediana = ajustes, mediana
        self.parametros = dict(archivo=parametros, k_Q=ajustes.config.k_q, R=ajustes.config.R,
                               mediana_min=mediana.minutos, bloque_min=60 * ajustes.config.ventana_h,
                               huella=huella(ajustes, mediana))
        self.siguiente = corrida
        self.actuales = dict.fromkeys(self.fermentadores)
        self.series = {f: [] for f in self.fermentadores}       # filas de backup_global_ekf.csv
        self.pulsos = {f: [] for f in self.fermentadores}       # (hora del lote, g N/L) ya ocurridos
        self.curvas = {}
        self._entregado = {}                                    # hasta qué hora recibió lecturas cada EKF
        self._ultimo_estado = {}                                # estado del EKF ya guardado, en JSON
        self._por_guardar = deque()
        self.aviso_disco = ""

    # ----- registros -----
    # Eventos y cierres pasan por una sola cola, en orden. Si el disco falla (por ejemplo,
    # el CSV abierto en Excel), se quedan en ella y se reintenta en la próxima llamada.
    def _fila_evento(self, segundos, evento, detalle, ferm):
        return dict(timestamp=sello(segundos), fermentador=ferm.fermentador if ferm else "",
                    lote=ferm.lote if ferm else "", corrida=ferm.corrida if ferm else "",
                    t_h=round(ferm.hora(segundos), 4) if ferm else "", evento=evento, detalle=detalle)

    def evento(self, segundos, evento, detalle="", ferm=None):
        fila = self._fila_evento(segundos, evento, detalle, ferm)
        self._por_guardar.append(lambda: self.respaldos.eventos.agregar(fila))
        self._guardar_pendientes()

    def _guardar_cierre(self, ferm, hora, fila, previa, estado):
        """Primero los CSV y después el estado: al recuperar no se pierde ni se repite un cierre."""
        if fila["valida"] != previa:
            self.respaldos.eventos.agregar(self._fila_evento(
                hora, "co2_valido" if fila["valida"] else "co2_no_valido", f"{fila['lecturas']} lecturas en el bloque", ferm))
        self.respaldos.ekf.agregar({c: fila[c] for c in self.respaldos.ekf.columnas})
        self.respaldos.guardar_estado(self._documento(ferm, hora), estado)
        if self.actuales[ferm.fermentador] is ferm:
            self._ultimo_estado[ferm.fermentador] = estado

    def _guardar_pendientes(self):
        while self._por_guardar:
            try:
                self._por_guardar[0]()
            except OSError as e:
                self.aviso_disco = f"no se pudo guardar el respaldo ({e})"
                return
            self._por_guardar.popleft()
        self.aviso_disco = ""

    def _documento(self, ferm, ahora):
        d = asdict(ferm)
        d.pop("t0")
        return dict(version=VERSION, **d, inoculacion=replay.a_fecha(ferm.t0).isoformat(sep=" "),
                    actualizado=sello(ahora))

    def _texto_condiciones(self, ferm):
        partes = [f"volumen {ferm.volumen_L:g} L" if ferm.volumen_L else "volumen sin ingresar"]
        for clave, nombre, unidad, factor, _ in CONDICIONES:
            valor = ferm.iniciales.get(clave)
            partes.append(f"{nombre.lower() if clave != 'N' else nombre} "
                          + ("sin ingresar" if valor is None else f"{factor * valor:.6g} {unidad}"))
        return "; ".join(partes)

    # ----- fermentaciones -----
    def revisar_t0(self, fermentador, t0, ahora):
        """Mensaje si no se puede empezar en `t0`, o cadena vacía."""
        if t0 > ahora:
            return f"La inoculación ({sello(t0)}) es posterior a la hora actual ({sello(ahora)})."
        bloque = 3600. * self.gestor.ventana_h
        if t0 + bloque <= ahora and not len(self.fuente.temperatura(fermentador, t0 - 1., t0 + bloque)["s"]):
            return (f"No hay lecturas de temperatura de {fermentador} en los primeros {bloque / 60:.0f} min "
                    f"desde {sello(t0)}. El EKF las necesita para partir.")
        return ""

    def registrar(self, fermentador, lote, t0, volumen_L, iniciales, ahora):
        """Registra la inoculación. El EKF parte ahora si no falta ninguna condición."""
        error = self.revisar_t0(fermentador, t0, ahora)
        if error:
            raise ValueError(error)
        if self.actuales[fermentador]:
            self.finalizar(fermentador, ahora, "reemplazada por una fermentación nueva")
        ferm = Fermentacion(self.siguiente, fermentador, lote, t0, volumen_L, dict(iniciales))
        ferm.parametros = self.parametros
        self.respaldos.guardar_estado(self._documento(ferm, ahora))
        self.siguiente += 1
        self._vaciar(fermentador)
        self.actuales[fermentador] = ferm
        self.evento(ahora, "inoculacion_registrada", f"t0 = {sello(t0)}", ferm)
        self._partir_si_esta_completa(ferm, ahora)
        return ferm

    def _partir_si_esta_completa(self, ferm, ahora):
        if ferm.faltantes:
            self.evento(ahora, "condiciones_pendientes", "faltan: " + ", ".join(ferm.faltantes), ferm)
            return
        cambios = dict(situacion=ACTIVA, parametros=self.parametros)
        self.respaldos.guardar_estado(self._documento(replace(ferm, **cambios), ahora))
        ferm.situacion, ferm.parametros = cambios.values()
        self.evento(ahora, "ekf_iniciado", self._texto_condiciones(ferm), ferm)
        self._arrancar(ferm, ahora)

    def completar(self, fermentador, lote, t0, volumen_L, iniciales, ahora):
        """Completa una inoculación ya registrada y reconstruye el EKF desde t0."""
        ferm = self.actuales[fermentador]
        if ferm is None or ferm.situacion != PENDIENTE:
            raise ValueError(f"{fermentador} no tiene condiciones por completar")
        error = self.revisar_t0(fermentador, t0, ahora)
        if error:
            raise ValueError(error)
        if (lote, t0) != (ferm.lote, ferm.t0):          # el nombre del archivo depende del lote
            self.finalizar(fermentador, ahora, f"corregida: lote {lote}, t0 = {sello(t0)}")
            return self.registrar(fermentador, lote, t0, volumen_L, iniciales, ahora)
        cambios = dict(volumen_L=volumen_L, iniciales=dict(iniciales))
        self.respaldos.guardar_estado(self._documento(replace(ferm, **cambios), ahora))
        ferm.volumen_L, ferm.iniciales = cambios.values()
        self._partir_si_esta_completa(ferm, ahora)
        return ferm

    def _arrancar(self, ferm, ahora, estado=None):
        """EKF desde la inoculación, o desde el estado guardado, puesto al día hasta `ahora`."""
        f = ferm.fermentador
        info = dict(lab=ferm.lote, inoculacion=replay.a_fecha(ferm.t0).isoformat(sep=" "), inicio_h=0.,
                    horizonte_h=float("inf"), volumen_L=ferm.volumen_L, iniciales=ferm.iniciales)
        self.gestor.iniciar(f, ferm.corrida, info, estado)
        cierres = estado["cierres"] if estado else 0
        # Desde el último cierre. En el inicio se incluye una lectura que coincida con t0.
        self._entregado[f] = ferm.t0 + 3600. * self.gestor.ventana_h * cierres - (0. if cierres else 1.)
        self.alimentar(ahora, [f])

    def finalizar(self, fermentador, ahora, motivo="finalizada por el usuario"):
        ferm = self.actuales[fermentador]
        if ferm is None:
            return
        self._guardar_pendientes()
        ferm.situacion = FINALIZADA
        ultimo = self._ultimo_estado.get(fermentador, "null")
        self.respaldos.guardar_estado(self._documento(ferm, ahora), ultimo)
        self.evento(ahora, "fermentacion_finalizada", motivo, ferm)
        self.gestor.detener(fermentador)
        self._vaciar(fermentador)

    def _vaciar(self, f):
        self.actuales[f], self.series[f], self.pulsos[f] = None, [], []
        self._ultimo_estado.pop(f, None)
        self._entregado.pop(f, None)
        self.curvas.pop(f, None)

    def recuperar(self, documento, ahora):
        """Reanuda una fermentación guardada. Devuelve un texto con lo que se hizo."""
        ferm = Fermentacion.desde_documento(documento)
        f, ekf = ferm.fermentador, documento["ekf"]
        self._vaciar(f)
        self.actuales[f] = ferm
        if ferm.situacion == PENDIENTE:
            texto = "faltan condiciones iniciales"
            self.evento(ahora, "fermentacion_recuperada", texto, ferm)
            return texto
        if ekf is not None and ferm.parametros["huella"] != self.parametros["huella"]:
            # Un estado calculado con otros parámetros no se puede continuar: se recalcula aparte.
            self._ultimo_estado[f] = json.dumps(ekf, allow_nan=False)
            self.finalizar(f, ahora, "los parámetros del EKF cambiaron; se recalcula desde la inoculación")
            self.registrar(f, ferm.lote, ferm.t0, ferm.volumen_L, ferm.iniciales, ahora)
            return "parámetros distintos: se recalcula desde la inoculación"
        if ekf is not None:
            self._ultimo_estado[f] = json.dumps(ekf, allow_nan=False)
            self.series[f] = self.respaldos.cierres(ferm.corrida, ekf["cierres"])
            self.pulsos[f] = [tuple(p) for p in ekf["pulsos"]]
        texto = f"desde el cierre de {ekf['t_h']:.1f} h" if ekf else "desde la inoculación"
        self.evento(ahora, "fermentacion_recuperada", texto, ferm)
        ferm.parametros = self.parametros
        self._arrancar(ferm, ahora, ekf)
        return texto

    def no_recuperar(self, documento, ahora):
        """Cierra una fermentación guardada que el usuario decidió no continuar."""
        f = documento["fermentador"]
        self.actuales[f] = Fermentacion.desde_documento(documento)
        self._ultimo_estado[f] = json.dumps(documento["ekf"], allow_nan=False)
        self.finalizar(f, ahora, "no recuperada al reiniciar")

    # ----- ciclo -----
    def alimentar(self, hasta, fermentadores=None):
        """Entrega a cada EKF activo lo registrado desde su última entrega hasta `hasta`."""
        for f in fermentadores or self.fermentadores:
            ferm = self.actuales[f]
            if ferm is None or ferm.situacion != ACTIVA or hasta <= self._entregado[f]:
                continue
            desde, self._entregado[f] = self._entregado[f], hasta
            co2, temperatura = self.fuente.co2(f, desde, hasta), self.fuente.temperatura(f, desde, hasta)
            pulsos = []
            for segundo, masa in self.fuente.nutriciones(f, max(desde, ferm.t0), hasta):
                pulso = (ferm.hora(segundo), masa / ferm.volumen_L)
                pulsos.append(pulso)
                self.pulsos[f].append(pulso)
                self.evento(segundo, "nutricion", f"{masa:.4f} g N; {1000. * pulso[1]:.1f} mg N/L", ferm)
            self.gestor.enviar(f, ferm.hora(hasta), (co2["s"] - ferm.t0, co2["flow_sccm"].astype(float)),
                               (temperatura["s"] - ferm.t0, temperatura["T"].astype(float)), pulsos)

    def recibir(self, ahora):
        """Registra los cierres que terminó el EKF."""
        for f, tipo, contenido in self.gestor.recoger():
            ferm = self.actuales[f]
            if tipo == "cierre":
                fila, estado = contenido
                hora = ferm.t0 + 3600. * fila["t_h"]
                fila = dict(fila, timestamp=sello(hora), fermentador=f, lote=ferm.lote, corrida=ferm.corrida,
                            asimilacion=texto_asimilacion(fila["valida"], fila["asimilada"]))
                previa = self.series[f][-1]["valida"] if self.series[f] else 1
                self.series[f].append(fila)
                self._por_guardar.append(partial(self._guardar_cierre, ferm, hora, fila, previa, estado))
            else:
                print(f"[EKF] {f}:\n{contenido}")
                self.evento(ahora, "error_ekf", contenido.strip().splitlines()[-1], ferm)
        self._guardar_pendientes()

    def curva_mediana(self, f, hasta):
        """(horas, SCCM) de la mediana causal de la fermentación actual."""
        ferm = self.actuales[f]
        if f not in self.curvas:
            self.curvas[f] = CurvaMediana(self.fuente, f, ferm.t0, self.mediana)
        return self.curvas[f].hasta(hasta)

    def abiertas(self):
        return [x for x in self.actuales.values() if x]

    def pendientes(self, fermentador=None):
        return self.gestor.pendientes(fermentador)
