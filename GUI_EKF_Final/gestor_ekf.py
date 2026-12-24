"""Un proceso del EKF por fermentador, para no congelar la ventana de Tkinter.

Los procesos quedan abiertos toda la sesión. Cada uno recibe `iniciar` (una
fermentación nueva, o una guardada junto con su estado), luego sus lecturas, y
`detener`. Las respuestas llevan el número de corrida, así que nada de una
fermentación anterior se mezcla con la siguiente.
"""
from __future__ import annotations

import json
import multiprocessing
import queue
import traceback

import numpy as np


def _trabajar(entrada, salida, fermentador, configs):
    from ekf_mediana import EKFConMediana, cargar_estimador

    padre = multiprocessing.parent_process()
    cola = []

    def siguiente():
        while not cola:
            try:
                cola.append(entrada.get(timeout=5.))
            except queue.Empty:
                if padre is not None and not padre.is_alive():
                    # La GUI se cayó. Sin esto, el proceso quedaría abierto esperando que alguien
                    # reciba sus últimos resultados; se vuelven a calcular al recuperar.
                    salida.cancel_join_thread()
                    return None
        return cola.pop(0)

    def interrumpido():
        """¿Llegó un cambio de fermentación mientras se calculaba?"""
        try:
            while True:
                cola.append(entrada.get_nowait())
        except queue.Empty:
            return any(m is None or m["tipo"] != "lecturas" for m in cola)

    corrida = motor = None
    try:
        ajustes, mediana = cargar_estimador(**configs)
        salida.put((fermentador, "listo", None, None))
        while (m := siguiente()) is not None:
            try:
                if m["tipo"] == "iniciar":
                    corrida, motor = m["corrida"], None
                    motor = EKFConMediana(m["info"], ajustes, mediana)
                    if m["estado"] is not None:
                        motor.restaurar(m["estado"])
                elif m["tipo"] == "detener":
                    motor = None
                elif motor is not None and m["corrida"] == corrida:
                    for fila in motor.procesar(m["t_h"], m["co2"], m["temperatura"], m["eventos"]):
                        salida.put((fermentador, "cierre", corrida, (fila, json.dumps(motor.estado(), allow_nan=False))))
                        if interrumpido():
                            break
            except Exception:
                motor = None
                salida.put((fermentador, "error", corrida, traceback.format_exc()))
    except KeyboardInterrupt:
        pass
    except Exception:
        salida.put((fermentador, "error", None, traceback.format_exc()))


class GestorEKF:
    """`configs`: argumentos de `ekf_mediana.cargar_estimador`."""

    def __init__(self, fermentadores, configs, ventana_h=0.5):
        self._ctx = ctx = multiprocessing.get_context("spawn")
        self.fermentadores, self.ventana_h = list(fermentadores), ventana_h
        self.salida = ctx.Queue()
        self.corridas = dict.fromkeys(self.fermentadores)
        self.enviados = dict.fromkeys(self.fermentadores, 0)    # último cierre pedido
        self.recibidos = dict.fromkeys(self.fermentadores, 0)   # último cierre calculado
        self.listos, self.errores = set(), {}
        self.entradas, self.procesos = {}, {}
        self._configs = {k: str(v) for k, v in configs.items() if v is not None}
        for f in self.fermentadores:
            self._lanzar(f)

    def _lanzar(self, f):
        self.entradas[f] = self._ctx.Queue()
        self.procesos[f] = self._ctx.Process(target=_trabajar, daemon=True, name=f"EKF-{f}",
                                             args=(self.entradas[f], self.salida, f, self._configs))
        self.procesos[f].start()

    def iniciar(self, fermentador, corrida, info, estado=None):
        if not self.procesos[fermentador].is_alive():
            self._lanzar(fermentador)
        self.corridas[fermentador] = corrida
        self.enviados[fermentador] = self.recibidos[fermentador] = estado["cierres"] if estado else 0
        self.errores.pop(fermentador, None)
        self.entradas[fermentador].put(dict(tipo="iniciar", corrida=corrida, info=info, estado=estado))

    def detener(self, fermentador):
        self.corridas[fermentador] = None
        self.enviados[fermentador] = self.recibidos[fermentador] = 0
        self.errores.pop(fermentador, None)
        self.entradas[fermentador].put(dict(tipo="detener"))

    def enviar(self, fermentador, t_h, co2, temperatura, eventos=()):
        """`co2` y `temperatura`: pares (segundos desde la inoculación, valores). `eventos`: de `balance.ordenar`."""
        cierres = max(0, int(np.floor(t_h / self.ventana_h + 1e-9)))
        if len(co2[0]) or len(temperatura[0]) or len(eventos) or cierres > self.enviados[fermentador]:
            self.entradas[fermentador].put(dict(tipo="lecturas", corrida=self.corridas[fermentador], t_h=t_h, co2=co2,
                                                temperatura=temperatura, eventos=list(eventos)))
            self.enviados[fermentador] = max(cierres, self.enviados[fermentador])

    def recoger(self):
        """Resultados disponibles, sin esperar: [(fermentador, tipo, contenido), ...].

        `tipo` es "cierre", con (fila, estado en JSON), o "error", con el detalle."""
        nuevos = []
        while True:
            try:
                f, tipo, corrida, contenido = self.salida.get_nowait()
            except queue.Empty:
                break
            if tipo == "listo":
                self.listos.add(f)
            elif corrida is not None and corrida != self.corridas[f]:
                continue                                # de una fermentación ya cerrada
            elif tipo == "cierre":
                self.recibidos[f] = contenido[0]["cierre"]
                nuevos.append((f, tipo, contenido))
            else:
                self.errores[f] = contenido
                nuevos.append((f, tipo, contenido))
        for f, p in self.procesos.items():
            if not p.is_alive() and f not in self.errores:
                self.errores[f] = f"El proceso del EKF de {f} terminó con código {p.exitcode}"
                nuevos.append((f, "error", self.errores[f]))
        return nuevos

    @property
    def iniciando(self):
        return any(f not in self.listos and f not in self.errores for f in self.fermentadores)

    def pendientes(self, fermentador=None):
        """Cierres pedidos que aún no vuelven (el mayor, si no se indica fermentador)."""
        if fermentador is None:
            return max(self.pendientes(f) for f in self.fermentadores)
        if self.corridas[fermentador] is None or fermentador in self.errores:
            return 0
        return self.enviados[fermentador] - self.recibidos[fermentador]

    def cerrar(self):
        for f, p in self.procesos.items():
            self.entradas[f].cancel_join_thread()
            if p.is_alive():
                p.terminate()
            p.join(timeout=2.)
