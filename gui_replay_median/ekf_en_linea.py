"""EKF de CO₂ en línea: recibe lecturas a medida que llegan y cierra ventanas.

No tiene ecuaciones propias. La predicción, la corrección, las ventanas de CO₂
y el filtro de temperatura son las funciones de `fermentacion` (`ekf.py`,
`modelo.py`, `gas.py`, `datos.py`). Aquí solo se ejecutan ventana a ventana, en
el mismo orden que `ekf.filtrar`.

Diferencia con el cálculo fuera de línea: la temperatura. El filtro de
`datos.temperatura_filtrada` es centrado (mediana de 20 min y media de 45 min),
así que fuera de línea usa datos posteriores. En línea se aplica la misma
función a lo registrado hasta el cierre de la ventana, y en el borde usa solo lo
que ya existe. Nada posterior al cierre de una ventana entra en su cálculo, por
lo que el resultado no depende de la velocidad del replay.

Parte del motor de `gui_replay/ekf_en_linea.py`. Se diferencia en que los pulsos
de YAN son eventos de volumen (`balance.py`): cada uno puede además diluir los
estados, y el CO₂ se convierte con el volumen vigente en cada lectura. Con
nutrición directa y sin extracciones da exactamente lo mismo que el original
(`pruebas/test_motor_mediana.py`). La mediana y el estado que se guarda están en
`ekf_mediana.py`, y los procesos en `gestor_ekf.py`.
"""
from __future__ import annotations

import json
import time
from collections import deque
from dataclasses import dataclass, replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import balance
from fermentacion import datos, ekf, gas as capa_gas, modelo

# Registro de temperatura que se conserva antes de la ventana abierta. El filtro
# centrado mira unos 33 min hacia atrás.
MARGEN_TEMPERATURA_H = 2.0


@dataclass(frozen=True)
class Ajustes:
    theta: dict
    regla: str
    gas: capa_gas.ParametrosGas
    config: ekf.ConfigEKF
    co2_ventanas: dict
    temperatura: dict
    factor_masa: float      # SCCM → g CO₂/h


def cargar_ajustes(carpeta_configs, parametros):
    """Lee todo desde `configs/`: calibración, EKF, ventanas e instrumento."""
    carpeta = Path(carpeta_configs)

    def leer(nombre):
        return json.loads((carpeta / nombre).read_text(encoding="utf-8"))

    theta, regla = modelo.cargar_parametros(carpeta / parametros)
    validacion = leer("datos_validacion.json")
    return Ajustes(
        theta=theta, regla=regla, gas=capa_gas.cargar_gas(carpeta / parametros),
        config=ekf.cargar_configuracion(carpeta / "ekf.json", carpeta / parametros),
        co2_ventanas=validacion["co2_ventanas"], temperatura=validacion["temperatura"],
        factor_masa=datos._factor_masa_co2(validacion["co2_ventanas"], leer("co2_instrument.json")))


class EKFEnLinea:
    """EKF de un lote que avanza ventana a ventana.

    `info` describe el lote: `lab`, `inoculacion` (hora local sin zona),
    `inicio_h`, `horizonte_h`, `volumen_L` (inicial) e `iniciales` (X, N, G, F, E
    en g/L). El tiempo de las lecturas va en segundos desde la inoculación.
    """

    def __init__(self, info, ajustes):
        self.ajustes = ajustes
        c = ajustes.config
        self.t0 = pd.Timestamp(info["inoculacion"])
        self.inicio = float(info.get("inicio_h", 0.))
        self.horizonte = float(info["horizonte_h"])
        self.volumen = float(info["volumen_L"])
        self.lote = modelo.Lote("natural", info["lab"], np.array([self.inicio]), np.array([np.nan]),
                                (), {}, {k: float(v) for k, v in info["iniciales"].items()})
        self.prediccion = ekf._Prediccion(self.lote, ajustes.theta, ajustes.gas, ajustes.regla, c)
        z0, P0 = ekf.estado_inicial(self.lote, ajustes.gas, c)
        self.ventana = ekf._Ventana(z0, P0, ekf.raiz_ruido(c))
        self.t = round(self.inicio, 10)          # hora hasta la que está calculado
        self.cierres = int(np.floor(self.inicio / c.ventana_h + 1e-9))   # ventanas ya cerradas
        self.validas = deque(maxlen=c.ventanas_validas_consecutivas)
        self.z_modelo, self.emision_modelo = z0.copy(), 0.      # simulación sin EKF
        self.eventos = []                        # de `balance.ordenar`, por número
        self.aplicados = 0                       # cuántos ya cambiaron el estado
        self._co2 = [np.zeros(0), np.zeros(0)]                  # h, g/(L·h)
        self._temp = [np.zeros(0), np.zeros(0)]                 # s, °C
        self._ultima_temperatura = None
        self.detalle_ventana = {}                               # columnas extra del diagnóstico

    # ----- entradas -----
    def agregar_evento(self, evento):
        """Extracción o nutrición. Debe informarse antes de que cierre su ventana, en orden."""
        if evento["numero"] != len(self.eventos) + 1:
            raise ValueError(f"Falta un evento de volumen antes del número {evento['numero']}")
        if round(evento["t_h"], 10) < self.t:
            raise ValueError(f"El evento de t = {evento['t_h']:.3f} h es anterior a lo ya calculado ({self.t:.3f} h)")
        self.eventos.append(evento)

    def volumen_en(self, horas):
        """Volumen [L] en cada instante. En el instante exacto de un evento vale todavía el anterior,
        igual que una medición que coincide con un pulso se evalúa antes de la dosis."""
        pasados = np.searchsorted([e["t_h"] for e in self.eventos], horas, side="left")
        return np.array([self.volumen, *(e["volumen_despues_L"] for e in self.eventos)])[pasados]

    def agregar_co2(self, segundos, flujo_sccm):
        """Caudal crudo del sensor (no el filtrado de la GUI) en SCCM. Los eventos se agregan antes."""
        h = np.asarray(segundos, float) / 3600.
        q = np.asarray(flujo_sccm, float) * self.ajustes.factor_masa / self.volumen_en(h)
        self._co2 = [np.r_[self._co2[0], h], np.r_[self._co2[1], q]]

    def agregar_temperatura(self, segundos, temperatura_c):
        self._temp = [np.r_[self._temp[0], np.asarray(segundos, float)],
                      np.r_[self._temp[1], np.asarray(temperatura_c, float)]]

    # ----- cálculo -----
    def avanzar(self, t_h):
        """Cierra las ventanas que terminan hasta `t_h`; entrega una por una."""
        ancho = self.ajustes.config.ventana_h
        while True:
            fin = (self.cierres + 1) * ancho
            if fin > min(float(t_h), self.horizonte) + 1e-9:
                return
            yield self._cerrar(fin)
            self.cierres += 1

    def flujo_medio(self, fin):
        """(media, lecturas, valida) de la ventana que termina en `fin`."""
        cc = self.ajustes.co2_ventanas
        h, q = self._co2
        # Misma asignación de lecturas a ventanas que `datos._ventanas_co2`.
        numero = np.ceil(h / cc["ventana_h"] - 1e-10)
        actual = numero == round(fin / cc["ventana_h"])
        fila = datos._ventanas_co2(h[actual], q[actual], fin, cc).iloc[-1]
        posterior = numero > round(fin / cc["ventana_h"])
        self._co2 = [h[posterior], q[posterior]]
        return float(fila.flujo), int(fila.lecturas), bool(fila.valida)

    def perfil_temperatura(self, desde, fin):
        """Temperatura de entrada en [desde, fin], solo con datos hasta `fin`."""
        s, c = self._temp
        conservar = s >= (desde - MARGEN_TEMPERATURA_H) * 3600.
        self._temp = [s[conservar], c[conservar]]
        usar = conservar & (s <= fin * 3600.)
        paso = 5. / 60.
        malla = np.unique(np.r_[np.arange(desde, fin, paso), fin])
        if usar.any():
            registro = pd.DataFrame(dict(timestamp=self.t0 + pd.to_timedelta(s[usar], unit="s"),
                                         T=c[usar], SP=np.nan))
            perfil = datos.temperatura_filtrada(registro, self.t0, self.ajustes.temperatura)
            perfil = perfil.dropna(subset=["filtrada"])
            if len(perfil):
                valores = np.interp(malla, perfil.time_h, perfil.filtrada)
                self._ultima_temperatura = float(valores[-1])
                return malla, valores
        if self._ultima_temperatura is None:
            raise RuntimeError(f"{self.lote.nombre}: no hay lecturas de temperatura hasta {fin:.2f} h")
        return malla, np.full(len(malla), self._ultima_temperatura)

    def _malla(self, fin):
        """Instantes del filtro en (t, fin]: pasos de predicción, eventos y cierre."""
        paso = self.ajustes.config.paso_h
        n = int(np.ceil((fin - self.inicio) / paso)) + 1
        pasos = np.round(self.inicio + np.arange(n) * paso, 10)
        puntos = np.unique(np.r_[pasos, [round(e["t_h"], 10) for e in self.eventos[self.aplicados:]], round(fin, 10)])
        return puntos[(puntos > self.t) & (puntos <= round(fin, 10))]

    def _antes_de_corregir(self):
        """Gancho para variantes experimentales (`ekf_intervenciones.py`)."""

    def _aplicar_eventos(self):
        """Salto del estado en los eventos que ocurren en el instante actual.

        Con f = V_antes / V_después: X, N, G, F, E y Cd se multiplican por f, y N recibe además
        m_N / V_después. Una extracción no cambia concentraciones y en la nutrición directa f = 1.
        ln g y el CO₂ ya emitido en la ventana (por litro) no cambian.

        El error se transforma con el jacobiano del salto, J = diag(f, …, f, 1, 1), sobre la
        representación lineal conjunta de `ekf._Ventana`. Equivale a C ← J·C·Jᵀ y conserva las
        correlaciones con la ganancia y con la emisión de la ventana. La masa de N y los volúmenes
        se conocen, así que no agregan incertidumbre.

        El azúcar inicial, referencia de la activación del CO₂, se diluye igual: si no, la dilución
        contaría como azúcar consumido."""
        while self.aplicados < len(self.eventos) and round(self.eventos[self.aplicados]["t_h"], 10) <= self.t:
            e = self.eventos[self.aplicados]
            self.aplicados += 1
            if e["tipo"] != balance.NUTRICION:
                continue
            f, dosis = e["volumen_antes_L"] / e["volumen_despues_L"], e["n_g"] / e["volumen_despues_L"]
            v, fisicos = self.ventana, slice(0, len(ekf.ESTADOS_EKF))
            for vector in (v.media, self.z_modelo):
                vector[fisicos] *= f
                vector[1] += dosis
            for error in (v.mapa, v.ruido):
                error[fisicos] *= f
            self.prediccion.s0 *= f

    def _cerrar(self, fin):
        reloj = time.perf_counter()
        self._aplicar_eventos()                  # los registrados justo después del cierre anterior
        a, c = self.ajustes, self.ajustes.config
        flujo, lecturas, valida = self.flujo_medio(fin)
        self.validas.append(valida)
        asimilable = (len(self.validas) == self.validas.maxlen and all(self.validas)
                      and fin - c.ventana_h >= self.inicio - 1e-9)
        tiempos, temperaturas = self.perfil_temperatura(self.t, fin)
        self.prediccion.lote = replace(self.lote, tiempo=tiempos, temperatura_c=temperaturas)
        malla = self._malla(fin)
        completa = fin - c.ventana_h >= self.inicio - 1e-9
        estados, sd, sd_gf, sin_ekf, fila = [], [], [], [], None
        for t in malla:
            self.ventana.avanzar(*self.prediccion.con_jacobianos(self.ventana.z, self.t, t))
            libre = self.prediccion.propagar(self.z_modelo, self.t, t)
            self.z_modelo, self.emision_modelo = libre[:-1], self.emision_modelo + libre[-1]
            if t == malla[-1]:
                self._antes_de_corregir()
                medicion = SimpleNamespace(flujo=flujo, valida=valida, asimilable=asimilable)
                fila = ekf.corregir_co2(self.ventana, medicion, fin, self.inicio, a.gas, c)
                self.ventana.abrir(self.ventana.z, self.ventana.P)
                fila["sin_ekf"] = a.gas.ganancia * self.emision_modelo / c.ventana_h if completa else np.nan
                self.emision_modelo = 0.
            ekf.registrar(self.ventana, estados, sd, sd_gf)
            sin_ekf.append(self.z_modelo.copy())
            self.t = t
            self._aplicar_eventos()              # después de corregir y registrar
        tabla = ekf.tabla_estados(malla, estados, sd, sd_gf)
        modelo_solo = pd.DataFrame(np.array(sin_ekf), index=malla, columns=ekf.COLUMNAS)
        for s in modelo.ESTADOS:
            tabla[f"{s}_sin_ekf"] = modelo_solo[s]
        tabla["GF_sin_ekf"] = modelo_solo.G + modelo_solo.F
        tabla["temperatura"] = np.interp(malla, tiempos, temperaturas)
        fila.update(lecturas=lecturas, volumen=float(self.volumen_en(fin)), **self.detalle_ventana, segundos_calculo=time.perf_counter() - reloj)
        return dict(estados=tabla, ventana=fila)
