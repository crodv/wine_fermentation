import json
import sys
import time
from pathlib import Path

import pytest
import numpy as np

CARPETA = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CARPETA))

import balance
from ekf_mediana import cargar_estimador
from fuente_real import FuenteReal
from gestor_ekf import GestorEKF
from operacion import Operacion
from respaldos import Respaldos, leer_estados


def test_lecturas_pulso_recuperacion(tmp_path):
    config = dict(carpeta_configs=CARPETA / "configs", parametros="parametros_calibracion_secuencial.json")
    ajustes, mediana = cargar_estimador(**config)
    nutricion = balance.cargar_nutricion(config["carpeta_configs"])
    assert mediana.minutos == 20
    assert ajustes.config.k_q == pytest.approx(17.32963394470172)
    assert nutricion[0]["modalidad"] == balance.LIQUIDA
    t0 = 1800000000.
    fuente = FuenteReal(tmp_path / "lecturas.sqlite")
    for t in np.arange(t0, t0+3601, 10):
        fuente.agregar("CO2", "F1", t, 8.)
        fuente.agregar("T", "F1", t, 20.)
    fuente.agregar("T", "F1", t0+1, float("nan"))
    fuente.guardar()
    assert len(fuente.temperatura("F1", t0-1, t0+3600)["s"]) == 361
    assert not len(fuente.co2("F2", t0-1, t0+3600)["s"])
    respaldos = Respaldos(tmp_path)
    gestor = GestorEKF(["F1"], config)
    def operacion(g):
        return Operacion(["F1"], fuente, g, respaldos, ajustes, mediana, config["parametros"], nutricion)
    def esperar(op, hasta, n):
        limite = time.monotonic()+40
        while len(op.series["F1"]) < n and time.monotonic() < limite:
            op.recibir(hasta)
            assert not op.gestor.errores, op.gestor.errores
            time.sleep(.05)
        assert len(op.series["F1"]) == n
    try:
        op = operacion(gestor)
        op.registrar("F1", "PRUEBA", t0, 2., dict(X=.4, N=.25, G=80., F=80., E=12.), t0)
        op.extraer("F1", 50., t0+300)
        op.registrar_dosis("F1", nutricion[0], t0+600, "pulso1")
        op.registrar_dosis("F1", nutricion[0], t0+600, "pulso1")
        op.alimentar(t0+1800)
        esperar(op, t0+1800, 1)
        assert op.series["F1"][-1]["volumen_L"] == pytest.approx(2.05)
        gestor.cerrar()
        datos = leer_estados(tmp_path)
        assert len(datos[0]["eventos"]) == 2
        assert datos[0]["ekf"]["cierres"] == 1
        gestor = GestorEKF(["F1"], config)
        op = operacion(gestor)
        op.recuperar(datos[0], t0+3600)
        esperar(op, t0+3600, 2)
        assert op.series["F1"][-1]["volumen_L"] == pytest.approx(2.05)
        assert len(respaldos.ekf.leer()) == 2
    finally:
        gestor.cerrar()
        respaldos.cerrar()
        fuente.cerrar()
