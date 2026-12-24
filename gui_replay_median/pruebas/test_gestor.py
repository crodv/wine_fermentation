"""Los procesos reales del EKF: mismos resultados que en el proceso de la GUI y caída de uno de ellos."""
import json
import subprocess
import sys
import time
from pathlib import Path

import pytest

import balance
from apoyo import CONFIGS, INICIALES, LIQUIDA, RECETA, T0, FuenteSimulada, GestorDirecto
from gestor_ekf import GestorEKF

FUENTE = FuenteSimulada()
EVENTOS = balance.ordenar(2., T0, [balance.extraccion(T0 + 4000, 50.),
                                   *(balance.nutricion(s, LIQUIDA, RECETA) for s in FUENTE.programadas)])
INFO = dict(lab="LOTE", inoculacion="2026-11-23 17:12:00", inicio_h=0., horizonte_h=float("inf"), volumen_L=2.,
            iniciales=INICIALES)


def enviar(gestor, f, desde_h, hasta_h):
    desde, hasta = T0 + 3600. * desde_h - (0. if desde_h else 1.), T0 + 3600. * hasta_h
    c, t = FUENTE.co2(f, desde, hasta), FUENTE.temperatura(f, desde, hasta)
    gestor.enviar(f, hasta_h, (c["s"] - T0, c["flow_sccm"]), (t["s"] - T0, t["T"]),
                  [e for e in EVENTOS if desde < e["s"] <= hasta])


def recoger(gestor, listo, limite=60.):
    salida, fin = [], time.time() + limite
    while not listo(salida):
        assert time.time() < fin, gestor.errores
        salida += gestor.recoger()
        time.sleep(.01)
    return salida


def cierres(salida, f):
    """Filas (sin el tiempo de cálculo) y último estado."""
    propias = [c for g, tipo, c in salida if g == f and tipo == "cierre"]
    return [{k: v for k, v in fila.items() if k != "segundos_calculo"} for fila, _ in propias], json.loads(propias[-1][1])


@pytest.fixture(scope="module")
def gestor():
    g = GestorEKF(("F1", "F2"), CONFIGS)
    yield g
    g.cerrar()


def test_procesos_reales_y_caida_de_uno(gestor):
    directo = GestorDirecto()
    for f in ("F1", "F2"):
        directo.iniciar(f, 1, INFO)
        enviar(directo, f, 0., 4.)
    esperado = directo.recoger()

    # Una corrida reemplazada mientras calculaba no deja resultados en la siguiente.
    gestor.iniciar("F1", 7, INFO)
    enviar(gestor, "F1", 0., 6.)
    for f in ("F1", "F2"):
        gestor.iniciar(f, 1, INFO)
        enviar(gestor, f, 0., 2.)
    primera = recoger(gestor, lambda s: gestor.pendientes() == 0)
    assert len(primera) == 8 and not gestor.errores

    # Muere el proceso de F1: se avisa una vez y F2 sigue.
    gestor.procesos["F1"].kill()
    gestor.procesos["F1"].join()
    enviar(gestor, "F2", 2., 4.)
    segunda = recoger(gestor, lambda s: gestor.pendientes() == 0 and "F1" in gestor.errores)
    assert [x[0] for x in segunda if x[1] == "error"] == ["F1"]

    # F1 vuelve a partir desde su último estado, en un proceso nuevo.
    gestor.iniciar("F1", 1, INFO, cierres(primera, "F1")[1])
    enviar(gestor, "F1", 2., 4.)
    segunda += recoger(gestor, lambda s: gestor.pendientes() == 0)
    assert not gestor.errores
    for f in ("F1", "F2"):
        assert cierres(primera + segunda, f) == cierres(esperado, f)


GUI_QUE_MUERE = """
import sys, time
sys.path[:0] = sys.argv[1:]
from test_gestor import CONFIGS, INFO, GestorEKF, enviar
if __name__ == "__main__":
    g = GestorEKF(("F1",), CONFIGS)
    g.iniciar("F1", 1, INFO)
    enviar(g, "F1", 0., 6.)
    print(g.procesos["F1"].pid, flush=True)
    time.sleep(60.)
"""


def test_si_la_gui_muere_no_quedan_procesos_sueltos(tmp_path):
    """Aunque el EKF tenga resultados que nadie alcanzó a recoger."""
    psutil = pytest.importorskip("psutil")
    guion = tmp_path / "gui.py"
    guion.write_text(GUI_QUE_MUERE, encoding="utf-8")
    aqui = Path(__file__).resolve().parent
    gui = subprocess.Popen([sys.executable, str(guion), *map(str, (aqui, aqui.parent, aqui.parents[1] / "src"))],
                           stdout=subprocess.PIPE, text=True)
    trabajador = psutil.Process(int(gui.stdout.readline()))
    time.sleep(8.)                          # calcula los 12 cierres y nadie los lee
    gui.kill()
    gui.wait()
    gui.stdout.close()
    try:
        trabajador.wait(timeout=15.)
    except psutil.TimeoutExpired:
        trabajador.kill()
        pytest.fail("el proceso del EKF siguió abierto")
