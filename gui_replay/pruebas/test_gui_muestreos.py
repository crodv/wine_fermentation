"""Auditoría de la GUI del replay completa: qué recibe el EKF, cuándo, y qué muestra el botón.

Usa los datos reales de LAB025–027 con un gestor espía en vez de los procesos del EKF.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPLAY = Path(__file__).resolve().parents[1]
RAIZ = REPLAY.parent
sys.path[:0] = [str(REPLAY), str(RAIZ / "src"), str(RAIZ / "references/codigo_GUI")]


class GestorEspia:
    """Guarda cada mensaje que la GUI manda al EKF y la hora del reloj en ese momento."""
    ventana_h, errores = .5, {}

    def __init__(self, lotes):
        self.listos, self.mensajes, self.reloj = set(lotes), [], None

    def enviar(self, fermentador, t_h, co2, temperatura, eventos=()):
        self.mensajes.append((fermentador, self.reloj.t, t_h, co2, temperatura, list(eventos)))

    def recoger(self):
        return []

    def pendientes(self, fermentador=None):
        return 0

    def cerrar(self):
        pass


@pytest.fixture(scope="module")
def corrida(tmp_path_factory):
    tkinter = pytest.importorskip("tkinter")
    try:
        tkinter.Tk().destroy()
    except tkinter.TclError:
        pytest.skip("sin pantalla")
    salida, previo = tmp_path_factory.mktemp("gui"), os.getcwd()
    os.environ.update(SIMULADOR="1", SAMPLE_PERIOD_SEC="10")
    os.chdir(salida)                                    # la GUI crea ahí ./Backup y ./Proceso
    try:
        import armar_paquete
        import muestreos
        import replay
        import simular_muestreos
        from fermentacion.datos import cargar_config
        from panel_replay import AppReplay

        cfg = cargar_config(RAIZ, "datos_lab025_027.json")
        fuente = replay.FuenteCSV(RAIZ / cfg["carpeta"] / cfg["carpeta_respaldos"])
        _, lotes = armar_paquete.lotes_replay()
        programa = simular_muestreos.programa(armar_paquete.muestreos_simulados(), replay.a_segundos)
        gestor = GestorEspia(lotes)
        inicio = replay.dt.datetime.fromisoformat(lotes["F1"]["inoculacion"])
        reloj = replay.Reloj(inicio, inicio + replay.dt.timedelta(hours=lotes["F1"]["horizonte_h"]), None)
        gestor.reloj = reloj
        app = AppReplay(lotes, fuente, reloj, gestor, salida, muestreos.cargar_ajustes(REPLAY / "muestreo.json"),
                        muestreos.OperadorSimulado(programa))
        pantalla = []
        while True:
            app.after_cancel(app._tick_job)
            pantalla.append((reloj.t, {p.name: (p.btn_muestreo["text"], p.estado_muestreo["text"]) for p in app.ferms}))
            if reloj.terminado:
                break
            app._tick()
        yield dict(app=app, gestor=gestor, programa=programa, reloj=reloj, pantalla=pantalla, fuente=fuente, salida=salida)
        app.on_close()
    finally:
        os.chdir(previo)


def test_el_ekf_no_recibe_nada_adelantado(corrida):
    app, previo = corrida["app"], {}
    for f, reloj_t, t_h, co2, temperatura, eventos in corrida["gestor"].mensajes:
        ahora, desde = t_h * 3600., previo.get(f, -np.inf)
        assert abs(app.t0[f] + ahora - reloj_t) < 1e-6
        for segundos in (co2[0], temperatura[0], np.array([s for _, s in eventos])):
            assert (segundos <= ahora + 1e-6).all() and (segundos > desde - 1e-6).all()
        assert all(len(e) == 2 for e in eventos)            # tipo y hora: el inicio no dice cuándo termina
        previo[f] = ahora


def test_llegan_todas_las_lecturas_tambien_durante_los_muestreos(corrida):
    app, reloj = corrida["app"], corrida["reloj"]
    for f in app.lotes:
        enviado = np.concatenate([m[3][0] for m in corrida["gestor"].mensajes if m[0] == f])
        esperado = corrida["fuente"].co2(f, reloj.inicio, reloj.fin)["s"] - app.t0[f]
        np.testing.assert_allclose(enviado, esperado, atol=1e-6)


def test_el_boton_sigue_a_los_muestreos_historicos(corrida):
    """La pantalla muestra cada estado, incluso a velocidad Máxima."""
    fin = corrida["reloj"].fin
    for f, programa in corrida["programa"].items():
        ocurridas = [(s, t) for s, t in programa if s <= fin]
        assert len(ocurridas) == 20                         # 9 muestreos y 1 nutrición; el último muestreo es posterior
        recibidas = [e for m in corrida["gestor"].mensajes if m[0] == f for e in m[5]]
        assert [(t, s + corrida["app"].t0[f]) for t, s in recibidas] == [(t, pytest.approx(s)) for s, t in ocurridas]
        for s, tipo in ocurridas:
            boton, texto = next(v[f] for t, v in corrida["pantalla"] if t >= s)
            assert boton == ("Finalizar muestreo" if tipo == "inicio" else "Iniciar muestreo")
            assert texto.startswith("Muestreo activo 0:00" if tipo == "inicio" else "Recuperación") and "simulado" in texto


def test_se_registran_ambas_horas(corrida):
    import csv

    for f, info in corrida["app"].lotes.items():
        with open(corrida["salida"] / f"muestreos_{info['lab']}.csv", encoding="utf-8", newline="") as archivo:
            filas = list(csv.DictReader(archivo))
        assert [x["evento"] for x in filas] == ["inicio", "fin"] * 10 and {x["origen"] for x in filas} == {"simulado"}
        assert all(float(x["duracion_min"]) > .8 for x in filas[1::2])


def test_el_boton_manual_alterna_solo_en_su_fermentador(corrida):
    app = corrida["app"]
    antes = {f: len(r.lista) for f, r in app.muestreos.items()}
    app.ferms[1].btn_muestreo.invoke()
    assert app.muestreos["F2"].activo["origen"] == "manual" and not app.muestreos["F1"].activo
    app.ferms[1].btn_muestreo.invoke()
    assert not app.muestreos["F2"].activo
    assert {f: len(r.lista) - antes[f] for f, r in app.muestreos.items()} == dict(F1=0, F2=1, F3=0)
