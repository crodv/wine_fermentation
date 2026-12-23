"""La GUI completa con datos reales de LAB025–027: botones, cuadro de datos y recuperación."""
import json
import os
import time

import numpy as np
import pytest

import armar_paquete
import iniciar_replay
import replay
import respaldos
from apoyo import AJUSTES, CONFIGS, MEDIANA, GestorDirecto

H = 3600.


class Gestor(GestorDirecto):
    iniciando = False

    def __init__(self):
        super().__init__()
        self.entregas = []

    def enviar(self, f, t_h, co2, temperatura, pulsos=()):
        self.entregas.append((f, t_h, co2, temperatura, list(pulsos)))
        super().enviar(f, t_h, co2, temperatura, pulsos)

    def cerrar(self):
        pass


def _tk_con_reintento(original):
    """En Windows y dentro de pytest, Tcl a veces no encuentra sus propios archivos al abrir otra ventana."""
    def iniciar(self, *a, **k):
        for intento in range(5):
            try:
                return original(self, *a, **k)
            except Exception as e:
                if "usable" not in str(e) or intento == 4:
                    raise
                time.sleep(.3)
    return iniciar


@pytest.fixture(scope="module")
def entorno(tmp_path_factory):
    tkinter = pytest.importorskip("tkinter")
    original, tkinter.Tk.__init__ = tkinter.Tk.__init__, _tk_con_reintento(tkinter.Tk.__init__)
    try:
        tkinter.Tk().destroy()
    except tkinter.TclError:
        tkinter.Tk.__init__ = original
        pytest.skip("sin pantalla")
    salida, previo = tmp_path_factory.mktemp("gui"), os.getcwd()
    iniciar_replay.preparar_entorno()
    os.chdir(salida)                                    # la GUI crea ahí ./Backup y ./Proceso
    experimentos = armar_paquete.experimentos_replay()
    yield salida, experimentos, iniciar_replay.abrir_fuente(armar_paquete.carpeta_respaldos(), experimentos)
    os.chdir(previo)
    tkinter.Tk.__init__ = original


def abrir(entorno, monkeypatch, recuperar=(), hora=None, **opciones):
    import dialogo_fermentacion
    import panel_replay

    salida, experimentos, fuente = entorno
    inicio = replay.dt.datetime.fromisoformat(experimentos["F1"]["inoculacion"])
    reloj = replay.Reloj(inicio, inicio + replay.dt.timedelta(hours=207.55), None)
    reloj.t = hora or reloj.t
    respuestas = dict(si=True, preguntas=[], errores=[])
    for modulo in (dialogo_fermentacion, panel_replay):
        monkeypatch.setattr(modulo.messagebox, "askyesno", lambda t, m, **k: respuestas["preguntas"].append(m) or respuestas["si"])
        monkeypatch.setattr(modulo.messagebox, "showerror", lambda t, m, **k: respuestas["errores"].append(m))
    app = panel_replay.AppReplay(experimentos, fuente, reloj, Gestor(), respaldos.Respaldos(salida), AJUSTES, MEDIANA,
                                 CONFIGS["parametros"], len(respaldos.leer_estados(salida)) + 1, recuperar, **opciones)
    app.respuestas = respuestas
    return app


def avanzar(app, horas):
    while app.reloj.t < app.reloj.inicio + H * horas - 1e-6:
        app.after_cancel(app._tick_job)
        app._tick()
    app.after_cancel(app._tick_job)
    app.reproduciendo = False                           # un ciclo sin avanzar, para mostrar el último cierre
    app._tick()
    app.reproduciendo = True


def test_sesion_completa(entorno, monkeypatch):
    app = abrir(entorno, monkeypatch)
    f1, f2, f3 = app.ferms
    assert f1.btn_fermentacion["text"] == "Nueva fermentación" and f1.btn_finalizar["state"] == "disabled"
    avanzar(app, 1.)
    assert not app.gestor.entregas and app.flow_samples["F1"]            # sin lote, la pantalla sigue mostrando caudal

    # F1: precarga exacta y reloj detenido con el cuadro abierto.
    f1.btn_fermentacion.invoke()
    cuadro, t = app._dialogo, app.reloj.t
    app._tick()
    assert app.reloj.t == t and "cuadro abierto" in app.estado_var.get()
    cuadro.btn_precargar.invoke()
    assert cuadro.leer() == dict(lote="LAB025", t0=app.reloj.inicio, volumen_L=2., iniciales=app.experimentos["F1"]["iniciales"])
    cuadro.btn_iniciar.invoke()
    assert not app.dialogo_abierto and app.op.actuales["F1"].situacion == "activa"
    np.testing.assert_array_equal(app.gestor.entregas[0][2][0][0], app.fuente.co2("F1", t - H, t)["s"][0] - app.reloj.inicio)

    # F2: errores de ingreso, copia desde F1 y condiciones que faltan.
    f2.btn_fermentacion.invoke()
    cuadro = app._dialogo
    cuadro.textos["X"].set("0")
    cuadro.textos["G"].set("abc")
    cuadro.btn_iniciar.invoke()
    [error] = app.respuestas["errores"]
    assert "código del lote" in error and "Biomasa viable" in error and "Glucosa" in error and app.dialogo_abierto
    cuadro.copia.set("F1 · LAB025")
    cuadro.copiar()
    cuadro.textos["lote"].set("LAB026")
    cuadro.textos["N"].set("")
    cuadro.textos["E"].set("10,5")
    cuadro.btn_iniciar.invoke()
    ferm = app.op.actuales["F2"]
    assert "Falta: YAN" in app.respuestas["preguntas"][-1] and ferm.situacion == "pendiente"
    assert ferm.t0 == int(app.reloj.t) and ferm.iniciales == {**app.experimentos["F1"]["iniciales"], "E": 10.5, "N": None}
    avanzar(app, 2.5)
    assert f2.btn_fermentacion["text"] == "Completar condiciones" and f2.estado_lote["text"] == "Falta: YAN"
    assert not app.op.series["F2"] and len(app.op.series["F1"]) == 5
    assert "± " in f1.ekf_valores["GF"].get() and "2,5 h: corrige" in f1.ultima_ventana.get()
    f2.btn_fermentacion.invoke()
    app._dialogo.textos["N"].set("249")
    app._dialogo.btn_iniciar.invoke()
    avanzar(app, 3.)
    assert app.op.actuales["F2"].iniciales["N"] == .249 and len(app.op.series["F2"]) == 4
    assert f3.estado_lote["text"] == "Sin fermentación en curso"

    # Los gráficos abren con y sin fermentación.
    app.reproduciendo = False
    for f in ("F1", "F3"):
        app.abrir_ekf(f)
        app.abrir_co2(f)
    app.update_idletasks()
    assert len(app._graficos_ekf["F1"].ejes[0].lines) == 4 and "LAB025" in app._graficos_co2["F1"].top.title()
    app.on_close()


def test_recuperar_en_la_gui(entorno, monkeypatch):
    salida, *_ = entorno
    carpeta, sesion, abiertas = respaldos.sesion_recuperable(salida.parent) if (salida / "sesion.json").exists() else pytest.skip()
    assert carpeta == salida and [d["fermentador"] for d in abiertas] == ["F1", "F2"]
    app = abrir(entorno, monkeypatch, abiertas, sesion["reloj_s"])
    app._tick()
    f1, f2, _ = app.ferms
    assert app.reloj.t >= sesion["reloj_s"] and len(app.op.series["F1"]) >= 6 and f1.caja_ekf["text"] == "EKF · LAB025"
    assert app.flow_samples["F1"][0][0] < replay.a_fecha(sesion["reloj_s"])
    app.respuestas["si"] = False                        # no confirma: sigue igual
    f1.btn_finalizar.invoke()
    assert app.op.actuales["F1"]
    app.respuestas["si"] = True
    f1.btn_finalizar.invoke()
    app.after_cancel(app._tick_job)
    app._tick()
    assert app.op.actuales["F1"] is None and f1.ekf_valores["GF"].get() == "--"
    app.on_close()
    assert [d["fermentador"] for d in respaldos.sesion_recuperable(salida.parent)[2]] == ["F2"]
    eventos = [e["evento"] for e in respaldos.TablaCSV(salida / "Backup/backup_global_eventos.csv", (), ("evento",)).leer()]
    assert eventos.count("fermentacion_recuperada") == 2 and eventos[-1] == "sesion_cerrada"


def test_automatico_no_entrega_nada_adelantado_ni_repetido(tmp_path, entorno, monkeypatch):
    """Cada lectura y la nutrición llegan una vez y no antes de su hora. No corre el EKF: revisa solo la entrega."""
    import panel_replay

    monkeypatch.setattr(GestorDirecto, "enviar", lambda *a, **k: None)
    _, experimentos, fuente = entorno
    app = abrir((tmp_path, experimentos, fuente), monkeypatch, automatico=True)
    horas = 100.
    avanzar(app, horas)
    for f, e in experimentos.items():
        propias, previo = [m for m in app.gestor.entregas if m[0] == f], -1.
        for _, t_h, co2, temperatura, pulsos in propias:
            for s in (co2[0], temperatura[0], np.array([3600. * t for t, _ in pulsos])):
                assert ((s <= H * t_h + 1e-6) & (s > previo - 1e-6)).all()
            previo = H * t_h
        enviado = np.concatenate([m[2][0] for m in propias])
        np.testing.assert_array_equal(enviado, fuente.co2(f, app.reloj.inicio - 1, app.reloj.t)["s"] - app.reloj.inicio)
        [(hora, dosis)] = [p for m in propias for p in m[4]]
        original = {"F1": 89.18333333333334, "F2": 89.08333333333333, "F3": 70.21666666666667}[f]
        assert abs(hora - original) < 1e-10 and dosis == e["nutriciones"][0]["masa_n_g"] / 2. == 0.09241332323996973
    assert panel_replay.base.SIMULADOR
    json.dumps(app.op._documento(app.op.actuales["F1"], app.reloj.t))
    app.on_close()
