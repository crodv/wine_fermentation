import os
from pathlib import Path
import sys
import tkinter as tk

import pytest

CARPETA = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CARPETA))


def test_arranque_sin_hardware(tmp_path, monkeypatch):
    monkeypatch.setenv("SIMULADOR", "1")
    monkeypatch.setenv("SAMPLE_PERIOD_SEC", "10")
    try:
        raiz = tk.Tk()
    except tk.TclError as e:
        pytest.skip(f"No hay servidor gráfico: {e}")
    raiz.withdraw()
    raiz.destroy()
    from panel_real import AppReal
    from fuente_real import FuenteReal
    from respaldos import Respaldos
    from gestor_ekf import GestorEKF
    from ekf_mediana import cargar_estimador
    import balance
    config = dict(carpeta_configs=CARPETA / "configs", parametros="parametros_calibracion_secuencial.json")
    ajustes, mediana = cargar_estimador(**config)
    fuente = FuenteReal(tmp_path / "lecturas.sqlite")
    respaldos = Respaldos(tmp_path)
    gestor = GestorEKF(("F1", "F2", "F3"), config)
    try:
        monkeypatch.chdir(tmp_path)
        app = AppReal(fuente, gestor, respaldos, ajustes, mediana, config["parametros"],
                      balance.cargar_nutricion(config["carpeta_configs"]), [])
        app.withdraw()
        app.update()
        assert len(app.ferms) == 3
        app.abrir_fermentacion("F1")
        app.update()
        app._dialogo.cerrar()
        from panel_real import segundos
        import time
        t0 = segundos()-10
        app.op.registrar("F1", "PRUEBA", t0, 2., dict(X=.4, N=.25, G=80., F=80., E=12.), segundos())
        app.abrir_nutricion("F1")
        app.update()
        app._dialogo.cerrar()
        app.registrar_dosis_manual("F1")
        app.update()
        app._dialogo.cerrar()
        p = app.ferms[0]
        # El cebado manual puede hacerse aun con un lote activo.
        p.toggle_manual_nut()
        assert p._nut_led_on
        assert "F1" not in app._pulso_en_curso
        p.toggle_manual_nut()
        assert not p._nut_led_on
        assert app.op.actuales["F1"].volumen[0] == 2.
        assert not app.op.actuales["F1"].nutriciones
        assert "F1" not in app._pulsos

        # El calendario sí registra el aporte después de parar la bomba.
        import control_tablero as base
        from datetime import timedelta
        hora = base.now()
        monkeypatch.setattr(base, "now", lambda: hora)
        p.cal_nut = {base.ymd(hora.date()): [{"time": hora.strftime("%H:%M"), "value": 92.}]}
        p._last_min = None
        p.update_process()
        assert p._nut_led_on
        assert app._pulsos["F1"]["origen"] == "calendario"
        app._pulso_en_curso["F1"] = time.monotonic()-92.
        p.nut_running_until = hora - timedelta(seconds=1)
        p.update_process()
        assert not p._nut_led_on
        assert app.op.actuales["F1"].volumen[0] == pytest.approx(2.100004, abs=.0002)
        assert len(app.op.actuales["F1"].nutriciones) == 1

        # El final del calendario delimita la dosis incluso si la bomba sigue manualmente.
        p._last_min = None
        p.update_process()
        p.toggle_manual_nut()
        app._pulso_en_curso["F1"] = time.monotonic()-92.
        p.nut_running_until = hora - timedelta(seconds=1)
        p.update_process()
        assert p._nut_led_on
        assert len(app.op.actuales["F1"].nutriciones) == 2
        p.toggle_manual_nut()
        assert len(app.op.actuales["F1"].nutriciones) == 2

        # Una bomba ya encendida manualmente no inicia una dosis automática.
        p.toggle_manual_nut()
        p._last_min = None
        p.update_process()
        assert "F1" not in app._pulso_en_curso
        p.nut_running_until = hora - timedelta(seconds=1)
        p.update_process()
        p.toggle_manual_nut()
        assert len(app.op.actuales["F1"].nutriciones) == 2
        assert app.op.actuales["F1"].volumen[0] == pytest.approx(2.200008, abs=.0004)

        # Una nutrición aplicada manualmente se incorpora solo mediante el diálogo.
        app.registrar_dosis_manual("F1")
        app.update()
        app._dialogo.btn_confirmar.invoke()
        assert not app.dialogo_abierto
        assert len(app.op.actuales["F1"].nutriciones) == 3
        assert app.op.actuales["F1"].volumen[0] == pytest.approx(2.300008, abs=.0004)
        # Completar una condición pendiente: t0 aparece escrito y sigue el mismo registro.
        t0 = float(int(segundos())-10)
        app.op.registrar("F2", "PENDIENTE", t0, 2., dict(X=.4, N=None, G=80., F=80., E=12.), segundos())
        pendiente = app.op.actuales["F2"]
        app.abrir_fermentacion("F2")
        app.update()
        cuadro = app._dialogo
        assert cuadro.leer()["t0"] == t0
        cuadro.textos["N"].set("250")
        cuadro.btn_iniciar.invoke()
        assert not app.dialogo_abierto
        assert app.op.actuales["F2"] is pendiente
        assert (pendiente.situacion, pendiente.t0, pendiente.iniciales["N"]) == ("activa", t0, .25)
        app.abrir_ekf("F1")
        app.update()
        app._graficos_ekf["F1"].cerrar()
        app.on_close()
        assert (tmp_path / "Backup/backup_global_temperatura.csv").exists()
        assert (tmp_path / "Backup/backup_global_co2.csv").exists()
    finally:
        gestor.cerrar()
        fuente.cerrar()
        respaldos.cerrar()
