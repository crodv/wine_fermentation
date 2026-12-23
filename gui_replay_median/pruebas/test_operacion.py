"""Fermentaciones, respaldos y recuperación, sin pantalla."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

import operacion
import respaldos
from apoyo import AJUSTES, CONFIGS, INICIALES, MEDIANA, T0, FuenteSimulada, GestorDirecto

H = 3600.
FUENTE = FuenteSimulada()


def abrir(carpeta, corrida=1, ajustes=AJUSTES):
    archivos = respaldos.Respaldos(carpeta)
    return operacion.Operacion(("F1", "F2", "F3"), FUENTE, GestorDirecto(), archivos, ajustes, MEDIANA,
                               CONFIGS["parametros"], corrida)


def avanzar(op, desde_h, hasta_h, paso_h=.21):
    for h in [*np.arange(desde_h + paso_h, hasta_h, paso_h), hasta_h]:
        op.alimentar(T0 + H * h)
        op.recibir(T0 + H * h)


def tabla(carpeta, nombre="ekf"):
    with open(Path(carpeta) / f"Backup/backup_global_{nombre}.csv", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def cortar(op):
    """Lo que queda si el programa muere: nada se cierra ordenadamente."""
    op.respaldos._bloqueo.close()


def reabrir(carpeta, ahora_h, ajustes=AJUSTES):
    documentos = respaldos.leer_estados(carpeta)
    op = abrir(carpeta, documentos[-1]["corrida"] + 1, ajustes)
    for d in documentos:
        if d["situacion"] != "finalizada":
            op.recuperar(d, T0 + H * ahora_h)
    op.recibir(T0 + H * ahora_h)
    return op


@pytest.fixture(scope="module")
def continua(tmp_path_factory):
    carpeta = tmp_path_factory.mktemp("continua")
    op = abrir(carpeta)
    for f in ("F1", "F2"):
        op.registrar(f, f"LAB-{f}", T0, 2., INICIALES, T0)
    avanzar(op, 0., 6.)
    return dict(op=op, carpeta=carpeta)


def test_una_fila_por_cierre_con_todo_lo_pedido(continua):
    filas = tabla(continua["carpeta"])
    assert [f["cierre"] for f in filas if f["fermentador"] == "F1"] == [str(i) for i in range(1, 13)]
    assert filas[0]["timestamp"] == "2026-11-23 17:42:00"                  # reloj simulado
    for columna in ("X", "N", "G", "F", "E", "GF", "sd_X", "sd_GF", "co2_medido", "co2_predicho", "ganancia", "NIS"):
        assert np.isfinite(float(filas[-1][columna])), columna
    assert {f["asimilacion"] for f in filas} == {"corrige", "válida, sin corregir", "no válida"}
    eventos = [e["evento"] for e in tabla(continua["carpeta"], "eventos") if e["fermentador"] == "F1"]
    assert eventos == ["inoculacion_registrada", "ekf_iniciado", "nutricion", "co2_no_valido", "co2_valido"]


@pytest.mark.parametrize("corte_h, perder", [(1.3, False), (2.9, True), (4.35, True)])
def test_interrumpida_y_reanudada_es_igual_a_continua(continua, tmp_path, corte_h, perder):
    """Corte justo tras la nutrición o el hueco, con cierres calculados que no llegaron a guardarse."""
    op = abrir(tmp_path)
    for f in ("F1", "F2"):
        op.registrar(f, f"LAB-{f}", T0, 2., INICIALES, T0)
    avanzar(op, 0., corte_h - .7)
    op.gestor.perder = perder
    avanzar(op, corte_h - .7, corte_h)
    cortar(op)
    op = reabrir(tmp_path, corte_h)
    avanzar(op, corte_h, 6.)
    cortar(op)
    orden = lambda filas: sorted(({k: v for k, v in f.items()} for f in filas), key=lambda f: (f["fermentador"], int(f["cierre"])))
    assert orden(tabla(tmp_path)) == orden(tabla(continua["carpeta"]))
    sin_recuperar = lambda c: sorted(tuple(e.values()) for e in tabla(c, "eventos") if e["evento"] != "fermentacion_recuperada")
    assert sin_recuperar(tmp_path) == sin_recuperar(continua["carpeta"])
    a, b = (respaldos.leer_estados(c) for c in (tmp_path, continua["carpeta"]))
    assert a == b                                                       # estado completo, incluidas covarianzas
    assert [f["t_h"] for f in op.series["F1"]] == [f["t_h"] for f in continua["op"].series["F1"]]
    assert op.pulsos == continua["op"].pulsos


def test_corte_entre_el_csv_y_el_estado_no_duplica(continua, tmp_path, monkeypatch):
    op = abrir(tmp_path)
    op.registrar("F1", "LAB-F1", T0, 2., INICIALES, T0)
    avanzar(op, 0., 2.6)
    real = op.respaldos.guardar_estado
    monkeypatch.setattr(op.respaldos, "guardar_estado", lambda *a: (_ for _ in ()).throw(OSError("disco lleno")))
    avanzar(op, 2.6, 3.1)
    assert "disco lleno" in op.aviso_disco
    cortar(op)
    with open(op.respaldos.ekf.ruta, "a", encoding="utf-8") as f:
        f.write("2026-11-23 20:42:00,F1,LAB-F1,1,7,3.5,0.2")            # línea a medio escribir
    assert respaldos.leer_estados(tmp_path)[0]["ekf"]["cierres"] == 5 and len(tabla(tmp_path)) == 7
    op = reabrir(tmp_path, 3.1)
    avanzar(op, 3.1, 6.)
    cortar(op)
    assert tabla(tmp_path) == [f for f in tabla(continua["carpeta"]) if f["fermentador"] == "F1"]
    assert real is not None


def test_disco_con_falla_pasajera_se_reintenta(tmp_path, monkeypatch):
    op = abrir(tmp_path)
    op.registrar("F1", "LAB-F1", T0, 2., INICIALES, T0)
    real = op.respaldos.ekf.agregar
    monkeypatch.setattr(op.respaldos.ekf, "agregar", lambda fila: (_ for _ in ()).throw(PermissionError("abierto en Excel")))
    avanzar(op, 0., 1.1)
    assert op.aviso_disco and not Path(op.respaldos.ekf.ruta).exists()
    monkeypatch.setattr(op.respaldos.ekf, "agregar", real)
    avanzar(op, 1.1, 1.2)
    assert not op.aviso_disco and [f["cierre"] for f in tabla(tmp_path)] == ["1", "2"]
    cortar(op)


def test_completar_despues_reconstruye_desde_la_inoculacion(continua, tmp_path):
    op = abrir(tmp_path)
    parciales = {**INICIALES, "E": None, "N": None}
    ferm = op.registrar("F1", "LAB-F1", T0, None, parciales, T0 + 60.)
    assert ferm.faltantes == ["volumen", "etanol", "YAN"] and ferm.situacion == "pendiente"
    avanzar(op, 0., 3.2)
    assert not Path(op.respaldos.ekf.ruta).exists()
    cortar(op)                                                          # también se recupera pendiente
    op = reabrir(tmp_path, 3.2)
    assert op.actuales["F1"].faltantes == ["volumen", "etanol", "YAN"]
    op.completar("F1", "LAB-F1", T0, 2., INICIALES, T0 + H * 3.2)
    avanzar(op, 3.2, 6.)
    cortar(op)
    assert tabla(tmp_path) == [f for f in tabla(continua["carpeta"]) if f["fermentador"] == "F1"]


def test_reemplazar_y_finalizar(tmp_path):
    op = abrir(tmp_path)
    op.registrar("F1", "LAB-A", T0, 2., INICIALES, T0)
    avanzar(op, 0., 1.1)
    op.registrar("F1", "LAB-B", T0 + 600., 2., INICIALES, T0 + H * 1.1)
    avanzar(op, 1.1, 1.8)
    assert [d["situacion"] for d in respaldos.leer_estados(tmp_path)] == ["finalizada", "activa"]
    assert respaldos.leer_estados(tmp_path)[0]["ekf"]["cierres"] == 2
    assert [(f["corrida"], f["cierre"]) for f in tabla(tmp_path)] == [("1", "1"), ("1", "2"), ("2", "1"), ("2", "2"), ("2", "3")]
    op.finalizar("F1", T0 + H * 1.8)
    assert op.actuales["F1"] is None and not op.abiertas()
    cortar(op)


def test_parametros_distintos_recalculan_aparte(tmp_path):
    from dataclasses import replace

    op = abrir(tmp_path)
    op.registrar("F1", "LAB-A", T0, 2., INICIALES, T0)
    avanzar(op, 0., 1.1)
    cortar(op)
    op = reabrir(tmp_path, 1.1, replace(AJUSTES, config=replace(AJUSTES.config, k_q=11.5)))
    assert [(d["corrida"], d["situacion"], d["parametros"]["k_Q"]) for d in respaldos.leer_estados(tmp_path)] == [
        (1, "finalizada", AJUSTES.config.k_q), (2, "activa", 11.5)]
    assert [(f["corrida"], f["cierre"]) for f in tabla(tmp_path)] == [("1", "1"), ("1", "2"), ("2", "1"), ("2", "2")]
    cortar(op)


def test_t0_imposible_se_rechaza(tmp_path):
    op = abrir(tmp_path)
    with pytest.raises(ValueError, match="posterior a la hora actual"):
        op.registrar("F1", "LAB-A", T0 + H, 2., INICIALES, T0)
    with pytest.raises(ValueError, match="No hay lecturas de temperatura"):
        op.registrar("F1", "LAB-A", T0 - 5 * H, 2., INICIALES, T0 + H)
    assert not respaldos.leer_estados(tmp_path)
    cortar(op)


def test_escritura_atomica_y_sesion_en_uso(tmp_path, monkeypatch):
    ruta = tmp_path / "estado.json"
    respaldos.escribir_atomico(ruta, "anterior")
    monkeypatch.setattr(respaldos.os, "replace", lambda *a: (_ for _ in ()).throw(OSError("corte")))
    with pytest.raises(OSError):
        respaldos.escribir_atomico(ruta, "nuevo")
    monkeypatch.undo()
    assert ruta.read_text(encoding="utf-8") == "anterior"
    a = respaldos.Respaldos(tmp_path)
    with pytest.raises(respaldos.SesionEnUso):
        respaldos.Respaldos(tmp_path)
    a.cerrar()
    respaldos.Respaldos(tmp_path).cerrar()


def test_se_ofrece_la_sesion_abierta_mas_reciente(tmp_path):
    for nombre, terminada in (("2026-01-01", False), ("2026-01-02", False), ("2026-01-03", True)):
        op = abrir(tmp_path / nombre)
        if nombre != "2026-01-02":
            op.registrar("F1", "LAB-A", T0, None, {}, T0)
        op.respaldos.guardar_sesion(dict(reloj_s=T0, velocidad=60., terminada=terminada))
        cortar(op)
    carpeta, sesion, abiertas = respaldos.sesion_recuperable(tmp_path)
    assert carpeta.name == "2026-01-01" and [d["lote"] for d in abiertas] == ["LAB-A"]
    respaldos.descartar_sesion(carpeta)
    assert respaldos.sesion_recuperable(tmp_path) is None
    assert json.loads((carpeta / "sesion.json").read_text(encoding="utf-8"))["reloj_s"] == T0
