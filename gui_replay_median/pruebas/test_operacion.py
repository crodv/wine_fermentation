"""Fermentaciones, respaldos y recuperación, sin pantalla."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

import balance
import operacion
import respaldos
from apoyo import AJUSTES, CONFIGS, INICIALES, LIQUIDA, MEDIANA, NUTRICION, T0, FuenteSimulada, GestorDirecto

H = 3600.
FUENTE = FuenteSimulada()


def abrir(carpeta, corrida=1, ajustes=AJUSTES):
    archivos = respaldos.Respaldos(carpeta)
    return operacion.Operacion(("F1", "F2", "F3"), FUENTE, GestorDirecto(), archivos, ajustes, MEDIANA,
                               CONFIGS["parametros"], NUTRICION, corrida)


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
    assert op.actuales["F1"].eventos == continua["op"].actuales["F1"].eventos


def test_corte_entre_el_csv_y_el_estado_no_duplica(continua, tmp_path, monkeypatch):
    op = abrir(tmp_path)
    op.registrar("F1", "LAB-F1", T0, 2., INICIALES, T0)
    avanzar(op, 0., 2.9)
    monkeypatch.setattr(op.respaldos, "guardar_estado", lambda *a: (_ for _ in ()).throw(OSError("disco lleno")))
    avanzar(op, 2.9, 3.1)
    assert "disco lleno" in op.aviso_disco
    cortar(op)
    with open(op.respaldos.ekf.ruta, "a", encoding="utf-8") as f:
        f.write("2026-11-23 20:42:00,F1,LAB-F1,1,7,3.5,0.2")            # línea a medio escribir
    assert respaldos.leer_estados(tmp_path)[0]["ekf"]["cierres"] == 5 and len(tabla(tmp_path)) == 7
    op = reabrir(tmp_path, 3.1)
    avanzar(op, 3.1, 6.)
    cortar(op)
    assert tabla(tmp_path) == [f for f in tabla(continua["carpeta"]) if f["fermentador"] == "F1"]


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


# ----- extracciones y nutrición líquida -----
RETIROS = [(1.2, 50.), (2.8, 50.), (3.5, 30.)]              # F1; el último, en el límite de una ventana


def con_eventos(op, desde, hasta):
    """Avanza de `desde` a `hasta` y registra cada retiro al llegar a su hora."""
    for h, mL in [r for r in RETIROS if desde < r[0] <= hasta]:
        avanzar(op, desde, h)
        op.extraer("F1", mL, T0 + H * h)
        desde = h
    if hasta > desde:
        avanzar(op, desde, hasta)


def iniciar(carpeta):
    op = abrir(carpeta)
    op.registrar("F1", "LAB-F1", T0, 2., INICIALES, T0, LIQUIDA)
    op.registrar("F2", "LAB-F2", T0, 2., INICIALES, T0)
    return op


def volumen(carpeta):
    columnas = ("fermentador", "t_h", "evento", "numero", "volumen_antes_L", "volumen_despues_L", "retirado_mL",
                "anadido_mL", "modalidad", "fda_g", "sfx_g", "n_g")
    return [tuple(e[c] for c in columnas) for e in tabla(carpeta, "eventos") if e["numero"]]


@pytest.fixture(scope="module")
def con_volumen(tmp_path_factory):
    carpeta = tmp_path_factory.mktemp("volumen")
    op = iniciar(carpeta)
    con_eventos(op, 0., 5.)
    cortar(op)
    return carpeta


def test_registro_completo_de_eventos(con_volumen, continua):
    n = balance.masa_nitrogeno(.4, 1., NUTRICION[1])
    filas = [f for f in volumen(con_volumen) if f[0] == "F1"]
    assert [(f[1], f[2], f[3], *(round(float(x), 6) for x in f[4:6]), f[6], f[7]) for f in filas] == [
        ("1.2", "extraccion", "1", 2., 1.95, "50.0", ""), ("2.7", "nutricion", "2", 1.95, 2.05, "", "100.0"),
        ("2.8", "extraccion", "3", 2.05, 2., "50.0", ""), ("3.5", "extraccion", "4", 2., 1.97, "30.0", "")]
    assert filas[1][8:] == ("liquida", "0.4", "1.0", str(n))
    d1, d2 = respaldos.leer_estados(con_volumen)
    assert (d1["volumen_L"], round(d1["volumen_actual_L"], 6), d1["nutricion"]["modalidad"]) == (2., 1.97, "liquida")
    assert [e["fecha_hora"] for e in d1["eventos"]] == ["2026-11-23 18:24:00", "2026-11-23 19:54:00", "2026-11-23 20:00:00",
                                                        "2026-11-23 20:42:00"]
    # F2 no se entera de lo que pasa en F1.
    assert (d2["volumen_actual_L"], [e["modalidad"] for e in d2["eventos"]]) == (2., ["directa"])
    otro = lambda c: [f for f in tabla(c) if f["fermentador"] == "F2" and float(f["t_h"]) <= 5.]
    assert otro(con_volumen) == otro(continua["carpeta"])


@pytest.mark.parametrize("corte_h, perder", [
    (1.19, False), (1.2, False), (1.3, False), (1.6, True),     # antes, justo después y con el cierre sin guardar
    (2.75, False), (2.85, False), (3.5, False), (3.9, True)])
def test_recuperar_con_eventos_es_igual_a_continua(con_volumen, tmp_path, corte_h, perder):
    op = iniciar(tmp_path)
    con_eventos(op, 0., corte_h - .35 if perder else corte_h)
    op.gestor.perder = perder
    con_eventos(op, corte_h - .35 if perder else corte_h, corte_h)
    cortar(op)
    documentos = respaldos.leer_estados(tmp_path)
    assert max(map(operacion.ultima_hora, documentos)) <= T0 + H * corte_h
    op = reabrir(tmp_path, corte_h)
    con_eventos(op, corte_h, 5.)
    cortar(op)
    orden = lambda c: sorted((tuple(f.values()) for f in tabla(c)))
    assert orden(tmp_path) == orden(con_volumen)
    assert sorted(volumen(tmp_path)) == sorted(volumen(con_volumen))
    assert respaldos.leer_estados(tmp_path) == respaldos.leer_estados(con_volumen)     # estado, covarianza y eventos


def test_corte_entre_guardar_la_extraccion_y_el_csv(con_volumen, tmp_path, monkeypatch):
    op = iniciar(tmp_path)
    avanzar(op, 0., 1.2)
    monkeypatch.setattr(op.respaldos.eventos, "agregar", lambda fila: (_ for _ in ()).throw(PermissionError("en uso")))
    op.extraer("F1", 50., T0 + H * 1.2)
    assert op.aviso_disco and not volumen(tmp_path)
    cortar(op)
    op = reabrir(tmp_path, 1.2)
    con_eventos(op, 1.2, 5.)
    cortar(op)
    assert sorted(volumen(tmp_path)) == sorted(volumen(con_volumen))


def test_extraccion_que_no_se_pudo_guardar_no_se_registra(tmp_path, monkeypatch):
    op = iniciar(tmp_path)
    avanzar(op, 0., 1.)
    monkeypatch.setattr(op.respaldos, "guardar_estado", lambda *a: (_ for _ in ()).throw(OSError("disco lleno")))
    with pytest.raises(OSError):
        op.extraer("F1", 50., T0 + H)
    monkeypatch.undo()
    assert not op.actuales["F1"].eventos
    for mL in (0., -1., 2000.):
        with pytest.raises(ValueError):
            op.extraer("F1", mL, T0 + H)
    with pytest.raises(ValueError, match="volumen inicial"):
        op.extraer("F3", 50., T0 + H)
    assert not op.actuales["F1"].eventos and not volumen(tmp_path)
    cortar(op)


def test_cambiar_la_modalidad_antes_y_despues_del_pulso(con_volumen, tmp_path):
    """Se puede elegir después de iniciar. No hay pulsos dobles ni cambian los ya registrados."""
    op = abrir(tmp_path)
    op.registrar("F1", "LAB-F1", T0, 2., INICIALES, T0)
    avanzar(op, 0., 2.)
    op.ajustar_nutricion("F1", LIQUIDA, T0 + H * 2.)
    avanzar(op, 2., 2.9)
    op.ajustar_nutricion("F1", NUTRICION[0], T0 + H * 2.9)
    cortar(op)
    op = reabrir(tmp_path, 2.9)
    avanzar(op, 2.9, 4.)
    [nutricion] = op.actuales["F1"].eventos
    assert nutricion["modalidad"] == "liquida" and op.actuales["F1"].volumen == (2.1, 0., 100.)
    assert len(volumen(tmp_path)) == 1
    cortar(op)


def test_extraccion_con_condiciones_pendientes(con_volumen, tmp_path):
    """Queda registrada y entra al cálculo cuando se completan, también si se corrige el volumen inicial."""
    op = abrir(tmp_path)
    op.registrar("F1", "LAB-F1", T0, 1.8, {**INICIALES, "N": None}, T0, LIQUIDA)
    con_eventos(op, 0., 3.9)
    assert [round(e["volumen_despues_L"], 6) for e in op.actuales["F1"].eventos] == [1.75, 1.85, 1.8, 1.77]
    cortar(op)
    op = reabrir(tmp_path, 3.9)
    with pytest.raises(ValueError, match="volumen inicial"):
        op.completar("F1", "LAB-F1", T0, None, INICIALES, T0 + H * 3.9)
    op.completar("F1", "LAB-F1", T0, 2., INICIALES, T0 + H * 3.9)
    avanzar(op, 3.9, 5.)
    cortar(op)
    propias = lambda c: [f for f in tabla(c) if f["fermentador"] == "F1"]
    assert propias(tmp_path) == propias(con_volumen)
    assert respaldos.leer_estados(tmp_path)[0]["ekf"] == respaldos.leer_estados(con_volumen)[0]["ekf"]


def test_sesion_de_otra_version_no_se_ofrece(tmp_path):
    op = abrir(tmp_path / "2026-01-01")
    op.registrar("F1", "LAB-A", T0, 2., INICIALES, T0)
    op.respaldos.guardar_sesion(dict(reloj_s=T0, velocidad=60., terminada=False))
    cortar(op)
    assert respaldos.sesion_recuperable(tmp_path)
    [ruta] = (tmp_path / "2026-01-01").glob("Backup/estados/*.json")
    ruta.write_text(ruta.read_text(encoding="utf-8").replace('"version": 2', '"version": 1'), encoding="utf-8")
    assert respaldos.sesion_recuperable(tmp_path) is None
