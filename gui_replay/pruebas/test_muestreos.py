"""Botón Iniciar/Finalizar muestreo del replay: estados, exclusión y causalidad.

    python -m pytest gui_replay/pruebas
"""
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPLAY = Path(__file__).resolve().parents[1]
RAIZ = REPLAY.parent
sys.path[:0] = [str(REPLAY), str(RAIZ / "src")]

import ekf_en_linea as linea
import muestreos
import replay
from ekf_intervenciones import EKFConIntervenciones
from ekf_muestreos import EKFConMuestreos
from muestreos import FIN, INICIO, OperadorSimulado, RegistroMuestreos

AJUSTES = linea.cargar_ajustes(RAIZ / "configs", "parametros_calibracion_secuencial.json")
MUESTREO = muestreos.cargar_ajustes(REPLAY / "muestreo.json")
INFO = dict(lab="PRUEBA", inoculacion="2026-11-23 10:00:00", inicio_h=0., horizonte_h=2., volumen_L=2.,
            iniciales=dict(X=1.5, N=.2, G=75., F=75., E=10.), pulsos=[])
SIN_TIEMPO = ["segundos_calculo", "motivo"]


def lecturas(horas=2., semilla=0):
    """CO₂ cada 10 s y temperatura cada 3 s, en segundos desde la inoculación."""
    azar = np.random.default_rng(semilla)
    s, st = np.arange(7., horas * 3600., 10.), np.arange(20., horas * 3600., 3.)
    return ((s, np.round(6. + 2. * s / 3600. + azar.normal(0., .3, len(s)), 4)),
            (st, np.round(16. + .8 * np.sin(st / 3000.) + azar.normal(0., .1, len(st)), 1)))


def nuevo(info=INFO, muestreo=MUESTREO):
    return EKFConMuestreos(info, AJUSTES, muestreo)


def correr(filtro, co2, temperatura, eventos=(), tramo_s=1800., hasta_s=7200.):
    """Entrega datos y pulsaciones en tramos, como el replay a cierta velocidad."""
    resultados, a = [], 0.
    while a < hasta_s:
        b = min(a + tramo_s, hasta_s)
        for tipo, segundo in eventos:
            if a < segundo <= b:
                filtro.agregar_evento(tipo, segundo)
        for (s, v), agregar in ((co2, filtro.agregar_co2), (temperatura, filtro.agregar_temperatura)):
            m = (s > a) & (s <= b)
            agregar(s[m], v[m])
        for r in filtro.avanzar(b / 3600.):
            assert r["ventana"]["fin_h"] * 3600. <= b + 1e-6        # nada se publica antes de su cierre
            resultados.append(r)
        a = b
    return tablas(resultados)


def tablas(resultados):
    return (pd.concat([r["estados"] for r in resultados]),
            pd.DataFrame([r["ventana"] for r in resultados]).set_index("fin_h"))


def iguales(uno, otro, hasta=np.inf):
    for a, b in zip(uno, otro):
        a, b = (t.drop(columns=SIN_TIEMPO, errors="ignore").loc[lambda x: x.index <= hasta + 1e-9] for t in (a, b))
        pd.testing.assert_frame_equal(a, b, check_exact=True)


# ----- botón -----

def test_el_boton_alterna_y_registra_ambas_horas():
    r = RegistroMuestreos(60.)
    assert r.estado(0.) == ("libre", 0.)
    assert r.anotar(INICIO, 100.) and not r.anotar(INICIO, 110.)
    assert r.estado(265.) == ("activo", 165.)                       # contador ascendente
    assert r.tramos_h() == [(100. / 3600., np.inf)]                 # sin término mientras esté activo
    assert r.anotar(FIN, 400.) and not r.anotar(FIN, 410.)
    assert r.lista == [dict(inicio=100., fin=400., origen="manual")]
    assert r.estado(430.) == ("recuperacion", 30.) and r.estado(460.) == ("libre", 0.)
    assert r.tramos_h() == [(100. / 3600., 460. / 3600.)]


def test_nunca_se_finaliza_solo():
    r = RegistroMuestreos(60.)
    r.anotar(INICIO, 0.)
    assert r.estado(MUESTREO.aviso_s + 1.)[0] == "activo" and r.estado(1e6) == ("activo", 1e6)


def test_lo_simulado_no_interrumpe_un_muestreo_manual():
    r = RegistroMuestreos(60.)
    r.anotar(INICIO, 100., "manual")
    assert not r.anotar(INICIO, 150., "simulado") and not r.anotar(FIN, 200., "simulado")
    assert r.activo and r.anotar(FIN, 300., "manual")
    r.anotar(INICIO, 500., "simulado")
    assert r.anotar(FIN, 520., "manual") and not r.anotar(FIN, 600., "simulado")


@pytest.mark.parametrize("velocidad", [1., 60., 600., None])
def test_el_operador_pulsa_a_su_hora_y_cada_fermentador_es_independiente(velocidad):
    t0 = replay.dt.datetime(2026, 11, 24, 8)
    s0 = replay.a_segundos(t0)
    programa = {"F1": [(s0 + 90.5, INICIO), (s0 + 200., FIN)], "F2": [(s0 + 150., INICIO), (s0 + 700., FIN)], "F3": []}
    operador, reloj = OperadorSimulado(programa), replay.Reloj(t0, t0 + replay.dt.timedelta(seconds=900), velocidad)
    vistos, registros = {f: [] for f in programa}, {f: RegistroMuestreos(60.) for f in programa}
    activos = []
    while not reloj.terminado:
        desde, hasta = reloj.avanzar(.2 if velocidad != 1. else 2., operador.proxima(reloj.t))
        for f in programa:
            for segundo, tipo in operador.pulsaciones(f, desde, hasta):
                assert segundo <= reloj.t                           # nunca antes de su hora
                registros[f].anotar(tipo, segundo, "simulado")
                vistos[f].append((segundo, tipo))
        activos.append(tuple(bool(registros[f].activo) for f in programa))
    assert vistos == programa
    # A cualquier velocidad la pantalla pasa por cada estado del botón.
    assert {(True, False, False), (True, True, False), (False, True, False), (False, False, False)} == set(activos)


# ----- EKF -----

def test_sin_muestreos_es_identico_al_ekf_original():
    co2, temperatura = lecturas()
    original, con_boton = (correr(f, co2, temperatura) for f in (linea.EKFEnLinea(INFO, AJUSTES), nuevo()))
    comunes = original[1].columns
    iguales(original, (con_boton[0], con_boton[1][comunes]))


def test_equivale_a_la_exclusion_ya_validada_con_el_mismo_tramo():
    """20–26 min más 1 min de recuperación = exclusión de 7 min; y otra que cruza un cierre."""
    co2, temperatura = lecturas()
    previo = EKFConIntervenciones(INFO, AJUSTES, MUESTREO.ekf)
    previo.agregar_intervencion(1200., 420.)
    previo.agregar_intervencion(3420., 360.)
    iguales(correr(previo, co2, temperatura),
            correr(nuevo(), co2, temperatura, [(INICIO, 1200.), (FIN, 1560.), (INICIO, 3420.), (FIN, 3720.)]))


def test_excluye_solo_lo_afectado_y_conserva_las_correcciones():
    """Muestreo de 27 a 32 min: cruza el cierre de los 30 min y no pierde correcciones."""
    co2, temperatura = lecturas()
    eventos = [(INICIO, 1620.), (FIN, 1920.)]
    _, v = correr(nuevo(), co2, temperatura, eventos)
    _, sin = correr(nuevo(), co2, temperatura)
    assert v.valida.all() and (v.asimilada == sin.asimilada).all()
    s = co2[0]
    assert v.excluidas.sum() == ((s > 1620.) & (s <= 1980.)).sum()
    perturbado = np.where((s > 1620.) & (s <= 1980.), 50., co2[1])
    iguales(correr(nuevo(), co2, temperatura, eventos), correr(nuevo(), (s, perturbado), temperatura, eventos))


def test_no_conoce_el_termino_antes_de_que_ocurra():
    """Con el muestreo activo, lo publicado no depende de cuándo terminará."""
    co2, temperatura = lecturas()
    salidas = [correr(nuevo(), co2, temperatura, [(INICIO, 1700.), *fin])
               for fin in ([], [(FIN, 1801.)], [(FIN, 2500.)], [(FIN, 7100.)])]
    for otra in salidas[1:]:
        iguales(salidas[0], otra, hasta=.5)
    iguales(salidas[0], salidas[3], hasta=1.5)
    assert salidas[1][1].excluidas[1.] < salidas[2][1].excluidas[1.] < salidas[3][1].excluidas[1.]


def test_cada_ventana_usa_solo_pulsaciones_ya_ocurridas():
    """Aunque lleguen juntas en un paso largo, se aplican en orden y a su hora."""
    co2, temperatura = lecturas()
    filtro, aplicadas = nuevo(), {}
    original = filtro.registro.tramos_h
    filtro.registro.tramos_h = lambda *a: aplicadas.setdefault(round(filtro.t, 6), original(*a))
    correr(filtro, co2, temperatura, [(INICIO, 1700.), (FIN, 2100.), (INICIO, 5000.), (FIN, 5600.)], tramo_s=7200.)
    primero, segundo = (1700. / 3600., 2160. / 3600.), 5000. / 3600.
    assert aplicadas == {0.: [(primero[0], np.inf)], .5: [primero], 1.: [primero, (segundo, np.inf)],
                         1.5: [primero, (segundo, 5660. / 3600.)]}


@pytest.mark.parametrize("corte_h", [.5, 1., 1.5])
def test_cambiar_o_borrar_el_futuro_no_altera_lo_publicado(corte_h):
    (s, q), (st, grados) = lecturas()
    eventos = [(INICIO, 1700.), (FIN, 2000.), (INICIO, 5000.), (FIN, 5300.)]
    corte = 3600. * corte_h
    base = correr(nuevo(), (s, q), (st, grados), eventos)
    falso = correr(nuevo(), (s, np.where(s > corte, 50., q)), (st, np.where(st > corte, 35., grados)),
                   [*(e for e in eventos if e[1] <= corte), (INICIO, corte + 900.)])
    iguales(base, falso, hasta=corte_h)
    truncado = correr(nuevo(), (s[s <= corte], q[s <= corte]), (st[st <= corte], grados[st <= corte]),
                      [e for e in eventos if e[1] <= corte], hasta_s=corte)
    iguales(tuple(t.loc[t.index <= corte_h + 1e-9] for t in base), truncado)


def test_la_velocidad_no_cambia_el_resultado():
    co2, temperatura = lecturas()
    eventos = [(INICIO, 1707.), (FIN, 1893.5), (INICIO, 4000.), (FIN, 4111.)]
    lento = correr(nuevo(), co2, temperatura, eventos, tramo_s=12.)
    for tramo in (120., 1800., 7200.):
        iguales(lento, correr(nuevo(), co2, temperatura, eventos, tramo_s=tramo))


def test_muestreo_largo_no_corrige_pero_el_modelo_avanza():
    co2, temperatura = lecturas()
    estados, v = correr(nuevo(), co2, temperatura, [(INICIO, 1900.)])          # nunca se finaliza
    assert v.valida.tolist() == [True, False, False, False] and not v.asimilada[1.:].any()
    assert v.motivo.tolist() == ["", "pocas lecturas", "sin lecturas", "sin lecturas"]
    tarde = estados.loc[1.:]
    assert len(tarde) > 10 and (np.diff(tarde.G + tarde.F) < 0).all() and np.isfinite(tarde.to_numpy(float)).all()


@pytest.mark.parametrize("minutos, valida", [(10.9, True), (11.1, False)])
def test_cobertura_minima_con_recuperacion(minutos, valida):
    """60 % de 30 min: 11 min de muestreo más 1 de recuperación."""
    co2, temperatura = lecturas()
    _, v = correr(nuevo(), co2, temperatura, [(INICIO, 1900.), (FIN, 1900. + 60. * minutos)])
    assert v.valida[1.] == valida and v.motivo[1.] == ("" if valida else "cobertura")


def test_falla_del_instrumento_durante_o_despues_del_muestreo():
    (s, q), temperatura = lecturas()
    eventos = [(INICIO, 2000.), (FIN, 2200.)]                                   # excluye hasta 2260 s
    for a, b, valida in ((2000., 2250., True), (2100., 2300., True), (2100., 2400., False), (3000., 3150., False)):
        m = (s <= a) | (s > b)
        _, v = correr(nuevo(), (s[m], q[m]), temperatura, eventos)
        assert v.valida[1.] == valida, (a, b)
        assert v.motivo[1.] == ("" if valida else "hueco")
        assert v.asimilada[1.5] == valida                                       # dos válidas consecutivas


# ----- pulsaciones simuladas y proceso real -----

def test_pulsaciones_simuladas_de_lab025_027():
    import armar_paquete

    t = armar_paquete.muestreos_simulados()
    for tipo, por_lote in (("muestreo", 10), ("nutrición", 1)):
        assert t.loc[t.tipo.eq(tipo)].groupby("lab").size().to_dict() == dict.fromkeys(("LAB025", "LAB026", "LAB027"), por_lote)
    assert len(t) == 33
    assert (t.primera_perturbada - t.inicio_simulado == pd.Timedelta(seconds=30)).all()
    assert (t.fin_simulado - t.ultima_perturbada).dt.total_seconds().between(1, 30).all()
    assert t.duracion_simulada_min.nunique() > 10 and t.duracion_simulada_min.between(.8, 6.5).all()
    for _, g in t.groupby("fermentador"):
        assert (g.inicio_simulado.to_numpy()[1:] > g.fin_simulado.to_numpy()[:-1]).all()


def test_el_fin_simulado_espera_a_que_la_meseta_no_vuelva():
    from simular_muestreos import ultima_perturbada

    deteccion = dict(corriente_corte_mA=1.1, rango_meseta_mA=[11.5, 12.6], tolerancia_meseta_mA=.06)
    #            corte, meseta, corte | señal de vuelta | meseta otra vez | normal ... meseta casual a los 200 s
    corriente = [6., 0., 12., 0., 7., 7., 7., 12., 12.] + [8.] * 14 + [12., 8.]
    registro = pd.DataFrame(dict(current_ma=corriente, hora=pd.Timestamp("2026-01-01") + pd.to_timedelta(
        10 * np.arange(len(corriente)), unit="s")))
    fin = registro.hora[3]
    assert ultima_perturbada(registro, fin, deteccion, 90.) == registro.hora[8]
    assert ultima_perturbada(registro, fin, deteccion, 30.) == fin


def test_el_proceso_del_ekf_recibe_las_pulsaciones_sin_adelanto():
    """`GestorEKF` con procesos reales da lo mismo que el filtro directo."""
    import time

    co2, temperatura = lecturas(1.)
    info = {**INFO, "horizonte_h": 1.}
    eventos = [(INICIO, 1700.), (FIN, 1950.)]
    gestor = linea.GestorEKF({"F1": info}, RAIZ / "configs", "parametros_calibracion_secuencial.json", muestreo=MUESTREO)
    try:
        enviados, limite, resultados, a = [], time.monotonic() + 60., [], 0.
        for b in np.arange(300., 3601., 300.):
            nuevos = [e for e in eventos if a < e[1] <= b]
            enviados += [(b, e) for e in nuevos]
            tramo = [(x[(x > a) & (x <= b)], y[(x > a) & (x <= b)]) for x, y in (co2, temperatura)]
            gestor.enviar("F1", b / 3600., *tramo, nuevos)
            a = b
        while len(resultados) < 2 and not gestor.errores and time.monotonic() < limite:
            resultados += [r for _, r in gestor.recoger()]
            time.sleep(.05)
        assert not gestor.errores and all(e[1] <= b for b, e in enviados)
        iguales(correr(nuevo(info), co2, temperatura, eventos, hasta_s=3600.), tablas(resultados))
    finally:
        gestor.cerrar()
