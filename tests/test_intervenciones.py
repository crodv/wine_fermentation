"""Exclusión del CO₂ de los muestreos en el replay (experimental)."""
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "gui_replay"))

import ekf_en_linea as linea
from ekf_intervenciones import EKFConIntervenciones
from fermentacion import ekf, intervenciones as iv, perturbaciones_co2 as perturbaciones
from fermentacion.datos import cargar_config

AJUSTES = linea.cargar_ajustes(RAIZ / "configs", "parametros_calibracion_secuencial.json")
CC = AJUSTES.co2_ventanas
INFO = dict(lab="PRUEBA", inoculacion="2026-11-23 10:00:00", inicio_h=0., horizonte_h=2., volumen_L=2.,
            iniciales=dict(X=1.5, N=.2, G=75., F=75., E=10.), pulsos=[])
SIMPLE = iv.AjustesIntervenciones(.7, "simple")
CD_EMISOR = 2.5             # g/L de CO₂ disuelto, sobresaturado: hay emisión desde el inicio
RIGUROSA = iv.AjustesIntervenciones(.7, "mismos_intervalos")
SIN_TIEMPO = ["segundos_calculo", "motivo"]


def lecturas(horas=2., semilla=0):
    """CO₂ cada 10 s y temperatura cada 3 s, en segundos desde la inoculación."""
    azar = np.random.default_rng(semilla)
    s = np.arange(7., horas * 3600., 10.)
    st = np.arange(20., horas * 3600., 3.)
    return ((s, np.round(6. + 2. * s / 3600. + azar.normal(0., .3, len(s)), 4)),
            (st, np.round(16. + .8 * np.sin(st / 3000.) + azar.normal(0., .1, len(st)), 1)))


def correr(filtro, co2, temperatura, pulsaciones=(), tramo_h=.5, hasta=2.):
    """Entrega datos y pulsaciones en tramos, como el replay a cierta velocidad."""
    resultados, previo = [], 0.
    for fin in np.unique(np.r_[np.arange(tramo_h, hasta, tramo_h), hasta]):
        a, b = previo * 3600., fin * 3600.
        for inicio, duracion in pulsaciones:
            if a < inicio <= b:
                filtro.agregar_intervencion(inicio, duracion)
        for (s, v), agregar in ((co2, filtro.agregar_co2), (temperatura, filtro.agregar_temperatura)):
            m = (s > a) & (s <= b)
            agregar(s[m], v[m])
        resultados += list(filtro.avanzar(fin))
        previo = fin
    return (pd.concat([r["estados"] for r in resultados]),
            pd.DataFrame([r["ventana"] for r in resultados]).set_index("fin_h"))


def ventana(exclusiones, horas, fin=.5, cobertura=.7):
    return iv.evaluar_ventana(horas, np.ones(len(horas)), fin, exclusiones, CC, cobertura)


def minutos(*pares):
    return [(a / 60., b / 60.) for a, b in pares]


CADA_10S = np.arange(10., 3601., 10.) / 3600.


# ---------------------------------------------------------------- ventanas

def test_intervencion_dentro_de_una_ventana_no_es_un_hueco():
    v = ventana(minutos((10, 15)), CADA_10S[CADA_10S <= .5])
    assert v.valida and v.excluidas == 30 and v.lecturas == 150
    assert v.cobertura == pytest.approx(25 / 30) and v.minutos_excluidos == pytest.approx(5.)
    np.testing.assert_allclose(v.utiles, minutos((0, 10), (15, 30)))


@pytest.mark.parametrize("minutos_excluidos, umbral, valida", [
    (3, .9, True), (5, .9, False), (5, .8, True), (7, .8, False), (7, .7, True), (10, .7, False), (10, .6, True)])
def test_cobertura_minima(minutos_excluidos, umbral, valida):
    v = ventana(minutos((10, 10 + minutos_excluidos)), CADA_10S[CADA_10S <= .5], cobertura=umbral)
    assert v.valida == valida and v.motivo == ("" if valida else "cobertura")


def test_cobertura_usa_los_intervalos_y_no_el_numero_de_lecturas():
    """La mitad de las lecturas cubre el mismo tiempo: misma cobertura."""
    todas = CADA_10S[CADA_10S <= .5]
    a, b = ventana(minutos((10, 15)), todas), ventana(minutos((10, 15)), todas[1::2])
    assert b.lecturas == a.lecturas / 2 and b.cobertura == pytest.approx(a.cobertura)


@pytest.mark.parametrize("falla, valida", [
    ((11, 14), True),       # falla cubierta por la exclusión (10–15)
    ((8.2, 12), True),      # sobresale 1,8 min: menos de 2
    ((7, 12), False),       # sobresale 3 min: hueco real
    ((20, 23), False)])     # falla en un tramo que debía medirse
def test_falla_instrumental_superpuesta(falla, valida):
    h = CADA_10S[CADA_10S <= .5]
    h = h[(h <= falla[0] / 60) | (h > falla[1] / 60)]
    v = ventana(minutos((10, 15)), h)
    assert v.valida == valida and v.motivo == ("" if valida else "hueco")


def test_tramos_superpuestos_y_ventana_totalmente_excluida():
    assert iv.unir_tramos([(3., 5.), (1., 2.), (4., 6.)]) == [(1., 2.), (3., 6.)]
    v = ventana(minutos((0, 30)), CADA_10S[CADA_10S <= .5])
    assert not v.valida and np.isnan(v.flujo) and v.cobertura == 0. and v.excluidas == 180


# --------------------------------------------------------------------- EKF

def test_sin_intervenciones_es_identico_al_ekf_de_referencia():
    co2, temperatura = lecturas()
    estados, ventanas = correr(linea.EKFEnLinea(INFO, AJUSTES), co2, temperatura)
    for opciones in (SIMPLE, RIGUROSA):
        e, v = correr(EKFConIntervenciones(INFO, AJUSTES, opciones), co2, temperatura)
        pd.testing.assert_frame_equal(e, estados, check_exact=True)
        columnas = [c for c in ventanas if c != "segundos_calculo"]
        pd.testing.assert_frame_equal(v[columnas], ventanas[columnas], check_exact=True)


@pytest.mark.parametrize("opciones", [SIMPLE, RIGUROSA])
def test_intervencion_entre_dos_ventanas_no_pierde_correcciones(opciones):
    """10:57–11:02 toca dos ventanas; ambas conservan datos y se siguen corrigiendo.
    Con la regla vigente de huecos se perderían tres correcciones."""
    co2, temperatura = lecturas()
    pulsaciones = [(57 * 60., 300.)]
    _, v = correr(EKFConIntervenciones(INFO, AJUSTES, opciones), co2, temperatura, pulsaciones)
    assert v.cobertura.to_list() == pytest.approx([1., 27 / 30, 28 / 30, 1.])
    assert v.valida.all() and v.asimilada.to_list() == [False, True, True, True]
    fuera = (co2[0] > 57 * 60) & (co2[0] <= 62 * 60)
    _, como_hueco = correr(linea.EKFEnLinea(INFO, AJUSTES), (co2[0][~fuera], co2[1][~fuera]), temperatura)
    assert como_hueco.asimilada.to_list() == [False] * 4 and como_hueco.valida.to_list() == [True, False, False, True]


def test_lecturas_excluidas_no_influyen():
    co2, temperatura = lecturas()
    dentro = (co2[0] > 2000.) & (co2[0] <= 2300.)
    sucio = np.where(dentro, 50., co2[1])
    for opciones in (SIMPLE, RIGUROSA):
        limpio, perturbado = (correr(EKFConIntervenciones(INFO, AJUSTES, opciones), (co2[0], q), temperatura,
                                     [(2000., 300.)])[0] for q in (co2[1], sucio))
        pd.testing.assert_frame_equal(limpio, perturbado, check_exact=True)


def test_prediccion_enmascarada_conserva_estado_y_ruido():
    """Enmascarar solo cambia la fila de la emisión: ni el estado, ni F, ni el
    ruido por paso (Q), aunque la exclusión corte el paso de 5 min."""
    base = linea.EKFEnLinea(INFO, AJUSTES)
    lote = replace(base.lote, tiempo=np.array([0., 1.]), temperatura_c=np.array([16., 17.]))
    argumentos = (lote, AJUSTES.theta, AJUSTES.gas, AJUSTES.regla, AJUSTES.config)
    normal, mascara = ekf._Prediccion(*argumentos), iv.PrediccionEnmascarada(*argumentos)
    z = base.ventana.z.copy()
    z[5] = CD_EMISOR
    a, corte, b = .25, .28, .25 + 1 / 12
    mascara.utiles = [(0., corte)]
    y, F, G = normal.con_jacobianos(z, a, b)
    ym, Fm, Gm = mascara.con_jacobianos(z, a, b)
    np.testing.assert_allclose(ym[:-1], y[:-1], rtol=1e-7)
    np.testing.assert_allclose(Fm[:-1], F[:-1], rtol=1e-4, atol=1e-6)
    np.testing.assert_allclose(Gm[:-1], G[:-1], rtol=1e-4, atol=1e-6)
    assert Gm.shape == G.shape                              # una perturbación por paso
    primero = normal.propagar(z, a, corte)
    assert ym[-1] == pytest.approx(primero[-1], rel=1e-9) and 0 < ym[-1] < y[-1]
    mascara.utiles = [(corte, 1.)]
    assert mascara.propagar(z, a, b)[-1] == pytest.approx(y[-1] - primero[-1], rel=1e-6)


def test_mismos_intervalos_compara_emision_y_tiempo_observados():
    """Predicho = g · (emisión en los tramos observados) / (tiempo observado)."""
    co2, temperatura = lecturas(.5)
    filtro = EKFConIntervenciones({**INFO, "horizonte_h": .5}, AJUSTES, RIGUROSA)
    filtro.ventana.media[5] = filtro.z_modelo[5] = CD_EMISOR
    _, v = correr(filtro, co2, temperatura, [(700., 400.)], hasta=.5)
    referencia = linea.EKFEnLinea({**INFO, "horizonte_h": .5}, AJUSTES)
    referencia.agregar_temperatura(*temperatura)
    tiempos, grados = referencia.perfil_temperatura(0., .5)
    referencia.prediccion.lote = replace(referencia.lote, tiempo=tiempos, temperatura_c=grados)
    referencia.ventana.media[5] = CD_EMISOR
    z, emision, cortes = referencia.ventana.z, 0., [0., 700 / 3600, 1100 / 3600, .5]
    for i, (a, b) in enumerate(zip(cortes, cortes[1:])):
        y = referencia.prediccion.propagar(z, a, b)
        z, emision = y[:-1], emision + (y[-1] if i != 1 else 0.)
    esperado = AJUSTES.gas.ganancia * emision / (.5 - 400 / 3600)
    completa = AJUSTES.gas.ganancia * referencia.prediccion.propagar(referencia.ventana.z, 0., .5)[-1] / .5
    assert esperado > 0 and abs(esperado / completa - 1.) > 2e-5        # distinto de la ventana completa
    assert v.predicho.iloc[0] == pytest.approx(esperado, rel=1e-6)
    assert v.sin_ekf.iloc[0] == pytest.approx(esperado, rel=1e-6)


# -------------------------------------------------------------- causalidad

@pytest.mark.parametrize("opciones", [SIMPLE, RIGUROSA])
def test_cambiar_el_futuro_no_altera_lo_publicado(opciones):
    """CO₂, temperatura y pulsaciones posteriores a 1,0 h no cambian nada hasta 1,0 h."""
    (s, q), (st, grados) = lecturas()
    pulsaciones = [(55 * 60., 420.)]                        # activa al cerrar la ventana de 1,0 h
    base, v = correr(EKFConIntervenciones(INFO, AJUSTES, opciones), (s, q), (st, grados), pulsaciones)
    otro, w = correr(EKFConIntervenciones(INFO, AJUSTES, opciones),
                     (s, np.where(s > 3600., 40., q)), (st, np.where(st > 3600., 25., grados)),
                     [*pulsaciones, (3601., 600.), (6000., 300.)])
    pd.testing.assert_frame_equal(base.loc[:1.], otro.loc[:1.], check_exact=True)
    pd.testing.assert_frame_equal(v.loc[:1.].drop(columns=SIN_TIEMPO), w.loc[:1.].drop(columns=SIN_TIEMPO),
                                  check_exact=True)
    assert not np.allclose(base.loc[1.5], otro.loc[1.5])    # el cambio sí actúa después


@pytest.mark.parametrize("opciones", [SIMPLE, RIGUROSA])
def test_la_velocidad_no_cambia_el_resultado(opciones):
    co2, temperatura = lecturas()
    pulsaciones = [(1700., 300.), (3600., 300.), (3700., 300.)]     # cruza un cierre, coincide con otro, se superpone
    lento, rapido, maximo = (correr(EKFConIntervenciones(INFO, AJUSTES, opciones), co2, temperatura, pulsaciones, tramo)
                             for tramo in (.07, .5, 2.))
    for otro in (rapido, maximo):
        pd.testing.assert_frame_equal(lento[0], otro[0], check_exact=True)
        pd.testing.assert_frame_equal(lento[1].drop(columns=SIN_TIEMPO), otro[1].drop(columns=SIN_TIEMPO),
                                      check_exact=True)


def test_pulsacion_tardia_no_modifica_ventanas_cerradas():
    co2, temperatura = lecturas(1.)
    filtro = EKFConIntervenciones({**INFO, "horizonte_h": 1.}, AJUSTES, SIMPLE)
    correr(filtro, co2, temperatura, hasta=.5)
    filtro.agregar_intervencion(1500., 600.)                # 25–35 min, con la ventana de 30 min cerrada
    assert filtro.exclusiones == [(.5, 2100. / 3600.)]
    filtro.agregar_intervencion(600., 300.)                 # terminó antes del cierre: no hace nada
    assert filtro.exclusiones == [(.5, 2100. / 3600.)]


def test_las_muestras_quimicas_no_entran_al_ekf():
    co2, temperatura = lecturas(.5)
    a, b = (correr(EKFConIntervenciones({**INFO, "horizonte_h": .5, "observaciones": o}, AJUSTES, SIMPLE),
                   co2, temperatura, hasta=.5)[0] for o in ([], [dict(t_h=.2, estado="G", valor=999.)]))
    pd.testing.assert_frame_equal(a, b, check_exact=True)


# ---------------------------------------------------- análisis retrospectivo

def test_deteccion_distingue_cortes_de_ceros_reales():
    s = np.arange(0., 1200., 10.)
    corriente = np.full(len(s), 3.8)                        # caudal cero real: 3,8 mA
    corriente[60:68] = [12.15, 12.15, -.1, 12.15, -.09, 25., 12.16, 12.15]
    cfg = json.loads((RAIZ / "configs/experimentales/intervenciones_co2.json").read_text(encoding="utf-8"))["deteccion"]
    assert perturbaciones.detectar(s, corriente, cfg) == [(60, 67)]
    assert perturbaciones.detectar(s, np.full(len(s), 3.8), cfg) == []


def test_muestreos_de_lab025_027():
    """Nueve muestras y un POSTNUT por lote, sin repetir por análisis ni contar la
    inoculación; cada uno tiene una perturbación propia en la señal."""
    ruta = RAIZ / "configs/experimentales/intervenciones_co2.json"
    cfg = json.loads(ruta.read_text(encoding="utf-8"))
    eventos = perturbaciones.eventos_registrados(RAIZ)
    muestreos = eventos.loc[eventos.tipo.eq("muestreo")]
    assert muestreos.groupby("lab").size().to_dict() == dict(LAB025=10, LAB026=10, LAB027=10)
    assert muestreos.t_h.min() > 0 and not muestreos.duplicated(["lab", "hora"]).any()
    episodios = perturbaciones.caracterizar(
        perturbaciones.leer_co2(RAIZ, cargar_config(RAIZ, "datos_lab025_027.json")), eventos, cfg["deteccion"])
    propios = episodios.loc[episodios.tipo.eq("muestreo")]
    assert len(propios) == 30 and not propios.duplicated(["lab", "hora_anotada"]).any()
    pulsos = perturbaciones.pulsaciones(episodios, "inicio", -1., 5.)
    assert [len(p) for p in pulsos.values()] == [10, 10, 10]
    assert iv.cargar_ajustes(ruta).observacion in iv.OBSERVACIONES
