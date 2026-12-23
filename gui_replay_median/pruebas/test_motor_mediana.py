"""El motor con mediana frente al del notebook, y su estado guardado."""
import functools
import inspect
import json

import numpy as np
import pandas as pd
import pytest

import ekf_en_linea
import replay
from apoyo import AJUSTES, INICIALES, MEDIANA, RAIZ, T0, FuenteSimulada
from ekf_mediana import CurvaMediana, EKFConMediana, huella
from fermentacion import replay_mediana

INFO = dict(lab="PRUEBA", inoculacion=str(replay.a_fecha(T0)), inicio_h=0., horizonte_h=float("inf"), volumen_L=2.,
            iniciales=INICIALES)
MOTOR = functools.partial(EKFConMediana, mediana=MEDIANA)


def entradas(fuente, f="F1", desde=-1e9, hasta=1e9):
    c, t = fuente.co2(f, T0 + desde, T0 + hasta), fuente.temperatura(f, T0 + desde, T0 + hasta)
    return (c["s"] - T0, c["flow_sccm"]), (t["s"] - T0, t["T"])


def correr(motor, fuente, cortes_h, alterar=lambda m: m):
    """Entrega por tramos, como el replay a distintas velocidades. `alterar` corre tras cada cierre."""
    filas, previo = [], -1e9
    pulsos = [((s - T0) / 3600., n / 2.) for s, n in fuente.masa]
    for hasta in cortes_h:
        co2, temperatura = entradas(fuente, desde=previo, hasta=3600. * hasta)
        nuevos = [p for p in pulsos if previo / 3600. < p[0] <= hasta]
        for fila in motor.procesar(hasta, co2, temperatura, nuevos):
            filas.append(fila)
        previo = 3600. * hasta
        motor = alterar(motor)
    return pd.DataFrame(filas).set_index("t_h").drop(columns="segundos_calculo")


@pytest.fixture(scope="module")
def fuente():
    return FuenteSimulada()


@pytest.fixture(scope="module")
def continua(fuente):
    return correr(MOTOR(INFO, AJUSTES), fuente, [6.])


def test_el_motor_copiado_es_el_del_notebook():
    original = pytest.importorskip("gui_replay.ekf_en_linea")
    for nombre in ("EKFEnLinea", "cargar_ajustes", "Ajustes"):
        assert inspect.getsource(getattr(ekf_en_linea, nombre)) == inspect.getsource(getattr(original, nombre))


def test_igual_al_notebook_con_las_mismas_entradas(fuente, continua):
    """`replay_mediana.ejecutar` con el motor original es lo que corre el notebook."""
    from gui_replay.ekf_en_linea import EKFEnLinea

    (s, q), (st, t) = entradas(fuente, desde=-.5)
    registro = replay_mediana.Registro({**INFO, "horizonte_h": 6.}, (s, q, np.full(len(s), 2.)), (st, t),
                                       tuple(((x - T0) / 3600., n / 2.) for x, n in fuente.masa))
    esperado = replay_mediana.ejecutar(EKFEnLinea, AJUSTES, registro, MEDIANA.minutos, MEDIANA.hueco_min)
    assert len(continua) == 12 and list(continua.index) == list(esperado.estados.index)
    for c in esperado.estados:
        np.testing.assert_array_equal(continua[c], esperado.estados[c], err_msg=c)
    for mia, suya in dict(co2_medido="medido", co2_predicho="predicho", co2_sin_ekf="sin_ekf").items():
        np.testing.assert_array_equal(continua[mia], esperado.ventanas[suya])
    for c in ("innovacion", "S", "NIS", "valida", "asimilada", "lecturas"):
        np.testing.assert_array_equal(continua[c], esperado.ventanas[c])
    assert 0 < continua.asimilada.sum() < continua.valida.sum() < len(continua)      # incluye un hueco
    assert (continua.G - continua.G_sin_ekf).abs().max() > .5                        # las correcciones pesan


def test_no_depende_de_la_velocidad_ni_usa_el_futuro(fuente, continua):
    lento = correr(MOTOR(INFO, AJUSTES), fuente, np.arange(.13, 6.01, .13).tolist() + [6.])
    pd.testing.assert_frame_equal(lento, continua, check_exact=True)
    corto = correr(MOTOR(INFO, AJUSTES), fuente, [2.99])
    pd.testing.assert_frame_equal(corto, continua.loc[:2.5], check_exact=True)


def test_guardar_y_restaurar_en_cada_cierre_no_cambia_nada(fuente):
    """El estado pasa por texto JSON, como en el disco. Se compara también el estado final."""
    finales = []

    def reiniciar(motor):
        texto = json.dumps(motor.estado(), allow_nan=False)
        nuevo = MOTOR(INFO, AJUSTES)
        nuevo.restaurar(json.loads(texto))
        assert json.dumps(nuevo.estado(), allow_nan=False) == texto
        finales.append(texto)
        return nuevo

    motor, cortes = MOTOR(INFO, AJUSTES), np.arange(.5, 6., .5)
    referencia = correr(motor, fuente, cortes)
    # Lo recibido después del último cierre no está en el estado: aquí cada entrega termina en un cierre.
    pd.testing.assert_frame_equal(correr(MOTOR(INFO, AJUSTES), fuente, cortes, reiniciar), referencia, check_exact=True)
    assert finales[-1] == json.dumps(motor.estado(), allow_nan=False)
    estado = json.loads(finales[-1])
    assert estado["pulsos"] and len(estado["mediana_co2"]) == 120
    assert max(estado["temperatura"]["segundos"]) <= 3600. * estado["t_h"]


def test_lecturas_repetidas_o_anteriores_a_t0_se_descartan(fuente, continua):
    co2, temperatura = entradas(fuente)
    filas = list(MOTOR(INFO, AJUSTES).procesar(1., co2, temperatura))
    repetidas = [tuple(np.repeat(x, 2) for x in c) for c in (co2, temperatura)]
    otra = list(MOTOR(INFO, AJUSTES).procesar(1., *repetidas))
    for a, b in zip(filas, otra):
        assert {k: v for k, v in a.items() if k != "segundos_calculo"} == {k: v for k, v in b.items() if k != "segundos_calculo"}
    assert filas[0]["lecturas"] == 180


def test_la_curva_dibujada_es_la_mediana_del_ekf(fuente, continua):
    curva = CurvaMediana(fuente, "F1", T0, MEDIANA)
    for hasta in np.arange(.2, 6.01, .2):
        h, q = curva.hasta(T0 + 3600. * hasta)
    bloque = (h > 2.5) & (h <= 3.)
    assert np.isclose(q[bloque].mean() * AJUSTES.factor_masa / 2., continua.at[3., "co2_medido"], rtol=1e-12)


def test_k_q_propio_y_huella():
    from dataclasses import replace
    from fermentacion import ekf
    from apoyo import CONFIGS

    original = ekf.cargar_configuracion(RAIZ / "configs/ekf.json", RAIZ / "configs" / CONFIGS["parametros"])
    assert np.isclose(AJUSTES.config.k_q, 17.32963394470172) and np.isclose(original.k_q, 11.535165091447197)
    assert AJUSTES.config.R == original.R and (MEDIANA.minutos, MEDIANA.hueco_min) == (20, 2)
    assert huella(AJUSTES, MEDIANA) != huella(replace(AJUSTES, config=original), MEDIANA)
