"""Verifica que el código del repositorio reproduce la calibración 16_3.

`tests/datos/trayectorias_16_3.npz` se generó una sola vez, el 2026-12-02, con
el código original del repositorio anterior (celdas 1 y 3 del notebook 16_2 y
el integrador por eventos de 16_3_clean_figures). Contiene los lotes LAB004–009
ya preparados, sus trayectorias con los parámetros 16_3, el valor del objetivo
y un lote sintético donde la glucosa se agota con nitrógeno disponible.
"""
from pathlib import Path

import numpy as np
import pytest

from fermentacion import modelo
from fermentacion.calibracion import residuos
from fermentacion.datos import cargar_config, lotes_calibracion

RAIZ = Path(__file__).resolve().parents[1]
REF = np.load(RAIZ / "tests/datos/trayectorias_16_3.npz")
THETA, REGLA = modelo.cargar_parametros(RAIZ / "configs/parametros_16_3.json")
CONFIG = cargar_config(RAIZ)


@pytest.fixture(scope="module")
def lotes():
    return lotes_calibracion(RAIZ, CONFIG)[0]


def test_parametros_16_3():
    assert REGLA == "alguno_16_3"
    assert set(THETA) == set(modelo.PARAMETROS)
    assert THETA["Kie0"] == pytest.approx(168.1204117857583, rel=1e-15)


def test_preparacion_de_lotes(lotes):
    assert [l.nombre for l in lotes] == CONFIG["lotes"]
    for l in lotes:
        np.testing.assert_array_equal(l.tiempo, REF[f"{l.nombre}/time"])
        np.testing.assert_allclose(l.temperatura_c, REF[f"{l.nombre}/temperature"], rtol=1e-12)
        np.testing.assert_array_equal(np.array(l.pulsos, float), REF[f"{l.nombre}/pulse"])
        np.testing.assert_array_equal([l.iniciales[e] for e in modelo.ESTADOS],
                                      REF[f"{l.nombre}/initials"])
        for e in modelo.ESTADOS:
            np.testing.assert_array_equal(l.observaciones[e], REF[f"{l.nombre}/obs_{e}"])


def test_trayectorias_16_3(lotes):
    for l in lotes:
        sim = modelo.simular(l, THETA, "alguno_16_3")[list(modelo.ESTADOS)].to_numpy()
        np.testing.assert_allclose(sim, REF[f"{l.nombre}/sim_alguno_16_3"], rtol=1e-7, atol=1e-9)


def test_objetivo_16_3(lotes):
    r = residuos(THETA, lotes, CONFIG["ponderacion"], "alguno_16_3")
    assert len(r) == int(REF["n_residuos"]) == 283
    assert float(np.mean(r * r)) == pytest.approx(float(REF["mse_alguno_16_3"]), rel=1e-7)


def _lote_sintetico():
    t = REF["SYN01/time"]
    return modelo.Lote("sintetico", "SYN01", t, np.full(len(t), 22.), ((30., .12),),
                       {e: np.full(len(t), np.nan) for e in modelo.ESTADOS},
                       dict(X=.3, N=.20, G=6., F=60., E=5.))


def test_agotamiento_de_glucosa_16_3():
    sim = modelo.simular(_lote_sintetico(), THETA, "alguno_16_3")[list(modelo.ESTADOS)]
    np.testing.assert_allclose(sim.to_numpy(), REF["SYN01/sim_alguno_16_3"], rtol=1e-7, atol=1e-9)


def test_balance_corregido_cobra_todo_al_azucar_restante():
    lote = _lote_sintetico()
    y = np.array([1., .1, 0., 30., 20.])          # glucosa agotada, con nitrógeno
    d_corr = modelo.derivadas(10., y, THETA, lote, "alguno")
    d_163 = modelo.derivadas(10., y, THETA, lote, "alguno_16_3")
    mu = modelo.tasas(THETA, lote.temperatura(10.), *y)["mu"]
    assert d_corr[2] == d_163[2] == 0.
    assert d_163[3] - d_corr[3] == pytest.approx(mu * y[0] / THETA["Yxg"], rel=1e-12)
    assert d_corr[0] == pytest.approx(d_163[0]) and d_corr[1] == pytest.approx(d_163[1])


def test_sin_azucar_no_hay_crecimiento():
    lote = _lote_sintetico()
    y = np.array([1., .1, 0., 0., 80.])
    for regla in modelo.REGLAS:
        d = modelo.derivadas(10., y, THETA, lote, regla)
        assert d[1] == 0. and d[2] == d[3] == 0.
        assert d[0] <= 0.


def test_reglas_iguales_mientras_quedan_ambos_azucares():
    lote = _lote_sintetico()
    y = np.array([1., .1, 20., 30., 20.])
    np.testing.assert_array_equal(modelo.derivadas(10., y, THETA, lote, "alguno"),
                                  modelo.derivadas(10., y, THETA, lote, "alguno_16_3"))
