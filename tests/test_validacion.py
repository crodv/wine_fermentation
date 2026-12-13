"""Verifica la preparación de LAB016–024.

`tests/datos/validacion_16_3.npz` se generó una sola vez, el 2026-12-02, con el
código original del repositorio anterior (celdas 1, 3, 12 y 13 del notebook
16_2 e integrador por eventos de 16_3_clean_figures). Contiene, por lote: malla,
temperatura, pulso, condiciones iniciales, CO₂ observado, horas de muestreo y
la trayectoria con los parámetros 16_3.

Diferencias intencionales con esa referencia:
- En LAB019–021 el punto inicial de biomasa medido usa la X₀ corregida
  (`configs/biomass_initial_conditions.json`).
- En LAB016–018, G₀, F₀, N₀ y E₀, y en LAB022–024, E₀, son la media de
  LAB019–021 en t = 0 (decisión del usuario del 2026-12-02). La reproducción de
  las trayectorias 16_3 usa las condiciones iniciales de la referencia.
"""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fermentacion import modelo
from fermentacion.datos import cargar_config, lotes_validacion

RAIZ = Path(__file__).resolve().parents[1]
REF = np.load(RAIZ / "tests/datos/validacion_16_3.npz")
LABS = [f"LAB{i:03d}" for i in range(16, 25)]
HEREDAN = ["LAB016", "LAB017", "LAB018"]
HEREDAN_E = ["LAB022", "LAB023", "LAB024"]
FUENTES = ["LAB019", "LAB020", "LAB021"]


@pytest.fixture(scope="module")
def lotes():
    return lotes_validacion(RAIZ)


def test_lotes_presentes(lotes):
    assert sorted(lotes) == LABS


@pytest.mark.parametrize("lab", LABS)
def test_entradas_y_co2(lotes, lab):
    lv = lotes[lab]
    l = lv.lote
    np.testing.assert_array_equal(l.tiempo, REF[f"{lab}/time"])
    np.testing.assert_allclose(l.temperatura_c, REF[f"{lab}/temperature"], rtol=1e-12)
    np.testing.assert_allclose(np.array(l.pulsos, float), REF[f"{lab}/pulse"], rtol=1e-14)
    propios = [i for i, e in enumerate(modelo.ESTADOS) if e not in lv.iniciales_heredadas]
    np.testing.assert_allclose(np.array([l.iniciales[e] for e in modelo.ESTADOS])[propios],
                               REF[f"{lab}/initials"][propios], rtol=1e-14)
    np.testing.assert_allclose(lv.co2.index, REF[f"{lab}/co2_t"], rtol=1e-14)
    np.testing.assert_allclose(lv.co2.to_numpy(), REF[f"{lab}/co2"], rtol=1e-12, equal_nan=True)
    if f"{lab}/horizonte" in REF:
        assert lv.horizonte == pytest.approx(float(REF[f"{lab}/horizonte"]), rel=1e-14)


def test_iniciales_heredadas(lotes):
    esperado = dict(G=79.10666666666667, F=79.84333333333333, N=0.22892766666666667, E=11.917524)
    for lab in HEREDAN:
        lv = lotes[lab]
        assert lv.iniciales_heredadas == ("G", "F", "N", "E")
        for e, v in esperado.items():
            assert lv.lote.iniciales[e] == pytest.approx(v, rel=1e-12)
            assert lv.lote.iniciales[e] == pytest.approx(np.mean([lotes[f].lote.iniciales[e] for f in FUENTES]),
                                                         rel=1e-14)
        # X₀ no se hereda: recuento del usuario.
        assert lv.lote.iniciales["X"] == pytest.approx(float(REF[f"{lab}/initials"][0]), rel=1e-14) == .39
    for lab in HEREDAN_E:
        assert lotes[lab].iniciales_heredadas == ("E",)
        assert lotes[lab].lote.iniciales["E"] == pytest.approx(esperado["E"], rel=1e-12)
    for lab in FUENTES:
        assert lotes[lab].iniciales_heredadas == ()


def test_observaciones_lab016_018(lotes):
    for lab in HEREDAN:
        obs = lotes[lab].observaciones
        # Solo X y G+F (densidad): los valores heredados no son mediciones.
        assert set(obs.estado) == {"X", "GF"}
        x0 = obs.loc[(obs.estado == "X") & np.isclose(obs.t_h, 0.)]
        assert len(x0) == 1 and x0.valor.iloc[0] == .39
        dens = lotes[lab].muestras["densidad"]
        gf = obs.loc[obs.estado == "GF"]
        dentro = dens.loc[dens.t_h.between(0., lotes[lab].horizonte)].sort_values("t_h")
        np.testing.assert_allclose(gf.valor, 2.5 * (dentro.density_g_l.to_numpy() - 1000.), rtol=1e-14)


def test_observaciones_lab019_024(lotes):
    for lab in LABS[3:]:
        lv = lotes[lab]
        obs = lv.observaciones
        assert obs.t_h.min() >= -1e-6 and obs.t_h.max() <= lv.horizonte + 1e-9
        # La primera medición de cada estado es la que fija la condición inicial.
        inicial = obs.groupby("estado").valor.first()
        for e in ("X", "N", "G", "F"):
            assert inicial[e] == pytest.approx(lv.lote.iniciales[e], rel=1e-12), (lab, e)
    assert set(lotes["LAB019"].observaciones.estado) == {"X", "N", "G", "F", "GF", "E"}
    assert set(lotes["LAB022"].observaciones.estado) == {"X", "N", "G", "F", "GF"}


@pytest.mark.parametrize("lab", LABS)
def test_horas_de_muestreo(lotes, lab):
    columna = "t_h" if lab <= "LAB021" else "hours"
    for nombre, tabla in lotes[lab].muestras.items():
        clave = f"{lab}/muestras_{nombre}"
        if clave in REF:
            np.testing.assert_allclose(tabla[columna].to_numpy(float), REF[clave], rtol=1e-12, atol=1e-12)


def test_biomasa_inicial_corregida(lotes):
    x0 = cargar_config(RAIZ, "biomass_initial_conditions.json")["corrected_measurements"]
    for lab, valor in x0.items():
        assert lotes[lab].lote.iniciales["X"] == valor
        quimica = lotes[lab].muestras["quimica"]
        inicial = quimica.loc[np.isclose(quimica.t_h, 0.), "X_viable_g_l"].dropna()
        assert len(inicial) == 1 and inicial.iloc[0] == valor


@pytest.mark.parametrize("lab", LABS)
def test_trayectorias_16_3(lotes, lab):
    theta, regla = modelo.cargar_parametros(RAIZ / "configs/parametros_16_3.json")
    lote = replace(lotes[lab].lote, iniciales=dict(zip(modelo.ESTADOS, REF[f"{lab}/initials"].tolist())))
    tabla = modelo.simular(lote, theta, regla)
    np.testing.assert_allclose(tabla[list(modelo.ESTADOS)].to_numpy(), REF[f"{lab}/sim_alguno_16_3"],
                               rtol=1e-7, atol=1e-10)


def test_yan_tratado_en_validacion(lotes):
    """Mismo tratamiento que la calibración: ≤ 20 mg N/L a cero y exclusión desde
    agotamiento + 12 h (decisión del usuario del 2026-12-12). Las lecturas
    originales quedan en `observaciones_crudas`."""
    def yan(obs):
        n = obs.loc[obs.estado.eq("N")]
        return dict(zip(n.t_h.round(2), (1000 * n.valor).round(1)))
    lab019 = yan(lotes["LAB019"].observaciones)
    assert lab019[70.5] == 0. and 87.5 not in lab019 and 166. not in lab019   # agotamiento 70,5 h
    assert yan(lotes["LAB019"].observaciones_crudas)[70.5] == 19.2
    lab021 = yan(lotes["LAB021"].observaciones)
    assert lab021[40.] == 0. and lab021[64.] == 0. and 87.5 not in lab021      # agotamiento 64 h
    assert 166. not in yan(lotes["LAB020"].observaciones)                      # agotamiento 87,5 h
    for lab in ("LAB022", "LAB023", "LAB024"):                                  # sin agotamiento tras el pulso
        assert yan(lotes[lab].observaciones) == yan(lotes[lab].observaciones_crudas)
    for lab, lv in lotes.items():
        otras = lambda o: o.loc[o.estado.ne("N")].reset_index(drop=True)
        pd.testing.assert_frame_equal(otras(lv.observaciones), otras(lv.observaciones_crudas))
