"""Pruebas de las piezas de las recalibraciones de 2026-12.

- Variante de YAN crudo de LAB004–009 y conversión de LAB019–021 a lotes de ajuste.
- Ajuste por bloques en paralelo: igual a la evaluación en serie y recupera
  parámetros conocidos en casos sintéticos.
- Ajuste de gas con medias de ventana, pesos del CO₂ autocorrelacionado y
  medidas de identificabilidad.
- LAB025–027 como lotes del modelo (decisiones del usuario del 2026-12-04).
- Coherencia de `configs/ajustes_recalibracion.json` y exclusión de muestras del
  objetivo (`excluir_del_ajuste`, decisión del usuario del 2026-12-05).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fermentacion import calibracion as cal
from fermentacion import gas, identificabilidad as idf, modelo
from fermentacion import recalibracion as rc
from fermentacion.datos import cargar_config, lote_de_calibracion, lotes_calibracion, lotes_validacion
from fermentacion.datos_lab025_027 import lotes_lab025_027, preparar_lab025_027

RAIZ = Path(__file__).resolve().parents[1]
THETA, _ = modelo.cargar_parametros(RAIZ / "configs/parametros_16_3.json")
GAS = gas.cargar_gas(RAIZ / "configs/parametros_16_3.json")
CONFIG = cargar_config(RAIZ)
AJUSTES = cargar_config(RAIZ, "ajustes_recalibracion.json")
PONDERACION = {k: v for k, v in AJUSTES["ponderacion"].items() if not k.startswith("_")}


@pytest.fixture(scope="module")
def calibracion():
    return {tratado: lotes_calibracion(RAIZ, CONFIG, yan_tratado=tratado)[0] for tratado in (True, False)}


@pytest.fixture(scope="module")
def validacion():
    return lotes_validacion(RAIZ)


def _lote_sintetico(horizonte=60., paso=1.):
    t = np.arange(0., horizonte + 1e-9, paso)
    return modelo.Lote("sintetico", "SYN_CAL", t, np.full(len(t), 22.), ((30., .06),),
                       {e: np.full(len(t), np.nan) for e in modelo.ESTADOS},
                       dict(X=.3, N=.2, G=100., F=100., E=0.))


# --- Datos --------------------------------------------------------------------

def test_yan_crudo_conserva_todas_las_lecturas(calibracion):
    tabla = pd.read_csv(RAIZ / "data/compatibility/chemistry/observations_cleaned_lab004_009.csv")
    for tratado, crudo in zip(calibracion[True], calibracion[False]):
        assert tratado.nombre == crudo.nombre
        filas = tabla.loc[tabla.batch.eq(crudo.nombre)].sort_values("time_h").drop_duplicates("time_h")
        medido = pd.to_numeric(filas.N_kg_m3, errors="coerce").clip(lower=0.).dropna()
        m = np.isfinite(crudo.observaciones["N"])
        np.testing.assert_allclose(crudo.tiempo[m], medido.index.map(filas.time_h).to_numpy(float))
        np.testing.assert_allclose(crudo.observaciones["N"][m], medido.to_numpy(float))
        # El tratamiento solo lleva a cero o excluye; lo demás coincide.
        t = tratado.observaciones["N"]
        iguales = np.isfinite(t) & (t > 0)
        np.testing.assert_array_equal(t[iguales], crudo.observaciones["N"][iguales])
        assert np.isfinite(crudo.observaciones["N"]).sum() >= np.isfinite(t).sum()
        for e in ("X", "G", "F", "E"):
            np.testing.assert_array_equal(tratado.observaciones[e], crudo.observaciones[e])


def test_lote_de_calibracion_lab019_021(validacion):
    regla = CONFIG["tratamiento_yan"]
    for lab in ("LAB019", "LAB020", "LAB021"):
        lv = validacion[lab]
        crudo, tratado = lote_de_calibracion(lv), lote_de_calibracion(lv, regla)
        assert crudo.tiempo[-1] == pytest.approx(lv.horizonte)
        assert crudo.pulsos == lv.lote.pulsos and crudo.iniciales == lv.lote.iniciales
        for estado, grupo in lv.observaciones_crudas.groupby("estado"):
            idx = np.searchsorted(crudo.tiempo, grupo.t_h.to_numpy(float))
            np.testing.assert_array_equal(crudo.tiempo[idx], grupo.t_h.to_numpy(float))
            np.testing.assert_array_equal(crudo.observaciones[estado][idx], grupo.valor.to_numpy(float))
            assert np.isfinite(crudo.observaciones[estado]).sum() == len(grupo)
        # X₀ corregida como primera muestra; no entra al objetivo (t > inicio).
        assert crudo.observaciones["X"][0] == lv.lote.iniciales["X"]
        n = tratado.observaciones["N"]
        assert np.all((n[np.isfinite(n)] == 0) | (n[np.isfinite(n)] > regla["umbral_cero_g_N_L"]))
        assert np.isfinite(n).sum() < np.isfinite(crudo.observaciones["N"]).sum()
        mascaras = dict(cal.mascaras_quimicas(crudo))
        gf = mascaras["GF"]
        assert not np.any(gf & np.isfinite(crudo.observaciones["G"]) & np.isfinite(crudo.observaciones["F"]))


def test_lotes_lab025_027(validacion):
    lotes = lotes_lab025_027(RAIZ, validacion)
    prep = preparar_lab025_027(RAIZ)
    receta = cargar_config(RAIZ, "datos_validacion.json")["lab022_024"]["pulso"]
    masa_n = receta["sfx_g"] * .1 + receta["fda_g"] * 2 * 14.007 / 132.1
    e0 = np.mean([validacion[l].lote.iniciales["E"] for l in ("LAB019", "LAB020", "LAB021")])
    for lab, lv in lotes.items():
        [(tp, dosis)] = lv.lote.pulsos
        nut = prep["nutricion"].set_index("lab").t_h[lab]
        assert tp == pytest.approx(nut) and dosis == pytest.approx(masa_n / 2.)
        q0 = prep["quimica"].loc[prep["quimica"].lab.eq(lab) & prep["quimica"]["sample"].eq(0)].iloc[0]
        ini = lv.lote.iniciales
        assert ini["X"] == .1394 and ini["N"] == pytest.approx(q0.YAN / 1000)
        assert ini["G"] == q0["GLUCOSE-320"] and ini["G"] + ini["F"] == pytest.approx(q0.GF)
        assert ini["E"] == pytest.approx(e0, rel=1e-14) and lv.iniciales_heredadas == ("E",)
        assert float(lv.volumen(100.)) == 2.
        assert 0 < lv.horizonte <= prep["offline"].t_h.max() + 1e-9
        assert lv.ventanas_co2.valida.sum() > .8 * len(lv.ventanas_co2)
        assert set(lv.observaciones.estado) == {"X", "N", "G", "F", "GF"}
        assert not lv.observaciones.duplicated(["estado", "t_h"]).any()
        assert lv.observaciones.t_h.max() <= lv.horizonte + 1e-9
        lote = lote_de_calibracion(lv)
        assert np.isfinite(lote.observaciones["N"]).sum() == lv.observaciones.estado.eq("N").sum()
        tabla = gas.simular(lv.lote, THETA, GAS, "alguno")
        assert np.isfinite(tabla.q_pred).all()


# --- Ajuste por bloques -------------------------------------------------------

def test_evaluador_paralelo_igual_a_serie(calibracion):
    lotes = calibracion[True]
    referencia = cal.residuos(THETA, lotes, CONFIG["ponderacion"], "alguno_16_3")
    with cal.Evaluador([cal.Bloque(l) for l in lotes], PONDERACION, "alguno_16_3", procesos=2) as ev:
        r = ev.residuos(THETA, GAS)
    np.testing.assert_array_equal(r, referencia)


def _datos_sinteticos(theta, gas_, lote):
    tabla = gas.simular(lote, theta, gas_, "alguno")
    obs = {e: np.full(len(lote.tiempo), np.nan) for e in modelo.ESTADOS}
    cada = np.arange(len(lote.tiempo)) % 6 == 0
    for e in modelo.ESTADOS:
        obs[e][cada] = tabla[e].to_numpy()[cada]
    fines = np.arange(1., lote.tiempo[-1] + 1e-9, .5)
    co2 = gas.medias_ventana(tabla, gas_, fines)
    return cal.Bloque(modelo.Lote(lote.medio, lote.nombre, lote.tiempo, lote.temperatura_c, lote.pulsos,
                                  obs, lote.iniciales), co2, peso_co2=10.)


def test_jacobiano_paralelo_y_serie_coinciden():
    bloque = _datos_sinteticos(THETA, GAS, _lote_sintetico())
    espacio = cal.Espacio(["mu0", "Yxn", "ganancia"], THETA, GAS)
    x = np.log(espacio.valores())
    J1, _, f1 = cal.jacobiano(cal.Evaluador([bloque, cal.Bloque(bloque.lote)], PONDERACION, "alguno", 1),
                              espacio, x)
    with cal.Evaluador([bloque, cal.Bloque(bloque.lote)], PONDERACION, "alguno", 2) as ev:
        J2, _, f2 = cal.jacobiano(ev, espacio, x)
    np.testing.assert_array_equal(J1, J2)
    assert f1 == f2 == 0
    # La ganancia no afecta un bloque sin CO₂.
    n_q, n_c = cal.tamanos(bloque)
    assert np.all(J1[n_q + n_c:, 2] == 0) and np.any(J1[n_q:n_q + n_c, 2] != 0)
    # Derivada respecto de ln(ganancia) del CO₂ = peso · media predicha.
    pred = bloque.co2.to_numpy() * bloque.peso_co2
    np.testing.assert_allclose(J1[n_q:n_q + n_c, 2], pred, rtol=2e-3)


def test_ajustar_bloques_recupera_parametros():
    verdad = {**THETA, "mu0": THETA["mu0"] * 1.3, "Yxn": THETA["Yxn"] * .8}
    gas_verdad = gas.ParametrosGas(GAS.kla, .7)
    bloque = _datos_sinteticos(verdad, gas_verdad, _lote_sintetico())
    espacio = cal.Espacio(["mu0", "Yxn", "ganancia"], THETA, GAS)
    cotas = {k: AJUSTES["cotas"][k] for k in espacio.nombres}
    opciones = dict(max_nfev=60, diff_step=1e-6, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    with cal.Evaluador([bloque], PONDERACION, "alguno", procesos=1) as ev:
        res = cal.ajustar_bloques(ev, espacio, cotas, {"16_3": espacio.valores()}, opciones, verbose=False)
    assert res["theta"]["mu0"] == pytest.approx(verdad["mu0"], rel=1e-4)
    assert res["theta"]["Yxn"] == pytest.approx(verdad["Yxn"], rel=1e-4)
    assert res["gas"].ganancia == pytest.approx(.7, rel=1e-4)
    cov, s2 = cal.covarianza_log(res["J"], res["r"])
    assert cov.shape == (3, 3) and s2 < 1e-8


def test_ajustar_gas_con_ventanas():
    lote = _lote_sintetico(horizonte=80.)
    verdad = gas.ParametrosGas(.3, .65)
    tabla = gas.simular(lote, THETA, verdad, "alguno")
    fines = np.arange(1., 80. + 1e-9, .5)
    obs = gas.medias_ventana(tabla, verdad, fines)
    ajustado, mse = gas.ajustar_gas([lote], [obs], THETA, "alguno", {"kLa": [.01, 10.], "ganancia": [.05, 3.]},
                                    puntos=13, verbose=False, ancho=.5)
    assert ajustado.ganancia == pytest.approx(.65, rel=1e-3)
    assert ajustado.kla == pytest.approx(.3, rel=2e-2)
    assert mse < 1e-8
    perfil = gas.perfil_kla([lote], [obs], THETA, "alguno", [.05, 3.], [ajustado.kla], ancho=.5)
    assert perfil.mse.iloc[0] == pytest.approx(mse)


def test_pesos_co2_ar1():
    rng = np.random.default_rng(1)
    n, rho = 4000, .9
    e = np.zeros(n)
    for i in range(1, n):
        e[i] = rho * e[i - 1] + rng.normal(0, .01)
    serie = pd.Series(e, index=.5 * np.arange(1, n + 1))
    p = cal.pesos_co2({"S": serie}).loc["S"]
    assert p.rho == pytest.approx(rho, abs=.02)
    assert p.n_eff == pytest.approx(n * (1 - p.rho) / (1 + p.rho))
    assert p.peso == pytest.approx(np.sqrt(p.n_eff / n) / np.sqrt(np.mean(e * e)))


# --- Identificabilidad --------------------------------------------------------

def test_medidas_de_identificabilidad():
    rng = np.random.default_rng(2)
    a, b = rng.normal(size=200), rng.normal(size=200)
    J = np.column_stack([3 * a, b, a + 1e-3 * b])
    assert idf.colinealidad(J, [0, 1]) == pytest.approx(1., abs=.1)
    assert idf.colinealidad(J, [0, 2]) > 100
    np.testing.assert_allclose(idf.delta_msqr(J), np.sqrt(np.mean(J ** 2, axis=0)))
    orden = idf.orden_ortogonalizacion(J, ["a", "b", "c"])
    assert orden.parametro.tolist()[0] == "a" and orden.parametro.tolist()[-1] == "c"
    sub = idf.subconjuntos(J, ["a", "b", "c"], [2])
    assert len(sub) == 3 and sub.gamma.max() > 100


# --- Configuración ------------------------------------------------------------

def test_configuracion_de_recalibracion():
    libres = AJUSTES["libres"]
    assert set(libres["quimica"]) <= set(modelo.PARAMETROS)
    assert set(libres["gas"]) <= set(cal.PARAMETROS_GAS)
    assert set(AJUSTES["cotas"]) == set(modelo.PARAMETROS) | set(cal.PARAMETROS_GAS)
    for k, (lo, hi) in AJUSTES["cotas"].items():
        assert 0 < lo < hi
        if k in THETA and k in libres["quimica"]:
            assert lo <= THETA[k] <= hi
    for nombre, v in AJUSTES["variantes"].items():
        assert v["parametros"] == f"configs/parametros_{nombre}.json"
        assert v["notebook"] == f"notebooks/calibraciones/cal_{nombre}.source.ipynb"
        assert v["esquema"] in AJUSTES["esquemas"]
        if v["esquema"] == "conjunta":
            assert AJUSTES["variantes"][v["secuencial_de_partida"]]["yan_tratado"] == v["yan_tratado"]
        if "comparar_con" in v:
            assert AJUSTES["variantes"][v["comparar_con"]]["yan_tratado"] == v["yan_tratado"]
        for estado, labs in v.get("excluir_del_ajuste", {}).items():
            assert estado in modelo.ESTADOS and set(labs) <= set(AJUSTES["esquemas"][v["esquema"]]["quimica"])
        assert nombre in rc.ESTILOS
    for inicio in AJUSTES["inicios"].values():
        assert (RAIZ / inicio["desde"]).is_file()


@pytest.mark.parametrize("nombre", list(AJUSTES["variantes"]))
def test_archivos_de_parametros(nombre):
    ruta = RAIZ / AJUSTES["variantes"][nombre]["parametros"]
    if not ruta.is_file():
        pytest.skip("La calibración todavía no se ha ejecutado")
    datos = json.loads(ruta.read_text(encoding="utf-8"))
    theta, regla = modelo.cargar_parametros(ruta)
    assert regla == AJUSTES["regla_crecimiento"]
    assert datos["calibracion"] == nombre and datos["notebook"] == AJUSTES["variantes"][nombre]["notebook"]
    fijos = set(modelo.PARAMETROS) - set(AJUSTES["libres"]["quimica"])
    assert all(theta[k] == THETA[k] for k in fijos)
    g = gas.cargar_gas(ruta)
    assert g.kla > 0 and g.ganancia > 0


def test_exclusion_de_x_lab019_021(validacion):
    """Sin X de LAB019–021 en el objetivo; todo lo demás igual que en la conjunta."""
    sin_x = rc.datos_variante(RAIZ, AJUSTES, "yan_tratado_conjunta_sin_x019_021", validacion)
    con_x = rc.datos_variante(RAIZ, AJUSTES, "yan_tratado_conjunta", validacion)
    excluidos = ("LAB019", "LAB020", "LAB021")
    assert sin_x["excluidas"] == {lab: ["X"] for lab in excluidos} and con_x["excluidas"] == {}
    assert list(sin_x["quimica"]) == list(con_x["quimica"])
    for lab, lote in sin_x["quimica"].items():
        ref = con_x["quimica"][lab]
        assert lote.iniciales == ref.iniciales
        np.testing.assert_array_equal(lote.tiempo, ref.tiempo)
        for e, obs in ref.observaciones.items():
            if lab in excluidos and e == "X":
                assert np.isnan(lote.observaciones[e]).all() and np.isfinite(obs).sum() >= 10
                np.testing.assert_array_equal(sin_x["sin_excluir"][lab].observaciones[e], obs)
            else:
                np.testing.assert_array_equal(lote.observaciones[e], obs)
        assert lote.iniciales["X"] == ref.iniciales["X"] > 0
    for lab in sin_x["co2"]:
        pd.testing.assert_series_equal(sin_x["co2"][lab], con_x["co2"][lab])
    n = {lab: dict(cal.mascaras_quimicas(l))["X"].sum() for lab, l in sin_x["quimica"].items()}
    assert all(n[lab] == 0 for lab in excluidos) and all(n[lab] > 0 for lab in n if lab not in excluidos)
    malo = json.loads(json.dumps(AJUSTES))
    malo["variantes"]["yan_tratado_conjunta_sin_x019_021"]["excluir_del_ajuste"] = {"X": ["LAB099"]}
    with pytest.raises(ValueError):
        rc.datos_variante(RAIZ, malo, "yan_tratado_conjunta_sin_x019_021", validacion)
