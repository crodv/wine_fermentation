"""Pruebas internas de la capa de CO₂ y del EKF.

No comparan con resultados del repositorio anterior: comprueban que el código
cumple sus propias ecuaciones (balances, casos límite, coherencia con el modelo
en lazo abierto y recuperación de un estado conocido en un caso sintético).
"""
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fermentacion import ekf, gas, modelo

RAIZ = Path(__file__).resolve().parents[1]
PARAMETROS = RAIZ / "configs/parametros_16_3.json"
THETA, _ = modelo.cargar_parametros(PARAMETROS)
GAS = gas.cargar_gas(PARAMETROS)
CONFIG = ekf.cargar_configuracion(RAIZ / "configs/ekf.json", PARAMETROS)


def lote_sintetico(x0=.3, horizonte=60.):
    tiempo = np.arange(0., horizonte + 1e-9, 1 / 12)
    return modelo.Lote("sintetico", "SYN_GAS", tiempo, np.full(len(tiempo), 22.), ((30., .05),),
                       {e: np.full(len(tiempo), np.nan) for e in modelo.ESTADOS},
                       dict(X=x0, N=.2, G=100., F=100., E=0.))


def con_s0(z, s0=200.):
    """Estado del EKF (físicos y S₀) a partir de los seis físicos; S₀ nominal
    del lote sintético (G₀ + F₀ = 200 g/L)."""
    return np.r_[z, s0]


@pytest.fixture(scope="module")
def simulacion():
    lote = lote_sintetico()
    return lote, gas.simular(lote, THETA, GAS)


# --- Capa de CO₂ -------------------------------------------------------------

def test_activacion():
    np.testing.assert_allclose(gas.activacion([0., 5., 7.5, 10., 20.]), [0., 0., .5, 1., 1.])


def test_activacion_escalar_coincide_exactamente_con_vector():
    """La ruta rapida del integrador conserva la activacion vectorial del gas."""
    rng = np.random.default_rng(20261211)
    consumido = np.r_[rng.uniform(-5., 200., 100), 5., 10., np.nan, -np.inf, np.inf]
    np.testing.assert_array_equal([gas.activacion(float(s)) for s in consumido],
                                  gas.activacion(consumido))


def test_intercambio():
    # Bajo saturación, una fuente pequeña se disuelve completa.
    acumulacion, q_gas = gas.intercambio(.1, cd=1., csat=1.5, kla=.5)
    assert acumulacion == pytest.approx(.1) and q_gas == pytest.approx(0.)
    # Bajo saturación, con fuente grande, solo se disuelve kLa·(Csat − Cd).
    acumulacion, q_gas = gas.intercambio(.5, cd=1., csat=1.5, kla=.5)
    assert acumulacion == pytest.approx(.25) and q_gas == pytest.approx(.25)
    # Sobre saturación sale toda la fuente más el exceso.
    acumulacion, q_gas = gas.intercambio(.2, cd=2., csat=1.5, kla=.5)
    assert acumulacion == pytest.approx(-.25) and q_gas == pytest.approx(.45)


def test_fuente_sin_azucar_es_cero():
    assert gas.fuente(THETA, 22., [1., .1, 0., 0., 80.], 200.) == 0.


def test_fuente_con_un_azucar_incluye_crecimiento():
    y = [1., .1, 0., 30., 60.]
    q = modelo.tasas(THETA, 22., *y)
    esperado = (q["mu"] / gas.Y_X_CO2 + (q["beta_g"] + q["beta_f"]) / gas.Y_E_CO2) * y[0]
    assert gas.fuente(THETA, 22., y, 200.) == pytest.approx(esperado, rel=1e-12)


def test_quimica_igual_al_modelo(simulacion):
    lote, tabla = simulacion
    sola = modelo.simular(lote, THETA)
    for estado, tolerancia in zip(modelo.ESTADOS, (1e-4, 1e-5, 5e-3, 5e-3, 5e-3)):
        np.testing.assert_allclose(tabla[estado], sola[estado], atol=tolerancia)


def test_balance_de_co2(simulacion):
    _, tabla = simulacion
    t = tabla.index.to_numpy()
    producido = np.r_[0., np.cumsum(np.diff(t) * (tabla.q_ef.to_numpy()[1:] + tabla.q_ef.to_numpy()[:-1]) / 2)]
    np.testing.assert_allclose(tabla.Cd + tabla.I, producido, rtol=2e-3, atol=2e-3)
    assert tabla.Cd.max() > 0 and (tabla.q_gas >= -1e-12).all()


def test_medias_de_ventana(simulacion):
    _, tabla = simulacion
    fines = np.arange(.5, 60.01, .5)
    medias = gas.medias_ventana(tabla, GAS, fines)
    t, q = tabla.index.to_numpy(), tabla.q_pred.to_numpy()
    for fin in fines[[20, 60, 100]]:
        dentro = (t >= fin - .5 - 1e-9) & (t <= fin + 1e-9)
        assert medias[fin] == pytest.approx(np.trapz(q[dentro], t[dentro]) / .5, rel=5e-3, abs=1e-4)


def test_ajuste_de_gas_recupera_parametros():
    lote = lote_sintetico(horizonte=80.)
    verdadero = gas.ParametrosGas(.3, .7)
    tabla = gas.simular(lote, THETA, verdadero)
    horas = np.arange(1., 80., 1.)
    obs = pd.Series(np.interp(horas, tabla.index, tabla.q_pred), index=horas)
    ajustado, mse = gas.ajustar_gas([lote], [obs], THETA, "alguno",
                                    dict(kLa=(.01, 5.), ganancia=(.05, 3.)), puntos=17, verbose=False)
    assert ajustado.kla == pytest.approx(.3, rel=1e-3)
    assert ajustado.ganancia == pytest.approx(.7, rel=1e-3)
    assert mse < 1e-10


# --- EKF ---------------------------------------------------------------------

def ventanas_desde(tabla, horizonte, validas=True):
    fines = np.arange(.5, horizonte + 1e-9, .5)
    return pd.DataFrame(dict(flujo=gas.medias_ventana(tabla, GAS, fines).to_numpy(),
                             valida=validas), index=fines)


def test_regla_de_ventanas():
    v = pd.DataFrame(dict(valida=[True, True, False, True, True, True]))
    np.testing.assert_array_equal(ekf.ventanas_asimilables(v, 2), [False, True, False, False, True, True])


def test_jacobiano_contra_diferencias_centrales(simulacion):
    lote, tabla = simulacion
    p = ekf._Prediccion(lote, THETA, GAS, "alguno", CONFIG)
    z = con_s0(tabla.loc[20., list(ekf.ESTADOS_EKF)].to_numpy(float))
    _, F, G = p.con_jacobianos(z, 20., 20. + 1 / 12)
    assert F.shape == (8, 7)            # estado (con S₀) al final del paso y emisión del paso
    assert F[ekf._S0, ekf._S0] == pytest.approx(1.) and not G[ekf._S0].any()
    for j in range(7):
        h = CONFIG.paso_relativo * CONFIG.escalas[j]
        arriba, abajo = z.copy(), z.copy()
        arriba[j] += h
        abajo[j] -= h
        central = (p.propagar(arriba, 20., 20. + 1 / 12) - p.propagar(abajo, 20., 20. + 1 / 12)) / (2 * h)
        # atol: ruido del integrador (rtol 1e-9) dividido por el paso.
        np.testing.assert_allclose(F[:, j], central, rtol=1e-3, atol=1e-5)
    assert np.abs(G).max() > 0


def test_sin_correcciones_ni_ruido_sigue_al_modelo(simulacion):
    lote, tabla = simulacion
    config = replace(CONFIG, d_theta=np.zeros((3, 3)))
    resultado = ekf.filtrar(lote, ventanas_desde(tabla, 60., validas=False), 60., THETA, GAS, config)
    comun = resultado.estados.reindex(tabla.index, method="nearest", tolerance=1e-8)
    for estado, tolerancia in zip(ekf.ESTADOS_EKF, (1e-4, 1e-5, 5e-3, 5e-3, 5e-3, 1e-4)):
        np.testing.assert_allclose(comun[estado], tabla[estado], atol=tolerancia)
    assert not resultado.ventanas.asimilada.any()


def test_media_de_ventana_igual_a_estado_aumentado(simulacion):
    """Llevar la emisión de la ventana fuera del estado da el mismo filtro que
    agregarla como séptimo estado que vuelve a cero al cerrar cada ventana.
    Con S₀ fijo (s0_incierto = False) el filtro es el del EKF sin S₀."""
    lote, tabla = simulacion
    v = ventanas_desde(tabla, 6.)
    v.iloc[1::3, 0] *= 1.3              # innovaciones distintas de cero
    resultado = ekf.filtrar(lote, v, 6., THETA, GAS, replace(CONFIG, s0_incierto=False))
    assert (resultado.estados.S0 == 200.).all() and (resultado.estados.sd_S0 == 0.).all()

    p = ekf._Prediccion(lote, THETA, GAS, "alguno", CONFIG)
    n = len(ekf.ESTADOS_EKF) + 1
    z = np.array([lote.iniciales[s] for s in modelo.ESTADOS] + [0., 0.])
    P = np.zeros((n, n))
    P[:-1, :-1] = ekf.covarianza_inicial(z[0], CONFIG.P0)
    D = CONFIG.k_q * CONFIG.d_theta
    H = np.zeros(n)
    H[-1] = GAS.ganancia / CONFIG.ventana_h
    asimilable = dict(zip(v.index, ekf.ventanas_asimilables(v, CONFIG.ventanas_validas_consecutivas)))
    malla = resultado.estados.index.to_numpy()
    estados, sd = [], []
    for i, t in enumerate(malla):
        if i:
            base, F, G = p.con_jacobianos(con_s0(z[:-1]), malla[i - 1], t)
            fisicas = list(range(6)) + [7]  # sin la fila de S₀
            base, F, G = base[fisicas], F[fisicas, :6], G[fisicas]
            A = np.eye(n)
            A[:, :-1] = F
            z = np.r_[base[:-1], z[-1] + base[-1]]
            P = A @ P @ A.T + G @ D @ G.T
        if t in asimilable:
            if asimilable[t]:
                S = H @ P @ H + CONFIG.R
                K = P @ H / S
                B = np.eye(n) - np.outer(K, H)
                z = z + K * (v.flujo[t] - H @ z)
                P = B @ P @ B.T + CONFIG.R * np.outer(K, K)
                z[:-1] = np.maximum(z[:-1], 0.)
            z[-1] = 0.
            P[-1, :] = P[:, -1] = 0.
        estados.append(z[:-1].copy())
        sd.append(np.sqrt(np.diag(P)[:-1]))
    assert resultado.ventanas.asimilada.sum() >= 10
    np.testing.assert_allclose(resultado.estados[list(ekf.ESTADOS_EKF)], estados, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(resultado.estados[[f"sd_{s}" for s in ekf.ESTADOS_EKF]], sd,
                               rtol=1e-7, atol=1e-12)


def test_recupera_biomasa_en_caso_sintetico():
    """Mediciones exactas de un lote con X0 = 0,45; el filtro parte de X0 = 0,25."""
    verdad = gas.simular(lote_sintetico(x0=.45, horizonte=40.), THETA, GAS)
    lote = lote_sintetico(x0=.25, horizonte=40.)
    sin_filtro = gas.simular(lote, THETA, GAS)
    resultado = ekf.filtrar(lote, ventanas_desde(verdad, 40.), 40., THETA, GAS, CONFIG)
    error_abierto = abs(sin_filtro.X.iloc[-1] - verdad.X.iloc[-1])
    error_filtro = abs(resultado.estados.X.iloc[-1] - verdad.X.iloc[-1])
    assert error_filtro < .25 * error_abierto
    asimiladas = resultado.ventanas[resultado.ventanas.asimilada]
    assert len(asimiladas) == 79 and np.isfinite(asimiladas.NIS).all()
    assert (resultado.estados.filter(like="sd_") >= 0).all().all()


def test_s0_inicial_correlacionado_con_g_y_f():
    """S₀ = G₀ + F₀: varianza y covarianzas del bloque G–F de P0; el azúcar
    consumido S₀ − G − F parte con varianza cero."""
    z, P = ekf.estado_inicial(lote_sintetico(), GAS, CONFIG)
    p0 = CONFIG.P0
    assert z[ekf._S0] == 200.
    assert P[ekf._S0, ekf._S0] == pytest.approx(p0["G_var"] + p0["F_var"] + 2 * p0["GF_cov"])
    assert P[ekf._S0, 2] == pytest.approx(p0["G_var"] + p0["GF_cov"])
    assert P[ekf._S0, 3] == pytest.approx(p0["F_var"] + p0["GF_cov"])
    a = np.zeros(7)
    a[[ekf._S0, 2, 3]] = 1., -1., -1.
    assert a @ P @ a == pytest.approx(0., abs=1e-12)
    assert np.linalg.eigvalsh(P).min() > -1e-12


def test_s0_corrige_la_activacion_con_el_co2():
    """Un lote cuyo azúcar inicial real es 20 g/L menor que el nominal: con el
    mismo consumo, el CO₂ se activa igual, pero el filtro parte del nominal.
    Con S₀ en el estado, el consumido estimado no se desvía del real tanto
    como para atrasar la activación: su error final es menor que con S₀ fijo."""
    verdad = gas.simular(lote_sintetico(horizonte=30.), THETA, GAS)
    lote = lote_sintetico(horizonte=30.)
    lote.iniciales.update(G=110., F=110.)          # nominal 220, real 200
    v = ventanas_desde(verdad, 30.)
    fijo = ekf.filtrar(lote, v, 30., THETA, GAS, replace(CONFIG, s0_incierto=False)).estados
    libre = ekf.filtrar(lote, v, 30., THETA, GAS, CONFIG).estados
    real = 200. - verdad.G.iloc[-1] - verdad.F.iloc[-1]
    assert abs(libre.consumido.iloc[-1] - real) < abs(fijo.consumido.iloc[-1] - real)
    assert libre.sd_S0.iloc[-1] < libre.sd_S0.iloc[0]


# --- D_θ en ln θ, k_Q y utilidades --------------------------------------------

def test_d_theta_diagonal_antigua_pasa_a_ln_theta():
    datos = json.loads(PARAMETROS.read_text(encoding="utf-8"))["ekf"]
    esperado = np.diag([v / THETA[k] ** 2 for k, v in zip(datos["D_theta_orden"], datos["D_theta_diagonal"])])
    np.testing.assert_allclose(CONFIG.d_theta, esperado)
    assert CONFIG.k_q == json.loads((RAIZ / "configs/ekf.json").read_text(encoding="utf-8"))["k_Q"]


def test_d_theta_completa_de_la_calibracion():
    ruta = RAIZ / "configs/parametros_calibracion_secuencial.json"
    config = ekf.cargar_configuracion(RAIZ / "configs/ekf.json", ruta)
    assert config.parametros_ruido == tuple(modelo.PARAMETROS)
    assert config.d_theta.shape == (15, 15)
    np.testing.assert_allclose(config.d_theta, config.d_theta.T)
    assert np.all(np.linalg.eigvalsh(config.d_theta) > 0)


def test_q_en_ln_theta_igual_a_q_absoluta(simulacion):
    """G·D_ln·Gᵀ con G respecto de ln θ = G_abs·D_abs·G_absᵀ (a primer orden)."""
    lote, tabla = simulacion
    p = ekf._Prediccion(lote, THETA, GAS, "alguno", CONFIG)
    z = con_s0(tabla.loc[20., list(ekf.ESTADOS_EKF)].to_numpy(float))
    base, _, G = p.con_jacobianos(z, 20., 20. + 1 / 12)
    for k, nombre in enumerate(CONFIG.parametros_ruido):
        h = 1e-4 * THETA[nombre]
        g_abs = (p.propagar(z, 20., 20. + 1 / 12, {**THETA, nombre: THETA[nombre] + h}) - base) / h
        np.testing.assert_allclose(G[:, k], THETA[nombre] * g_abs, rtol=2e-3, atol=1e-6)


def test_k_q_escala_q(simulacion):
    lote, tabla = simulacion
    v = ventanas_desde(tabla, 10., validas=False)
    sd = {k: ekf.filtrar(lote, v, 10., THETA, GAS, replace(CONFIG, k_q=k)).estados.sd_X.iloc[-1]
          for k in (0., 1., 4.)}
    sin_ruido = ekf.filtrar(lote, v, 10., THETA, GAS, replace(CONFIG, d_theta=np.zeros((3, 3)))).estados.sd_X.iloc[-1]
    assert sd[0.] == pytest.approx(sin_ruido)
    assert sd[0.] < sd[1.] < sd[4.]


def test_filtrar_lotes_y_nis_medio(simulacion):
    lote, tabla = simulacion
    v = ventanas_desde(tabla, 8.)
    directo = ekf.filtrar(lote, v, 8., THETA, GAS, replace(CONFIG, k_q=2.))
    varios = ekf.filtrar_lotes({"a": (lote, v, 8., 2.), "b": (lote, v, 8.)}, THETA, GAS, CONFIG, procesos=1)
    pd.testing.assert_frame_equal(varios["a"].estados, directo.estados)
    media, n = ekf.nis_medio(directo)
    nis = directo.ventanas.loc[directo.ventanas.asimilada, "NIS"]
    assert n == len(nis) and media == pytest.approx(nis.mean())
    assert ekf.nis_medio([directo, directo]) == (pytest.approx(media), 2 * n)


def test_guardar_k_q_solo_cambia_sus_lineas(tmp_path):
    ruta = tmp_path / "ekf.json"
    original = (RAIZ / "configs/ekf.json").read_text(encoding="utf-8")
    ruta.write_text(original, encoding="utf-8")
    ekf.guardar_k_q(ruta, 2.5, "prueba «k_Q»")
    nuevo = ruta.read_text(encoding="utf-8")
    datos = json.loads(nuevo)
    assert datos["k_Q"] == 2.5 and datos["_origen_k_Q"] == "prueba «k_Q»"
    cambiadas = [(a, b) for a, b in zip(original.splitlines(), nuevo.splitlines()) if a != b]
    assert len(cambiadas) <= 2 and len(original.splitlines()) == len(nuevo.splitlines())
