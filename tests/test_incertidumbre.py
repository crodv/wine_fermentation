"""Pruebas del Jacobiano para identificabilidad y de la covarianza sandwich.

- Diferencias centrales: exactas para residuos lineales en ln θ; con
  `gas_estructural`, las filas químicas de kLa y ganancia son cero.
- Tolerancias del integrador: se pasan hasta `solve_ivp` y la solución converge.
- AR(p): Yule–Walker recupera un AR(2) simulado, el BIC elige su orden, las
  autocovarianzas del modelo cumplen la fórmula del AR(1), Ljung–Box no rechaza
  innovaciones blancas y sí un AR(1) tratado como ruido blanco.
- Sandwich: con Ω = s²I se reduce a s²(JᵀJ)⁻¹; Bartlett con banda 0 es el de
  White; los huecos de la malla se respetan.
- Selección que descarta y sigue.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fermentacion import calibracion as cal
from fermentacion import gas, identificabilidad as idf
from fermentacion import incertidumbre as inc
from fermentacion import modelo

RAIZ = Path(__file__).resolve().parents[1]
THETA, _ = modelo.cargar_parametros(RAIZ / "configs/parametros_16_3.json")
GAS = gas.cargar_gas(RAIZ / "configs/parametros_16_3.json")
PONDERACION = dict(piso=dict(X=.06, N=.012, G=2.5, F=2.5, GF=2.5, E=2.),
                   relativo=dict(X=.08, N=.08, G=.025, F=.025, GF=.025, E=.025))


def _lote(horizonte=60.):
    t = np.arange(0., horizonte + 1e-9, 1.)
    obs = {e: np.full(len(t), np.nan) for e in modelo.ESTADOS}
    lote = modelo.Lote("sintetico", "SYN", t, np.full(len(t), 22.), ((30., .06),), obs,
                       dict(X=.3, N=.2, G=100., F=100., E=0.))
    tabla = gas.simular(lote, THETA, GAS)
    for e in modelo.ESTADOS:
        obs[e][::6] = tabla[e].to_numpy()[::6] * 1.05
    co2 = gas.medias_ventana(tabla, GAS, np.arange(1., horizonte + 1e-9, .5)) * 1.02
    return cal.Bloque(lote, co2, peso_co2=5.)


def test_tolerancias_llegan_al_integrador_y_convergen():
    b = _lote()
    base = gas.simular(b.lote, THETA, GAS)
    fina = gas.simular(b.lote, THETA, GAS, tolerancias=dict(rtol=1e-10, atol=1e-12))
    finisima = gas.simular(b.lote, THETA, GAS, tolerancias=dict(rtol=1e-11, atol=1e-13))
    assert not np.array_equal(base.I.to_numpy(), fina.I.to_numpy())
    assert np.max(np.abs(fina.I - finisima.I)) < np.max(np.abs(base.I - finisima.I))
    np.testing.assert_allclose(fina.E, finisima.E, rtol=1e-7)


def test_jacobiano_central_y_gas_estructural():
    b = _lote()
    espacio = cal.Espacio(["mu0", "kLa", "ganancia"], THETA, GAS)
    x = np.log(espacio.valores())
    with cal.Evaluador([b], PONDERACION, "alguno", procesos=1) as ev:
        Jf, base, _ = cal.jacobiano(ev, espacio, x)
        Jc, _, fallas = cal.jacobiano(ev, espacio, x, centrado=True, gas_estructural=True)
    n_q, n_c = cal.tamanos(b)
    assert fallas == 0
    # Filas químicas de kLa y ganancia: cero exacto.
    assert np.all(Jc[:n_q, 1:] == 0)
    # La ganancia entra linealmente en el CO₂: ∂r/∂ln g = peso · media predicha.
    pred = b.peso_co2 * (base[0][n_q:] / b.peso_co2 + b.co2.to_numpy())
    np.testing.assert_allclose(Jc[n_q:, 2], pred, rtol=1e-6)
    # Central y adelante coinciden a primer orden en μ₀.
    np.testing.assert_allclose(Jc[:, 0], Jf[:, 0], rtol=0, atol=2e-2 * np.abs(Jf[:, 0]).max())
    # Con el esquema hacia adelante por defecto no cambia nada respecto del optimizador.
    with cal.Evaluador([b], PONDERACION, "alguno", procesos=1) as ev:
        J2, _, _ = cal.jacobiano(ev, espacio, x, paso=1e-3)
    np.testing.assert_array_equal(Jf, J2)


def test_jacobiano_central_respeta_cotas():
    b = _lote(30.)
    espacio = cal.Espacio(["mu0"], THETA, GAS)
    x = np.log(espacio.valores())
    cotas = (x - 1e-9, x + 1.)
    with cal.Evaluador([b], PONDERACION, "alguno", procesos=1) as ev:
        J1, _, _ = cal.jacobiano(ev, espacio, x, paso=1e-4, cotas=cotas, centrado=True)
        J2, _, _ = cal.jacobiano(ev, espacio, x, paso=1e-4)
    np.testing.assert_array_equal(J1, J2)


def test_filas_bloques():
    b = _lote()
    filas = cal.filas_bloques([b, cal.Bloque(b.lote)])
    n_q, n_c = cal.tamanos(b)
    assert len(filas) == 2 * n_q + n_c
    assert filas.tipo.iloc[:n_q].eq("quimica").all() and filas.tipo.iloc[n_q:n_q + n_c].eq("co2").all()
    np.testing.assert_array_equal(filas.t.iloc[n_q:n_q + n_c], b.co2.index.to_numpy(float))


def _ar(phi, n, rng, sigma=1.):
    e = np.zeros(n + 500)
    for i in range(len(phi), len(e)):
        e[i] = phi @ e[i - len(phi):i][::-1] + rng.normal(0, sigma)
    return e[500:]


def test_yule_walker_bic_y_autocovarianzas():
    rng = np.random.default_rng(3)
    phi = np.array([1.2, -.4])
    e = _ar(phi, 20000, rng)
    t = .5 * np.arange(1, len(e) + 1)
    est, s2 = inc.ajustar_ar(e, t, .5, 2)
    np.testing.assert_allclose(est, phi, atol=.03)
    assert s2 == pytest.approx(1., rel=.05)
    assert inc.orden_bic(e, t, .5, 6).bic.idxmin() == 2
    gam = inc.autocov_modelo([.8], 1., 5)
    np.testing.assert_allclose(gam, .8 ** np.arange(6) / (1 - .64))
    np.testing.assert_allclose(inc.autocov_modelo(phi, 1., 10)[:3],
                               inc.autocov_modelo(phi, 1., 2), rtol=1e-12)


def test_ljung_box_y_innovaciones():
    rng = np.random.default_rng(4)
    e = _ar(np.array([.9]), 3000, rng)
    t = .5 * np.arange(1, len(e) + 1)
    phi, _ = inc.ajustar_ar(e, t, .5, 1)
    a, ta = inc.innovaciones(e, t, .5, phi)
    assert len(a) == len(e) - 1 and ta[0] == pytest.approx(t[1])
    assert inc.ljung_box(a, ta, .5, 24, 1)[1] > .01
    assert inc.ljung_box(e, t, .5, 24)[1] < 1e-10


def test_sandwich_y_carnes():
    rng = np.random.default_rng(5)
    J = rng.normal(size=(200, 3))
    s2 = 2.5
    cov = inc.sandwich(J, s2 * J.T @ J)
    np.testing.assert_allclose(cov, s2 * np.linalg.inv(J.T @ J), rtol=1e-10)
    e = rng.normal(size=200)
    t = .5 * np.arange(200)
    np.testing.assert_allclose(inc.carne_bartlett(J, e, t, .5, 0), J.T @ (e[:, None] ** 2 * J), rtol=1e-12)
    # Huecos: dos ventanas separadas por un hueco tienen el rezago real.
    th = np.r_[0., .5, 3.]
    omega = inc.omega_ar(th, .5, [.5], 1.)
    gam = inc.autocov_modelo([.5], 1., 6)
    assert omega[0, 2] == pytest.approx(gam[6]) and omega[0, 1] == pytest.approx(gam[1])
    with pytest.raises(ValueError):
        inc.rezagos([0., .7], .5)


def test_carne_por_estado_y_co2():
    rng = np.random.default_rng(6)
    filas = pd.DataFrame(dict(tipo=["quimica"] * 40 + ["co2"] * 60, lote=["A"] * 100,
                              estado=["X"] * 20 + ["G"] * 20 + ["CO2"] * 60,
                              t=np.r_[np.arange(20.), np.arange(20.), .5 * np.arange(1, 61)]))
    J = rng.normal(size=(100, 2))
    r = np.r_[rng.normal(0, 1, 20), rng.normal(0, 3, 20), rng.normal(0, .1, 60)]
    modelo_blanco = {"A": dict(metodo="ar", p=0, phi=np.zeros(0), sigma2=.01)}
    M = inc.carne(J, r, filas, p=0, co2=modelo_blanco)
    esperado = (np.sum(r[:20] ** 2) / 20 * J[:20].T @ J[:20] + np.sum(r[20:40] ** 2) / 20 * J[20:40].T @ J[20:40]
                + .01 * J[40:].T @ J[40:])
    np.testing.assert_allclose(M, esperado, rtol=1e-12)


def test_seleccion_con_descarte():
    rng = np.random.default_rng(7)
    a, b, c = rng.normal(size=(3, 300))
    J = np.column_stack([5 * a, a + 1e-4 * b, 2 * b, c])
    def se(cols):
        return np.sqrt(np.diag(np.linalg.pinv(J[:, cols].T @ J[:, cols])))
    t = idf.seleccion_con_descarte(J, ["a", "a2", "b", "c"], se, 20., 1.)
    assert t.set_index("candidato").aceptado.to_dict() == {"a": True, "b": True, "c": True, "a2": False}
    assert t.candidato.iloc[-1] == "a2"


# --- D_θ y Monte Carlo --------------------------------------------------------

def test_sigma_prior():
    assert np.isclose(inc.sigma_prior(3.), np.log(3.) / 1.959963984540054)
    s = inc.sigma_prior(2., .9)
    assert np.isclose(np.exp(1.6448536269514722 * s), 2.)


def test_d_theta_con_prior():
    rng = np.random.default_rng(0)
    J = rng.normal(size=(40, 3))
    J[:, 2] = 0.                         # un parámetro que los datos no informan
    r = rng.normal(size=40)
    estados = np.array(["X", "N"] * 20)
    D, fim, esc = inc.d_theta(J, r, estados, 2, .5)
    w = np.array([esc[e] for e in estados])
    np.testing.assert_allclose(fim, J.T @ np.diag(1 / w) @ J)
    np.testing.assert_allclose(D, np.linalg.inv(fim + np.eye(3) / .25))
    assert np.isclose(D[2, 2], .25) and np.allclose(D[2, :2], 0.)
    # Con un prior muy ancho se recupera la inversa de la FIM en lo informado.
    D_ancho, _, _ = inc.d_theta(J[:, :2], r, estados, 2, 1e6)
    np.testing.assert_allclose(D_ancho, np.linalg.inv(fim[:2, :2]), rtol=1e-6)


def test_muestras_log():
    D = np.array([[.04, .01], [.01, .09]])
    x = np.log([1., .5])
    m, acept = inc.muestras_log(x, D, 20000, 1)
    assert acept == 1. and m.shape == (20000, 2)
    np.testing.assert_allclose(np.cov(m.T), D, atol=.004)
    np.testing.assert_array_equal(m, inc.muestras_log(x, D, 20000, 1)[0])
    t, acept = inc.muestras_log(x, D, 5000, 2, maximos=[np.inf, .5])
    assert (np.exp(t[:, 1]) <= .5).all() and .4 < acept < .6


def test_montecarlo_coincide_con_la_simulacion():
    b = _lote(40.)
    lote = b.lote
    h_muestras = np.array([6., 12.5, 30.])
    pts = inc.PuntosMC(np.arange(0., 40.01, .5), dict(X=h_muestras, N=h_muestras), np.array([10., 20.]))
    otro = {**THETA, "mu0": THETA["mu0"] * 1.1}
    salida = inc.montecarlo({"SYN": lote}, {"SYN": pts}, [THETA, otro], GAS, "alguno", procesos=1)["SYN"]
    tabla = gas.simular(lote, THETA, GAS)
    assert salida["malla"].shape == (2, len(pts.malla), len(inc.COLUMNAS_MC)) and not salida["fallas"].any()
    t = tabla.index.to_numpy(float)
    np.testing.assert_allclose(salida["malla"][0, :, 0], np.interp(pts.malla, t, tabla.X))
    np.testing.assert_allclose(salida["muestras"]["N"][0], np.interp(h_muestras, t, tabla.N))
    np.testing.assert_allclose(salida["co2"][0], gas.medias_ventana(tabla, GAS, pts.ventanas))
    assert not np.allclose(salida["malla"][1], salida["malla"][0])
    reducido = inc.montecarlo({"SYN": lote}, {"SYN": pts}, [THETA], GAS, "alguno", procesos=1,
                              reducir=lambda lab, s: s["co2"].shape)
    assert reducido == {"SYN": (1, 2)}


def test_varianza_lineal_y_explicada():
    rng = np.random.default_rng(3)
    D = np.array([[.04, .02], [.02, .09]])
    a = np.array([[1., 2.], [3., -1.]])          # y = a · x, dos salidas
    x0 = np.zeros(2)
    h = 1e-3
    mas = np.array([a @ (x0 + h * np.eye(2)[j]) for j in range(2)])
    menos = np.array([a @ (x0 - h * np.eye(2)[j]) for j in range(2)])
    np.testing.assert_allclose(inc.varianza_lineal(mas, menos, h, D), np.diag(a @ D @ a.T))
    x = rng.multivariate_normal(x0, D, 200000)
    y = x @ a.T
    expl, total = inc.varianza_explicada(y, x)
    np.testing.assert_allclose(total, np.diag(a @ D @ a.T), rtol=.02)
    # Var(E[y | x_0]) = (a D[:, 0])² / D_00
    np.testing.assert_allclose(expl[:, 0], (a @ D[:, 0]) ** 2 / D[0, 0], rtol=.03)


def test_thetas_centrados():
    th = inc.thetas_centrados(THETA, ["mu0", "Yxn"], .01)
    assert len(th) == 4
    assert np.isclose(th[0]["mu0"], THETA["mu0"] * np.exp(.01)) and th[0]["Yxn"] == THETA["Yxn"]
    assert np.isclose(th[3]["Yxn"], THETA["Yxn"] * np.exp(-.01))


def test_configuracion_d_theta():
    import json
    c = json.loads((RAIZ / "configs/d_theta.json").read_text(encoding="utf-8"))
    assert c["incluidos"] == list(modelo.PARAMETROS)
    assert np.isclose(c["maximos_fisicos"]["Yef"], 2 * 46.07 / 180.16, atol=1e-4)


def test_guardar_d_theta(tmp_path):
    ruta = tmp_path / "parametros.json"
    ruta.write_text(json.dumps({"quimica": {"mu0": 1.}, "pendientes": [inc.PENDIENTE_D_THETA, "otro"]},
                               indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    D = np.array([[.04, .01], [.01, .09]])
    inc.guardar_d_theta(ruta, ["mu0", "Yxn"], D, "prueba.")
    datos = json.loads(ruta.read_text(encoding="utf-8"))
    assert datos["pendientes"] == ["otro"] and datos["quimica"] == {"mu0": 1.}
    assert datos["ekf"]["D_theta_orden"] == ["mu0", "Yxn"]
    np.testing.assert_array_equal(datos["ekf"]["D_theta"], D)
    with pytest.raises(ValueError):
        inc.guardar_d_theta(ruta, ["mu0"], D, "x")
