"""Balance de volumen, dilución de estados y covarianzas, y conversión del CO₂."""
import functools

import numpy as np
import pandas as pd
import pytest

import balance
import replay
from apoyo import AJUSTES, AJUSTES_NUTRICION, INICIALES, LIQUIDA, MEDIANA, RAIZ, RECETA, T0, FuenteSimulada
from ekf_mediana import EKFConMediana
from fermentacion import ekf, gas, modelo, replay_mediana

H = 3600.
INFO = dict(lab="PRUEBA", inoculacion=str(replay.a_fecha(T0)), inicio_h=0., horizonte_h=float("inf"), volumen_L=2.,
            iniciales=INICIALES)
FUENTE = FuenteSimulada(horas=4., hueco=(9., 9.))
SIN_CO2 = FuenteSimulada(horas=4., hueco=(-1., 9.))         # sin lecturas: el EKF solo predice
RETIRO = functools.partial(balance.extraccion, volumen_mL=50.)
DILUIDOS = ["X", "G", "F", "E", "Cd"]


def pulso(s, ajustes=LIQUIDA):
    return balance.nutricion(s, ajustes, RECETA)


def motor(**iniciales):
    return EKFConMediana({**INFO, "iniciales": {**INICIALES, **iniciales}}, AJUSTES, MEDIANA)


def correr(eventos, hasta=4., fuente=FUENTE, m=None):
    """(motor, tabla por cierre) con los eventos pedidos."""
    m = m or motor()
    c, t = fuente.co2("F1", T0 - 1, T0 + H * hasta), fuente.temperatura("F1", T0 - 1, T0 + H * hasta)
    filas = m.procesar(hasta, (c["s"] - T0, c["flow_sccm"]), (t["s"] - T0, t["T"]), balance.ordenar(2., T0, eventos))
    return m, pd.DataFrame(filas).set_index("t_h").drop(columns="segundos_calculo")


# ----- volumen -----
def test_masa_de_nitrogeno_es_la_historica():
    import armar_paquete

    masa = balance.masa_nitrogeno(AJUSTES_NUTRICION["fda_g"], AJUSTES_NUTRICION["sfx_g"], RECETA)
    assert (AJUSTES_NUTRICION["modalidad"], AJUSTES_NUTRICION["fda_g"], AJUSTES_NUTRICION["sfx_g"]) == ("directa", .4, 1.)
    assert round(1000. * masa, 2) == 184.83
    assert {n["masa_n_g"] for e in armar_paquete.experimentos_replay().values() for n in e["nutriciones"]} == {masa}


@pytest.mark.parametrize("eventos, volumenes, acumulado", [
    ([], [], (2., 0., 0.)),
    ([RETIRO(T0 + 60)], [1.95], (1.95, 50., 0.)),
    ([RETIRO(T0 + 60), RETIRO(T0 + 120), balance.extraccion(T0 + 180, 25.)], [1.95, 1.9, 1.875], (1.875, 125., 0.)),
    ([pulso(T0 + 60)], [2.1], (2.1, 0., 100.)),
    ([pulso(T0 + 60, AJUSTES_NUTRICION)], [2.], (2., 0., 0.)),
    ([RETIRO(T0 + 60), pulso(T0 + 300), RETIRO(T0 + 120)], [1.95, 1.9, 2.], (2., 100., 100.)),      # se ordenan por hora
])
def test_volumen(eventos, volumenes, acumulado):
    salida = balance.ordenar(2., T0, eventos)
    assert [e["volumen_despues_L"] for e in salida] == pytest.approx(volumenes, abs=1e-12)
    assert [e["volumen_antes_L"] for e in salida] == [2., *(e["volumen_despues_L"] for e in salida)][:len(salida)]
    assert balance.resumen(2., salida) == pytest.approx(acumulado, abs=1e-12)
    assert [e["numero"] for e in salida] == list(range(1, len(salida) + 1))


@pytest.mark.parametrize("volumen", [0., -50., 2000., 2500., float("nan"), float("inf")])
def test_extraccion_imposible(volumen):
    with pytest.raises(ValueError):
        balance.ordenar(2., T0, [balance.extraccion(T0 + 60, volumen)])


# ----- salto de los estados -----
@pytest.mark.parametrize("eventos, volumen, yan", [
    ([pulso(T0 + 60, AJUSTES_NUTRICION)], 2., 92.41),                                  # caso 1
    ([pulso(T0 + 60)], 2.1, 88.01),                                                    # caso 2
    ([balance.extraccion(T0 + 30, 100.), pulso(T0 + 60)], 2., 92.41),                  # caso 3
])
def test_casos_numericos_con_yan_agotado(eventos, volumen, yan):
    m = motor(N=0.)
    for e in balance.ordenar(2., T0, eventos):
        m.agregar_evento({**e, "t_h": 0.})                  # al instante, sin consumo entremedio
    m._aplicar_eventos()
    assert m.volumen_en(1.) == pytest.approx(volumen, abs=1e-12)
    assert round(1000. * m.ventana.z[1], 2) == round(1000. * m.z_modelo[1], 2) == yan


def salto(evento, **iniciales):
    """Estado y covarianza conjunta [x; e] antes y después, a mitad de una ventana ya corregida antes."""
    m, _ = correr([], hasta=1.5, m=motor(**iniciales))
    m.prediccion.lote = modelo.Lote("natural", "P", np.array([1.5, 1.6]), np.array([16., 16.]), (), {}, INICIALES)
    m.ventana.avanzar(*m.prediccion.con_jacobianos(m.ventana.z, 1.5, 1.6))
    antes = m.ventana.media.copy(), m.ventana.covarianza(), m.z_modelo.copy(), m.prediccion.s0
    m.t = 1.6
    m.agregar_evento({**balance.ordenar(2., T0, [evento])[0], "t_h": 1.6})
    m._aplicar_eventos()
    return antes, (m.ventana.media, m.ventana.covarianza(), m.z_modelo, m.prediccion.s0)


@pytest.mark.parametrize("yan", [0., .252])
def test_dilucion_de_estados_y_covarianza_conjunta(yan):
    evento, f = pulso(T0 + 5760), 2. / 2.1
    masa = evento["n_g"]
    (x0, C0, m0, s0), (x1, C1, m1, s1) = salto(evento, N=yan)
    for a, b in ((x0, x1), (m0, m1)):
        np.testing.assert_allclose(b[[0, 2, 3, 4, 5]], f * a[[0, 2, 3, 4, 5]], rtol=1e-14)
        assert b[1] == pytest.approx((a[1] * 2. + masa) / 2.1, rel=1e-14)
        assert b[6] == a[6]                                 # ln g
    assert x1[7] == x0[7] > 0. and s1 == pytest.approx(f * s0)

    def fisico(x):                                          # el salto como balance de masa, para derivarlo
        return np.r_[2. * x[:6] / 2.1 + np.array([0., masa / 2.1, 0., 0., 0., 0.]), x[6:]]
    J = np.column_stack([(fisico(x0 + d) - fisico(x0 - d)) / (2 * 1e-3) for d in 1e-3 * np.eye(8)])
    np.testing.assert_allclose(C1, J @ C0 @ J.T, rtol=1e-9, atol=1e-16)
    assert abs(C0[:6, 6]).max() > 0. and abs(C0[:6, 7]).max() > 0.      # hay correlaciones que conservar
    corr = lambda C: C[2, 7] / np.sqrt(C[2, 2] * C[7, 7])
    assert corr(C1) == pytest.approx(corr(C0), rel=1e-9)


def test_la_extraccion_y_la_nutricion_directa_no_diluyen():
    (x0, C0, m0, s0), (x1, C1, m1, s1) = salto(RETIRO(T0 + 5760))
    assert (x0 == x1).all() and (C0 == C1).all() and (m0 == m1).all() and s0 == s1
    (x0, C0, _, s0), (x1, C1, _, s1) = salto(pulso(T0 + 5760, AJUSTES_NUTRICION))
    assert (C0 == C1).all() and s0 == s1 and (np.delete(x0, 1) == np.delete(x1, 1)).all()


# ----- dentro de la fermentación -----
def test_evento_dentro_de_una_ventana_integra_por_tramos():
    """Frente a una integración aparte del modelo: hasta el evento, salto, y hasta el cierre."""
    s = T0 + 4000                                           # 1,11 h, dentro de (1; 1,5]
    m, tabla = correr([RETIRO(T0 + 3700), pulso(s)], hasta=1.5, fuente=SIN_CO2)
    previo, _ = correr([], hasta=1., fuente=SIN_CO2)
    lote, te = m.prediccion.lote, (s - T0) / H
    extra = lambda s0: gas.derivadas_gas(AJUSTES.theta, lote, AJUSTES.gas, s0)
    s0 = INICIALES["G"] + INICIALES["F"]
    integrar = lambda a, b, y, s0: modelo.integrar(AJUSTES.theta, lote, AJUSTES.regla, a, b, y, np.array([b]), extra(s0),
                                                   dict(rtol=1e-10, atol=1e-12))[:, -1]
    y = integrar(1., te, np.r_[previo.ventana.z[:6], 0.], s0)
    f = 1.95 / 2.05
    y[:6] *= f
    y[1] += pulso(s)["n_g"] / 2.05
    y = integrar(te, 1.5, y, f * s0)
    np.testing.assert_allclose(tabla.loc[1.5, [*modelo.ESTADOS, "Cd"]].to_numpy(float), y[:6], rtol=1e-6)
    assert tabla.at[1.5, "co2_predicho"] == pytest.approx(AJUSTES.gas.ganancia * y[6] / .5, rel=1e-5)
    np.testing.assert_allclose(tabla.loc[1.5, [f"{e}_sin_ekf" for e in modelo.ESTADOS]].to_numpy(float), y[:5], rtol=1e-6)


def test_conversion_del_co2_con_el_volumen_de_cada_lectura():
    """Extracción y nutrición líquida en una misma ventana. La mediana no cambia."""
    eventos = [RETIRO(T0 + 5733), pulso(T0 + 6303), RETIRO(T0 + 9003)]
    _, tabla = correr(eventos)
    c = FUENTE.co2("F1", T0 - 1, T0 + H * 4)
    s, volumen = c["s"] - T0, np.full(len(c["s"]), 2.)
    for e in balance.ordenar(2., T0, eventos):
        volumen[s > e["s"] - T0] = e["volumen_despues_L"]
    med = replay_mediana.MedianaCausal(20, 2)
    q = np.array([med.leer(a, b) for a, b in zip(s, c["flow_sccm"])]) * AJUSTES.factor_masa / volumen
    for fin in tabla.index:
        assert tabla.at[fin, "co2_medido"] == pytest.approx(q[(s > H * (fin - .5)) & (s <= H * fin)].mean(), rel=1e-12)
    assert set(volumen[(s > 5400) & (s <= 7200)]) == {2., 1.95, 2.05}
    assert list(tabla.volumen_L) == pytest.approx([2., 2., 2., 2.05, 2.05, 2., 2., 2.])
    # Lo mismo que calcula `replay_mediana.ejecutar`, que ya admitía volumen variable.
    from gui_replay.ekf_en_linea import EKFEnLinea
    t = FUENTE.temperatura("F1", T0 - 1, T0 + H * 4)
    registro = replay_mediana.Registro({**INFO, "horizonte_h": 4.}, (s, c["flow_sccm"], volumen), (t["s"] - T0, t["T"]), ())
    esperado = replay_mediana.ejecutar(EKFEnLinea, AJUSTES, registro, 20, 2).ventanas
    np.testing.assert_allclose(tabla.co2_medido, esperado.medido, rtol=1e-13)
    # Ninguna ventana se invalida ni se deja de asimilar por un evento.
    _, base = correr([])
    for columna in ("valida", "asimilada", "lecturas"):
        assert list(tabla[columna]) == list(base[columna])
    antes = tabla.index <= 1.5                              # nada cambia antes del primer evento
    pd.testing.assert_frame_equal(tabla[antes], base[antes], check_exact=True)


def test_evento_en_el_limite_de_una_ventana():
    """Cierra con lo anterior al evento, y da igual si se registró antes o después de calcular el cierre."""
    eventos = [RETIRO(T0 + 7200), pulso(T0 + 7200)]
    _, base = correr([], hasta=2.)
    _, tabla = correr(eventos, hasta=3.)
    pd.testing.assert_frame_equal(tabla.loc[:2.], base, check_exact=True)
    assert tabla.at[2.5, "volumen_L"] == pytest.approx(2.05) and tabla.at[2.5, "N"] > base.at[2., "N"] + .05

    m, previa = correr([], hasta=2.)
    c, t = FUENTE.co2("F1", T0 + 7200, T0 + 10800), FUENTE.temperatura("F1", T0 + 7200, T0 + 10800)
    resto = pd.DataFrame(m.procesar(3., (c["s"] - T0, c["flow_sccm"]), (t["s"] - T0, t["T"]), balance.ordenar(2., T0, eventos)))
    resto = resto.set_index("t_h").drop(columns="segundos_calculo")
    pd.testing.assert_frame_equal(pd.concat([previa, resto]), tabla, check_exact=True)


def test_un_evento_repetido_no_se_aplica_dos_veces():
    eventos = balance.ordenar(2., T0, [RETIRO(T0 + 4000), pulso(T0 + 5000)])
    una, tabla = correr(eventos)
    m, filas, previo = motor(), [], T0 - 1.
    for hasta in (1., 1.2, 2., 4.):                         # la lista completa en cada entrega
        c, t = FUENTE.co2("F1", previo, T0 + H * hasta), FUENTE.temperatura("F1", previo, T0 + H * hasta)
        filas += m.procesar(hasta, (c["s"] - T0, c["flow_sccm"]), (t["s"] - T0, t["T"]), eventos)
        previo = T0 + H * hasta
    pd.testing.assert_frame_equal(pd.DataFrame(filas).set_index("t_h").drop(columns="segundos_calculo"), tabla, check_exact=True)
    assert m.estado() == una.estado() and m.aplicados == 2


def test_pulso_duplicado_en_un_envio_y_estado_anterior_independiente():
    m, _ = correr([], hasta=.5)
    guardado = m.estado()
    evento = pulso(T0 + 2200)
    eventos = balance.ordenar(2., T0, [evento])
    c, t = FUENTE.co2("F1", T0 + 1800, T0 + 3600), FUENTE.temperatura("F1", T0 + 1800, T0 + 3600)
    [fila] = m.procesar(1., (c["s"] - T0, c["flow_sccm"]), (t["s"] - T0, t["T"]), eventos * 2)
    assert guardado["eventos"] == []
    assert m.aplicados == 1 and fila["volumen_L"] == pytest.approx(2.1)
    esperado, _ = correr([evento], hasta=1.)
    assert m.estado() == esperado.estado()


def test_dilucion_temprana_no_activa_la_fuente_de_co2():
    """La activación depende del azúcar consumido. Diluir antes de consumir no cuenta como consumo."""
    m, _ = correr([pulso(T0 + 1000)], hasta=.5, fuente=SIN_CO2)
    x = m.ventana.z
    consumido = m.prediccion.s0 - x[2] - x[3]
    sin_diluir, _ = correr([pulso(T0 + 1000, AJUSTES_NUTRICION)], hasta=.5, fuente=SIN_CO2)
    y = sin_diluir.ventana.z
    assert consumido == pytest.approx(sin_diluir.prediccion.s0 - y[2] - y[3], rel=.06)
    assert INICIALES["G"] + INICIALES["F"] - x[2] - x[3] > 7.           # con S0 fijo parecería haber consumo


def test_ecuaciones_y_ajustes_son_los_del_repositorio():
    original = ekf.cargar_configuracion(RAIZ / "configs/ekf.json", RAIZ / "configs/parametros_calibracion_secuencial.json")
    assert AJUSTES.config.R == original.R and (AJUSTES.config.d_theta == original.d_theta).all()
    assert AJUSTES.gas == gas.cargar_gas(RAIZ / "configs/parametros_calibracion_secuencial.json")
    assert len(motor().ventana.z) == len(ekf.COLUMNAS) == 7             # sin estados nuevos
