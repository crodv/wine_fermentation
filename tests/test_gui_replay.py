"""EKF en línea y lector de CSV del replay (`gui_replay/`)."""
import datetime as dt
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "gui_replay"))

import ekf_en_linea as linea
import replay
from fermentacion import datos, ekf

AJUSTES = linea.cargar_ajustes(RAIZ / "configs", "parametros_calibracion_secuencial.json")
INFO = dict(lab="PRUEBA", inoculacion="2026-11-23 17:12:00", inicio_h=0., horizonte_h=5.2, volumen_L=2.,
            iniciales=dict(X=1.5, N=.2, G=75., F=75., E=10.), pulsos=[[2.7, .09]])


def lecturas(horas, semilla=0, hueco=None):
    """CO₂ cada 10 s y temperatura cada 3 s, en segundos desde la inoculación."""
    azar = np.random.default_rng(semilla)
    s = np.arange(7., horas * 3600., 10.)
    if hueco:
        s = s[(s < hueco[0] * 3600.) | (s > hueco[1] * 3600.)]
    flujo = np.round(6. + 2. * s / 3600. + azar.normal(0., .3, len(s)), 4)
    st = np.arange(20., horas * 3600., 3.)
    temperatura = np.round(16. + .8 * np.sin(st / 3000.) + azar.normal(0., .1, len(st)), 1)
    return (s, flujo), (st, temperatura)


def correr(filtro, co2, temperatura, tramo_h, hasta):
    """Entrega las lecturas en tramos, como lo haría el replay a cierta velocidad."""
    resultados, previo = [], 0.
    for fin in np.r_[np.arange(tramo_h, hasta, tramo_h), hasta]:
        for (s, v), agregar in ((co2, filtro.agregar_co2), (temperatura, filtro.agregar_temperatura)):
            m = (s > previo * 3600.) & (s <= fin * 3600.)
            agregar(s[m], v[m])
        resultados += list(filtro.avanzar(fin))
        previo = fin
    return (pd.concat([r["estados"] for r in resultados]),
            pd.DataFrame([r["ventana"] for r in resultados]).set_index("fin_h"))


def test_en_linea_igual_a_filtrar_con_la_misma_temperatura():
    """Con igual temperatura, ventana a ventana se obtiene lo mismo que `ekf.filtrar`."""
    co2, temperatura = lecturas(5.2, hueco=(3.1, 3.2))       # la ventana 3,0–3,5 h no es válida
    malla = np.unique(np.r_[np.arange(0., 5.2, 1 / 12), 5.2])
    grados = 16. + .5 * np.sin(malla)

    class ConTemperaturaFija(linea.EKFEnLinea):
        def perfil_temperatura(self, desde, fin):
            return malla, grados

    filtro = ConTemperaturaFija(INFO, AJUSTES)
    estados, ventanas = correr(filtro, co2, temperatura, .4, 5.2)

    h = co2[0] / 3600.
    medidas = datos._ventanas_co2(h, co2[1] * AJUSTES.factor_masa / 2., 5.2, AJUSTES.co2_ventanas)
    lote = replace(filtro.lote, tiempo=malla, temperatura_c=grados, pulsos=((2.7, .09),))
    esperado = ekf.filtrar(lote, medidas, 5.2, AJUSTES.theta, AJUSTES.gas, AJUSTES.config, AJUSTES.regla)

    assert not medidas.valida.loc[3.5] and medidas.valida.loc[3.]
    comunes = esperado.estados.loc[(esperado.estados.index > 0) & (esperado.estados.index <= 5.)]
    np.testing.assert_array_equal(estados.index, comunes.index)
    np.testing.assert_allclose(estados[comunes.columns], comunes, rtol=1e-9, atol=1e-12)
    columnas = ["medido", "valida", "asimilada", "predicho", "innovacion", "S", "NIS"]
    np.testing.assert_allclose(ventanas[columnas].astype(float), esperado.ventanas[columnas].astype(float),
                               rtol=1e-7, atol=1e-12)
    assert list(ventanas.asimilada) == [False, True, True, True, True, True, False, False, True, True]


def test_resultado_no_depende_de_la_velocidad():
    """Entregar los datos en tramos cortos o largos da el mismo resultado: ninguna
    ventana usa lecturas posteriores a su cierre."""
    co2, temperatura = lecturas(2.6)
    info = {**INFO, "horizonte_h": 2.6, "pulsos": []}
    lento, v_lento = correr(linea.EKFEnLinea(info, AJUSTES), co2, temperatura, .11, 2.6)
    rapido, v_rapido = correr(linea.EKFEnLinea(info, AJUSTES), co2, temperatura, 2.6, 2.6)
    pd.testing.assert_frame_equal(lento, rapido, check_exact=True)
    pd.testing.assert_frame_equal(v_lento.drop(columns="segundos_calculo"),
                                  v_rapido.drop(columns="segundos_calculo"), check_exact=True)


def test_temperatura_en_linea_usa_el_filtro_del_repositorio():
    """La temperatura de una ventana es la de `temperatura_filtrada` con lo registrado hasta su cierre."""
    _, (s, grados) = lecturas(4.)
    filtro = linea.EKFEnLinea({**INFO, "pulsos": []}, AJUSTES)
    filtro.agregar_temperatura(s, grados)
    malla, valores = filtro.perfil_temperatura(2.5, 3.)
    hasta = s <= 3. * 3600.
    registro = pd.DataFrame(dict(timestamp=filtro.t0 + pd.to_timedelta(s[hasta], unit="s"), T=grados[hasta], SP=16.))
    perfil = datos.temperatura_filtrada(registro, filtro.t0, AJUSTES.temperatura).dropna(subset=["filtrada"])
    np.testing.assert_allclose(valores, np.interp(malla, perfil.time_h, perfil.filtrada), rtol=1e-12)


def test_sin_temperatura_y_pulso_atrasado_dan_error_claro():
    filtro = linea.EKFEnLinea({**INFO, "pulsos": []}, AJUSTES)
    with pytest.raises(RuntimeError, match="no hay lecturas de temperatura"):
        list(filtro.avanzar(.5))
    filtro.t = 1.
    with pytest.raises(ValueError, match="anterior a lo ya calculado"):
        filtro.agregar_pulso(.8, .09)


@pytest.mark.parametrize("velocidad", [1, 60, 600, None])
def test_replay_entrega_cada_lectura_una_vez(tmp_path, velocidad):
    """A cualquier velocidad llegan todas las filas, en orden y sin repetir."""
    base = pd.Timestamp("2026-11-23 17:00:00")
    s = np.arange(0, 400 if velocidad == 1 else 7200, 10)
    sellos = (base + pd.to_timedelta(s, unit="s")).strftime("%Y-%m-%d %H:%M:%S")
    partes = [pd.DataFrame(dict(timestamp=sellos, fermentador=f, flow_sccm=s + i, flow_filt_sccm=0.,
                                current_ma=5., voltage=.7, status="OK")) for i, f in enumerate(("F1", "F2"))]
    pd.concat(partes).sort_values("timestamp").to_csv(tmp_path / "backup_global_co2.csv", index=False)
    pd.concat([pd.DataFrame(dict(timestamp=sellos, fermentador=f, T=16., SP=16., banda=.5, cold=0, hot=1,
                                 nutricion_activa=0, freq_nut=1000.)) for f in ("F1", "F2")]
              ).to_csv(tmp_path / "backup_global_temperatura.csv", index=False)
    fuente = replay.FuenteCSV(tmp_path)
    reloj = replay.Reloj(base.to_pydatetime(), (base + pd.Timedelta(seconds=int(s[-1]))).to_pydatetime(), velocidad)
    assert reloj.ahora() == dt.datetime(2026, 11, 23, 17, 0)
    recibidas = [fuente.co2("F2", reloj.t - 1, reloj.t)["flow_sccm"]]
    while not reloj.terminado:
        desde, hasta = reloj.avanzar(1.)
        recibidas.append(fuente.co2("F2", desde, hasta)["flow_sccm"])
    np.testing.assert_array_equal(np.concatenate(recibidas), s + 1)
    assert len(fuente.temperatura("F1", reloj.inicio - 1, reloj.fin)["T"]) == len(s)
