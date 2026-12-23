"""Reloj, memoria y causalidad del experimento de mediana en línea."""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fermentacion import datos
from fermentacion.replay_mediana import MedianaCausal, Registro, ejecutar
from gui_replay.ekf_en_linea import EKFEnLinea, cargar_ajustes


def test_borde_izquierdo_abierto_y_reinicio_tras_hueco():
    m = MedianaCausal(20, 2)
    for t in range(0, 1200, 120):
        m.leer(t, t)
    assert m.leer(1200, 1200) == 660  # (0, 1200], diez valores
    assert m.leer(1321, 8) == 8
    with pytest.raises(ValueError):
        m.leer(1321, 9)


def test_cierres_con_volumen_variable_y_futuro_distinto():
    raiz = Path(__file__).resolve().parents[1]
    parametros = Path(datos.cargar_config(raiz, "d_theta.json")["parametros"])
    ajustes = cargar_ajustes(raiz / "configs", parametros.name)
    info = dict(lab="PRUEBA", inoculacion="2026-01-01", inicio_h=0., horizonte_h=1.75,
                volumen_L=2., iniciales=dict(X=.2, N=.15, G=75., F=80., E=10.))
    s = np.arange(0., 6301., 10.)
    q = np.where(s <= 1800, 3., 7.)
    v = np.where(s < 2100, 2., 1.9)
    temp = np.full_like(s, 18.)
    r = Registro(info, (s, q, v), (s, temp), ())
    a = ejecutar(EKFEnLinea, ajustes, r, 20, 2)
    np.testing.assert_array_equal(a.estados.index, [.5, 1., 1.5])
    np.testing.assert_array_equal(a.ventanas.asimilada, [False, True, True])
    x = pd.Series(q, index=pd.to_timedelta(s, unit="s")).rolling("20min").median()
    esperado = datos._ventanas_co2(s/3600, x.to_numpy()*ajustes.factor_masa/v,
                                   info["horizonte_h"], ajustes.co2_ventanas)
    np.testing.assert_allclose(a.ventanas.medido, esperado.flujo, rtol=1e-12)

    # Modificar todas las entradas futuras justo después de la primera corrección.
    futuro = s > 3600
    otro = replace(r, co2=(s, q + 8*futuro, v - .1*futuro),
                   temperatura=(s, temp + 4*futuro), pulsos=((1.25, .1),))
    b = ejecutar(EKFEnLinea, ajustes, otro, 20, 2)
    for u, w in [(a.estados, b.estados), (a.ventanas, b.ventanas)]:
        pd.testing.assert_frame_equal(u.loc[:1.], w.loc[:1.], check_exact=True)
    assert a.ventanas.at[1.5, "medido"] != b.ventanas.at[1.5, "medido"]
    assert a.estados.at[1.5, "N"] != b.estados.at[1.5, "N"]
