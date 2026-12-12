from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from fermentacion import ekf, gas, modelo, ekf_azucares as az
from fermentacion.comparacion_pasos import firma_codigo_ekf

RAIZ = Path(__file__).resolve().parents[1]


def caso():
    p = RAIZ / 'configs/parametros_calibracion_secuencial.json'
    theta, regla = modelo.cargar_parametros(p)
    cfg = ekf.cargar_configuracion(RAIZ / 'configs/ekf.json', p)
    lote = modelo.Lote('natural', 'prueba', np.array([0., 1.]), np.array([18., 18.]),
                      ((.75, .02),), {}, dict(X=.3, N=.2, G=80., F=80., E=10.))
    v = pd.DataFrame(dict(flujo=[0., .02], valida=[True, True]), index=[.5, 1.])
    return lote, v, 1., theta, gas.cargar_gas(p), cfg, regla


def muestra(t=.5):
    return pd.DataFrame(dict(extraccion_h=[t - .25], llegada_h=[t], G=[70.], F=[75.], en_horizonte=[True]))


def test_sin_correccion_reproduce_ekf_original_en_misma_malla():
    args = caso()
    original = ekf.filtrar(*args)
    control = az.filtrar(*args, muestra(), np.array([[4., 1.], [1., 9.]]), False)
    pd.testing.assert_frame_equal(control.estados, original.estados, check_exact=True)
    pd.testing.assert_frame_equal(control.ventanas, original.ventanas, check_exact=True)


def test_retraso_no_anticipa_muestra_y_corrige_a_la_llegada():
    args = caso()
    m = muestra(.5)
    control = az.filtrar(*args, m, np.diag([4., 9.]), False)
    fusion = az.filtrar(*args, m, np.diag([4., 9.]), True)
    pd.testing.assert_frame_equal(fusion.estados.loc[lambda d:d.index < .5],
                                  control.estados.loc[lambda d:d.index < .5], check_exact=True)
    assert fusion.estados.loc[.5, 'G'] < control.estados.loc[.5, 'G']
    assert fusion.estados.loc[.5, 'sd_G'] < control.estados.loc[.5, 'sd_G']
    assert fusion.azucares.llegada_h.tolist() == [.5]
    assert fusion.azucares.asimilada.all()


def test_seleccion_pares_completos_sin_inicial_ni_interpolacion():
    o = pd.DataFrame(dict(estado=['G','F','G','F','G','G','F','G','F'],
                         t_h=[0,0,1,1,2,3,3,4,4], valor=[80,80,78,79,76,74,75,72,73]))
    lv = SimpleNamespace(lote=SimpleNamespace(tiempo=[0.]), observaciones=o, horizonte=4.)
    m = az.seleccionar(lv, 3, .5)
    assert m.extraccion_h.tolist() == [1., 3., 4.]
    assert m.llegada_h.tolist() == [1.5, 3.5, 4.5]
    assert m.en_horizonte.tolist() == [True, True, False]


def test_correcion_con_covarianza_equivale_a_cambio_de_mediciones():
    z = np.array([5., 6.]);P = np.array([[4.,1.],[1.,3.]])
    R = np.array([[2.,.7],[.7,5.]]);y = np.array([3.,8.])
    directo = az.corregir(z, P, np.eye(2), y, R)
    T = np.array([[1.,0.],[1.,1.]])  # (G,F) -> (G,G+F)
    transformado = az.corregir(z, P, T, T @ y, T @ R @ T.T)
    np.testing.assert_allclose(directo[0], transformado[0], atol=1e-14)
    np.testing.assert_allclose(directo[1], transformado[1], atol=1e-14)
    assert np.linalg.eigvalsh(directo[1]).min() > 0


def test_firma_cache_no_depende_de_experimentos_independientes(tmp_path):
    carpeta = tmp_path/'src/fermentacion';carpeta.mkdir(parents=True)
    for nombre in ['ekf.py','gas.py','modelo.py']:
        (carpeta/nombre).write_text(nombre)
    firma = firma_codigo_ekf(tmp_path)
    (carpeta/'otro_experimento.py').write_text('nuevo')
    assert firma_codigo_ekf(tmp_path) == firma
    (carpeta/'modelo.py').write_text('ecuaciones distintas')
    assert firma_codigo_ekf(tmp_path) != firma


def test_no_acepta_covarianza_invalida():
    with pytest.raises(ValueError, match='definida positiva'):
        az.filtrar(*caso(), muestra(), np.array([[1., 2.], [2., 1.]]))
