import numpy as np
import pytest
from fermentacion.comparacion_pasos import sintonizar


@pytest.mark.parametrize('inicial', [.1, 10., 1000.])
def test_sintonia_encuentra_y_verifica_objetivo(inicial):
    k, historia = sintonizar(lambda k: 10 / k, inicial, 1., .01, 10, 15, 2.)
    assert abs(historia[k] - 1) <= .01
    assert np.isclose(k, 10, rtol=.011)


def test_sintonia_no_acepta_objetivo_inalcanzable():
    with pytest.raises(RuntimeError, match='bracket'):
        sintonizar(lambda k: 2., 1., 1., .01, 10, 3, 2.)
