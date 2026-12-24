"""Funciones importables por los procesos de Jupyter en Windows."""
from copy import deepcopy

import numpy as np
import pandas as pd

import balance
from ekf_mediana import EKFConMediana
from fermentacion import ekf


class Ensayo(EKFConMediana):
    """Mismo motor del replay. Registra los dos lados del salto, antes de la corrección siguiente."""

    conservar_cd = False

    def volumen_en(self, horas):
        """Volumen histórico en lecturas y cierres más el pulso ya recibido."""
        i = np.searchsorted(self.horas, horas, side="right") - 1
        v = self.volumen_base[i]
        if self.eventos:
            v = v + self.adicion * (np.asarray(horas) > self.eventos[0]["t_h"])
        return v

    def _aplicar_eventos(self):
        if self.aplicados == len(self.eventos):
            return
        antes = self.ventana.z.copy()
        numero = self.aplicados
        super()._aplicar_eventos()
        if self.aplicados == numero:
            return
        # Se reproduce la prueba puntual de LAB025. Se conserva únicamente la
        # media de Cd. La covarianza y el modelo libre siguen la rama líquida.
        if self.conservar_cd:
            i = ekf.ESTADOS_EKF.index("Cd")
            self.ventana.media[i] = antes[i]
        self.salto = (self.t, antes, self.ventana.z.copy())


def comparar(registro, ajustes, mediana, volumen_pulso, volumen_cierres, adicion):
    """Calcula una vez el prefijo común y bifurca antes del bloque del pulso."""
    info = registro.info
    [(tp, incremento)] = registro.pulsos
    s, q, v = registro.co2
    st, temp = registro.temperatura
    v0 = volumen_pulso
    ancho = ajustes.config.ventana_h
    corte = (np.ceil(tp / ancho) - 1) * ancho
    fin = info["horizonte_h"]
    i, j = (np.searchsorted(t, corte * 3600, side="right") for t in (s, st))
    base = Ensayo(info, ajustes, mediana)
    # Las extracciones modifican la conversión, sin subdividir la integración.
    cierres = np.arange(1, len(volumen_cierres) + 1) * ancho
    base.horas, indices = np.unique(np.r_[s / 3600., cierres], return_index=True)
    base.volumen_base = np.r_[v, volumen_cierres][indices]
    np.testing.assert_array_equal(base.volumen_en(cierres), volumen_cierres)
    prefijo = list(base.procesar(corte, (s[:i], q[:i]), (st[:j], temp[:j])))
    resultados, saltos = {}, {}
    for caso in ("directa", "liquida", "cd_fijo"):
        motor = deepcopy(base)
        motor.conservar_cd = caso == "cd_fijo"
        motor.adicion = 0. if caso == "directa" else adicion
        evento = dict(numero=1, tipo=balance.NUTRICION, t_h=tp, n_g=incremento*v0,
                      volumen_antes_L=v0, volumen_despues_L=v0+motor.adicion)
        eventos = [evento]
        resto = list(motor.procesar(fin, (s[i:], q[i:]), (st[j:], temp[j:]), eventos))
        df = pd.DataFrame(prefijo + resto).set_index("t_h").drop(columns="segundos_calculo")
        assert motor.aplicados == 1 and len(df) == int(np.floor(fin / ancho))
        t, antes, despues = motor.salto
        assert abs(t - tp) < 1e-8
        vf = eventos[0]["volumen_despues_L"]
        np.testing.assert_allclose(df.volumen_L, volumen_cierres + motor.adicion*(cierres > tp))
        x = dict(zip(ekf.COLUMNAS, antes))
        y = dict(zip(ekf.COLUMNAS, despues))
        for k in ekf.ESTADOS_EKF:
            esperado = x[k] * v0 + (evento["n_g"] if k == "N" else 0.)
            if k == "Cd" and motor.conservar_cd:
                assert y[k] == x[k]
            else:
                np.testing.assert_allclose(y[k] * vf, esperado, atol=1e-12)
        assert x["ln_g"] == y["ln_g"]
        saltos[caso] = (x, y)
        resultados[caso] = df
    return resultados, saltos
