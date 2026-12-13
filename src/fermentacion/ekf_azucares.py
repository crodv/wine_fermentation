"""Experimento de mediciones G/F asincronas sobre la prediccion del EKF vigente.

No contiene copias de modelo, gas, integrador ni Jacobianos: usa _Prediccion,
_Ventana y corregir_co2 de ekf.py. Conserva el EKF CO2 original; agrega eventos
y correccion vectorial. Una muestra G/F que llega con la ventana de CO2 abierta
corrige tambien la emision acumulada de esa ventana, por su covarianza con G y F.
El retraso se aproxima como medicion actual a la llegada, no como suavizado.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import ekf, modelo


@dataclass
class ResultadoAzucares(ekf.ResultadoEKF):
    azucares: pd.DataFrame


def seleccionar(lv, numero, retraso_h):
    """Pares completos propios; conserva hora de extraccion y disponibilidad."""
    if numero < 1 or retraso_h < 0:
        raise ValueError('Numero positivo y retraso no negativo requeridos')
    o = lv.observaciones
    o = o.loc[o.estado.isin(['G', 'F']) & o.t_h.gt(lv.lote.tiempo[0] + 1e-9)]
    pares = o.pivot(index='t_h', columns='estado', values='valor').reindex(columns=['G', 'F'])
    pares = pares.replace([np.inf, -np.inf], np.nan).dropna().sort_index().head(numero)
    pares = pares.rename_axis('extraccion_h').reset_index()
    pares['llegada_h'] = pares.extraccion_h + retraso_h
    pares['en_horizonte'] = pares.llegada_h.le(lv.horizonte + 1e-9)
    return pares


def malla(lote, ventanas, horizonte, config, muestras):
    inicio = float(lote.tiempo[0])
    fines = ventanas.index.to_numpy(float)
    pulsos = [float(t) for t, _ in lote.pulsos if inicio < t <= horizonte]
    llegada = muestras.loc[muestras.en_horizonte, 'llegada_h'].to_numpy(float)
    return np.unique(np.round(np.r_[np.arange(inicio, horizonte, config.paso_h), horizonte,
                                     fines[(fines > inicio) & (fines <= horizonte + 1e-9)],
                                     pulsos, llegada], 10))


def corregir(z, P, H, observado, R):
    """Correccion conjunta de Joseph; admite errores correlacionados."""
    innovacion = np.asarray(observado) - H @ z
    S = H @ P @ H.T + R
    K = np.linalg.solve(S, H @ P).T
    A = np.eye(len(z)) - K @ H
    actualizado = z + K @ innovacion
    cov = A @ P @ A.T + K @ R @ K.T
    return actualizado, (cov + cov.T) / 2, innovacion, S


def filtrar(lote, ventanas, horizonte, theta, gas, config, regla, muestras, R, usar_azucar=True):
    """CO2 primero, G/F despues, registro y finalmente pulso de YAN.

    usar_azucar=False conserva los tiempos de llegada sin aplicar correccion,
    para aislar el efecto de dividir intervalos sobre Q de la nueva medicion.
    """
    R = np.asarray(R, float)
    if R.shape != (2, 2) or not np.allclose(R, R.T) or np.linalg.eigvalsh(R).min() <= 0:
        raise ValueError('R de G/F debe ser simetrica definida positiva de 2x2')
    inicio = float(lote.tiempo[0])
    ventanas = ventanas.loc[ventanas.index <= horizonte + 1e-9].copy()
    ventanas['asimilable'] = (ekf.ventanas_asimilables(ventanas, config.ventanas_validas_consecutivas)
                              & (ventanas.index.to_numpy() - config.ventana_h >= inicio - 1e-9))
    por_fin = {round(float(t), 10): fila for t, fila in ventanas.iterrows()}
    pulsos = {}
    for t, dosis in lote.pulsos:
        if inicio < t <= horizonte:
            pulsos[round(float(t), 10)] = pulsos.get(round(float(t), 10), 0.) + dosis
    por_llegada = {}
    for fila in muestras.loc[muestras.en_horizonte].itertuples(index=False):
        por_llegada.setdefault(round(float(fila.llegada_h), 10), []).append(fila)
    tiempos = malla(lote, ventanas, horizonte, config, muestras)
    prediccion = ekf._Prediccion(lote, theta, gas, regla, config)
    z = np.array([lote.iniciales[s] for s in modelo.ESTADOS] + [0.], float)
    ventana = ekf._Ventana(z, ekf.covarianza_inicial(z[0], config.P0), ekf.raiz_ruido(config))
    Hs = np.zeros((2, len(z) + 1))     # G y F; la emisión de la ventana no se mide aquí
    Hs[0, 2] = Hs[1, 3] = 1.
    estados, sd, sd_gf, filas, azucares = [], [], [], [], []
    for i, t in enumerate(tiempos):
        if i:
            ventana.avanzar(*prediccion.con_jacobianos(ventana.z, tiempos[i - 1], t))
        if t in por_fin:
            filas.append(ekf.corregir_co2(ventana, por_fin[t], t, inicio, gas, config))
            ventana.abrir(ventana.z, ventana.P)
        for muestra in por_llegada.get(t, []):
            previo = ventana.z[[2, 3]].copy()
            observado = [muestra.G, muestra.F]
            if usar_azucar:
                innovacion, S = ventana.corregir(Hs, R, observado)
            else:
                innovacion = np.asarray(observado) - Hs @ ventana.media
                S = Hs @ ventana.covarianza() @ Hs.T + R
            z = ventana.z
            azucares.append(dict(extraccion_h=muestra.extraccion_h, llegada_h=t,
                                 G=muestra.G, F=muestra.F, G_previo=previo[0], F_previo=previo[1],
                                 G_posterior=z[2], F_posterior=z[3],
                                 innovacion_G=innovacion[0], innovacion_F=innovacion[1],
                                 S_G=S[0, 0], S_F=S[1, 1], S_GF=S[0, 1],
                                 NIS_GF=float(innovacion @ np.linalg.solve(S, innovacion)),
                                 asimilada=bool(usar_azucar)))
        ekf.registrar(ventana, estados, sd, sd_gf)
        if t in pulsos:
            ventana.pulso(pulsos[t], config.sd_dosis)
    tabla = pd.DataFrame(np.array(estados), index=tiempos, columns=ekf.ESTADOS_EKF)
    tabla[[f'sd_{s}' for s in ekf.ESTADOS_EKF]] = np.array(sd)
    tabla['GF'] = tabla.G + tabla.F
    tabla['sd_GF'] = sd_gf
    return ResultadoAzucares(tabla, pd.DataFrame(filas).set_index('fin_h'), pd.DataFrame(azucares))
