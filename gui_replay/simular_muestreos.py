"""Pulsaciones SIMULADAS de los muestreos y nutriciones de LAB025–027. Análisis RETROSPECTIVO.

No se sabe cuándo habría pulsado el operador: la planilla tiene una sola hora
para los tres fermentadores y no coincide con la perturbación. Aquí se deducen
de la señal completa, antes de correr el replay:

- Inicio: `margen_inicio_s` antes de la primera lectura con firma de corte.
- Fin: primera lectura normal después de la última perturbada (señal de vuelta).
  Si la meseta reaparece antes de `regreso_s`, la intervención no había terminado.

Cada intervención conserva así su propia duración. Solo lo usan `armar_paquete.py`
y `evaluar_muestreos.py` en el PC; este archivo no viaja a la Raspberry.
"""
from __future__ import annotations

import pandas as pd

from fermentacion import perturbaciones_co2 as pert
from muestreos import FIN, INICIO


def ultima_perturbada(registro, fin, deteccion, regreso_s):
    """Extiende `fin` mientras la meseta reaparezca antes de `regreso_s`.

    El detector solo une mesetas contiguas a un corte; si la señal vuelve unos
    segundos y se perturba otra vez sin corte, termina antes de tiempo.
    """
    corriente = registro.current_ma
    en_meseta = (corriente - pert.meseta(corriente.to_numpy(float), deteccion)).abs() < deteccion["tolerancia_meseta_mA"]
    for hora in registro.hora[en_meseta & (registro.hora > fin)]:
        if (hora - fin).total_seconds() > regreso_s:
            break
        fin = hora
    return fin


def tabla_eventos(co2, episodios, simulacion, deteccion):
    """Una fila por intervención de los `tipos` pedidos, con lo observado en la señal y las horas simuladas."""
    filas = []
    for e in episodios.loc[episodios.tipo.isin(simulacion["tipos"])].itertuples():
        horas = co2[e.fermentador].hora
        ultima = ultima_perturbada(co2[e.fermentador], e.fin, deteccion, simulacion["regreso_s"])
        inicio = e.inicio - pd.Timedelta(seconds=simulacion["margen_inicio_s"])
        fin = horas[horas > ultima].iloc[0]
        filas.append(dict(
            lab=e.lab, fermentador=e.fermentador, tipo=e.tipo, muestra=e.sample, hora_anotada=e.hora_anotada,
            primera_perturbada=e.inicio, ultima_perturbada=ultima, inicio_simulado=inicio, fin_simulado=fin,
            duracion_simulada_min=round((fin - inicio).total_seconds() / 60., 3)))
    return pd.DataFrame(filas).sort_values(["fermentador", "inicio_simulado"], ignore_index=True)


def programa(tabla, a_segundos):
    """{fermentador: [(segundo, tipo), ...]} para `OperadorSimulado`."""
    salida = {}
    for e in tabla.itertuples():
        salida.setdefault(e.fermentador, []).extend(
            [(a_segundos(e.inicio_simulado), INICIO), (a_segundos(e.fin_simulado), FIN)])
    return salida
