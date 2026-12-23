"""Análisis RETROSPECTIVO de las perturbaciones de CO₂ por intervenciones.

Busca en el registro completo cuándo se perturbó la señal. Usa datos posteriores
a cada instante, así que no puede alimentar un filtro en línea: sirve para
caracterizar las perturbaciones y para fijar, antes de correr el replay, a qué
hora se supone que el operador pulsó el botón (`pulsaciones`).

Firma de una intervención en LAB025–027: la corriente del caudalímetro alterna
entre ~0 mA y una meseta fija de ~12 mA, a veces con lecturas sobre 20,5 mA. Un
lazo 4–20 mA conectado no entrega 0 mA (NAMUR NE 43 trata ≤ 3,6 mA y ≥ 21 mA
como falla), así que esos ceros son pérdida de señal. Los ceros de caudal real
quedan en 3,3–4,0 mA y no se marcan.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def eventos_registrados(raiz):
    """Intervenciones anotadas de LAB025–027, una fila por evento.

    Los distintos análisis de una misma muestra comparten extracción y cuentan
    una vez. La muestra 0 (inoculación) no es una intervención. `hora` es local,
    sin zona, como los sellos de la GUI.
    """
    from .datos_lab025_027 import preparar_lab025_027

    p = preparar_lab025_027(raiz)
    offline = p["offline"]
    reactor = offline.drop_duplicates("lab").set_index("lab").Fermentador
    m = p["muestras"]
    numeradas = m.loc[m["sample"].ne(0), ["lab", "sample", "sampled_at"]]
    anotadas = offline.loc[offline["sample"].ne(0), ["lab", "sample", "sampled_at"]]
    muestras = pd.concat([anotadas, numeradas]).assign(
        sample=lambda t: t["sample"].astype(str)).drop_duplicates(["lab", "sampled_at"])
    muestras["tipo"] = "muestreo"
    nutricion = p["nutricion"].rename(columns={"timestamp": "sampled_at"})[["lab", "sampled_at"]]
    nutricion = nutricion.assign(tipo="nutrición", sample="NUT")
    t = pd.concat([muestras, nutricion], ignore_index=True)
    t["fermentador"] = t.lab.map(reactor)
    t["hora"] = pd.DatetimeIndex([x.tz_localize(None) for x in t.sampled_at])
    t["t_h"] = [(s - p["inoculacion"][lab]).total_seconds() / 3600 for s, lab in zip(t.sampled_at, t.lab)]
    return t.sort_values(["lab", "hora"], ignore_index=True)[["lab", "fermentador", "tipo", "sample", "hora", "t_h"]]


def meseta(corriente, cfg):
    """Corriente de la meseta: mediana de las vecinas de las lecturas de corte."""
    i = np.flatnonzero(corriente < cfg["corriente_corte_mA"])
    vecinas = np.r_[corriente[np.maximum(i - 1, 0)], corriente[np.minimum(i + 1, len(corriente) - 1)]]
    a, b = cfg["rango_meseta_mA"]
    vecinas = vecinas[(vecinas > a) & (vecinas < b)]
    return float(np.median(vecinas)) if len(vecinas) else np.nan


def detectar(segundos, corriente, cfg):
    """Episodios [(primera lectura, última lectura)] en índices del registro.

    Un episodio parte de lecturas eléctricamente imposibles (corte o sobre
    rango) y se extiende a las de la meseta contiguas, con a lo más una lectura
    intermedia sin marcar.
    """
    s, i = np.asarray(segundos, float), np.asarray(corriente, float)
    seguras = (i < cfg["corriente_corte_mA"]) | (i > cfg["corriente_alta_mA"])
    marcadas = seguras | (np.abs(i - meseta(i, cfg)) < cfg["tolerancia_meseta_mA"])
    k = np.flatnonzero(seguras)
    if not len(k):
        return []
    episodios = []
    for grupo in np.split(k, np.flatnonzero(np.diff(s[k]) > cfg["separacion_s"]) + 1):
        limites = []
        for borde, paso in ((grupo[0], -1), (grupo[-1], 1)):
            while True:
                siguiente = [j for j in (borde + paso, borde + 2 * paso) if 0 <= j < len(s) and marcadas[j]]
                if not siguiente:
                    break
                borde = siguiente[0]
            limites.append(borde)
        episodios.append(tuple(limites))
    return episodios


def leer_co2(raiz, cfg_lotes):
    ruta = Path(raiz) / cfg_lotes["carpeta"] / cfg_lotes["carpeta_respaldos"] / "backup_global_co2.csv"
    t = pd.read_csv(ruta)
    t["hora"] = pd.to_datetime(t.timestamp, format="%Y-%m-%d %H:%M:%S")
    return {f: g.sort_values("hora", kind="stable").reset_index(drop=True) for f, g in t.groupby("fermentador")}


def caracterizar(co2, eventos, cfg):
    """Un episodio por fila, con el evento anotado más cercano si está a menos de
    `emparejar_min`; los demás quedan como tipo "sin anotar"."""
    filas = []
    for (lab, f), propios in eventos.groupby(["lab", "fermentador"]):
        g = co2[f]
        s = (g.hora - g.hora[0]).dt.total_seconds().to_numpy()
        q, i = g.flow_sccm.to_numpy(float), g.current_ma.to_numpy(float)
        for a, b in detectar(s, i, cfg):
            desfase = (g.hora[a] - propios.hora).dt.total_seconds() / 60
            j = desfase.abs().idxmin()
            cerca = abs(desfase[j]) <= cfg["emparejar_min"]
            previo = q[(s >= s[a] - 600) & (s < s[a] - 30)]
            tras = q[(s > s[b]) & (s <= s[b] + 60)]
            filas.append(dict(
                lab=lab, fermentador=f, tipo=propios.tipo[j] if cerca else "sin anotar",
                sample=propios["sample"][j] if cerca else "", hora_anotada=propios.hora[j] if cerca else pd.NaT,
                inicio=g.hora[a], fin=g.hora[b], duracion_min=(s[b] - s[a]) / 60, lecturas=b - a + 1,
                cortes=int((i[a:b + 1] < cfg["corriente_corte_mA"]).sum()),
                saturadas=int((q[a:b + 1] >= 50.).sum()), inicio_vs_anotada_min=desfase[j] if cerca else np.nan,
                fin_vs_anotada_min=desfase[j] + (s[b] - s[a]) / 60 if cerca else np.nan,
                flujo_previo=np.median(previo) if len(previo) else np.nan, flujo_perturbado=q[a:b + 1].mean(),
                flujo_primer_minuto=tras.mean() if len(tras) else np.nan))
    return pd.DataFrame(filas).sort_values(["lab", "inicio"], ignore_index=True)


def pulsaciones(episodios, referencia, desfase_min, duracion_min, tipos=("muestreo",)):
    """Pulsaciones SUPUESTAS del botón: {fermentador: [(hora, minutos), ...]}.

    `referencia`: "hora_anotada" (la planilla) o "inicio" (primera lectura
    perturbada, conocida solo en retrospectiva). Es una hipótesis sobre el
    operador que se fija antes del replay; el EKF la recibe cuando el reloj llega.
    """
    e = episodios.loc[episodios.tipo.isin(tipos)]
    horas = e[referencia] + pd.to_timedelta(desfase_min, unit="min")
    return {f: sorted((h, float(duracion_min)) for h in horas[e.fermentador.eq(f)].dropna())
            for f in sorted(episodios.fermentador.unique())}
