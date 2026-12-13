"""Preparación de los lotes.

- `lotes_calibracion`: LAB004–009, para el ajuste químico. Configuración en
  `configs/calibracion_quimica.json`.
- `lotes_validacion`: LAB016–024, para validar química y CO₂. Configuración en
  `configs/datos_validacion.json`.
"""
from __future__ import annotations

import json
import re
import ast
import csv
from dataclasses import dataclass, field, replace
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import butter, sosfiltfilt

from .modelo import ESTADOS, Lote

COLUMNAS = dict(X="X_viable_kg_m3", N="N_kg_m3", G="G_g_l", F="F_g_l", E="E_g_l")
_INICIALES_POR_DEFECTO = dict(X=.45, N=.18, G=80., F=80., E=0.)


def raiz_repositorio(desde=None):
    """Carpeta raíz del repositorio (la que contiene `configs/` y `src/fermentacion/`)."""
    inicio = Path(desde or Path.cwd()).resolve()
    for p in (inicio, *inicio.parents):
        if (p / "configs").is_dir() and (p / "src/fermentacion").is_dir():
            return p
    raise FileNotFoundError("No se encontró la raíz del repositorio")


def cargar_config(raiz, nombre="calibracion_quimica.json"):
    return json.loads((Path(raiz) / "configs" / nombre).read_text(encoding="utf-8"))


def _lotes_desde_tabla(datos):
    lotes = {}
    for (medio, nombre), grupo in datos.groupby(["medium", "batch"], sort=True):
        grupo = grupo.sort_values("time_h").drop_duplicates("time_h")
        iniciales = {}
        for estado, col in COLUMNAS.items():
            finitos = pd.to_numeric(grupo[col], errors="coerce").dropna()
            iniciales[estado] = float(finitos.iloc[0]) if len(finitos) else _INICIALES_POR_DEFECTO[estado]
        lotes[nombre] = Lote(
            medio, nombre, grupo.time_h.to_numpy(float),
            grupo.temperature_c.interpolate(limit_direction="both").fillna(18.).to_numpy(float),
            (), {e: grupo[col].to_numpy(float) for e, col in COLUMNAS.items()}, iniciales)
    return lotes


def _perfil_temperatura(raiz, nombre, t0):
    """Medianas de 30 min del registro de temperatura, suavizadas por tramo de setpoint."""
    numero = int(nombre[3:])
    rutas = sorted(p for p in (raiz / "data/original/natural/process_logs").rglob("*.csv")
                   if p.name.lower().startswith("temp")
                   and re.search(rf"lab0*{numero}(?:\D|$)", p.name, re.I))
    partes = []
    for ruta in rutas:
        tabla = pd.read_csv(ruta, usecols=["timestamp", "T", "SP"])
        tabla["timestamp"] = pd.to_datetime(tabla.timestamp, errors="coerce")
        for col in ("T", "SP"):
            tabla[col] = pd.to_numeric(tabla[col], errors="coerce")
        partes.append(tabla.dropna(subset=["timestamp"]))
    crudo = pd.concat(partes).sort_values("timestamp", kind="stable")
    duplicados = crudo[crudo.timestamp.duplicated(keep=False)]
    if len(duplicados):
        assert duplicados.groupby("timestamp")[["T", "SP"]].nunique().le(1).all().all()
    crudo = crudo.drop_duplicates("timestamp")
    crudo["t_h"] = (crudo.timestamp - t0).dt.total_seconds() / 3600.
    crudo = crudo[crudo.t_h.ge(0)].dropna(subset=["T"])
    perfil = (crudo.set_index("timestamp")[["T", "SP"]].resample("30min").median()
              .dropna(subset=["T"]).reset_index())
    perfil["t_h"] = (perfil.timestamp - t0).dt.total_seconds() / 3600. + .25
    perfil = perfil[perfil.t_h.between(0, crudo.t_h.max())].copy()
    hueco = perfil.t_h.diff().gt(.500001)
    cambio_sp = perfil.SP.diff().abs().gt(.5)
    perfil["tramo"] = (hueco | cambio_sp).cumsum()
    perfil["filtrada"] = np.nan
    sos = butter(2, 1 / 4., fs=2., output="sos")
    for _, grupo in perfil.groupby("tramo"):
        suave = grupo["T"].rolling(3, center=True, min_periods=1).median().to_numpy()
        perfil.loc[grupo.index, "filtrada"] = sosfiltfilt(sos, suave) if len(suave) > 9 else suave
    return perfil


def lotes_calibracion(raiz=None, config=None, yan_tratado=True):
    """Lotes LAB004–009 listos para el ajuste químico.

    Devuelve (lotes, perfiles): `lotes` es una lista de `Lote` con malla de
    tiempo refinada para la temperatura, pulso real y biomasa inicial
    corregida; `perfiles` son los perfiles térmicos por lote. Con
    `yan_tratado=True` (calibración 16_2/16_3) el YAN pasa por `tratar_yan`
    (`tratamiento_yan` de la configuración); con `False` se conservan todas
    las lecturas de YAN tal como están en la tabla depurada.
    """
    raiz = Path(raiz or raiz_repositorio())
    config = config or cargar_config(raiz)
    datos = pd.read_csv(raiz / "data/compatibility/chemistry/observations_cleaned_lab004_009.csv")
    for col in COLUMNAS.values():
        datos[col] = pd.to_numeric(datos[col], errors="coerce")
        datos.loc[datos[col] < 0, col] = 0.
    base = _lotes_desde_tabla(datos)
    relojes = pd.read_csv(raiz / "data/compatibility/chemistry/clocks.csv").set_index("batch").t0
    planilla = raiz / "data/cleaned/natural/lab004_012/mosto_natural_depurado.xlsx"
    pulso = config["pulso_nutricion"]
    lotes, perfiles = [], {}
    for nombre in config["lotes"]:
        hoja = pd.read_excel(planilla, sheet_name=nombre)
        evento = hoja[hoja["pulso real"].notna()]
        assert len(evento) == 1 and np.isclose(evento.pulso_nut.iloc[0], pulso["dosis_planilla_mg_N_L"])
        hora_pulso = float(evento["pulso real"].iloc[0])
        perfil = _perfil_temperatura(raiz, nombre, pd.Timestamp(relojes[nombre]))
        perfiles[nombre] = perfil
        lote = base[nombre]
        horizonte = float(lote.tiempo[-1])
        nodos = np.arange(0, horizonte + 1e-9, 2.)
        cambios = perfil.loc[perfil.tramo.diff().fillna(0).ne(0), "t_h"].to_numpy()
        nodos = np.r_[nodos, cambios, cambios - .5]
        malla = np.unique(np.r_[lote.tiempo, nodos[(nodos >= 0) & (nodos <= horizonte)]])
        obs = {e: np.full(len(malla), np.nan) for e in ESTADOS}
        for e in ESTADOS:
            obs[e][np.searchsorted(malla, lote.tiempo)] = lote.observaciones[e]
        lote = replace(lote, tiempo=malla,
                       temperatura_c=np.interp(malla, perfil.t_h, perfil.filtrada),
                       pulsos=((hora_pulso, pulso["dosis_g_N_L"]),), observaciones=obs)
        lote = corregir_biomasa_inicial(lote, config["biomasa_inicial"])
        if yan_tratado:
            lote = tratar_yan(lote, config["tratamiento_yan"])
        lotes.append(lote)
    return lotes, perfiles


def corregir_biomasa_inicial(lote, regla):
    recuentos = regla["recuento_corregido_millones_mL"]
    if lote.nombre not in recuentos:
        return lote
    x0 = recuentos[lote.nombre] * regla["factor_g_L_por_millon_mL"]
    [i] = np.flatnonzero(np.isclose(lote.tiempo, 0.))
    obs = {k: v.copy() for k, v in lote.observaciones.items()}
    obs["X"][i] = x0
    return replace(lote, iniciales={**lote.iniciales, "X": x0}, observaciones=obs)


def reglas_yan(nombre, tiempos, valores, pulsos, regla):
    """Regla `tratamiento_yan` sobre lecturas de YAN [g N/L] (NaN = sin lectura).

    Las lecturas ≤ `umbral_cero_g_N_L` pasan a cero. El agotamiento es la
    primera lectura en cero desde el último pulso (o el de `agotamiento_manual`)
    y se excluyen las lecturas posteriores a agotamiento + `horas_tras_agotamiento`.
    Si ninguna lectura llega a cero después del último pulso no hay agotamiento
    y no se excluye nada. Devuelve (valores tratados, incluida).
    """
    tiempos = np.asarray(tiempos, float)
    original = np.asarray(valores, float)
    tratado = original.copy()
    tratado[np.isfinite(original) & (original <= regla["umbral_cero_g_N_L"])] = 0.
    manual = regla["agotamiento_manual"].get(nombre)
    if manual:
        idx = np.flatnonzero(np.isclose(tiempos, manual["t_h"]) & np.isfinite(original))
        assert len(idx) == 1 and np.isclose(original[idx[0]], manual["lectura_original_g_N_L"])
        tratado[idx] = 0.
        agotamiento = manual["t_h"]
    else:
        ultimo = max((float(t) for t, _ in pulsos), default=-np.inf)
        ceros = tiempos[(tiempos >= ultimo) & np.isfinite(tratado) & (tratado == 0)]
        agotamiento = float(ceros.min()) if len(ceros) else np.inf
    return tratado, tiempos <= agotamiento + regla["horas_tras_agotamiento"]


def tratar_yan(lote, regla):
    obs = {k: v.copy() for k, v in lote.observaciones.items()}
    tratado, incluida = reglas_yan(lote.nombre, lote.tiempo, obs["N"], lote.pulsos, regla)
    tratado[~incluida] = np.nan
    obs["N"] = tratado
    return replace(lote, observaciones=obs)


def tratar_yan_observaciones(lv, regla):
    """`observaciones` de un `LoteValidacion` (formato largo) con el YAN tratado
    según `reglas_yan`. Las demás variables no cambian."""
    o = lv.observaciones_crudas
    es_n = o.estado.eq("N")
    n = o.loc[es_n].sort_values("t_h", kind="stable")
    tratado, incluida = reglas_yan(lv.lote.nombre, n.t_h, n.valor, lv.lote.pulsos, regla)
    n = n.assign(valor=tratado).loc[incluida]
    return (pd.concat([o.loc[~es_n], n]).sort_values(["estado", "t_h"], kind="stable")
            .reset_index(drop=True))


def aplicar_yan_tratado(lotes, raiz, config):
    """Guarda las lecturas originales en `observaciones_crudas` y deja en
    `observaciones` el YAN tratado (`yan_validacion` de `datos_validacion.json`)."""
    regla = cargar_config(raiz, config["yan_validacion"]["regla_desde"])["tratamiento_yan"]
    for lv in lotes.values():
        lv.observaciones_crudas = lv.observaciones
        lv.observaciones = tratar_yan_observaciones(lv, regla)


def lote_de_calibracion(lv, regla_yan=None):
    """Convierte un `LoteValidacion` en un `Lote` con muestras en la malla.

    Para usar LAB019–021 en un ajuste: la malla del lote se corta en el
    horizonte y se le agregan las horas de muestreo; `observaciones` lleva X,
    N, G, F, E y GF (NaN donde no hay muestra). Con `regla_yan` el YAN pasa
    por `tratar_yan`, igual que en LAB004–009. Parte siempre de las lecturas
    originales (`observaciones_crudas`), así que las calibraciones con YAN
    crudo no cambian.
    """
    lote = lv.lote
    crudas = lv.observaciones if lv.observaciones_crudas is None else lv.observaciones_crudas
    obs = crudas.loc[crudas.t_h.le(lv.horizonte + 1e-9)]
    base = lote.tiempo[lote.tiempo <= lv.horizonte + 1e-9]
    malla = np.unique(np.r_[base, lv.horizonte, obs.t_h.to_numpy(float)])
    malla = malla[malla >= lote.tiempo[0] - 1e-12]
    valores = {}
    for estado in (*ESTADOS, "GF"):
        serie = obs.loc[obs.estado.eq(estado)]
        assert serie.t_h.is_unique, (lote.nombre, estado)
        v = np.full(len(malla), np.nan)
        v[np.searchsorted(malla, serie.t_h.to_numpy(float))] = serie.valor.to_numpy(float)
        valores[estado] = v
    nuevo = replace(lote, tiempo=malla, temperatura_c=np.interp(malla, lote.tiempo, lote.temperatura_c),
                    observaciones=valores)
    return tratar_yan(nuevo, regla_yan) if regla_yan is not None else nuevo


# ---------------------------------------------------------------------------
# Lotes de validación LAB016–024
# ---------------------------------------------------------------------------

@dataclass
class LoteValidacion:
    """Un lote de validación: entradas del modelo, CO₂ medido y muestras.

    `co2` es el flujo medido [g/(L·h)] indexado por hora: medianas horarias en
    LAB016–021 y medias de 30 min válidas (fin de ventana) en LAB022–024.
    `ventanas_co2` tiene, para los nueve lotes, las medias de 30 min con su
    número de lecturas y validez (índice: fin de ventana). `muestras` reúne las
    tablas fuera de línea, con la hora en `t_h` (LAB016–021) o `hours`
    (LAB022–024). `volumen(t)` es el volumen del fermentador [L].

    `observaciones` son las mediciones en unidades del modelo, en formato
    largo: columnas `t_h`, `estado` (X, N, G, F, GF, E; g/L) y `fuente`, entre
    la inoculación (t = 0) y el horizonte. En LAB022–024 la química de la
    muestra 01 es de t = 0 y la simulación parte en la biomasa, a 0,25 h. Solo incluye mediciones: los valores
    iniciales heredados (`iniciales_heredadas`) son entradas del modelo.
    El YAN de `observaciones` está tratado con `reglas_yan` (lecturas ≤ 20 mg
    N/L a cero, exclusión desde agotamiento + 12 h; decisión del usuario del
    2026-12-12, para gráficos y RMSE); `observaciones_crudas` conserva las
    lecturas originales.
    """
    lote: Lote
    co2: pd.Series
    horizonte: float
    muestras: dict = field(default_factory=dict)
    volumen: object = None
    ventanas_co2: pd.DataFrame = None
    observaciones: pd.DataFrame = None
    iniciales_heredadas: tuple = ()
    observaciones_crudas: pd.DataFrame = None


# Columnas medidas por grupo de lotes: estado -> (tabla de `muestras`, columna, factor a g/L).
_COLUMNAS_LAB019_021 = dict(X=("quimica", "X_viable_g_l", 1.), N=("quimica", "N_kg_m3", 1.),
                            G=("quimica", "G_g_l", 1.), F=("quimica", "F_g_l", 1.),
                            GF=("quimica", "GF_g_l", 1.), E=("quimica", "E_g_l", 1.))
_COLUMNAS_LAB022_024 = dict(X=("biomasa", "X_g_L", 1.), N=("quimica", "YAN for plot", 1e-3),
                            G=("quimica", "GLUCOSE-320", 1.), F=("quimica", "Fructose (derived)", 1.),
                            GF=("quimica", "GLU-FRU-320", 1.))


def _tabla_observaciones(partes, horizonte):
    filas = []
    for estado, t, valores, fuente in partes:
        t, valores = np.asarray(t, float), np.asarray(valores, float)
        ok = np.isfinite(t) & np.isfinite(valores) & (t >= -1e-6) & (t <= horizonte + 1e-9)
        filas.append(pd.DataFrame(dict(t_h=t[ok], estado=estado, valor=valores[ok], fuente=fuente)))
    return pd.concat(filas, ignore_index=True).sort_values(["estado", "t_h"], kind="stable").reset_index(drop=True)


def _observaciones_por_columnas(muestras, columnas, hora, horizonte):
    partes = [(estado, muestras[tabla][hora], factor * pd.to_numeric(muestras[tabla][col], errors="coerce"),
               f"{tabla}:{col}") for estado, (tabla, col, factor) in columnas.items()]
    return _tabla_observaciones(partes, horizonte)


def _observaciones_lab016_018(lv, regla):
    """X: recuento inicial y Oculyze; G+F: densidad. No hay química medida."""
    bio, dens = lv.muestras["biomasa"], lv.muestras["densidad"]
    inicio = float(lv.lote.tiempo[0])
    partes = [("X", [inicio], [lv.lote.iniciales["X"]], "recuento inicial (usuario)"),
              ("X", bio.t_h, bio.X_viable_g_l, "biomasa:X_viable_g_l"),
              ("GF", dens.t_h, regla["pendiente"] * (dens.density_g_l - regla["densidad_referencia_g_L"]),
               "densidad:density_g_l")]
    return _tabla_observaciones(partes, lv.horizonte)


def _heredar_iniciales(lotes, regla):
    """Media de los valores en t = 0 de los lotes `desde` para los `estados` pedidos."""
    columnas = {e: _COLUMNAS_LAB019_021[e][1] for e in regla["estados"]}
    valores = {e: [] for e in columnas}
    for lab in regla["desde"]:
        q = lotes[lab].muestras["quimica"]
        inicial = q.loc[np.isclose(q.t_h.to_numpy(float), 0.)]
        assert len(inicial) == 1, lab
        for e, col in columnas.items():
            v = float(inicial[col].iloc[0])
            assert np.isclose(v, lotes[lab].lote.iniciales[e], rtol=1e-12), (lab, e)
            valores[e].append(v)
    medias = {e: float(np.mean(v)) for e, v in valores.items()}
    for lab in regla["lotes"]:
        lv = lotes[lab]
        lv.lote = replace(lv.lote, iniciales={**lv.lote.iniciales, **medias})
        lv.iniciales_heredadas = lv.iniciales_heredadas + tuple(regla["estados"])


def _a_utc(valores, zona):
    """Hora civil local a UTC; rechaza horas ambiguas o inexistentes."""
    return pd.DatetimeIndex(pd.to_datetime(valores)).tz_localize(
        zona, ambiguous="raise", nonexistent="raise").tz_convert("UTC")


def _horas_transcurridas(horas_civiles, origen_local, zona):
    """Horas de reloj civil desde el origen convertidas a horas reales transcurridas."""
    pared = origen_local + pd.to_timedelta(np.asarray(horas_civiles, float), unit="h")
    return (_a_utc(pared, zona) - _a_utc([origen_local], zona)[0]).total_seconds() / 3600.


def _tramos(mascara):
    bordes = np.diff(np.r_[False, np.asarray(mascara, bool), False].astype(int))
    return list(zip(np.flatnonzero(bordes == 1), np.flatnonzero(bordes == -1)))


def _rellenar_huecos_cortos(serie, max_muestras):
    resultado = serie.copy()
    candidato = serie.interpolate(method="time", limit_area="inside")
    for a, b in _tramos(serie.isna().to_numpy()):
        if b - a <= max_muestras and a > 0 and b < len(serie):
            resultado.iloc[a:b] = candidato.iloc[a:b]
    return resultado


def temperatura_filtrada(registro, t0, cfg):
    """Temperatura de entrada del modelo.

    `registro` tiene `timestamp` (UTC), `T` y `SP`. Mediana por minuto, huecos
    cortos interpolados y, por tramo continuo, mediana y media centradas.
    """
    minuto = registro.set_index("timestamp")[["T", "SP"]].resample("1min").median()
    minuto["T"] = _rellenar_huecos_cortos(minuto["T"], cfg["huecos_max_min"])
    salida = pd.DataFrame(index=minuto.index)
    salida["cruda_1min"] = minuto["T"]
    salida["filtrada"] = np.nan
    for a, b in _tramos(minuto["T"].notna()):
        tramo = minuto["T"].iloc[a:b]
        filtrado = (tramo.rolling(cfg["mediana"], center=True, min_periods=1).median()
                    .rolling(cfg["media"], center=True, min_periods=1).mean())
        salida.iloc[a:b, salida.columns.get_loc("filtrada")] = filtrado.to_numpy()
    salida["SP"] = minuto.SP
    salida["time_h"] = (salida.index - t0).total_seconds() / 3600.
    return salida


def _leer_desde(ruta, columnas, inicio):
    partes = []
    for trozo in pd.read_csv(ruta, usecols=columnas, chunksize=400000, low_memory=False):
        sello = pd.to_datetime(trozo.timestamp, errors="coerce")
        mantener = sello.ge(inicio)
        if mantener.any():
            parte = trozo.loc[mantener].copy()
            parte["timestamp"] = sello[mantener]
            partes.append(parte)
    return pd.concat(partes, ignore_index=True)


def _registros_lab016_021(raiz, c, zona):
    """Origen, CO₂ crudo y temperatura cruda de LAB016–021, con sellos en UTC."""
    previa = pd.Timedelta(hours=c["ventana_previa_h"])
    carpeta_016 = raiz / "data/original/natural/lab016_018"
    hoja = pd.read_excel(carpeta_016 / "LAB016-018-offline-measurements.xlsx",
                         sheet_name="CondicionesIniciales").set_index("CodigoLab")
    carpeta_019 = raiz / "data/original/natural/lab019_021"
    t0_019 = pd.Timestamp(c["inicio_lab019_021_local"])
    co2_019 = _leer_desde(carpeta_019 / "backup_global_co2_lab019_021.csv",
                          ["timestamp", "fermentador", "flow_sccm"], t0_019 - previa)
    temp_019 = _leer_desde(carpeta_019 / "backup_global_temperatura_lab019_021.csv",
                           ["timestamp", "fermentador", "T", "SP"], t0_019 - previa)
    temp_016 = {"LAB016": "Temp_F1_LAB016.csv", "LAB017": "Temp_F2_LAB017.csv",
                "LAB018": "Temp_F3._LAB018.csv"}
    salida = {}
    for i, lab in enumerate(c["lotes"]):
        fermentador = f"F{i % 3 + 1}"
        if lab in temp_016:
            fila = hoja.loc[lab]
            reloj = fila.Hora if hasattr(fila.Hora, "hour") else pd.to_datetime(str(fila.Hora)).time()
            origen = pd.Timestamp.combine(pd.Timestamp(fila.Fecha).date(), reloj)
            co2 = pd.read_csv(carpeta_016 / f"CO2_{fermentador}_{lab}.csv", parse_dates=["timestamp"])
            temp = pd.read_csv(carpeta_016 / temp_016[lab], parse_dates=["timestamp"])
        else:
            origen = t0_019
            co2 = co2_019[co2_019.fermentador.eq(fermentador)].copy()
            temp = temp_019[temp_019.fermentador.eq(fermentador)].copy()
        t0 = _a_utc([origen], zona)[0]
        for tabla in (co2, temp):
            tabla["timestamp"] = _a_utc(pd.DatetimeIndex(tabla.timestamp), zona)
        co2 = co2[co2.timestamp.ge(t0 - previa)].sort_values("timestamp").copy()
        temp = temp[temp.timestamp.ge(t0 - previa)].sort_values("timestamp").copy()
        assert co2.timestamp.is_unique and temp.timestamp.is_unique
        temp["t_h"] = (temp.timestamp - t0).dt.total_seconds() / 3600.
        salida[lab] = dict(origen=origen, t0=t0, co2=co2, temperatura=temp)
    return salida


def _fin_registro_co2(co2, t0):
    """Hora del centro del último intervalo regular del registro de CO₂."""
    dt = float(co2.timestamp.diff().dt.total_seconds().median())
    assert 5. <= dt <= 30., dt
    serie = co2.set_index("timestamp")[["flow_sccm"]].resample(pd.Timedelta(seconds=dt)).median()
    return float((serie.index[-1] + pd.Timedelta(seconds=dt / 2.) - t0).total_seconds() / 3600.)


def _factor_masa_co2(cc, instrumento):
    """SCCM → g CO₂/h."""
    return 44.0095 * 60 * instrumento["co2_correction_factor"] / (1000 * cc["volumen_molar_L_mol"])


def _ventanas_co2(horas, flujo, horizonte, cc):
    """Medias de ventanas (fin − ancho, fin] hasta el horizonte, con su validez."""
    ancho = cc["ventana_h"]
    datos = pd.DataFrame(dict(h=np.asarray(horas, float), flujo=np.asarray(flujo, float)))
    datos = datos.loc[datos.h.gt(0)].sort_values("h", kind="stable")
    datos["ventana"] = np.ceil(datos.h / ancho - 1e-10).astype(int)
    grupos = dict(tuple(datos.groupby("ventana")))
    fines = np.arange(ancho, horizonte + 1e-9, ancho)
    filas = []
    for fin in fines:
        ventana = grupos.get(int(round(fin / ancho)))
        if ventana is None:
            filas.append((np.nan, 0, False))
            continue
        huecos = np.diff(np.r_[fin - ancho, ventana.h, fin])
        valida = len(ventana) >= cc["lecturas_min"] and huecos.max() <= cc["hueco_max_h"] + 1e-10
        filas.append((ventana.flujo.mean(), len(ventana), bool(valida)))
    return pd.DataFrame(filas, columns=["flujo", "lecturas", "valida"], index=pd.Index(fines, name="fin_h"))


def _corregir_x_inicial(tabla, x0):
    """Reemplaza la X inicial archivada (t = 0) por la medición corregida."""
    inicial = np.isclose(tabla.t_h.to_numpy(float), 0.) & tabla.X_viable_g_l.notna().to_numpy()
    tabla.loc[inicial, "X_viable_g_l"] = x0
    return tabla


def _lotes_lab016_021(raiz, cfg, x0_corregidas, instrumento):
    zona, c = cfg["zona_horaria"], cfg["lab016_021"]
    carpeta = raiz / "data/compatibility/co2_v3"
    iniciales = pd.read_csv(carpeta / "initial_conditions_v2.csv").set_index("lab")
    tablas = {"quimica": pd.read_csv(carpeta / "chemistry_v2.csv"),
              "biomasa": pd.read_csv(carpeta / "biomass_v2.csv"),
              "densidad": pd.read_csv(carpeta / "density_v2.csv")}
    balance = pd.read_csv(raiz / "data/processed/co2_mass_balance_lab016_021_g_l_h.csv",
                          usecols=["lab", "time_h", "record_kind", "remaining_volume_L", "co2_raw_g_l_h"])
    registros = _registros_lab016_021(raiz, c, zona)
    lotes = {}
    for lab in c["lotes"]:
        r = registros[lab]
        muestras = {}
        for nombre, tabla in tablas.items():
            sub = tabla.loc[tabla.lab.eq(lab)].copy()
            sub["t_h"] = _horas_transcurridas(sub.t_h.to_numpy(float), r["origen"], zona) if len(sub) else []
            if nombre == "quimica" and lab in x0_corregidas:
                sub = _corregir_x_inicial(sub, x0_corregidas[lab])
            muestras[nombre] = sub
        eventos = tuple((float(_horas_transcurridas([h], r["origen"], zona)[0]), dosis)
                        for h, dosis in ast.literal_eval(iniciales.loc[lab, "N_events"]))
        disponible = min(_fin_registro_co2(r["co2"], r["t0"]), float(r["temperatura"].t_h.max()))
        malla = np.unique(np.r_[np.arange(0., disponible, c["paso_malla_h"]), disponible,
                                [t for t, _ in eventos]])
        temp = temperatura_filtrada(r["temperatura"], r["t0"], cfg["temperatura"]).dropna(subset=["filtrada"])
        assert temp.time_h.min() <= 0. and disponible - temp.time_h.max() <= 1. / 60. + 1e-8
        x0 = {e: float(iniciales.loc[lab, e]) for e in ESTADOS}
        if lab in x0_corregidas:
            x0["X"] = x0_corregidas[lab]
        # Volumen restante tras cada retiro de muestra.
        retiros = balance.loc[balance.lab.eq(lab) & balance.record_kind.eq("withdrawal_after")].sort_values("time_h")
        t_ret, v_ret = retiros.time_h.to_numpy(), retiros.remaining_volume_L.to_numpy()
        v_ini = c["volumen_inicial_L"]

        def volumen(t, t_ret=t_ret, v_ret=v_ret, v_ini=v_ini):
            return np.r_[v_ini, v_ret][np.searchsorted(t_ret, np.asarray(t), side="right")]

        if lab in c["lotes_con_pulso_por_volumen"]:
            eventos = tuple((t, d * v_ini / float(volumen(t))) for t, d in eventos)
        if lab in c["lotes_con_pulsos_unidos"]:
            eventos = ((min(t for t, _ in eventos), sum(d for _, d in eventos)),)
        lote = Lote("natural", lab, malla, np.interp(malla, temp.time_h, temp.filtrada), eventos,
                    {e: np.full(len(malla), np.nan) for e in ESTADOS}, x0)
        horizonte = float(c["horizontes_h"][lab])
        nativo = balance[balance.lab.eq(lab) & balance.time_h.ge(0) & balance.record_kind.eq("native")].copy()
        nativo["hora"] = np.floor(nativo.time_h).astype(int)
        horario = nativo.groupby("hora")[["time_h", "co2_raw_g_l_h"]].median().dropna()
        horario = horario.loc[horario.time_h.between(0, horizonte)]
        co2 = pd.Series(horario.co2_raw_g_l_h.to_numpy(), index=horario.time_h.to_numpy(), name="co2_g_L_h")
        crudo = r["co2"]
        horas = (crudo.timestamp - r["t0"]).dt.total_seconds().to_numpy() / 3600.
        masa = crudo.flow_sccm.to_numpy(float) * _factor_masa_co2(cfg["co2_ventanas"], instrumento) / volumen(horas)
        ventanas = _ventanas_co2(horas, masa, horizonte, cfg["co2_ventanas"])
        lotes[lab] = LoteValidacion(lote, co2, horizonte, muestras, volumen, ventanas)
    for lab, lv in lotes.items():
        if lab in c["densidad_a_azucar"]["lotes"]:
            lv.observaciones = _observaciones_lab016_018(lv, c["densidad_a_azucar"])
        else:
            lv.observaciones = _observaciones_por_columnas(lv.muestras, _COLUMNAS_LAB019_021, "t_h", lv.horizonte)
    return lotes


def _mediciones_lab022_024(raiz, c):
    """Planilla offline, química Y15 y biomasa Oculyze de LAB022–024."""
    carpeta = raiz / "data/original/natural/lab022_024"
    labs = c["lotes"]
    libro = carpeta / "lab022-024MedicionesOffline_estandar.xlsx"
    experimentos = pd.read_excel(libro, sheet_name="Experimentos").set_index("CodigoLab").loc[labs]
    inoculacion = experimentos["FechaHora_Inoculacion"]
    offline = (pd.read_excel(libro, sheet_name="MedicionesOffline")
               .rename(columns={"CodigoLab": "lab", "Muestra": "sample"})
               .loc[lambda f: f["lab"].isin(labs)].copy())
    offline["sampled_at"] = [datetime.combine(d.date(), h) for d, h in zip(offline["Fecha"], offline["Hora"])]
    nutricion = offline.loc[offline["Observaciones"].eq("Hora de nutrición")].set_index("lab")["sampled_at"].loc[labs]
    offline = offline.dropna(subset="sample").copy()
    offline["sample"] = offline["sample"].replace(
        {**{n: f"{n:02d}" for n in range(1, 7)}, "POST NUT": "POSTNUT"})
    offline = offline.sort_values(["lab", "sampled_at"])

    def horas(tabla):
        return (tabla["sampled_at"] - tabla["lab"].map(inoculacion)).dt.total_seconds() / 3600

    offline["hours"] = horas(offline)
    tiempos = offline[["lab", "sample", "sampled_at"]]
    # Archivos del Y15 y la etiqueta de muestra que corresponde a cada sufijo.
    fuentes = {"EXPAuto(2026-11-02 11-57).txt": {"3": "01", "02": "02", "03": "03", "04": "04"},
               "ONLINE(26-11-09 09-52)_1.txt": {"05": "05", "06": "06", "POSTNUT": "POSTNUT"}}
    columnas = ["source_label", "assay", "station", "reading", "unit", "assayed_at"]
    ensayos = ["PAN", "AMMONIA", "YAN", "GLUCOSE-320", "GLU-FRU-320"]
    partes = []
    for archivo, sufijos in fuentes.items():
        etiquetas = {f"{lab}-{suf}": (lab, m) for lab in labs for suf, m in sufijos.items()}
        crudo = pd.read_csv(carpeta / archivo, sep="\t", header=None, names=columnas,
                            dtype={"reading": str}, encoding="utf-8-sig")
        sel = crudo.loc[crudo["source_label"].isin(etiquetas) & crudo["assay"].isin(ensayos)].drop_duplicates().copy()
        sel[["lab", "sample"]] = sel["source_label"].map(etiquetas).tolist()
        sel["reading"] = pd.to_numeric(sel["reading"].str.replace(",", ".", regex=False))
        partes.append(sel)
    y15 = pd.concat(partes, ignore_index=True).merge(tiempos, on=["lab", "sample"], how="left",
                                                     validate="many_to_one")
    quimica = (y15.pivot(index=["lab", "sample", "sampled_at"], columns="assay", values="reading")
               .reset_index().sort_values(["lab", "sampled_at"]))
    quimica["hours"] = horas(quimica)
    quimica["Fructose (derived)"] = quimica["GLU-FRU-320"] - quimica["GLUCOSE-320"]
    quimica["YAN (calculated)"] = quimica["PAN"] + c["amonio_fraccion_n"] * quimica["AMMONIA"]
    quimica["YAN for plot"] = quimica["YAN"].fillna(quimica["YAN (calculated)"])
    oculyze = []
    for lab in labs:
        # Cada registro del CSV viene envuelto en un único campo entre comillas.
        with (carpeta / f"oculyze_{lab.lower()}.csv").open(encoding="utf-8-sig", newline="") as fh:
            registros = [fila[0] for fila in csv.reader(fh) if fila]
        m = pd.DataFrame(csv.DictReader(registros))
        nombres = m["Name"].replace({"LAB024-05": "LAB023-05"}) if lab == "LAB023" else m["Name"]
        m[["lab", "sample"]] = nombres.str.rsplit("-", n=1, expand=True)
        assert m["lab"].eq(lab).all()
        m["sampled_at"] = pd.to_datetime(m["Description"].str.strip(), format="%d/%m/%y %H:%M")
        for col in ("Concentration", "Viability", "Density"):
            m[col] = pd.to_numeric(m[col])
        oculyze.append(m)
    oculyze = pd.concat(oculyze, ignore_index=True).sort_values(["lab", "sampled_at"])
    oculyze["hours"] = horas(oculyze)
    oculyze["Viable concentration"] = oculyze["Concentration"] * oculyze["Viability"] / 100
    oculyze["X_g_L"] = c["factor_biomasa_g_L_por_millon_mL"] * oculyze["Viable concentration"]
    return dict(carpeta=carpeta, experimentos=experimentos, inoculacion=inoculacion,
                offline=offline, nutricion=nutricion, quimica=quimica, biomasa=oculyze)


def _lotes_lab022_024(raiz, cfg, instrumento):
    zona, c = cfg["zona_horaria"], cfg["lab022_024"]
    m = _mediciones_lab022_024(raiz, c)
    inoc = m["inoculacion"]
    hora_pulso = (m["nutricion"] - inoc).dt.total_seconds() / 3600
    horizonte = c["horizonte_h"]
    p = c["pulso"]
    masa_n = p["sfx_g"] * p["sfx_fraccion_yan"] + p["fda_g"] * (2 * p["n_masa_molar_g_mol"] / p["fda_masa_molar_g_mol"])
    reactores = pd.Series(m["experimentos"].index, index=m["experimentos"]["Fermentador"])

    def respaldo(nombre, *valores, horas_previas=0.):
        tabla = pd.read_csv(m["carpeta"] / nombre, usecols=["timestamp", "fermentador", *valores],
                            parse_dates=["timestamp"])
        tabla["lab"] = tabla["fermentador"].map(reactores)
        tabla["h"] = (tabla["timestamp"] - tabla["lab"].map(inoc)).dt.total_seconds() / 3600
        return tabla.loc[tabla["h"].ge(-horas_previas)].sort_values("h")

    temperatura = respaldo("backup_global_temperatura.csv", "T", "SP",
                           horas_previas=c["ventana_previa_temperatura_h"])
    temperatura["timestamp"] = _a_utc(temperatura["timestamp"], zona)
    flujo = respaldo("backup_global_co2.csv", "flow_sccm")
    cc = cfg["co2_ventanas"]
    factor_masa = _factor_masa_co2(cc, instrumento)
    lotes = {}
    for lab in c["lotes"]:
        off = m["offline"].loc[m["offline"]["lab"].eq(lab)]
        retiros = off.loc[off["Observaciones"].eq(c["observacion_retiro"]), "hours"].to_numpy()
        v0 = float(m["experimentos"].at[lab, "Volumen_Inicial_L"].removesuffix("L"))

        def volumen(t, retiros=retiros, v0=v0):
            return v0 - c["retiro_por_muestra_L"] * np.searchsorted(retiros, np.asarray(t), side="right")

        tp = float(hora_pulso[lab])
        dosis = masa_n / float(volumen(tp))
        bio = m["biomasa"].loc[m["biomasa"]["lab"].eq(lab)]
        muestra_01 = bio.loc[bio["sample"].eq("01")].iloc[0]
        inicio = float(muestra_01["hours"])
        assert inicio == c["inicio_h"]
        quim = m["quimica"].loc[m["quimica"]["lab"].eq(lab)]
        q0 = quim.loc[quim["sample"].eq("01")].iloc[0]
        x0 = {"X": float(muestra_01["X_g_L"]), "N": float(q0["YAN for plot"]) / 1000,
              "G": float(q0["GLUCOSE-320"]), "F": float(q0["Fructose (derived)"]),
              "E": np.nan}     # sin medición: se hereda (ver `lotes_validacion`)
        malla = np.unique(np.r_[np.arange(inicio, horizonte, c["paso_malla_h"]), horizonte, tp,
                                quim.loc[quim["hours"].ge(inicio), "hours"], bio["hours"]])
        temp = temperatura.loc[temperatura["lab"].eq(lab)]
        assert temp.timestamp.is_unique and temp["h"].min() <= inicio and temp["h"].max() >= horizonte
        perfil = temperatura_filtrada(temp, _a_utc([inoc[lab]], zona)[0], cfg["temperatura"])
        filtrada = perfil.dropna(subset=["filtrada"])
        assert filtrada.time_h.min() <= inicio and horizonte - filtrada.time_h.max() <= 1 / 60 + 1e-8
        lote = Lote("natural", lab, malla, np.interp(malla, filtrada.time_h, filtrada.filtrada),
                    ((tp, dosis),), {e: np.full(len(malla), np.nan) for e in ESTADOS}, x0)
        # CO₂: medias de ventanas de 30 min, convertidas con el volumen vigente.
        crudo = flujo.loc[flujo["lab"].eq(lab) & flujo["h"].gt(0)]
        assert crudo["h"].max() >= horizonte
        h = crudo["h"].to_numpy(float)
        ventanas = _ventanas_co2(h, crudo["flow_sccm"].to_numpy(float) * factor_masa / volumen(h), horizonte, cc)
        co2 = ventanas.flujo.where(ventanas.valida).rename("co2_g_L_h")
        co2.index.name = None
        muestras = dict(quimica=quim.copy(), biomasa=bio.copy(), offline=off.copy())
        lotes[lab] = LoteValidacion(lote, co2, horizonte, muestras, volumen, ventanas)
        lotes[lab].observaciones = _observaciones_por_columnas(muestras, _COLUMNAS_LAB022_024, "hours", horizonte)
    return lotes


def lotes_validacion(raiz=None, config=None):
    """Lotes LAB016–024 con entradas del modelo, CO₂ medido y muestras.

    Devuelve {lab: LoteValidacion}. Las X₀ de LAB019–021 vienen de
    `configs/biomass_initial_conditions.json` y reemplazan también el punto
    inicial de biomasa medido. Los valores iniciales sin medición se heredan
    de la media de LAB019–021 en t = 0 (mismo mosto), según
    `iniciales_heredadas` de la configuración: G₀, F₀, N₀ y E₀ en LAB016–018 y
    E₀ en LAB022–024. En LAB016–018, G+F medido sale de la densidad,
    2,5·(ρ − 1000). El YAN de `observaciones` queda tratado (`yan_validacion`).
    """
    raiz = Path(raiz or raiz_repositorio())
    config = config or cargar_config(raiz, "datos_validacion.json")
    x0 = cargar_config(raiz, "biomass_initial_conditions.json")["corrected_measurements"]
    instrumento = cargar_config(raiz, "co2_instrument.json")
    lotes = {**_lotes_lab016_021(raiz, config, x0, instrumento), **_lotes_lab022_024(raiz, config, instrumento)}
    for regla in config["iniciales_heredadas"]:
        _heredar_iniciales(lotes, regla)
    for lab, lv in lotes.items():
        assert all(np.isfinite(lv.lote.iniciales[e]) for e in ESTADOS), f"Condición inicial sin valor en {lab}"
    aplicar_yan_tratado(lotes, raiz, config)
    return lotes
