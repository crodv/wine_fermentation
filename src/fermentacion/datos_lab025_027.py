"""Mediciones de LAB025–027, con el reloj de muestreo del Excel offline.

`preparar_lab025_027` arma la vista de mediciones (no completa química
faltante). `lotes_lab025_027` construye los lotes del modelo para usarlos como
holdout, con las decisiones de la sección `modelo` de
`configs/datos_lab025_027.json`. Los archivos originales permanecen intactos;
las correcciones se aplican en memoria.
"""
from datetime import datetime
from pathlib import Path

import pandas as pd

from .datos import cargar_config, raiz_repositorio


def preparar_lab025_027(raiz=None):
    """Devuelve muestras, química sin hora de extracción y registros de la GUI.

    `muestras` tiene lab, sample, sampled_at, t_h, estado, valor y fuente.
    Los tiempos provienen de MedicionesOffline y de las horas POSTNUT
    confirmadas por el usuario; los tiempos de análisis se conservan para
    trazabilidad. La muestra 0 define la inoculación y recibe la X₀ acordada.
    Los registros PREINO son las muestras químicas de t = 0, según la
    confirmación del usuario; sus valores se conservan sin ajustes.
    """
    raiz = Path(raiz or raiz_repositorio())
    cfg = cargar_config(raiz, "datos_lab025_027.json")
    carpeta = raiz / cfg["carpeta"]
    labs, zona = cfg["lotes"], cfg["zona_horaria"]
    offline = pd.read_excel(carpeta / cfg["libro_offline"], sheet_name="MedicionesOffline")
    offline = offline.rename(columns={"CodigoLab": "lab", "Muestra": "sample"})
    offline = offline.loc[offline.lab.isin(labs)].copy()
    offline["sample"] = pd.to_numeric(offline["sample"], errors="raise").astype("Int64")
    offline["sampled_at"] = pd.DatetimeIndex([
        datetime.combine(d.date(), h) for d, h in zip(offline.Fecha, offline.Hora)
    ]).tz_localize(zona, ambiguous="raise", nonexistent="raise")
    if offline.duplicated(["lab", "sample"]).any():
        raise ValueError("Muestras offline duplicadas en LAB025–027")
    inicial = offline.loc[offline["sample"].eq(0)].set_index("lab").loc[labs]
    inoculacion = inicial.sampled_at
    if not inicial.index.is_unique:
        raise ValueError("Debe haber una inoculación por lote")
    offline["t_h"] = (offline.sampled_at - offline.lab.map(inoculacion)).dt.total_seconds() / 3600
    offline = offline.sort_values(["lab", "t_h"]).reset_index(drop=True)
    tiempos = offline[["lab", "sample", "sampled_at", "t_h"]]
    adicionales = pd.DataFrame(cfg["muestras_adicionales"])
    adicionales["sampled_at"] = pd.to_datetime(adicionales.sampled_at).dt.tz_localize(zona)
    adicionales["t_h"] = (adicionales.sampled_at - adicionales.lab.map(inoculacion)).dt.total_seconds() / 3600
    tiempos = pd.concat([tiempos, adicionales], ignore_index=True)

    def asociar_horas(tabla):
        return tabla.merge(tiempos, on=["lab", "sample"], how="left", validate="many_to_one")

    columnas = ["source_label", "assay", "station", "reading", "unit", "assayed_at"]
    partes = []
    for archivo in sorted((carpeta / cfg["carpeta_y15"]).glob("*.txt")):
        t = pd.read_csv(archivo, sep="\t", header=None, names=columnas, dtype=str, encoding="utf-8-sig")
        t["archivo"] = archivo.name
        partes.append(t)
    y15 = pd.concat(partes, ignore_index=True)
    y15 = y15.loc[y15.assay.isin(["YAN", "PAN", "AMMONIA", "GLUCOSE-320", "GLU-FRU-320"])].copy()
    y15["assayed_at"] = pd.to_datetime(y15.assayed_at, format="%d-%m-%Y %H:%M:%S")
    y15["original_label"] = y15.source_label
    for regla in cfg["correcciones_etiquetas_y15"]:
        corregir = (y15.source_label.eq(regla["etiqueta_original"])
                    & y15.assayed_at.dt.strftime("%Y-%m-%d").eq(regla["fecha_analisis"]))
        y15.loc[corregir, "source_label"] = regla["etiqueta_corregida"]
    y15["reading"] = pd.to_numeric(y15.reading.str.replace(",", ".", regex=False), errors="raise")
    # ONLINE y EXPAuto repiten ensayos: una lectura con la misma etiqueta,
    # ensayo, valor y hora de análisis es un único registro, no una réplica.
    claves = ["source_label", "assay", "reading", "assayed_at", "unit", "original_label"]
    y15 = y15.groupby(claves, as_index=False, dropna=False).agg(
        archivo=("archivo", lambda s: " | ".join(sorted(set(s)))))
    if y15.duplicated(["source_label", "assay"]).any():
        raise ValueError("Ensayos Y15 distintos bajo la misma etiqueta; revisar antes de graficar")
    y15["lab"] = y15.source_label.str.extract(r"(LAB\d{3})", expand=False)
    quimica = y15.pivot(index=["lab", "source_label"], columns="assay", values="reading").reset_index()
    quimica.columns.name = None
    # El sufijo -YAN es un reanálisis de la misma muestra (no otra extracción).
    quimica["sample"] = quimica.source_label.str.extract(
        r"^LAB\d{3}-(\d+)(?:-YAN)?$", expand=False).astype("Int64").astype(object)
    preino = quimica.source_label.eq(quimica.lab.map(cfg["etiquetas_y15_t0"]))
    if sorted(quimica.loc[preino, "lab"]) != sorted(labs):
        raise ValueError("Debe haber una muestra PREINO inicial por lote")
    quimica.loc[preino, "sample"] = 0
    quimica.loc[quimica.source_label.str.endswith("-POSTNUT"), "sample"] = "POSTNUT"
    quimica = asociar_horas(quimica)
    numeradas_sin_hora = quimica["sample"].notna() & quimica.sampled_at.isna()
    if numeradas_sin_hora.any():
        raise ValueError("Hay muestras Y15 numeradas sin correspondencia offline")
    quimica["G"] = quimica["GLUCOSE-320"]
    quimica["GF"] = quimica["GLU-FRU-320"]
    quimica["F"] = quimica.GF - quimica.G
    quimica["N"] = quimica.YAN  # mg N/L; se conserva el YAN informado por Y15.

    biomasas, recuentos_anteriores = [], []
    for lab in labs:
        b = pd.read_csv(carpeta / f"Oculyze_{lab.lower()}.csv", encoding="utf-8-sig")
        nombres = b.Name.str.extract(r"^(LAB\d{3})-(\d+)(?:-.+)?$")
        b["lab"], b["sample"] = nombres[0], nombres[1].astype("Int64")
        if not b.lab.eq(lab).all() or b.Name.duplicated().any():
            raise ValueError(f"Etiquetas Oculyze inesperadas en {lab}")
        b = asociar_horas(b)
        if b.sampled_at.isna().any():
            raise ValueError(f"Oculyze sin hora offline en {lab}")
        for regla in cfg["oculyze_muestras_preferidas"]:
            if regla["lab"] != lab:
                continue
            misma = b["sample"].eq(regla["sample"])
            preferida = b.Name.eq(regla["Name"])
            if (misma & preferida).sum() != 1:
                raise ValueError(f"No se encuentra el recuento preferido {regla['Name']}")
            recuentos_anteriores.append(b.loc[misma & ~preferida].copy())
            b = b.loc[~misma | preferida].copy()
        # Concentration ya incluye las diluciones configuradas en Oculyze.
        b["X"] = (pd.to_numeric(b.Concentration) * pd.to_numeric(b.Viability) / 100
                  * cfg["factor_biomasa_g_L_por_millon_mL"])
        biomasas.append(b)
    biomasa = pd.concat(biomasas, ignore_index=True)

    muestras = []

    def agregar(tabla, estado, columna, fuente, etiqueta=None):
        t = tabla[["lab", "sample", "sampled_at", "t_h", columna]].rename(columns={columna: "valor"})
        t = t.dropna(subset=["valor", "sampled_at"]).copy()
        t["estado"], t["fuente"] = estado, fuente
        if etiqueta == "source_label":
            t.loc[t["sample"].eq(0), "fuente"] = cfg["fuente_quimica_inicial"]
        t.loc[t["sample"].eq("POSTNUT"), "fuente"] = "Y15; hora de extracción confirmada por el usuario"
        t["registro"] = tabla.loc[t.index, etiqueta] if etiqueta else (
            t.lab + "-" + t["sample"].astype(str))
        muestras.append(t)

    agregar(biomasa, "X", "X", "Oculyze; hora de extracción offline", "Name")
    x0 = tiempos.loc[tiempos["sample"].eq(0)].copy()
    x0["X"] = x0.lab.map(cfg["biomasa_inicial_g_L"])
    agregar(x0, "X", "X", cfg["fuente_biomasa_inicial"])
    for estado in ("N", "G", "F", "GF"):
        agregar(quimica, estado, estado, "Y15; hora de extracción offline", "source_label")
    for estado, columna in (("rho", "Densidad_g_L"), ("Brix", "Brix")):
        agregar(offline, estado, columna, "MedicionesOffline")
    muestras = pd.concat(muestras, ignore_index=True).sort_values(["estado", "lab", "t_h"])

    # Horas confirmadas por el usuario; la corrección de LAB025 a las 10:23
    # se aplica en esta vista y no modifica la nota original de LAB027.
    nutricion = pd.DataFrame(cfg["nutriciones"])
    nutricion["timestamp"] = pd.to_datetime(nutricion.timestamp).dt.tz_localize(zona)
    nutricion["t_h"] = (nutricion.timestamp - nutricion.lab.map(inoculacion)).dt.total_seconds() / 3600
    nutricion["fuente"] = cfg["fuente_horas_postnut_y_nutricion"]

    reactores = inicial.reset_index().set_index("Fermentador").lab
    registros = {}
    for nombre, columnas in (("temperatura", ["T", "SP"]), ("co2", ["flow_sccm", "flow_filt_sccm"])):
        ruta = carpeta / cfg["carpeta_respaldos"] / f"backup_global_{nombre}.csv"
        t = pd.read_csv(ruta, usecols=["timestamp", "fermentador", *columnas])
        t["timestamp"] = pd.to_datetime(t.timestamp).dt.tz_localize(zona, ambiguous="raise", nonexistent="raise")
        t["lab"] = t.fermentador.map(reactores)
        t["t_h"] = (t.timestamp - t.lab.map(inoculacion)).dt.total_seconds() / 3600
        t = t.loc[t.lab.isin(labs) & t.t_h.ge(0)].sort_values(["lab", "timestamp"])
        if t.duplicated(["lab", "timestamp"]).any():
            raise ValueError(f"Sellos de tiempo duplicados en {ruta}")
        # Resumen visual por minuto: los minutos sin datos se conservan como
        # NaN para no unir huecos. No se extrapola hasta la inoculación.
        partes = []
        for lab in labs:
            s = t.loc[t.lab.eq(lab)].set_index("timestamp")[columnas].resample(cfg["resumen_registros"]).median()
            s["lab"] = lab
            s["t_h"] = (s.index - inoculacion[lab]).total_seconds() / 3600
            partes.append(s.reset_index())
        registros[nombre] = pd.concat(partes, ignore_index=True)

    return dict(config=cfg, inoculacion=inoculacion, offline=offline, biomasa=biomasa,
                quimica=quimica, y15=y15, muestras=muestras.reset_index(drop=True),
                sin_hora=quimica.loc[quimica.sampled_at.isna()].copy(),
                nutricion=nutricion, registros=registros,
                oculyze_anteriores=pd.concat(recuentos_anteriores, ignore_index=True))


def preferir_yan_remedido(lecturas, sufijo):
    """Deja una lectura de YAN por muestra, la re-medida si hay dos.

    `lecturas` son filas de `muestras` (columnas `sample` y `registro`). Si una
    muestra tiene una lectura con registro terminado en `sufijo` y otra sin él,
    se queda solo la primera (`yan_remedido` de `configs/datos_lab025_027.json`).
    """
    repetida = lecturas.duplicated("sample", keep=False)
    remedida = lecturas.registro.astype(str).str.endswith(sufijo)
    return lecturas.loc[~repetida | remedida]


def lotes_lab025_027(raiz=None, validacion=None):
    """LAB025–027 como lotes del modelo, para usarlos como holdout.

    Devuelve {lab: LoteValidacion}, con la misma estructura que
    `datos.lotes_validacion`. Decisiones del usuario del 2026-12-04, en la
    sección `modelo` de `configs/datos_lab025_027.json`:

    - Volumen fijo de 2 L (sin descontar retiros de muestra), para el pulso y
      para convertir el CO₂ a g/(L·h).
    - Dosis del pulso: la receta de LAB022–024 (`lab022_024.pulso` de
      `configs/datos_validacion.json`) dividida por el volumen.
    - X₀ acordada (0,1394 g/L); G₀, F₀ y N₀ de la muestra PREINO; E₀ heredado
      de la media de LAB019–021 en t = 0 (necesita `validacion`, el resultado
      de `datos.lotes_validacion`).
    - Temperatura de la GUI filtrada como en LAB016–024; CO₂ en ventanas de
      30 min con el factor de `configs/co2_instrument.json`.
    - YAN de la muestra 9: si hay dos lecturas, la re-medida (`yan_remedido`).
    - YAN tratado con la misma regla que LAB016–024 (`yan_validacion` de
      `configs/datos_validacion.json`); originales en `observaciones_crudas`.
    """
    import numpy as np

    from . import datos
    from .modelo import ESTADOS, Lote

    raiz = Path(raiz or raiz_repositorio())
    prep = preparar_lab025_027(raiz)
    cfg = prep["config"]
    m = cfg["modelo"]
    cfg_val = cargar_config(raiz, "datos_validacion.json")
    instrumento = cargar_config(raiz, "co2_instrument.json")
    validacion = validacion if validacion is not None else datos.lotes_validacion(raiz, cfg_val)
    zona, cc = cfg["zona_horaria"], cfg_val["co2_ventanas"]
    receta = cfg_val["lab022_024"]["pulso"]
    masa_n = (receta["sfx_g"] * receta["sfx_fraccion_yan"]
              + receta["fda_g"] * 2 * receta["n_masa_molar_g_mol"] / receta["fda_masa_molar_g_mol"])
    volumen_l = float(m["volumen_L"])
    carpeta = raiz / cfg["carpeta"] / cfg["carpeta_respaldos"]
    reactores = (prep["offline"].loc[prep["offline"]["sample"].eq(0)]
                 .set_index("Fermentador").lab)

    def respaldo(nombre, columnas):
        t = pd.read_csv(carpeta / nombre, usecols=["timestamp", "fermentador", *columnas])
        t["timestamp"] = datos._a_utc(t.timestamp, zona)
        t["lab"] = t.fermentador.map(reactores)
        return t.loc[t.lab.notna()].sort_values("timestamp")

    temperatura = respaldo("backup_global_temperatura.csv", ["T", "SP"])
    flujo = respaldo("backup_global_co2.csv", ["flow_sccm"])
    quimica = prep["quimica"]
    muestras = prep["muestras"]
    lotes = {}
    for lab in cfg["lotes"]:
        t0 = prep["inoculacion"][lab].tz_convert("UTC")
        temp = temperatura.loc[temperatura.lab.eq(lab)]
        crudo = flujo.loc[flujo.lab.eq(lab)].copy()
        crudo["h"] = (crudo.timestamp - t0).dt.total_seconds() / 3600
        crudo = crudo.loc[crudo.h.gt(0)]
        propias = muestras.loc[muestras.lab.eq(lab) & muestras.estado.isin([*ESTADOS, "GF"])]
        horizonte = float(min(propias.t_h.max(), crudo.h.max(),
                              (temp.timestamp.max() - t0).total_seconds() / 3600))
        [tp] = prep["nutricion"].loc[prep["nutricion"].lab.eq(lab), "t_h"].to_numpy(float)
        perfil = datos.temperatura_filtrada(temp, t0, cfg_val["temperatura"]).dropna(subset=["filtrada"])
        assert perfil.time_h.min() <= m["hueco_inicial_temperatura_max_h"], lab
        assert horizonte - perfil.time_h.max() <= 1 / 60 + 1e-8, lab
        malla = np.unique(np.r_[np.arange(0., horizonte, cfg_val["lab016_021"]["paso_malla_h"]), horizonte,
                                tp, propias.loc[propias.t_h.le(horizonte), "t_h"].to_numpy(float)])
        q0 = quimica.loc[quimica.lab.eq(lab) & quimica["sample"].eq(0)].iloc[0]
        iniciales = dict(X=float(cfg["biomasa_inicial_g_L"][lab]), N=float(q0.YAN) / 1000.,
                         G=float(q0["GLUCOSE-320"]), F=float(q0.GF - q0["GLUCOSE-320"]), E=np.nan)
        # Antes del primer registro de temperatura se mantiene el primer valor filtrado.
        lote = Lote("natural", lab, malla, np.interp(malla, perfil.time_h, perfil.filtrada),
                    ((tp, masa_n / volumen_l),), {e: np.full(len(malla), np.nan) for e in ESTADOS},
                    iniciales)
        masa = crudo.flow_sccm.to_numpy(float) * datos._factor_masa_co2(cc, instrumento) / volumen_l
        ventanas = datos._ventanas_co2(crudo.h.to_numpy(float), masa, horizonte, cc)
        co2 = ventanas.flujo.where(ventanas.valida).rename("co2_g_L_h")
        co2.index.name = None
        partes = []
        for estado in ("X", "N", "G", "F", "GF"):
            s = propias.loc[propias.estado.eq(estado)].sort_values("t_h")
            if estado == "N":
                s = preferir_yan_remedido(s, m["yan_remedido"]["sufijo"])
            if not s.t_h.is_unique:
                raise ValueError(f"{lab}: lecturas repetidas de {estado} sin regla en configs/datos_lab025_027.json")
            factor = 1e-3 if estado == "N" else 1.
            partes.append((estado, s.t_h, factor * s.valor, s.fuente.iloc[0] if len(s) else ""))
        lv = datos.LoteValidacion(lote, co2, horizonte,
                                  dict(muestras=propias.copy(), temperatura=perfil),
                                  lambda t, v=volumen_l: np.full(np.shape(t), v), ventanas)
        lv.observaciones = datos._tabla_observaciones(partes, horizonte)
        lotes[lab] = lv
    fuentes = {lab: validacion[lab] for lab in m["iniciales_heredadas"]["desde"]}
    datos._heredar_iniciales({**fuentes, **lotes}, m["iniciales_heredadas"])
    for lab, lv in lotes.items():
        assert all(np.isfinite(lv.lote.iniciales[e]) for e in ESTADOS), lab
    datos.aplicar_yan_tratado(lotes, raiz, cfg_val)
    return lotes
