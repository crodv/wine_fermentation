"""Covarianza de ln(theta) para 15 parámetros con varianza residual por variable.

Diagnóstico local. Se perturban los 15 parámetros de la calibración de ocho.
Se evalúan las nuevas ponderaciones en el punto calibrado, sin reajustar.
Ejecutar desde la raíz con python src/fermentacion/covarianza_x_variable_15p.py
"""
import math
import re
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve
from scipy.signal import butter, sosfiltfilt

# Carpeta del proyecto para ubicar los datos experimentales.
RAIZ = Path(__file__).resolve().parents[2]

# %% Estados químicos en el orden del modelo
# Biomasa viable, nitrógeno asimilable, glucosa, fructosa y etanol.
ESTADOS = ["X", "N", "G", "F", "E"]

# %% Parámetros nominales (calibracion_secuencial, 2026-12-07)
THETA = {
    "mu0": 0.08673236560538373,
    "betaG0": 0.42921358006597365,
    "betaF0": 0.5957139708337732,
    "Kn0": 0.008257860224319971,
    "Kg0": 4.400775419123265,
    "Kf0": 19.296083508118652,
    "Kig0": 80.16634363379377,
    "Kie0": 165.69336992494445,
    "Kd0": 0.00044,
    "Yxn": 5.274624347617664,
    "Yxg": 0.9660935553477866,
    "Yxf": 1.1098958529485594,
    "Yeg": 0.45945273360050676,
    "Yef": 0.5105353525221614,
    "m0": 0.0183385793928771,
}

# Los ocho parámetros ajustados tienen cotas. Solo estos consumen grados de libertad.
COTAS = {
    "mu0": (0.05, 1.0),
    "betaG0": (0.1, 10.0),
    "betaF0": (0.1, 10.0),
    "Kig0": (5.0, 1000.0),
    "Kie0": (5.0, 1000.0),
    "Yxn": (1.0, 100.0),
    "Yeg": (0.1, 0.5114),
    "Yef": (0.1, 0.5114),
}
CALIBRADOS = list(COTAS)
PARAMETROS = list(THETA)

# %% Ponderación del ajuste, sigma_i = max(piso, relativo * |observación_i|), en g/L
PONDERACION = {
    "piso": {"X": 0.06, "N": 0.012, "G": 2.5, "F": 2.5, "E": 2.0},
    "relativo": {"X": 0.08, "N": 0.08, "G": 0.025, "F": 0.025, "E": 0.025},
}

# %% Preparación experimental
PREPARACION = {
    "lotes": ["LAB004", "LAB005", "LAB006", "LAB007", "LAB008", "LAB009"],
    "biomasa_inicial": {
        "factor_g_L_por_millon_mL": 0.03,
        "recuento_corregido_millones_mL": {"LAB004": 10.75, "LAB005": 11.25},
    },
    "pulso_nutricion": {"dosis_g_N_L": 0.08, "dosis_planilla_mg_N_L": 80.0},
    "tratamiento_yan": {
        "umbral_cero_g_N_L": 0.020,
        "horas_tras_agotamiento": 12.0,
        "agotamiento_manual": {"LAB006": {"t_h": 122.0, "lectura_original_g_N_L": 0.027}},
    },
}

# %% Diferencias finitas e integrador
H_REL = 1e-3
TOLERANCIAS = {"method": "LSODA", "rtol": 1e-10, "atol": 1e-12, "max_step": 0.5}


# %% Datos experimentales de LAB004 a LAB009
COLUMNAS = {"X": "X_viable_kg_m3", "N": "N_kg_m3", "G": "G_g_l", "F": "F_g_l", "E": "E_g_l"}


@dataclass
class Lote:
    nombre: str
    tiempo: np.ndarray
    temperatura_c: np.ndarray
    hora_pulso: float
    iniciales: np.ndarray
    observaciones: dict


def perfil_temperatura(nombre, t0):
    """Medianas de 30 min del registro de temperatura, suavizadas por tramo de setpoint."""
    numero = int(nombre[3:])
    rutas = sorted(p for p in (RAIZ / "data/original/natural/process_logs").rglob("*.csv")
                   if p.name.lower().startswith("temp")
                   and re.search(rf"lab0*{numero}(?:\D|$)", p.name, re.I))
    partes = []
    for ruta in rutas:
        tabla = pd.read_csv(ruta, usecols=["timestamp", "T", "SP"])
        tabla["timestamp"] = pd.to_datetime(tabla.timestamp, errors="coerce")
        for col in ("T", "SP"):
            tabla[col] = pd.to_numeric(tabla[col], errors="coerce")
        partes.append(tabla.dropna(subset=["timestamp"]))
    if not partes:
        raise FileNotFoundError(f"Faltan los registros de temperatura de {nombre}")
    crudo = pd.concat(partes).sort_values("timestamp", kind="stable")
    duplicados = crudo[crudo.timestamp.duplicated(keep=False)]
    if duplicados.groupby("timestamp")[["T", "SP"]].nunique().gt(1).any().any():
        raise ValueError(f"Temperaturas incompatibles en un mismo instante de {nombre}")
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


def tratar_yan(nombre, tiempos, valores, hora_pulso):
    """Aplicar el umbral de YAN y excluir las lecturas tardías tras el agotamiento."""
    regla = PREPARACION["tratamiento_yan"]
    tratado = valores.copy()
    tratado[valores <= regla["umbral_cero_g_N_L"]] = 0.0

    manual = regla["agotamiento_manual"].get(nombre)
    if manual:
        agotamiento = manual["t_h"]
        i = np.flatnonzero(np.isclose(tiempos, agotamiento))
        if len(i) != 1 or not np.isclose(valores[i[0]], manual["lectura_original_g_N_L"]):
            raise ValueError(f"Revisar la lectura de YAN de {nombre} a las {agotamiento} h")
        tratado[i] = 0.0
    else:
        ceros = tiempos[(tiempos >= hora_pulso) & (tratado == 0)]
        agotamiento = ceros[0] if len(ceros) else np.inf

    tratado[tiempos > agotamiento + regla["horas_tras_agotamiento"]] = np.nan
    return tratado


def cargar_lotes():
    carpeta = RAIZ / "data/compatibility/chemistry"
    datos = pd.read_csv(carpeta / "observations_cleaned_lab004_009.csv")
    relojes = pd.read_csv(carpeta / "clocks.csv").set_index("batch").t0
    planilla = RAIZ / "data/cleaned/natural/lab004_012/mosto_natural_depurado.xlsx"
    lotes = []
    for nombre in PREPARACION["lotes"]:
        grupo = datos[datos.batch == nombre].sort_values("time_h").drop_duplicates("time_h")
        tiempos = grupo.time_h.to_numpy(float)
        obs = {}
        for estado, columna in COLUMNAS.items():
            serie = pd.to_numeric(grupo[columna], errors="coerce")
            obs[estado] = serie.clip(lower=0).to_numpy(float)

        # La muestra de t = 0 fija las condiciones iniciales y se excluye del ajuste.
        biomasa = PREPARACION["biomasa_inicial"]
        recuentos = biomasa["recuento_corregido_millones_mL"]
        if nombre in recuentos:
            obs["X"] = obs["X"].copy()
            obs["X"][0] = recuentos[nombre] * biomasa["factor_g_L_por_millon_mL"]
        iniciales = np.array([obs[estado][0] for estado in ESTADOS])
        if tiempos[0] != 0 or not np.isfinite(iniciales).all():
            raise ValueError(f"Faltan condiciones iniciales en {nombre}")

        # Cada lote tiene un único pulso registrado en la planilla.
        hoja = pd.read_excel(planilla, sheet_name=nombre)
        evento = hoja[hoja["pulso real"].notna()]
        dosis = PREPARACION["pulso_nutricion"]["dosis_planilla_mg_N_L"]
        if len(evento) != 1 or not np.isclose(evento.pulso_nut.iloc[0], dosis):
            raise ValueError(f"Revisar el pulso de nutrición de {nombre}")
        hora_pulso = float(evento["pulso real"].iloc[0])
        obs["N"] = tratar_yan(nombre, tiempos, obs["N"], hora_pulso)

        # Interpolar la temperatura cada dos horas, en los cambios y en las muestras.
        perfil = perfil_temperatura(nombre, pd.Timestamp(relojes[nombre]))
        cambios = perfil.loc[perfil.tramo.diff().fillna(0).ne(0), "t_h"].to_numpy()
        nodos = np.r_[np.arange(0, tiempos[-1] + 1e-9, 2.0), cambios, cambios - 0.5]
        malla = np.unique(np.r_[tiempos, nodos[(nodos >= 0) & (nodos <= tiempos[-1])]])
        temperatura = np.interp(malla, perfil.t_h, perfil.filtrada)

        # Los nodos añadidos para la temperatura no son mediciones químicas.
        posiciones = np.searchsorted(malla, tiempos)
        mediciones = {}
        for estado in ESTADOS:
            mediciones[estado] = np.full(len(malla), np.nan)
            mediciones[estado][posiciones] = obs[estado]
        lotes.append(Lote(nombre, malla, temperatura, hora_pulso, iniciales, mediciones))
    return lotes


# %% Modelo químico de los cinco estados
# Energías de activación [J/mol] y constantes de muerte, de Zenteno (2010) y
# Boulton (1979). Son parte de la estructura del modelo, no de la calibración.
R_GAS = 8.314
EAC = 59453.        # crecimiento, referencia 300 K
EAFE = 11000.       # producción de etanol, referencia 296,15 K
EAK = 46055.        # constantes de saturación e inhibición, referencia 293,15 K
EAM = 37681.        # mantención, referencia 293,3 K
CDE = .0415         # efecto del etanol en la muerte [L/g]
ETD = 130000.       # muerte térmica, referencia 305,65 K
CORTE_AZUCAR_MANTENCION = 1.   # g/L
EPS = 1e-8
AZUCAR_AGOTADO = 1e-12  # g/L al iniciar un tramo
POSITIVO_MINIMO = np.finfo(float).tiny
MINIMOS_ADMITIDOS = np.array([1e-6, 1e-6, 1e-4, 1e-4, 1e-6])


def derivadas(t, y, theta, lote):
    """Calcular dX/dt, dN/dt, dG/dt, dF/dt y dE/dt a la temperatura del lote."""
    x, n, g, f, e = (max(float(v), 0.0) for v in y)
    temperatura_c = np.interp(t, lote.tiempo, lote.temperatura_c)

    # Tasas de crecimiento, producción de etanol, mantención y muerte.
    tk = float(temperatura_c) + 273.15
    a_mu = math.exp(EAC * (tk - 300.) / (300. * R_GAS * tk))
    a_beta = math.exp(EAFE * (tk - 296.15) / (296.15 * R_GAS * tk))
    a_k = math.exp(EAK * (tk - 293.15) / (293.15 * R_GAS * tk))
    kn, kg, kf = theta["Kn0"] * a_k, theta["Kg0"] * a_k, theta["Kf0"] * a_k
    kig, kie = theta["Kig0"] * (a_k + EPS), theta["Kie0"] * (a_k + EPS)
    mu = theta["mu0"] * a_mu * n / (n + kn + EPS)
    beta_g = theta["betaG0"] * a_beta * g / (g + kg + EPS) * (kie / (e + kie))
    beta_f = (theta["betaF0"] * a_beta * f / (f + kf + EPS)
              * (kig / (g + kig)) * (kie / (e + kie)))
    mantencion = theta["m0"] * math.exp(EAM * (tk - 293.3) / (293.3 * R_GAS * tk))
    t_muerte = -.0001 * e**3 + .0049 * e**2 - .1279 * e + 315.89
    kd = (theta["Kd0"] * math.exp(CDE * e + ETD * (tk - 305.65) / (305.65 * R_GAS * tk))
          if tk >= t_muerte else 0.)
    azucar = g + f + EPS
    m = mantencion * (azucar / (azucar + CORTE_AZUCAR_MANTENCION))

    # Balances de biomasa, nitrógeno, glucosa, fructosa y etanol.
    dx = (mu - kd) * x
    dn = -mu / theta["Yxn"] * x
    dg = -(mu / theta["Yxg"] + beta_g / theta["Yeg"] + m * g / azucar) * x
    df = -(mu / theta["Yxf"] + beta_f / theta["Yef"] + m * f / azucar) * x
    de = (beta_g + beta_f) * x

    # Regla «alguno». Si queda un solo azúcar, cubre todo el crecimiento.
    crecimiento = mu * x
    if g == 0 and f == 0:
        dx -= crecimiento
        dn += crecimiento / theta["Yxn"]
    elif g == 0:
        df -= crecimiento / theta["Yxg"]
    elif f == 0:
        dg -= crecimiento / theta["Yxf"]
    if g == 0:
        dg = 0.0
    if f == 0:
        df = 0.0
    return np.array([dx, dn, dg, df, de])


# %% Integración con detección del agotamiento de glucosa y fructosa
def integrar_tramo(theta, lote, inicio, fin, estado, t_eval):
    """Reiniciar la integración cada vez que un azúcar llega a cero."""
    estado = estado.copy()
    activos = [i for i in (2, 3) if estado[i] > AZUCAR_AGOTADO]
    for i in (2, 3):
        if i not in activos:
            estado[i] = 0.
    tiempos, valores = [], []
    pendientes = np.asarray(t_eval)
    while inicio < fin:
        congelados = [i for i in (2, 3) if i not in activos]

        def rhs(t, y, congelados=congelados, activos=tuple(activos)):
            fisico = y.copy()
            # Mantener el consumo activo hasta localizar el cruce por cero.
            for i in activos:
                fisico[i] = max(fisico[i], POSITIVO_MINIMO)
            fisico[congelados] = 0.
            return derivadas(t, fisico, theta, lote)

        eventos = []
        for i in activos:
            def agotado(t, y, i=i):
                return y[i]
            agotado.terminal, agotado.direction = True, -1
            eventos.append(agotado)
        sol = solve_ivp(rhs, (inicio, fin), estado, t_eval=pendientes,
                        events=eventos or None, **TOLERANCIAS)
        if not sol.success:
            raise RuntimeError(f"Integración fallida en {lote.nombre}: {sol.message}")
        tiempos.append(np.asarray(sol.t))
        valores.append(np.asarray(sol.y).reshape(len(estado), -1))
        if sol.status != 1:
            break
        [k] = [j for j, te in enumerate(sol.t_events) if len(te)]
        inicio = sol.t_events[k][0]
        estado = sol.y_events[k][0].copy()
        estado[activos.pop(k)] = 0.
        pendientes = pendientes[pendientes > inicio]
    t = np.concatenate(tiempos)
    v = np.concatenate(valores, axis=1)
    if not np.array_equal(t, t_eval):
        raise RuntimeError(f"Faltan instantes simulados en {lote.nombre}")
    return v


def simular_lote(lote, theta):
    """Integrar los cinco estados antes y después del pulso de nitrógeno."""
    tiempos = lote.tiempo
    inicio = tiempos[0]
    estado = lote.iniciales.copy()
    if not inicio < lote.hora_pulso <= tiempos[-1]:
        raise ValueError(f"Hora de pulso fuera del intervalo de {lote.nombre}")

    prediccion = np.empty((len(tiempos), len(ESTADOS)))
    prediccion[0] = estado
    for fin in sorted({lote.hora_pulso, tiempos[-1]}):
        tramo = (tiempos > inicio) & (tiempos <= fin)
        # Se necesita el estado al final del tramo aunque no haya muestra allí.
        pedidos = np.unique(np.r_[tiempos[tramo], fin])
        valores = integrar_tramo(theta, lote, inicio, fin, estado, pedidos)
        if not np.isfinite(valores).all() or np.any(valores.min(axis=1) < -MINIMOS_ADMITIDOS):
            raise RuntimeError(f"Integración química inválida en {lote.nombre}")
        # Si el pulso cae entre muestras, descartar la columna añadida para el salto.
        prediccion[tramo] = valores[:, :tramo.sum()].T
        estado = valores[:, -1].copy()
        inicio = fin

        # Una muestra a la hora del pulso corresponde al estado previo a la dosis.
        if fin == lote.hora_pulso:
            estado[1] += PREPARACION["pulso_nutricion"]["dosis_g_N_L"]

    return pd.DataFrame(np.maximum(prediccion, 0), index=tiempos, columns=ESTADOS)


# %% Mediciones que entran al ajuste y sus ponderaciones
def observaciones(lote):
    """Una fila por medición válida posterior a la inicial, en orden X, N, G, F, E."""
    filas = []
    for estado in ESTADOS:
        piso = PONDERACION["piso"][estado]
        relativo = PONDERACION["relativo"][estado]
        for t, observado in zip(lote.tiempo, lote.observaciones[estado]):
            if t <= lote.tiempo[0] or not np.isfinite(observado):
                continue
            sigma = max(piso, relativo * abs(observado))
            filas.append((lote.nombre, t, estado, observado, sigma))

    return pd.DataFrame(filas, columns=["lote", "t", "estado", "observado", "sigma"])


# %% Simulación y residuos ponderados
def residuos(lote, theta, muestras):
    """La simulación cambia con theta. Las mediciones y sus pesos permanecen fijos."""
    prediccion = simular_lote(lote, theta)
    r = np.empty(len(muestras))
    for i, muestra in enumerate(muestras.itertuples(index=False)):
        predicho = prediccion.at[muestra.t, muestra.estado]
        r[i] = (predicho - muestra.observado) / muestra.sigma

    if not np.isfinite(r).all():
        raise ValueError(f"Residuos no finitos en {lote.nombre}")
    return r


# %% Jacobiano de los residuos respecto de ln(theta)
def sensibilidad_lote(lote):
    muestras = observaciones(lote)
    r = residuos(lote, THETA, muestras)
    J = np.empty((len(r), len(PARAMETROS)))
    pasos = []

    for j, nombre in enumerate(PARAMETROS):
        # Perturbar solo el parámetro j en escala logarítmica.
        u = np.log(THETA[nombre])
        h = H_REL * max(1.0, abs(u))
        theta_mas = THETA.copy()
        theta_menos = THETA.copy()
        theta_mas[nombre] = np.exp(u + h)
        theta_menos[nombre] = np.exp(u - h)

        # Los parámetros sin cotas admiten perturbaciones en ambos sentidos.
        inferior, superior = COTAS.get(nombre, (0.0, np.inf))
        subir = theta_mas[nombre] <= superior
        bajar = theta_menos[nombre] >= inferior
        if subir:
            r_mas = residuos(lote, theta_mas, muestras)
        if bajar:
            r_menos = residuos(lote, theta_menos, muestras)

        # Cada columna contiene una derivada por medición de este lote.
        if subir and bajar:
            J[:, j] = (r_mas - r_menos) / (2 * h)
            esquema = "central"
        elif subir:
            J[:, j] = (r_mas - r) / h
            esquema = "adelante"
        elif bajar:
            J[:, j] = (r - r_menos) / h
            esquema = "atrás"
        else:
            raise ValueError(f"No hay perturbación admisible para {nombre}")

        pasos.append({"ln(theta)": u, "h": h, "esquema": esquema,
                      "theta -": theta_menos[nombre] if bajar else np.nan,
                      "theta +": theta_mas[nombre] if subir else np.nan})

    if not np.isfinite(J).all():
        raise ValueError(f"Jacobiano no finito en {lote.nombre}")
    return muestras, r, J, pd.DataFrame(pasos, index=PARAMETROS)


# %% Unión de los lotes en el mismo orden para las mediciones, r y J
def calcular_sensibilidad():
    lotes = cargar_lotes()
    with ProcessPoolExecutor(max_workers=len(lotes)) as procesos:
        muestras, residuos_lotes, jacobianos, pasos = zip(*procesos.map(sensibilidad_lote, lotes))

    filas = pd.concat(muestras, ignore_index=True)
    r = np.concatenate(residuos_lotes)
    J = np.vstack(jacobianos)
    # Las perturbaciones dependen de los parámetros y son iguales en todos los lotes.
    return filas, r, J, pasos[0]


# %% Varianzas de los residuos ya ponderados
def varianzas_por_variable(filas, r):
    """Distribución aproximada de los grados de libertad en proporción a n_e."""
    datos = pd.DataFrame({"variable": filas.estado, "r2": r**2})
    tabla = datos.groupby("variable").r2.agg(n_e="size", RSS_e="sum").loc[list(ESTADOS)]
    tabla["gl_e"] = tabla.n_e * (1 - len(CALIBRADOS) / len(r))
    tabla["s2_e"] = tabla.RSS_e / tabla.gl_e
    tabla["s_e"] = np.sqrt(tabla.s2_e)
    return tabla


# %% Información por lote e instante de muestreo
def calcular_fim(filas, J, varianzas):
    """Cada W_k incluye solo las variables medidas en ese lote e instante."""
    if not np.isfinite(varianzas).all() or (varianzas <= 0).any():
        raise ValueError("Las varianzas residuales deben ser positivas y finitas.")
    if len(filas) != len(J) or filas.duplicated(["lote", "t", "estado"]).any():
        raise ValueError("Revisar la correspondencia entre observaciones y filas de J.")

    p = J.shape[1]
    FIM = np.zeros((p, p))
    ejemplo = pd.DataFrame()
    usos = np.zeros(len(J), dtype=int)
    for (lote, hora), grupo in filas.groupby(["lote", "t"], sort=False):
        indices = grupo.index.to_numpy()
        variables = grupo.estado.tolist()
        J_k = J[indices]
        W_k = np.diag(varianzas.loc[variables])

        # Resolver W_k A = J_k equivale a multiplicar J_k por la inversa de W_k.
        FIM += J_k.T @ np.linalg.solve(W_k, J_k)
        usos[indices] += 1
        if len(variables) > len(ejemplo):
            ejemplo = pd.DataFrame(W_k, index=variables, columns=variables)
            ejemplo.index.name = f"{lote}, {hora:g} h"

    if not np.all(usos == 1) or len(ejemplo) > len(ESTADOS):
        raise ValueError("Cada observación debe entrar exactamente una vez en la FIM.")
    return FIM, ejemplo


# %% Covarianza de ln(theta) y correlaciones
def invertir_fim(FIM):
    """Calcula D_theta = inv(FIM) por Cholesky, sin regularización."""
    valores = np.linalg.eigvalsh(FIM)
    if valores[0] <= len(FIM) * np.finfo(float).eps * valores[-1]:
        print("FIM singular a precisión numérica. No se puede estimar D_theta.")
        return None
    if valores[-1] / valores[0] > 1e10:
        print("ADVERTENCIA: FIM mal condicionada. La inversión puede ser imprecisa.")
    D_theta = cho_solve(cho_factor(FIM), np.eye(len(FIM)))
    return (D_theta + D_theta.T) / 2


# %% Resultados en consola
def imprimir(titulo, tabla, formato=".5g"):
    print(f"\n{titulo}")
    print(tabla.to_string(float_format=lambda valor: format(valor, formato), line_width=120))


def mostrar_ajuste(filas, pasos, rss, gl, s2):
    nominales = pd.DataFrame({"valor": THETA}, index=list(THETA))
    nominales["uso"] = np.where(nominales.index.isin(CALIBRADOS), "calibrado", "fijo")
    imprimir("Parámetros nominales", nominales)
    conteos = pd.crosstab(filas.lote, filas.estado, margins=True, margins_name="Total")
    imprimir("Observaciones por lote y estado", conteos[[*ESTADOS, "Total"]])
    print(f"\nn = {len(filas)}, ajustados = {len(CALIBRADOS)}, grados de libertad = {gl}")
    print(f"RSS = {rss:.6f}, s² global = {s2:.6f}, s = {np.sqrt(s2):.6f}")
    if len(filas) != 283 or not np.isclose(rss, 1334.4928224459402, rtol=1e-4):
        print("ADVERTENCIA: los datos o el RSS difieren de la calibración de referencia.")
    imprimir("Perturbaciones de los parámetros", pasos, ".6g")


def mostrar_covarianza(FIM, D_theta):
    sd = np.sqrt(np.diag(D_theta))
    correlacion = D_theta / np.outer(sd, sd)
    theta = np.array([THETA[k] for k in PARAMETROS])
    resumen = pd.DataFrame({
        "Uso original": ["calibrado" if k in CALIBRADOS else "fijo" for k in PARAMETROS],
        "Valor nominal": theta,
        "Varianza ln": np.diag(D_theta),
        "SD ln": sd,
        "SD física aprox.": theta * sd,
        "Incertidumbre relativa aprox. (%)": 100 * sd,
    }, index=PARAMETROS)
    imprimir("D_theta en escala logarítmica", pd.DataFrame(D_theta, PARAMETROS, PARAMETROS), ".4e")
    imprimir("Correlación paramétrica", pd.DataFrame(correlacion, PARAMETROS, PARAMETROS), ".4f")
    imprimir("Resumen", resumen)
    if np.any(sd > 1):
        print("ADVERTENCIA: para SD ln > 1, la aproximación física lineal puede ser imprecisa.")

    i, j = np.triu_indices(len(PARAMETROS), k=1)
    pares = pd.DataFrame({"Correlación": correlacion[i, j]},
                         index=[f"{PARAMETROS[a]} / {PARAMETROS[b]}" for a, b in zip(i, j)])
    imprimir("Pares con mayor correlación absoluta",
             pares.sort_values("Correlación", key=np.abs, ascending=False).head(10), "+.4f")

    error = np.max(np.abs(FIM @ D_theta - np.eye(len(FIM))))
    error_corr = np.max(np.abs(np.diag(correlacion) - 1))
    print(f"\nError máximo de FIM · D_theta - I = {error:.3g}")
    print(f"Error en la diagonal de correlación = {error_corr:.3g}")
    print(f"Asimetría máxima de D_theta = {np.max(np.abs(D_theta - D_theta.T)):.3g}")
    print(f"Menor varianza de ln(theta) = {np.min(np.diag(D_theta)):.5g}")
    if error > 1e-6 or error_corr > 1e-12 or not np.all(np.isfinite(sd) & (sd > 0)):
        print("ADVERTENCIA: revisar la inversión de la FIM y las varianzas.")


def mostrar_informacion(J, FIM, filas, varianzas):
    imprimir("FIM en escala logarítmica", pd.DataFrame(FIM, PARAMETROS, PARAMETROS), ".4e")
    print(f"\nJ de {J.shape[0]} × {J.shape[1]}, rango = {np.linalg.matrix_rank(J)}")
    print(f"Condición de J = {np.linalg.cond(J):.5g}, de FIM = {np.linalg.cond(FIM):.5g}")
    print("Valores singulares de J:", np.linalg.svd(J, compute_uv=False))
    print("Valores propios de FIM:", np.linalg.eigvalsh(FIM))
    print(f"Asimetría máxima de FIM = {np.max(np.abs(FIM - FIM.T)):.3g}")
    if np.linalg.matrix_rank(J) < J.shape[1] or np.linalg.cond(J) > 1e5:
        print("ADVERTENCIA: revisar el rango y el condicionamiento de J.")

    # Las últimas filas de Vt indican las combinaciones peor determinadas.
    sigma = np.sqrt(filas.estado.map(varianzas).to_numpy())
    _, valores, Vt = np.linalg.svd(J / sigma[:, None], full_matrices=False)
    print("\nDirecciones menos informadas de ln(theta), con |coeficiente| >= 0,2")
    for valor, vector in zip(valores[-3:][::-1], Vt[-3:][::-1]):
        sd = 1 / valor if valor > 0 else np.inf
        terminos = [f"{v:+.2f} {k}" for k, v in zip(PARAMETROS, vector) if abs(v) >= 0.2]
        print(f"Información = {valor**2:.4g}, SD = {sd:.4g}    {'  '.join(terminos)}")


# %% Ejecución
def main():
    inicio = time.perf_counter()
    print("COVARIANZA DE 15 PARÁMETROS CON VARIANZA RESIDUAL POR VARIABLE")
    print("Diagnóstico local de 15 parámetros. Ocho se ajustaron y siete quedaron fijos.")

    filas, r, J, pasos = calcular_sensibilidad()
    rss = r @ r
    gl = len(r) - len(CALIBRADOS)
    s2 = rss / gl
    mostrar_ajuste(filas, pasos, rss, gl, s2)

    tabla = varianzas_por_variable(filas, r)
    imprimir("Varianzas residuales por variable", tabla)
    varianzas = tabla["s2_e"]
    FIM, ejemplo = calcular_fim(filas, J, varianzas)
    imprimir("Ejemplo de W_k", ejemplo)
    mostrar_informacion(J, FIM, filas, varianzas)

    D_theta = invertir_fim(FIM)
    if D_theta is not None:
        mostrar_covarianza(FIM, D_theta)

    print(f"\nTiempo de ejecución: {time.perf_counter() - inicio:.1f} s")


if __name__ == "__main__":
    main()
