"""Compara las alternativas de exclusión de CO₂ en LAB025–027, sin GUI. EXPERIMENTAL.

    python gui_replay/evaluar_intervenciones.py            # las que falten (≈ 45 min en total)
    python gui_replay/evaluar_intervenciones.py --repetir  # todas de nuevo

Corre el mismo EKF en línea del replay sobre lotes completos: los datos y las
pulsaciones se entregan ventana a ventana. Cada corrida se guarda al terminar en
`tmp/intervenciones_co2/` y se reutiliza si no cambiaron el escenario, el código
ni los `configs/`. El resultado reunido queda en `results/intervenciones_co2/`:
`ventanas.csv.gz` (una fila por ventana), `cierres.csv.gz` (estado al cierre de cada
ventana), `muestras.csv` (estimación a la hora de cada muestra de laboratorio, que
no entra al EKF), `episodios.csv` y `escenarios.json`. Los lee el notebook
`notebooks/EKF/intervenciones_co2.source.ipynb`. No recalibra nada.
"""
import hashlib
import itertools
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.path[:0] = [str(AQUI), str(RAIZ / "src")]

import numpy as np
import pandas as pd

SALIDA = RAIZ / "results/intervenciones_co2"
PARCIAL = RAIZ / "tmp/intervenciones_co2"
CONFIG = RAIZ / "configs/experimentales/intervenciones_co2.json"
TODAS = ("muestreo", "nutrición", "sin anotar")
ESTADOS = ["X", "N", "G", "F", "E", "GF", "ganancia", "sd_X", "sd_N", "sd_G", "sd_F", "sd_E", "sd_GF", "sd_ln_g"]


def escenario(referencia, desfase, duracion, observacion, cobertura, tipos=("muestreo",)):
    return dict(referencia=referencia, desfase_min=float(desfase), duracion_min=float(duracion),
                observacion=observacion, cobertura_min=cobertura, tipos=list(tipos))


def escenarios():
    """{nombre: escenario}. A es el EKF actual. B–F parten de la hora anotada en la
    planilla; G, del inicio real de la perturbación (pulsación 1 min antes)."""
    e = {"A": None}
    for sufijo, observacion in (("simple", "simple"), ("mismos", "mismos_intervalos")):
        for m in (5, 7, 10, 3) if sufijo == "simple" else (5, 7, 10):
            e[f"G{m} | {sufijo}"] = escenario("inicio", -1, m, observacion, .6)
        for letra, m in zip("BCDE", (1, 2, 3, 5)):
            if sufijo == "simple" or m in (2, 5):
                e[f"{letra} ±{m} | {sufijo}"] = escenario("hora_anotada", -m, 2 * m, observacion, .6)
        e[f"G7 todas | {sufijo}"] = escenario("inicio", -1, 7, observacion, .6, TODAS)
    e["F −14/+11 | simple"] = escenario("hora_anotada", -14, 25, "simple", .6)
    for m, umbral in ((5, .9), (7, .8), (7, .9), (10, .7), (10, .8)):
        e[f"G{m} cobertura {umbral:.0%} | simple"] = escenario("inicio", -1, m, "simple", umbral)
    e["G5 pulsa tarde 1 min | simple"] = escenario("inicio", 1, 5, "simple", .6)
    e["G5 pulsa 3 min antes | simple"] = escenario("inicio", -3, 5, "simple", .6)
    return e


def preparar():
    """Lotes (como los arma el paquete), CSV y episodios de la señal."""
    import armar_paquete
    import replay
    from fermentacion import perturbaciones_co2 as pert
    from fermentacion.datos import cargar_config

    parametros, lotes = armar_paquete.lotes_replay()
    cfg = cargar_config(RAIZ, "datos_lab025_027.json")
    deteccion = json.loads(CONFIG.read_text(encoding="utf-8"))["deteccion"]
    episodios = pert.caracterizar(pert.leer_co2(RAIZ, cfg), pert.eventos_registrados(RAIZ), deteccion)
    fuente = replay.FuenteCSV(RAIZ / cfg["carpeta"] / cfg["carpeta_respaldos"])
    return parametros.name, lotes, fuente, episodios


def correr(nombre, e, info, parametros, co2, temperatura, pulsos):
    """Un lote completo. `pulsos`: (segundo, duración en s) desde la inoculación."""
    import ekf_en_linea as linea
    from ekf_intervenciones import EKFConIntervenciones
    from fermentacion.intervenciones import AjustesIntervenciones

    ajustes = linea.cargar_ajustes(RAIZ / "configs", parametros)
    filtro = (linea.EKFEnLinea(info, ajustes) if e is None else
              EKFConIntervenciones(info, ajustes, AjustesIntervenciones(e["cobertura_min"], e["observacion"])))
    reloj, salida = time.perf_counter(), []
    ancho = ajustes.config.ventana_h * 3600.
    for k in range(int(np.floor(info["horizonte_h"] * 3600. / ancho + 1e-9))):
        a, b = k * ancho if k else -1., (k + 1) * ancho
        for inicio, duracion in pulsos:
            if a < inicio <= b:
                filtro.agregar_intervencion(inicio, duracion)
        for (s, v), agregar in ((co2, filtro.agregar_co2), (temperatura, filtro.agregar_temperatura)):
            m = (s > a) & (s <= b)
            agregar(s[m], v[m])
        salida += list(filtro.avanzar(b / 3600.))
    estados = pd.concat([r["estados"][ESTADOS] for r in salida]).rename_axis("t_h").reset_index()
    ventanas = pd.DataFrame([r["ventana"] for r in salida])
    for t in (estados, ventanas):
        t.insert(0, "lab", info["lab"])
        t.insert(0, "escenario", nombre)
    return estados, ventanas, time.perf_counter() - reloj


def _prioridad_baja():
    if os.name == "nt":                         # el equipo sigue utilizable durante la corrida
        import ctypes

        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)


def firma(e, info, parametros, pulsos):
    """Identifica una corrida: escenario, lote, código del EKF y configuración."""
    h = hashlib.sha256(json.dumps([e, info, parametros, pulsos], sort_keys=True, default=str).encode())
    for ruta in [*(RAIZ / "src/fermentacion" / n for n in ("modelo.py", "gas.py", "ekf.py", "datos.py", "intervenciones.py")),
                 AQUI / "ekf_en_linea.py", AQUI / "ekf_intervenciones.py",
                 *(RAIZ / "configs" / n for n in ("ekf.json", "datos_validacion.json", "co2_instrument.json", parametros))]:
        h.update(ruta.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:16]


def reunir(rutas, lotes, salida=SALIDA):
    """Junta las corridas guardadas. `rutas`: [(escenario, archivo)]."""
    ventanas, cierres, muestras = [], [], []
    observaciones = {i["lab"]: pd.DataFrame(i["observaciones"]) for i in lotes.values()}
    for nombre, ruta in rutas:
        estados, v = pd.read_pickle(ruta)
        ventanas.append(v)
        cierres.append(estados.loc[estados.t_h.round(6).isin(v.fin_h.round(6))])
        for lab, e in estados.groupby("lab"):
            # La última muestra (207,55 h) usa el último cierre, 3 min antes.
            o = observaciones[lab].loc[lambda t: t.estado.isin(["X", "N", "G", "F", "GF"])]
            valores = [np.interp(t, e.t_h, e[s]) for t, s in zip(o.t_h, o.estado)]
            muestras.append(o.assign(escenario=nombre, lab=lab, estimado=valores))
    for nombre, partes in (("ventanas.csv.gz", ventanas), ("cierres.csv.gz", cierres), ("muestras.csv", muestras)):
        pd.concat(partes, ignore_index=True).to_csv(salida / nombre, index=False, float_format="%.7g")


def main(repetir=False, procesos=6):
    from fermentacion import perturbaciones_co2 as pert

    parametros, lotes, fuente, episodios = preparar()
    for carpeta in (SALIDA, PARCIAL):
        carpeta.mkdir(parents=True, exist_ok=True)
    episodios.to_csv(SALIDA / "episodios.csv", index=False)
    (SALIDA / "escenarios.json").write_text(json.dumps(escenarios(), indent=1, ensure_ascii=False), encoding="utf-8")
    trabajos, rutas = [], []
    for (nombre, e), (f, info) in itertools.product(escenarios().items(), lotes.items()):
        t0 = (pd.Timestamp(info["inoculacion"]) - pd.Timestamp(1970, 1, 1)).total_seconds()
        fin = t0 + info["horizonte_h"] * 3600.
        pulsos = [] if e is None else [
            ((h - pd.Timestamp(info["inoculacion"])).total_seconds(), 60. * m)
            for h, m in pert.pulsaciones(episodios, e["referencia"], e["desfase_min"], e["duracion_min"], e["tipos"])[f]]
        ruta = PARCIAL / f"{firma(e, info, parametros, pulsos)}.pkl"
        rutas.append((nombre, ruta))
        if repetir or not ruta.exists():
            c, t = fuente.co2(f, t0 - 1, fin), fuente.temperatura(f, t0 - 1, fin)
            trabajos.append((ruta, (nombre, e, info, parametros, (c["s"] - t0, c["flow_sccm"].astype(float)),
                                    (t["s"] - t0, t["T"].astype(float)), pulsos)))
    reloj = time.perf_counter()
    with ProcessPoolExecutor(procesos, initializer=_prioridad_baja) as pool:
        futuros = {pool.submit(correr, *t): (ruta, t[0], t[2]["lab"]) for ruta, t in trabajos}
        for i, futuro in enumerate(as_completed(futuros), 1):
            ruta, nombre, lab = futuros[futuro]
            estados, ventanas, segundos = futuro.result()
            pd.to_pickle((estados, ventanas), ruta)
            print(f"{i}/{len(trabajos)} {nombre} {lab} {segundos:.0f} s ({time.perf_counter() - reloj:.0f} s)", flush=True)
    reunir(rutas, lotes)


if __name__ == "__main__":
    main("--repetir" in sys.argv[1:])
