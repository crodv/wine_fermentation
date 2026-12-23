"""Comprueba el botón Iniciar/Finalizar en LAB025–027 completos, sin GUI.

    python gui_replay/evaluar_muestreos.py            # corre el EKF (≈ 15 min) y resume
    python gui_replay/evaluar_muestreos.py --resumir  # solo rehace tablas y figuras

Cada muestreo o nutrición simulada conserva su duración (`simular_muestreos.py`). El EKF
recibe las pulsaciones como en el replay, por ventanas y sin datos posteriores.
"A" es el EKF original (`EKFEnLinea`), que queda de referencia. Es una evaluación
exploratoria con los mismos lotes que sirvieron para definir el tratamiento.
Escribe solo en `gui_replay/resultados_muestreos/`.
"""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.path[:0] = [str(AQUI), str(RAIZ / "src")]
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
import pandas as pd

import muestreos

SALIDA = AQUI / "resultados_muestreos"
ESTADOS = ["X", "N", "G", "F", "E", "GF", "ganancia", "sd_X", "sd_N", "sd_G", "sd_F", "sd_E", "sd_GF", "sd_ln_g"]
ESCALA = dict(G=1., F=1., GF=1., X=1., N=1000.)
ADOPTADA = "Recuperación 1 min"


def escenarios():
    """{nombre: None | (recuperación en min, corrimiento del inicio y del fin en min, tipos)}"""
    m = ("muestreo", "nutrición")
    return {"A: sin exclusión": None, "Recuperación 0 min": (0., 0., 0., m), ADOPTADA: (1., 0., 0., m),
            "Recuperación 2 min": (2., 0., 0., m), "1 min, solo muestreos": (1., 0., 0., ("muestreo",)),
            "1 min, inicia 1 min tarde": (1., 1., 0., m), "1 min, finaliza 1 min antes": (1., 0., -1., m),
            "1 min, finaliza 3 min después": (1., 0., 3., m)}


def correr(nombre, ajustes_muestreo, info, parametros, co2, temperatura, eventos):
    """Un lote completo. `eventos`: [(tipo, segundo desde la inoculación), ...]."""
    import ekf_en_linea as linea
    from ekf_muestreos import EKFConMuestreos

    ajustes = linea.cargar_ajustes(RAIZ / "configs", parametros)
    filtro = (linea.EKFEnLinea(info, ajustes) if ajustes_muestreo is None else
              EKFConMuestreos(info, ajustes, ajustes_muestreo))
    salida, ancho = [], ajustes.config.ventana_h * 3600.
    for k in range(int(np.floor(info["horizonte_h"] * 3600. / ancho + 1e-9))):
        a, b = k * ancho if k else -1., (k + 1) * ancho
        for tipo, segundo in eventos:
            if a < segundo <= b:
                filtro.agregar_evento(tipo, segundo)
        for (s, v), agregar in ((co2, filtro.agregar_co2), (temperatura, filtro.agregar_temperatura)):
            m = (s > a) & (s <= b)
            agregar(s[m], v[m])
        salida += list(filtro.avanzar(b / 3600.))
    estados = pd.concat([r["estados"][ESTADOS] for r in salida]).rename_axis("t_h").reset_index()
    ventanas = pd.DataFrame([r["ventana"] for r in salida])
    for t in (estados, ventanas):
        t.insert(0, "lab", info["lab"])
        t.insert(0, "escenario", nombre)
    return estados, ventanas


def correr_todo(procesos=6):
    import armar_paquete
    import evaluar_intervenciones as previa
    import replay
    from fermentacion.datos import cargar_config

    parametros, lotes = armar_paquete.lotes_replay()
    cfg = cargar_config(RAIZ, "datos_lab025_027.json")
    fuente = replay.FuenteCSV(RAIZ / cfg["carpeta"] / cfg["carpeta_respaldos"])
    base = muestreos.cargar_ajustes(AQUI / "muestreo.json")
    tablas = {t: armar_paquete.muestreos_simulados(tipos=list(t))
              for t in {e[3] for e in escenarios().values() if e}}
    trabajos = []
    for nombre, e in escenarios().items():
        for f, info in lotes.items():
            t0 = replay.a_segundos(pd.Timestamp(info["inoculacion"]).to_pydatetime())
            fin = t0 + info["horizonte_h"] * 3600.
            c, t = fuente.co2(f, t0 - 1, fin), fuente.temperatura(f, t0 - 1, fin)
            ajustes, eventos = None, []
            if e:
                recuperacion, corre_inicio, corre_fin, tipos = e
                ajustes = replace(base, recuperacion_s=60. * recuperacion)
                for x in tablas[tipos].loc[tablas[tipos].fermentador.eq(f)].itertuples():
                    a = replay.a_segundos(x.inicio_simulado) - t0 + 60. * corre_inicio
                    b = max(a, replay.a_segundos(x.fin_simulado) - t0 + 60. * corre_fin)
                    eventos += [(muestreos.INICIO, a), (muestreos.FIN, b)]
            trabajos.append((nombre, ajustes, info, parametros.name, (c["s"] - t0, c["flow_sccm"].astype(float)),
                             (t["s"] - t0, t["T"].astype(float)), eventos))
    reloj, estados, ventanas = time.perf_counter(), [], []
    with ProcessPoolExecutor(procesos, initializer=previa._prioridad_baja) as pool:
        futuros = {pool.submit(correr, *t): (t[0], t[2]["lab"]) for t in trabajos}
        for i, futuro in enumerate(as_completed(futuros), 1):
            e, v = futuro.result()
            estados.append(e)
            ventanas.append(v)
            print(f"{i}/{len(trabajos)} {futuros[futuro]} ({time.perf_counter() - reloj:.0f} s)", flush=True)
    estados, ventanas = pd.concat(estados, ignore_index=True), pd.concat(ventanas, ignore_index=True)
    muestras = []
    for (nombre, lab), e in estados.groupby(["escenario", "lab"]):
        o = pd.DataFrame(next(i for i in lotes.values() if i["lab"] == lab)["observaciones"])
        o = o.loc[o.estado.isin(list(ESCALA))]
        muestras.append(o.assign(escenario=nombre, lab=lab, estimado=[
            np.interp(t, e.t_h, e[s]) for t, s in zip(o.t_h, o.estado)]))
    cierres = estados.loc[estados.t_h.round(6).isin(ventanas.fin_h.round(6).unique())]
    SALIDA.mkdir(exist_ok=True)
    ventanas.to_csv(SALIDA / "ventanas.csv.gz", index=False, float_format="%.9g")
    cierres.to_csv(SALIDA / "cierres.csv.gz", index=False, float_format="%.7g")
    pd.concat(muestras, ignore_index=True).to_csv(SALIDA / "muestras.csv", index=False, float_format="%.7g")
    armar_paquete.muestreos_simulados().to_csv(SALIDA / "muestreos_simulados.csv", index=False)


def resumir():
    """Tablas por escenario. El RMSE excluye la muestra inicial.

    "cambio máx." es contra A; "aparta" es contra la configuración adoptada, con
    las pulsaciones a tiempo.
    """
    from fermentacion.datos import cargar_config

    raiz_R = np.sqrt(cargar_config(RAIZ, "ekf.json")["R"])
    v = pd.read_csv(SALIDA / "ventanas.csv.gz", keep_default_na=False,
                    na_values={c: [""] for c in ("medido", "innovacion", "S", "NIS", "excluidas", "minutos_excluidos", "cobertura")})
    c, m = pd.read_csv(SALIDA / "cierres.csv.gz"), pd.read_csv(SALIDA / "muestras.csv")
    for k in ("valida", "asimilada"):
        v[k] = v[k].astype(str).eq("True")
    m = m.loc[m.t_h.gt(0)].assign(error=lambda t: (t.estimado - t.valor) * t.estado.map(ESCALA))
    nombres = list(escenarios())
    llave = ["lab", "fin_h"]
    tocadas = v.loc[v.escenario.eq(ADOPTADA) & v.excluidas.gt(0)].set_index(llave).index
    referencia, ref_estados = (t.loc[t.escenario.eq(nombres[0])].set_index(k)
                               for t, k in ((v, llave), (c, ["lab", "t_h"])))
    adoptada, adoptada_estados = (t.loc[t.escenario.eq(ADOPTADA)].set_index(k)
                                  for t, k in ((v, llave), (c, ["lab", "t_h"])))
    filas = {}
    for n in nombres:
        x, y = v.loc[v.escenario.eq(n)].set_index(llave), m.loc[m.escenario.eq(n)]
        a = x.loc[x.asimilada & (x.predicho > 1e-6)]      # antes, el modelo no emite y la corrección no actúa
        e = c.loc[c.escenario.eq(n)].set_index(["lab", "t_h"])
        filas[n] = {**{f"RMSE {s}": np.sqrt((y.loc[y.estado.eq(s), "error"] ** 2).mean()) for s in ESCALA},
                    "NIS medio": a.NIS.mean(), "NIS > 3,84 [%]": 100 * a.NIS.gt(3.84).mean(),
                    "NIS medio en muestreos": a.loc[a.index.isin(tocadas), "NIS"].mean(),
                    "lecturas excluidas": int(x.excluidas.fillna(0).sum()), "ventanas afectadas": int(x.excluidas.gt(0).sum()),
                    "cobertura mínima [%]": 100 * x.cobertura.min(), "ventanas no válidas": int((~x.valida).sum()),
                    "correcciones": int(x.asimilada.sum()),
                    "perdidas": int(referencia.asimilada.sum() - x.asimilada.sum()),
                    **{f"cambio máx. {s}": ESCALA.get(s, 1.) * (e[s] - ref_estados[s]).abs().max() for s in ("GF", "E", "X", "N")},
                    "cambio máx. ganancia": (e.ganancia - ref_estados.ganancia).abs().max()}
        d = ((x.medido - adoptada.medido) / raiz_R).abs().loc[x.excluidas.gt(0) | adoptada.excluidas.gt(0)]
        filas[n] |= {"aparta media 30 min, mediana [√R]": d.median(), "aparta media 30 min, máx. [√R]": d.max(),
                     "aparta GF, máx.": (e.GF - adoptada_estados.GF).abs().max()}
    tabla = pd.DataFrame(filas).T
    tabla.to_csv(SALIDA / "resumen.csv", float_format="%.5g", index_label="escenario")
    por_lote = (m.groupby(["estado", "lab", "escenario"]).error.apply(lambda e: np.sqrt((e ** 2).mean()))
                .unstack("escenario")[nombres].loc[list(ESCALA)])
    por_lote.to_csv(SALIDA / "rmse_por_lote.csv", float_format="%.5g")
    return tabla, por_lote


def graficar():
    """Los 30 muestreos y las 3 nutriciones sobre la señal cruda, con las pulsaciones simuladas y la recuperación."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from fermentacion import perturbaciones_co2 as pert
    from fermentacion.datos import cargar_config

    horas = ["hora_anotada", "primera_perturbada", "ultima_perturbada", "inicio_simulado", "fin_simulado"]
    t = pd.read_csv(SALIDA / "muestreos_simulados.csv", parse_dates=horas)
    co2 = pert.leer_co2(RAIZ, cargar_config(RAIZ, "datos_lab025_027.json"))
    recuperacion = muestreos.cargar_ajustes(AQUI / "muestreo.json").recuperacion_s / 60.
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
                         "axes.edgecolor": "#c2c2c2", "axes.grid": True, "grid.color": "#e7e7e7", "legend.frameon": False})
    fig, ejes = plt.subplots(t.groupby("lab").size().max(), 3, figsize=(12, 21), sharex=True, sharey=True, layout="constrained")
    for j, (lab, propios) in enumerate(t.groupby("lab")):
        for ax, e in zip(ejes[:, j], propios.itertuples()):
            m = (co2[e.fermentador].hora - e.inicio_simulado).dt.total_seconds() / 60.
            ver = m.between(-4, 11)
            ax.axvspan(0, e.duracion_simulada_min, color="#E69F00", alpha=.32, lw=0, label="Muestreo")
            ax.axvspan(e.duracion_simulada_min, e.duracion_simulada_min + recuperacion, color="#0072B2", alpha=.16, lw=0,
                       label="Recuperación")
            ax.plot(m[ver], co2[e.fermentador].flow_sccm[ver], color="#191919", lw=.8, marker=".", ms=3, label="Caudal crudo")
            ax.axvline(0, color="#E69F00", lw=1.2, label="Iniciar (simulado)")
            ax.axvline(e.duracion_simulada_min, color="#E69F00", lw=1.2, ls="--", label="Finalizar (simulado)")
            nombre = "nutrición" if e.tipo == "nutrición" else f"muestra {e.muestra}"
            ax.set_title(f"{lab} · {nombre} · {e.inicio_simulado:%d-%m %H:%M:%S}", fontsize=8.5)
    ejes[0, 0].set(xlim=(-3, 10), ylim=(0, 52))
    fig.supxlabel("Minutos desde Iniciar muestreo (simulado)")
    fig.supylabel("Caudal crudo [SCCM]")
    fig.legend(*ejes[0, 0].get_legend_handles_labels(), loc="outside upper center", ncols=5)
    fig.savefig(SALIDA / "muestreos_simulados.png", dpi=120)


if __name__ == "__main__":
    if "--resumir" not in sys.argv[1:]:
        correr_todo()
    graficar()
    for tabla in resumir():
        print(tabla.round(3).T.to_string() if len(tabla.columns) > 12 else tabla.round(3).to_string())
