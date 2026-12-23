"""¿Cuánto seguir excluyendo después de Finalizar muestreo? Análisis RETROSPECTIVO.

    python gui_replay/analizar_recuperacion.py

Mide, en los 30 muestreos de LAB025–027, el exceso de caudal tras la primera
lectura normal (la pulsación simulada de Finalizar) respecto del nivel 15–25 min
después. Lo compara con la misma cuenta en momentos sin intervención del mismo
lote. Escribe `recuperacion.csv` y `recuperacion.png` en `resultados_muestreos/`.
"""
import json
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.path[:0] = [str(AQUI), str(RAIZ / "src")]

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import armar_paquete
from fermentacion import datos, perturbaciones_co2 as pert
from fermentacion.datos import cargar_config

SALIDA = AQUI / "resultados_muestreos"
OPCIONES = [0., .5, 1., 1.5, 2., 3., 5.]            # minutos de recuperación
HASTA_S, NIVEL_S, UMBRAL = 600., (900., 1500.), 5.  # cola analizada, nivel de referencia, SCCM


def main():
    cfg = cargar_config(RAIZ, "datos_lab025_027.json")
    cc = cargar_config(RAIZ, "datos_validacion.json")["co2_ventanas"]
    factor = datos._factor_masa_co2(cc, cargar_config(RAIZ, "co2_instrument.json")) / cfg["modelo"]["volumen_L"]
    raiz_R = np.sqrt(cargar_config(RAIZ, "ekf.json")["R"]) / factor          # SCCM en la media de 30 min
    co2 = pert.leer_co2(RAIZ, cfg)
    series = {f: ((g.hora - g.hora[0]).dt.total_seconds().to_numpy(), g.flow_sccm.to_numpy(float), g.hora[0])
              for f, g in co2.items()}
    deteccion = cargar_config(RAIZ, armar_paquete.DETECCION)["deteccion"]
    episodios = pert.caracterizar(co2, pert.eventos_registrados(RAIZ), deteccion)
    simulados = armar_paquete.muestreos_simulados(tipos=["muestreo"])

    def cola(f, t):
        s, q, _ = series[f]
        nivel = q[(s > t + NIVEL_S[0]) & (s <= t + NIVEL_S[1])].mean()
        m = (s > t) & (s <= t + HASTA_S)
        x, y, dt = s[m] - t, q[m] - nivel, np.diff(np.r_[t, s[m]])
        sesgo = [(y * dt)[x > 60. * r].sum() / (3600. * cc["ventana_h"]) / raiz_R for r in OPCIONES]
        medio_minuto = [y[(x > 30. * k) & (x <= 30. * k + 30.)].mean() for k in range(12)]
        return sesgo, medio_minuto

    azar, reales, controles = np.random.default_rng(0), [], []
    for e in simulados.itertuples():
        s, _, origen = series[e.fermentador]
        t = (e.fin_simulado - origen).total_seconds()
        if t + NIVEL_S[1] > s[-1]:
            continue
        reales.append(cola(e.fermentador, t))
        propios = episodios.loc[episodios.fermentador.eq(e.fermentador)]
        a, b = ((propios[c] - origen).dt.total_seconds().to_numpy() for c in ("inicio", "fin"))
        for _ in range(40):                                  # sin episodios 45 min antes ni 25 después
            x = t + azar.uniform(3600., 18000.) * azar.choice([-1, 1])
            if 900. < x < s[-1] - 1600. and not np.any((a < x + 1500.) & (b > x - 2700.)):
                controles.append(cola(e.fermentador, x))
    sesgo, medio = (np.array([r[i] for r in reales]) for i in (0, 1))
    sesgo_c, medio_c = (np.array([r[i] for r in controles]) for i in (0, 1))
    tabla = pd.DataFrame(dict(
        recuperacion_min=OPCIONES, sesgo_mediano=np.median(sesgo, 0), sesgo_p90=np.percentile(sesgo, 90, 0),
        control_p90=np.percentile(sesgo_c, 90, 0), cobertura_que_cuesta_pct=100. * np.array(OPCIONES) / 30.))
    sobre = pd.DataFrame(dict(desde_s=30 * np.arange(12), exceso_mediano_SCCM=np.median(medio, 0),
                              muestreos_sobre_5_SCCM=(medio > UMBRAL).sum(0),
                              esperado_sin_muestreo=len(medio) * (medio_c > UMBRAL).mean(0)))
    SALIDA.mkdir(exist_ok=True)
    tabla.to_csv(SALIDA / "recuperacion.csv", index=False, float_format="%.4g")
    sobre.to_csv(SALIDA / "exceso_por_medio_minuto.csv", index=False, float_format="%.4g")
    print(f"{len(sesgo)} muestreos, {len(sesgo_c)} controles; sesgo de la media de 30 min en √R = {raiz_R:.2f} SCCM")
    print(tabla.round(3).to_string(index=False), "\n", sobre.round(2).to_string(index=False))

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
                         "axes.edgecolor": "#c2c2c2", "axes.axisbelow": True, "legend.frameon": False})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
    x = sobre.desde_s / 60. + .25
    adoptada = json.loads((AQUI / "muestreo.json").read_text(encoding="utf-8"))["recuperacion_min"]
    a1.bar(x, sobre.muestreos_sobre_5_SCCM, width=.44, color="#E69F00", label="Tras Finalizar muestreo")
    a1.plot(x, sobre.esperado_sin_muestreo, color="#737373", marker="o", ms=4, label="Esperado sin muestreo")
    a1.set(xlabel="Minutos desde Finalizar muestreo (simulado)", ylabel=f"Muestreos de {len(sesgo)}",
           title=f"Muestreos con más de {UMBRAL:g} SCCM de exceso")
    a2.plot(OPCIONES, tabla.sesgo_mediano, color="#0072B2", marker="o", label="Mediana de los muestreos")
    a2.plot(OPCIONES, tabla.sesgo_p90, color="#E69F00", marker="s", label="Percentil 90 de los muestreos")
    a2.plot(OPCIONES, tabla.control_p90, color="#737373", ls="--", label="Percentil 90 sin muestreo")
    a2.set(xlabel="Recuperación excluida [min]", ylabel="Sesgo que queda [√R]", title="Sesgo en la media de 30 min", ylim=(0, None))
    for ax in (a1, a2):
        ax.axvline(adoptada, color="#191919", lw=1, ls=":")
        ax.grid(axis="y", color="#e7e7e7")
        ax.legend()
    fig.savefig(SALIDA / "recuperacion.png", dpi=130)


if __name__ == "__main__":
    main()
