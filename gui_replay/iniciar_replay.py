"""Inicia el replay de LAB025–027 en la GUI, con el EKF en línea.

    python iniciar_replay.py                    # GUI a x60
    python iniciar_replay.py --velocidad x300   # otra velocidad inicial
    python iniciar_replay.py --medir 12         # sin GUI: mide el EKF en 12 h de lote

Se ejecuta desde la carpeta autónoma que genera `armar_paquete.py`.
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

CARPETA = Path(__file__).resolve().parent


def preparar_entorno():
    """Debe ocurrir antes de importar numpy y la GUI; los procesos del EKF lo heredan."""
    os.environ["SIMULADOR"] = "1"               # nunca mover relés ni bombas
    os.environ["SAMPLE_PERIOD_SEC"] = "10"      # período de los CSV de CO₂
    for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"                     # un núcleo por fermentador
    if str(CARPETA) not in sys.path:
        sys.path.insert(0, str(CARPETA))


def leer_muestreos():
    """(ajustes del botón, operador simulado con las pulsaciones deducidas de la señal)."""
    import csv
    from datetime import datetime

    import muestreos
    import replay

    programa = {}
    with open(CARPETA / "datos/muestreos_simulados.csv", encoding="utf-8", newline="") as archivo:
        for fila in csv.DictReader(archivo):
            for columna, tipo in (("inicio_simulado", muestreos.INICIO), ("fin_simulado", muestreos.FIN)):
                segundo = replay.a_segundos(datetime.fromisoformat(fila[columna]))
                programa.setdefault(fila["fermentador"], []).append((segundo, tipo))
    return muestreos.cargar_ajustes(CARPETA / "muestreo.json"), muestreos.OperadorSimulado(programa)


def medir(horas, datos, fuente, gestor):
    """Tiempo del EKF con los tres fermentadores a la vez y velocidad que soporta."""
    import replay
    from datetime import datetime

    lotes = datos["lotes"]
    segundos = {f: [] for f in lotes}
    print(f"Midiendo {horas:g} h de cada lote, tres procesos a la vez…", flush=True)
    while len(gestor.listos) < len(lotes) and not gestor.errores:
        gestor.recoger()
        time.sleep(.05)
    inicio = time.perf_counter()
    for f, info in lotes.items():
        t0 = replay.a_segundos(datetime.fromisoformat(info["inoculacion"]))
        co2, temp = (leer(f, t0 - 6 * 3600., t0 + horas * 3600.) for leer in (fuente.co2, fuente.temperatura))
        gestor.enviar(f, horas, (co2["s"] - t0, co2["flow_sccm"].astype(float)),
                      (temp["s"] - t0, temp["T"].astype(float)))
    while gestor.pendientes() and not gestor.errores:
        for f, r in gestor.recoger():
            segundos[f].append(r["ventana"]["segundos_calculo"])
        time.sleep(.02)
    total = time.perf_counter() - inicio
    if gestor.errores:
        print("\n".join(gestor.errores.values()))
        return 1
    for f, s in segundos.items():
        print(f"{f} {lotes[f]['lab']}: {sum(s) / len(s):.2f} s por ventana (máximo {max(s):.2f} s)")
    ventanas = max(len(s) for s in segundos.values())
    print(f"Total: {total:.1f} s. Sin contar la pantalla, el EKF soporta hasta x{ventanas * 1800 / total:.0f}.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--velocidad", default="x60", help="x1, x2, x4, x6, x10, x60, x300, x600 o Máxima")
    parser.add_argument("--medir", type=float, metavar="HORAS", help="solo medir el EKF, sin abrir la GUI")
    args = parser.parse_args()
    preparar_entorno()

    if not (CARPETA / "datos/lotes_replay.json").exists():
        sys.exit("Faltan los datos. Ejecuta el replay desde la carpeta que genera armar_paquete.py.")
    import replay
    from ekf_en_linea import GestorEKF

    if args.velocidad not in replay.VELOCIDADES:
        parser.error(f"velocidad desconocida: {args.velocidad}. Opciones: {', '.join(replay.VELOCIDADES)}")
    datos = json.loads((CARPETA / "datos/lotes_replay.json").read_text(encoding="utf-8"))
    print("Leyendo los CSV…", flush=True)
    fuente = replay.FuenteCSV(CARPETA / "datos")
    ajustes, operador = leer_muestreos()
    gestor = GestorEKF(datos["lotes"], CARPETA / "configs", datos["parametros"], muestreo=ajustes)
    try:
        if args.medir:
            return medir(args.medir, datos, fuente, gestor)
        from datetime import datetime, timedelta

        salida = CARPETA / "salidas" / datetime.now().strftime("%Y-%m-%d_%H%M%S")
        salida.mkdir(parents=True)
        # La GUI crea ./Backup y ./Proceso donde corre: aquí nunca son los del tablero.
        os.chdir(salida)
        from panel_replay import AppReplay

        inoculacion = [datetime.fromisoformat(i["inoculacion"]) for i in datos["lotes"].values()]
        fin = [t + timedelta(hours=i["horizonte_h"]) for t, i in zip(inoculacion, datos["lotes"].values())]
        reloj = replay.Reloj(min(inoculacion), max(fin), replay.VELOCIDADES[args.velocidad])
        AppReplay(datos["lotes"], fuente, reloj, gestor, salida, ajustes, operador).mainloop()
        return 0
    finally:
        gestor.cerrar()


if __name__ == "__main__":
    sys.exit(main())
