"""Inicia el replay con mediana causal del CO₂, con el EKF en línea.

    python iniciar_replay.py                    # GUI a x60; las fermentaciones se inician con su botón
    python iniciar_replay.py --automatico       # inicia LAB025–027 con sus condiciones reales
    python iniciar_replay.py --velocidad x300   # otra velocidad inicial
    python iniciar_replay.py --recuperar        # continúa la última sesión sin preguntar
    python iniciar_replay.py --nueva            # sesión nueva sin preguntar
    python iniciar_replay.py --medir 12         # sin GUI: mide el EKF en 12 h de lote

Si quedaron fermentaciones abiertas, pregunta si recuperarlas. Se ejecuta desde
la carpeta autónoma que genera `armar_paquete.py`.
"""
import argparse
import json
import os
import sys
import time
from datetime import datetime, timedelta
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


def abrir_fuente(carpeta, experimentos):
    """CSV de los sensores más la hora de las nutriciones de cada experimento."""
    import replay

    nutriciones = {f: [replay.a_segundos(datetime.fromisoformat(n["hora"])) for n in e["nutriciones"]]
                   for f, e in experimentos.items()}
    return replay.FuenteCSV(carpeta, nutriciones)


def medir(horas, experimentos, fuente, gestor):
    """Tiempo del EKF con los tres fermentadores a la vez y velocidad que soporta."""
    import replay

    segundos = {f: [] for f in experimentos}
    print(f"Midiendo {horas:g} h de cada lote, tres procesos a la vez…", flush=True)
    while gestor.iniciando:
        gestor.recoger()
        time.sleep(.05)
    inicio = time.perf_counter()
    for f, e in experimentos.items():
        t0 = replay.a_segundos(datetime.fromisoformat(e["inoculacion"]))
        co2, temp = (leer(f, t0 - 1., t0 + horas * 3600.) for leer in (fuente.co2, fuente.temperatura))
        gestor.iniciar(f, 1, dict(lab=e["lab"], inoculacion=e["inoculacion"], horizonte_h=float("inf"),
                                  volumen_L=e["volumen_L"], iniciales=e["iniciales"]))
        gestor.enviar(f, horas, (co2["s"] - t0, co2["flow_sccm"].astype(float)),
                      (temp["s"] - t0, temp["T"].astype(float)))
    while gestor.pendientes():
        for f, tipo, contenido in gestor.recoger():
            if tipo == "cierre":
                segundos[f].append(contenido[0]["segundos_calculo"])
        time.sleep(.02)
    total = time.perf_counter() - inicio
    if gestor.errores:
        print("\n".join(gestor.errores.values()))
        return 1
    for f, s in segundos.items():
        print(f"{f} {experimentos[f]['lab']}: {sum(s) / len(s):.2f} s por ventana (máximo {max(s):.2f} s)")
    ventanas = max(len(s) for s in segundos.values())
    print(f"Total: {total:.1f} s. Sin contar la pantalla, el EKF soporta hasta x{ventanas * 1800 / total:.0f}.")
    return 0


def elegir_sesion(args):
    """(carpeta, sesión, fermentaciones por recuperar, por cerrar), o None si se canceló."""
    from respaldos import descartar_sesion, sesion_recuperable

    encontrada = None if args.nueva or args.automatico else sesion_recuperable(CARPETA / "salidas")
    if encontrada:
        carpeta, sesion, abiertas = encontrada
        if args.recuperar:
            elegidas = [d["fermentador"] for d in abiertas]
        else:
            from dialogo_fermentacion import elegir_recuperacion
            elegidas = elegir_recuperacion(sesion, abiertas)
        if elegidas is None:
            return None
        if elegidas:
            return (carpeta, sesion, [d for d in abiertas if d["fermentador"] in elegidas],
                    [d for d in abiertas if d["fermentador"] not in elegidas])
        descartar_sesion(carpeta)
    elif args.recuperar:
        print("No hay fermentaciones por recuperar; se abre una sesión nueva.")
    return CARPETA / "salidas" / datetime.now().strftime("%Y-%m-%d_%H%M%S"), None, [], []


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--velocidad", help="x1, x2, x4, x6, x10, x60, x300, x600 o Máxima (x60 por omisión)")
    parser.add_argument("--medir", type=float, metavar="HORAS", help="solo medir el EKF, sin abrir la GUI")
    modo = parser.add_mutually_exclusive_group()
    modo.add_argument("--automatico", action="store_true", help="iniciar LAB025–027 con sus condiciones reales")
    modo.add_argument("--recuperar", action="store_true", help="continuar la última sesión sin preguntar")
    modo.add_argument("--nueva", action="store_true", help="abrir una sesión nueva sin preguntar")
    args = parser.parse_args()
    preparar_entorno()

    if not (CARPETA / "datos/lotes_replay.json").exists():
        sys.exit("Faltan los datos. Ejecuta el replay desde la carpeta que genera armar_paquete.py.")
    import balance
    import replay
    from ekf_mediana import cargar_variante
    from gestor_ekf import GestorEKF
    from respaldos import Respaldos, SesionEnUso, leer_estados

    if args.velocidad and args.velocidad not in replay.VELOCIDADES:
        parser.error(f"velocidad desconocida: {args.velocidad}. Opciones: {', '.join(replay.VELOCIDADES)}")
    datos = json.loads((CARPETA / "datos/lotes_replay.json").read_text(encoding="utf-8"))
    experimentos = datos["experimentos"]
    configs = dict(carpeta_configs=CARPETA / "configs", parametros=datos["parametros"])

    if args.medir:
        gestor = GestorEKF(experimentos, configs)
        try:
            return medir(args.medir, experimentos, abrir_fuente(CARPETA / "datos", experimentos), gestor)
        finally:
            gestor.cerrar()

    elegida = elegir_sesion(args)
    if elegida is None:
        return 0
    salida, sesion, recuperar, cerrar = elegida
    try:
        respaldos = Respaldos(salida)
    except SesionEnUso as e:
        sys.exit(str(e))
    print("Leyendo los CSV…", flush=True)
    fuente = abrir_fuente(CARPETA / "datos", experimentos)
    ajustes, mediana = cargar_variante(**configs)
    nutricion = balance.cargar_nutricion(CARPETA / "configs")
    gestor = GestorEKF(experimentos, configs, ajustes.config.ventana_h)
    try:
        # La GUI crea ./Backup y ./Proceso donde corre: aquí nunca son los del tablero.
        os.chdir(salida)
        from operacion import ultima_hora
        from panel_replay import AppReplay

        inoculacion = [datetime.fromisoformat(e["inoculacion"]) for e in experimentos.values()]
        fin = [t + timedelta(hours=e["horizonte_h"]) for t, e in zip(inoculacion, experimentos.values())]
        velocidad = replay.VELOCIDADES[args.velocidad or "x60"]
        if sesion and not args.velocidad and sesion["velocidad"] in replay.VELOCIDADES.values():
            velocidad = sesion["velocidad"]
        reloj = replay.Reloj(min(inoculacion), max(fin), velocidad)
        documentos = leer_estados(salida)
        if sesion:
            # La hora se anota cada pocos segundos: nunca volver antes de un cierre o evento ya guardado.
            reloj.t = min(max([sesion["reloj_s"], *map(ultima_hora, recuperar)]), reloj.fin)
        AppReplay(experimentos, fuente, reloj, gestor, respaldos, ajustes, mediana, datos["parametros"], nutricion,
                  max((d["corrida"] for d in documentos), default=0) + 1, recuperar, cerrar, args.automatico).mainloop()
        return 0
    finally:
        gestor.cerrar()


if __name__ == "__main__":
    sys.exit(main())
