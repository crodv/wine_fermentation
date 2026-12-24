"""Valida el replay con mediana en los lotes completos LAB025–027.

    python gui_replay_median/validar.py

1. Histórica: el replay completo (lector de CSV, procesos del EKF y respaldos en
   disco), con nutrición directa y sin extracciones, frente a
   `replay_mediana.ejecutar` con el motor de `gui_replay`, que es lo que ejecutan
   los notebooks. Con el k_Q resintonizado y con el original.
2. Escenario de prueba: nutrición líquida a la hora histórica y extracciones
   supuestas (`RETIROS`; no ocurrieron en estos lotes). Se corre de una vez, y
   también en otro proceso terminado a la fuerza varias veces y recuperado desde
   sus archivos. Las dos corridas deben ser idénticas.

Se corre en el PC, desde la raíz del repositorio. Tarda unos 10 min y escribe
`gui_replay_median/resultados/VALIDACION.md`. No abre la GUI.
"""
import argparse
import csv
import json
import random
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.dont_write_bytecode = True
sys.path[:0] = [str(AQUI), str(RAIZ / "src")]
sys.path.append(str(RAIZ))
import iniciar_replay

iniciar_replay.preparar_entorno()

import numpy as np

import armar_paquete
import balance
import replay
import respaldos
from ekf_mediana import cargar_variante
from operacion import Operacion, ultima_hora

DIAGNOSTICO = dict(co2_medido="medido", co2_predicho="predicho", co2_sin_ekf="sin_ekf", innovacion="innovacion", S="S",
                   NIS="NIS", valida="valida", asimilada="asimilada", lecturas="lecturas")


# Horas del lote y mL. En F2, dos retiros de la misma ventana que la nutrición y uno en un cierre exacto.
RETIROS = dict(F1=[(39.4, 50.), (63.2, 50.), (87.75, 50.), (112.1, 50.)], F2=[(88.6, 50.), (88.95, 25.), (120., 50.)], F3=[])


def configuracion(variante):
    return dict(carpeta_configs=RAIZ / "configs", parametros=armar_paquete.parametros_calibracion().name,
                ruta_variante=variante)


def correr(carpeta, variante, horas=None):
    """El replay a velocidad máxima y sin pantalla. Si la carpeta tiene una sesión, la recupera.

    Con un archivo `escenario` en la carpeta usa nutrición líquida y los `RETIROS`."""
    from gestor_ekf import GestorEKF

    carpeta = Path(carpeta)
    experimentos = json.loads((carpeta / "experimentos.json").read_text(encoding="utf-8"))
    fuente = iniciar_replay.abrir_fuente(armar_paquete.carpeta_respaldos(), experimentos)
    configs = configuracion(variante)
    ajustes_nutricion, receta = balance.cargar_nutricion(RAIZ / "configs", AQUI / "configs/nutricion.json")
    retiros = []
    if (carpeta / "escenario").exists():
        ajustes_nutricion["modalidad"] = balance.LIQUIDA
        retiros = sorted((replay.a_segundos(datetime.fromisoformat(experimentos[f]["inoculacion"])) + round(3600. * h), f, mL)
                         for f, lista in RETIROS.items() for h, mL in lista)
    archivos, documentos = respaldos.Respaldos(carpeta), respaldos.leer_estados(carpeta)
    inicio = datetime.fromisoformat(next(iter(experimentos.values()))["inoculacion"])
    reloj = replay.Reloj(inicio, inicio + replay.dt.timedelta(
        hours=horas or max(e["horizonte_h"] for e in experimentos.values())), None)
    if documentos:
        reloj.t = max([respaldos.leer_sesion(carpeta)["reloj_s"], *map(ultima_hora, documentos)])
    gestor = GestorEKF(experimentos, configs)
    try:
        op = Operacion(experimentos, fuente, gestor, archivos, *cargar_variante(**configs), configs["parametros"],
                       (ajustes_nutricion, receta), 9)
        if documentos:
            for d in documentos:
                op.recuperar(d, reloj.t)
        else:
            for f, e in experimentos.items():
                op.registrar(f, e["lab"], replay.a_segundos(datetime.fromisoformat(e["inoculacion"])), e["volumen_L"],
                             e["iniciales"], reloj.t)
        while not reloj.terminado or op.pendientes():
            op.recibir(reloj.t)
            if gestor.errores:
                raise RuntimeError("\n".join(gestor.errores.values()))
            if not reloj.terminado and not gestor.iniciando and op.pendientes() <= 2:
                reloj.avanzar(0.)
                hechos = {(f, e["s"]) for f, x in op.actuales.items() for e in x.eventos}
                ahora = [r for r in retiros if (r[1], r[0]) not in hechos and r[0] <= reloj.t][:1]
                reloj.t = min([reloj.t, *(s for s, *_ in ahora)])        # el reloj para en cada retiro
                op.alimentar(reloj.t)
                for s, f, mL in ahora:
                    op.extraer(f, mL, s)
                archivos.guardar_sesion(dict(reloj_s=reloj.t))
            else:
                time.sleep(.01)
        op.recibir(reloj.t)
    finally:
        gestor.cerrar()
        archivos.cerrar()


def referencia(tarea):
    """Lo que calcula el notebook para un lote: su lector, su mediana y su motor."""
    from fermentacion import replay_mediana
    from gui_replay.ekf_en_linea import EKFEnLinea

    registro, variante = tarea
    ajustes, mediana = cargar_variante(**configuracion(variante))
    return replay_mediana.ejecutar(EKFEnLinea, ajustes, registro, mediana.minutos, mediana.hueco_min)


def filas(carpeta):
    with open(Path(carpeta) / "Backup/backup_global_ekf.csv", encoding="utf-8", newline="") as f:
        return sorted(csv.DictReader(f), key=lambda x: (x["lote"], int(x["cierre"])))


def mayor_diferencia(propias, esperado):
    """Mayor diferencia absoluta entre el CSV y el resultado del notebook, en todas sus columnas."""
    assert [float(x["t_h"]) for x in propias] == list(esperado.estados.index), "los cierres no coinciden"
    columnas = {c: esperado.estados[c] for c in esperado.estados if c in propias[0]}
    columnas |= {mia: esperado.ventanas[suya] for mia, suya in DIAGNOSTICO.items()}
    mayor = 0.
    for c, v in columnas.items():
        real = np.array([float(x[c]) for x in propias])
        referencia = v.to_numpy(float)
        # Un hueco esperado no debe ocultar diferencias en el resto de la columna.
        if (np.isinf(real).any() or np.isinf(referencia).any()
                or not np.array_equal(np.isnan(real), np.isnan(referencia))):
            raise ValueError(f"Datos ausentes o no finitos incompatibles en {c}")
        usar = np.isfinite(real)
        mayor = max(mayor, np.max(np.abs(real[usar] - referencia[usar]), initial=0.))
    return len(columnas), mayor


def lanzar(carpeta, variante):
    return subprocess.Popen([sys.executable, __file__, "--correr", str(carpeta), str(variante)])


def esperar(proceso):
    if proceso.wait():
        raise RuntimeError(f"La corrida terminó con código {proceso.returncode}")


def interrumpir(carpeta, variante, cortes, semilla=1):
    """Termina el proceso a la fuerza `cortes` veces, en momentos al azar, y lo deja acabar."""
    azar, hechos, ruta = random.Random(semilla), [], carpeta / "Backup/backup_global_ekf.csv"
    contar = lambda: len(ruta.read_bytes().splitlines()) if ruta.exists() else 0
    for _ in range(cortes):
        proceso, meta = lanzar(carpeta, variante), contar() + azar.randint(100, 260)
        while proceso.poll() is None and contar() < meta:
            time.sleep(azar.uniform(.01, .2))
        if proceso.poll() is not None:
            break
        proceso.kill()                      # sin aviso: nada alcanza a cerrarse
        proceso.wait()
        hechos.append(contar() - 1)
    esperar(lanzar(carpeta, variante))
    return hechos


def eventos(carpeta):
    with open(Path(carpeta) / "Backup/backup_global_eventos.csv", encoding="utf-8", newline="") as f:
        return [tuple(e.values()) for e in csv.DictReader(f)]


def comparar_dilucion(carpeta, variante, horas=None):
    """Compara desde el mismo cierre previo, cambiando solo el volumen de solución.

    La señal grabada sigue siendo la histórica en las dos ramas. No compara con
    una fermentación que haya recibido solución líquida en el laboratorio.
    """
    from ekf_mediana import EKFConMediana

    experimentos = armar_paquete.experimentos_replay()
    fuente = iniciar_replay.abrir_fuente(carpeta, experimentos)
    ajustes, mediana = cargar_variante(**configuracion(variante))
    directa, receta = balance.cargar_nutricion(RAIZ / "configs", AQUI / "configs/nutricion.json")
    ancho = ajustes.config.ventana_h
    for f, info in experimentos.items():
        t0 = replay.a_segundos(datetime.fromisoformat(info["inoculacion"]))
        fin = info["horizonte_h"]
        [s] = fuente.nutriciones(f, t0, t0 + 3600 * fin)
        previo = np.floor((s - t0) / (3600 * ancho)) * ancho
        if horas is not None:
            fin = min(fin, previo + horas)

        def tramo(desde, hasta):
            c = fuente.co2(f, desde, hasta)
            t = fuente.temperatura(f, desde, hasta)
            return (c["s"] - t0, c["flow_sccm"]), (t["s"] - t0, t["T"])

        base = EKFConMediana(info, ajustes, mediana)
        corte = t0 + 3600 * previo
        for _ in base.procesar(previo, *tramo(t0 - 1., corte)):
            pass
        estado = base.estado()
        entradas = tramo(corte, t0 + 3600 * fin)
        ramas = []
        for modo in (balance.DIRECTA, balance.LIQUIDA):
            motor = EKFConMediana(info, ajustes, mediana)
            motor.restaurar(estado)
            evento = balance.nutricion(s, dict(directa, modalidad=modo), receta)
            lista = balance.ordenar(info["volumen_L"], t0, [evento])
            ramas.append(list(motor.procesar(fin, *entradas, lista)))
        a, b = ramas
        assert a and [r["t_h"] for r in a] == [r["t_h"] for r in b]
        print(f"{info['lab']} | {directa['volumen_mL']:g} mL | primer cierre {a[0]['t_h']:g} h | "
              f"YAN directo/líquido {1000*a[0]['N']:.2f}/{1000*b[0]['N']:.2f} mg N/L")
        for clave in ("GF", "GF_sin_ekf", "X", "N", "E", "Cd", "co2_predicho"):
            cambios = np.array([y[clave] - x[clave] for x, y in zip(a, b)])
            if not np.isfinite(cambios).all():
                raise ValueError(f"{info['lab']} {clave} sin valor finito")
            i = np.argmax(np.abs(cambios))
            print(f"  {clave}: mayor diferencia {cambios[i]:+.5g} a las {a[i]['t_h']:g} h", flush=True)


def main():
    from fermentacion import datos, replay_mediana
    from fermentacion.datos_lab025_027 import lotes_lab025_027

    inicio, historicos = time.perf_counter(), []
    coincide = True
    experimentos = armar_paquete.experimentos_replay()
    labs = [e["lab"] for e in experimentos.values()]
    lotes = datos.lotes_validacion(RAIZ)
    lotes.update(lotes_lab025_027(RAIZ, validacion=lotes))
    registros = replay_mediana.registros(RAIZ, lotes)
    propio = json.loads((AQUI / "configs/ekf_mediana.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory() as temporal, ProcessPoolExecutor(6) as grupo:
        temporal, variantes = Path(temporal), {}
        for nombre, k_q in (("resintonizado", propio["k_Q"]), ("original", None)):
            variantes[nombre] = temporal / f"{nombre}.json"
            variantes[nombre].write_text(json.dumps({**propio, "k_Q": k_q}), encoding="utf-8")
        carpetas = {n: temporal / n for n in (*variantes, "escenario", "cortada")}
        for nombre, carpeta in carpetas.items():
            carpeta.mkdir()
            (carpeta / "experimentos.json").write_text(json.dumps(experimentos), encoding="utf-8")
            if nombre in ("escenario", "cortada"):
                (carpeta / "escenario").touch()

        for proceso in [lanzar(carpetas[n], v) for n, v in variantes.items()]:
            esperar(proceso)
        tareas = [(n, lab) for n in variantes for lab in labs]
        for (nombre, lab), esperado in zip(tareas, grupo.map(
                referencia, [(registros[lab], variantes[n]) for n, lab in tareas])):
            propias = [x for x in filas(carpetas[nombre]) if x["lote"] == lab]
            n, diferencia = mayor_diferencia(propias, esperado)
            coincide &= diferencia == 0.
            nis = np.mean([float(x["NIS"]) for x in propias if x["asimilada"] == "1"])
            k_q = cargar_variante(**configuracion(variantes[nombre]))[0].config.k_q
            historicos.append(f"| {lab} | {k_q:.4f} | {len(propias)} | {n} | {diferencia:.3g} | {nis:.4f} |")
            print(historicos[-1], flush=True)

        continua = lanzar(carpetas["escenario"], variantes["resintonizado"])
        cortes = interrumpir(carpetas["cortada"], variantes["resintonizado"], 5)
        esperar(continua)
        una, otra = carpetas["escenario"], carpetas["cortada"]
        iguales = filas(una) == filas(otra)
        documentos = respaldos.leer_estados(una)
        estados = documentos == respaldos.leer_estados(otra)
        volumen = lambda c: sorted(e for e in eventos(c) if e[5] in (balance.EXTRACCION, balance.NUTRICION))
        mismos = volumen(una) == volumen(otra)
        repetidos = len(eventos(otra)) - len(set(eventos(otra)))
        total = len(filas(otra))
    escenario = []
    for d in documentos:
        escenario += [f"| {d['lote']} | {e['t_h']:.2f} | {e['tipo']} | {e['volumen_mL']:g} | {e['volumen_antes_L']:.3f} | "
                      f"{e['volumen_despues_L']:.3f} | {1000 * e.get('n_g', 0.):.2f} |" for e in d["eventos"]]
    si = lambda x: "sí" if x else "NO"
    texto = "\n".join([
        "# Validación del replay con mediana", "",
        f"Generado por `validar.py` el {datetime.now():%Y-%m-%d %H:%M} en {(time.perf_counter() - inicio) / 60:.0f} min, "
        f"sobre el commit {armar_paquete.version()} y los archivos de trabajo.", "",
        "## Reproducción histórica frente al cálculo del notebook", "",
        "Nutrición directa y sin extracciones. Diferencia máxima entre `backup_global_ekf.csv` y "
        "`replay_mediana.ejecutar`, en todos los cierres.", "",
        "| Lote | k_Q | Cierres | Columnas | Diferencia máxima | NIS medio |", "|---|---|---|---|---|---|", *historicos, "",
        "## Escenario con volumen variable, interrumpido y recuperado", "",
        "Nutrición líquida de 100 mL a la hora histórica y extracciones supuestas, que no ocurrieron en estos lotes. "
        "Solo prueba el funcionamiento: el CO₂ grabado es de reactores que no se diluyeron.", "",
        "| Lote | Hora [h] | Evento | mL | V antes [L] | V después [L] | N [mg] |", "|---|---|---|---|---|---|---|", *escenario, "",
        f"Proceso terminado a la fuerza {len(cortes)} veces, con {', '.join(map(str, cortes))} filas ya escritas.", "",
        f"- Filas de `backup_global_ekf.csv` idénticas a la corrida continua: {si(iguales)} ({total}).",
        f"- Estado final idéntico, con covarianzas, volumen e historial de eventos: {si(estados)}.",
        f"- Extracciones y nutriciones idénticas en `backup_global_eventos.csv`: {si(mismos)}.",
        f"- Eventos repetidos: {repetidos}.", ""])
    (AQUI / "resultados").mkdir(exist_ok=True)
    (AQUI / "resultados/VALIDACION.md").write_text(texto, encoding="utf-8")
    print(texto)
    return 0 if coincide and iguales and estados and mismos and not repetidos and len(cortes) == 5 else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--correr", nargs=2, metavar=("CARPETA", "VARIANTE"), help=argparse.SUPPRESS)
    parser.add_argument("--dilucion", action="store_true", help="comparar nutrición directa y líquida sin extracciones")
    args = parser.parse_args()
    if args.dilucion:
        sys.exit(comparar_dilucion(armar_paquete.carpeta_respaldos(), AQUI / "configs/ekf_mediana.json"))
    sys.exit(correr(*args.correr) if args.correr else main())
