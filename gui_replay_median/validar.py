"""Valida el replay con mediana en los lotes completos LAB025–027.

    python gui_replay_median/validar.py

1. Continua: el replay completo (lector de CSV, procesos del EKF y respaldos en
   disco) frente a `replay_mediana.ejecutar` con el motor de `gui_replay`, que es
   lo que ejecutan los notebooks. Con el k_Q resintonizado y con el original.
2. Interrumpida: el mismo replay en otro proceso, terminado a la fuerza varias
   veces y recuperado desde sus archivos, frente a la corrida continua.

Se corre en el PC, desde la raíz del repositorio. Tarda unos minutos y escribe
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
import replay
import respaldos
from ekf_mediana import cargar_variante
from operacion import Operacion

DIAGNOSTICO = dict(co2_medido="medido", co2_predicho="predicho", co2_sin_ekf="sin_ekf", innovacion="innovacion", S="S",
                   NIS="NIS", valida="valida", asimilada="asimilada", lecturas="lecturas")


def configuracion(variante):
    return dict(carpeta_configs=RAIZ / "configs", parametros=armar_paquete.parametros_calibracion().name,
                ruta_variante=variante)


def correr(carpeta, variante, horas=None):
    """El replay a velocidad máxima y sin pantalla. Si la carpeta tiene una sesión, la recupera."""
    from gestor_ekf import GestorEKF

    carpeta = Path(carpeta)
    experimentos = json.loads((carpeta / "experimentos.json").read_text(encoding="utf-8"))
    fuente = iniciar_replay.abrir_fuente(armar_paquete.carpeta_respaldos(), experimentos)
    configs = configuracion(variante)
    archivos, documentos = respaldos.Respaldos(carpeta), respaldos.leer_estados(carpeta)
    inicio = datetime.fromisoformat(next(iter(experimentos.values()))["inoculacion"])
    reloj = replay.Reloj(inicio, inicio + replay.dt.timedelta(
        hours=horas or max(e["horizonte_h"] for e in experimentos.values())), None)
    if documentos:
        reloj.t = max([respaldos.leer_sesion(carpeta)["reloj_s"],
                       *(replay.a_segundos(datetime.fromisoformat(d["actualizado"])) for d in documentos)])
    gestor = GestorEKF(experimentos, configs)
    try:
        op = Operacion(experimentos, fuente, gestor, archivos, *cargar_variante(**configs), configs["parametros"], 9)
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
                op.alimentar(reloj.avanzar(0.)[1])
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
    return len(columnas), max(np.max(np.abs(np.array([float(x[c]) for x in propias]) - v.to_numpy(float)))
                              for c, v in columnas.items())


def interrumpir(carpeta, variante, cortes, semilla=1):
    """Termina el proceso a la fuerza `cortes` veces, en momentos al azar, y lo deja acabar."""
    azar, orden, hechos = random.Random(semilla), [sys.executable, __file__, "--correr", str(carpeta), str(variante)], []
    ruta = carpeta / "Backup/backup_global_ekf.csv"
    contar = lambda: len(ruta.read_bytes().splitlines()) if ruta.exists() else 0
    for _ in range(cortes):
        proceso, meta = subprocess.Popen(orden), contar() + azar.randint(60, 220)
        while proceso.poll() is None and contar() < meta:
            time.sleep(azar.uniform(.01, .2))
        if proceso.poll() is not None:
            break
        proceso.kill()                      # sin aviso: nada alcanza a cerrarse
        proceso.wait()
        hechos.append(contar() - 1)
    subprocess.run(orden, check=True)
    return hechos


def main():
    from fermentacion import datos, replay_mediana
    from fermentacion.datos_lab025_027 import lotes_lab025_027

    inicio, lineas = time.perf_counter(), []
    experimentos = armar_paquete.experimentos_replay()
    lotes = datos.lotes_validacion(RAIZ)
    lotes.update(lotes_lab025_027(RAIZ, validacion=lotes))
    registros = replay_mediana.registros(RAIZ, lotes)
    propio = json.loads((AQUI / "configs/ekf_mediana.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory() as temporal, ProcessPoolExecutor(3) as grupo:
        temporal, carpetas = Path(temporal), {}
        for nombre, k_q in (("resintonizado", propio["k_Q"]), ("original", None)):
            variante = temporal / f"{nombre}.json"
            variante.write_text(json.dumps({**propio, "k_Q": k_q}), encoding="utf-8")
            valor = cargar_variante(**configuracion(variante))[0].config.k_q
            carpetas[nombre] = temporal / nombre
            carpetas[nombre].mkdir()
            (carpetas[nombre] / "experimentos.json").write_text(json.dumps(experimentos), encoding="utf-8")
            correr(carpetas[nombre], variante)
            labs = [e["lab"] for e in experimentos.values()]
            for lab, esperado in zip(labs, grupo.map(referencia, [(registros[lab], variante) for lab in labs])):
                propias = [x for x in filas(carpetas[nombre]) if x["lote"] == lab]
                n, diferencia = mayor_diferencia(propias, esperado)
                nis = np.mean([float(x["NIS"]) for x in propias if x["asimilada"] == "1"])
                lineas.append(f"| {lab} | {valor:.4f} | {len(propias)} | {n} | {diferencia:.3g} | {nis:.4f} |")
                print(lineas[-1], flush=True)
        cortada = temporal / "cortada"
        cortada.mkdir()
        (cortada / "experimentos.json").write_text(json.dumps(experimentos), encoding="utf-8")
        cortes = interrumpir(cortada, temporal / "resintonizado.json", 5)
        iguales = filas(cortada) == filas(carpetas["resintonizado"])
        estados = respaldos.leer_estados(cortada) == respaldos.leer_estados(carpetas["resintonizado"])
        with open(cortada / "Backup/backup_global_eventos.csv", encoding="utf-8", newline="") as f:
            eventos = [tuple(e.values()) for e in csv.DictReader(f)]
        repetidos = len(eventos) - len(set(eventos))
        total = len(filas(cortada))
    texto = "\n".join([
        "# Validación del replay con mediana", "",
        f"Generado por `validar.py` el {datetime.now():%Y-%m-%d %H:%M} en {(time.perf_counter() - inicio) / 60:.0f} min, "
        f"sobre el commit {armar_paquete.version()} y los archivos de trabajo.", "",
        "## Corrida continua frente al cálculo del notebook", "",
        "Diferencia máxima entre `backup_global_ekf.csv` y `replay_mediana.ejecutar`, en todos los cierres.", "",
        "| Lote | k_Q | Cierres | Columnas | Diferencia máxima | NIS medio |", "|---|---|---|---|---|---|", *lineas, "",
        "## Corrida interrumpida y recuperada", "",
        f"Proceso terminado a la fuerza {len(cortes)} veces, con {', '.join(map(str, cortes))} filas ya escritas.", "",
        f"- Filas de `backup_global_ekf.csv` idénticas a la corrida continua: {'sí' if iguales else 'NO'} ({total}).",
        f"- Estado final del EKF idéntico, incluidas las covarianzas: {'sí' if estados else 'NO'}.",
        f"- Eventos repetidos: {repetidos}.", ""])
    (AQUI / "resultados").mkdir(exist_ok=True)
    (AQUI / "resultados/VALIDACION.md").write_text(texto, encoding="utf-8")
    print(texto)
    return 0 if iguales and estados and not repetidos and len(cortes) == 5 else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--correr", nargs=2, metavar=("CARPETA", "VARIANTE"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    sys.exit(correr(*args.correr) if args.correr else main())
