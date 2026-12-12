"""Mide el EKF vigente y compara sus salidas con una referencia guardada.

Ejecutar desde la raiz con el Python del entorno fermentation. No recalibra,
no modifica configuraciones y no ejecuta notebooks. Los NPZ de referencia
quedan en tmp/; el resumen JSON y los perfiles, en results/perfil_ekf/.
"""
from __future__ import annotations

import argparse
import cProfile
import hashlib
import json
import os
from pathlib import Path
import platform
import pstats
import sys
import time

sys.dont_write_bytecode = True
RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "src"))

import numpy as np
import scipy

from fermentacion import ekf, gas, modelo
from fermentacion.datos import cargar_config, lotes_validacion


def huellas():
    rutas = [*sorted((RAIZ / "configs").glob("*.json")),
             *(RAIZ / "src/fermentacion" / n for n in ("ekf.py", "modelo.py", "gas.py"))]
    return {str(p.relative_to(RAIZ)): hashlib.sha256(p.read_bytes()).hexdigest() for p in rutas}


def guardar_resultado(ruta, resultado):
    np.savez_compressed(ruta, estados=resultado.estados.to_numpy(float),
                        tiempos=resultado.estados.index.to_numpy(float),
                        ventanas=resultado.ventanas.to_numpy(float),
                        fines=resultado.ventanas.index.to_numpy(float),
                        columnas_estados=resultado.estados.columns.to_numpy(str),
                        columnas_ventanas=resultado.ventanas.columns.to_numpy(str))


def comparar(ruta, resultado):
    actual = {"estados": resultado.estados.to_numpy(float),
              "tiempos": resultado.estados.index.to_numpy(float),
              "ventanas": resultado.ventanas.to_numpy(float),
              "fines": resultado.ventanas.index.to_numpy(float),
              "columnas_estados": resultado.estados.columns.to_numpy(str),
              "columnas_ventanas": resultado.ventanas.columns.to_numpy(str)}
    diferencias = {}
    with np.load(ruta) as referencia:
        for nombre, valores in actual.items():
            esperado = referencia[nombre]
            np.testing.assert_array_equal(valores, esperado, err_msg=nombre)
            if nombre in ("estados", "ventanas"):
                finitos = np.isfinite(valores) & np.isfinite(esperado)
                diferencias[nombre] = float(np.max(np.abs(valores[finitos] - esperado[finitos])))
    return {"iguales_exactamente": True, "diferencias_maximas": diferencias}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lotes", nargs="+", default=["LAB019", "LAB024"])
    parser.add_argument("--etiqueta", required=True)
    parser.add_argument("--referencia", help="Etiqueta de una medicion previa para igualdad exacta")
    parser.add_argument("--perfil", action="store_true", help="cProfile; su tiempo incluye instrumentacion")
    parser.add_argument("--repeticiones", type=int, default=1)
    parser.add_argument("--horizonte", type=float, help="Limita la medicion a este tiempo del lote [h]")
    args = parser.parse_args()
    if Path(sys.prefix).name.lower() != "fermentation":
        raise RuntimeError(f"Se requiere el entorno fermentation, recibido: {sys.executable}")
    salida = RAIZ / "results/perfil_ekf"
    referencias = RAIZ / "tmp/perfil_ekf"
    salida.mkdir(parents=True, exist_ok=True)
    referencias.mkdir(parents=True, exist_ok=True)
    configuracion = cargar_config(RAIZ, "d_theta.json")
    parametros = RAIZ / configuracion["parametros"]
    theta, regla = modelo.cargar_parametros(parametros)
    gases = gas.cargar_gas(parametros)
    config = ekf.cargar_configuracion(RAIZ / "configs/ekf.json", parametros)
    informe = dict(etiqueta=args.etiqueta, python=sys.executable, version_python=sys.version,
                   numpy=np.__version__, scipy=scipy.__version__, plataforma=platform.platform(),
                   cpu_logicos=os.cpu_count(), paso_h=config.paso_h, ventana_h=config.ventana_h,
                   k_q=config.k_q, R=config.R, tolerancias=config.tolerancias,
                   parametros_ruido=list(config.parametros_ruido), huellas=huellas(), mediciones=[])
    try:
        from threadpoolctl import threadpool_info
        informe["bibliotecas_hilos"] = threadpool_info()
    except ImportError:
        pass
    inicio = time.perf_counter()
    lotes = lotes_validacion(RAIZ)
    if any(lab not in lotes for lab in args.lotes):
        from fermentacion.datos_lab025_027 import lotes_lab025_027
        lotes.update(lotes_lab025_027(RAIZ, validacion=lotes))
    informe["preparacion_s"] = time.perf_counter() - inicio
    print(f"Preparacion: {informe['preparacion_s']:.2f} s; {sys.executable}", flush=True)
    for lab in args.lotes:
        lv = lotes[lab]
        horizonte = min(lv.horizonte, args.horizonte) if args.horizonte is not None else lv.horizonte
        for repeticion in range(args.repeticiones):
            perfil = cProfile.Profile() if args.perfil else None
            print(f"Inicio {lab} ({repeticion + 1}/{args.repeticiones}), horizonte {horizonte:g} h", flush=True)
            inicio = time.perf_counter()
            if perfil:
                perfil.enable()
            resultado = ekf.filtrar(lv.lote, lv.ventanas_co2, horizonte, theta, gases, config, regla)
            if perfil:
                perfil.disable()
            segundos = time.perf_counter() - inicio
            medicion = dict(lote=lab, repeticion=repeticion + 1, segundos=segundos,
                            instrumentado=bool(perfil), filas=len(resultado.estados),
                            ventanas_asimiladas=int(resultado.ventanas.asimilada.sum()),
                            nis_medio=ekf.nis_medio(resultado)[0])
            if args.referencia:
                medicion["comparacion"] = comparar(referencias / f"{args.referencia}_{lab}.npz", resultado)
            if repeticion == 0:
                guardar_resultado(referencias / f"{args.etiqueta}_{lab}.npz", resultado)
            if perfil:
                nombre = salida / f"{args.etiqueta}_{lab}_{repeticion + 1}"
                perfil.dump_stats(str(nombre.with_suffix(".prof")))
                with nombre.with_suffix(".txt").open("w", encoding="utf-8") as archivo:
                    pstats.Stats(perfil, stream=archivo).strip_dirs().sort_stats("cumulative").print_stats(55)
                estadisticas = pstats.Stats(perfil)
                medicion["funciones"] = [dict(archivo=k[0], linea=k[1], funcion=k[2],
                                               llamadas=v[1], tiempo_propio_s=v[2], acumulado_s=v[3])
                                         for k, v in sorted(estadisticas.stats.items(),
                                                            key=lambda par: par[1][3], reverse=True)[:70]]
            informe["mediciones"].append(medicion)
            (salida / f"{args.etiqueta}.json").write_text(json.dumps(informe, indent=2, ensure_ascii=False), encoding="utf-8")
            print(json.dumps(medicion | {"funciones": "ver archivo"} if perfil else medicion, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
