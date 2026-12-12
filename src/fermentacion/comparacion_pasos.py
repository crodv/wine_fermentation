"""Orquestacion del EKF vigente: cache por entradas/codigo y sintonia por paso.

No contiene ecuaciones del modelo ni del filtro. Solo llama a ekf.filtrar.
Los pickle son resultados locales generados aqui; no cargar caches ajenas.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import hashlib
import os
from pathlib import Path
import pickle
import sys
import time

import numpy as np
import scipy

from . import ekf


def firma_codigo_ekf(raiz):
    """Firma del codigo numerico; los datos preparados ya estan en las entradas.

    Agregar un analisis independiente no invalida una corrida del EKF vigente.
    Cambios en el modelo, gas, filtro o entorno numerico si la invalidan.
    """
    carpeta = Path(raiz) / 'src/fermentacion'
    codigo = b''.join((carpeta / n).read_bytes() for n in ('ekf.py', 'gas.py', 'modelo.py'))
    entorno = repr((sys.version, np.__version__, scipy.__version__)).encode()
    return hashlib.sha256(codigo + entorno).digest()


def sintonizar(evaluar, inicial, objetivo, tolerancia, max_iteraciones, max_expansiones, factor):
    """Busca NIS objetivo en log k. Siempre verifica el valor devuelto."""
    historial = {}

    def medir(k):
        k = float(k)
        if k not in historial:
            historial[k] = float(evaluar(k))
        if not np.isfinite(historial[k]) or historial[k] <= 0:
            raise ValueError("NIS no positivo o no finito")
        return historial[k]

    def cerca(y):
        return abs(y / objetivo - 1) <= tolerancia

    y = medir(inicial)
    if cerca(y):
        return float(inicial), historial
    lo = hi = float(inicial)
    for _ in range(max_expansiones):
        if y > objetivo:
            hi *= factor
            candidato = hi
        else:
            lo /= factor
            candidato = lo
        y = medir(candidato)
        if cerca(y):
            return candidato, historial
        if medir(lo) >= objetivo >= medir(hi):
            break
    else:
        raise RuntimeError("No se encontro un bracket de k_Q; revisar el historial/cache")
    for _ in range(max_iteraciones):
        yl, yh = medir(lo), medir(hi)
        if not yl > yh:
            raise RuntimeError("La respuesta local de NIS no es decreciente")
        fraccion = np.clip(np.log(yl / objetivo) / np.log(yl / yh), .15, .85)
        k = float(np.exp(np.log(lo) + fraccion * np.log(hi / lo)))
        y = medir(k)
        if cerca(y):
            return k, historial
        if y > objetivo:
            lo = k
        else:
            hi = k
    raise RuntimeError("La sintonia no alcanzo la tolerancia; no se acepta un k sin verificar")


def _trabajo(lote, ventanas, horizonte, theta, gases, config, regla):
    inicio = time.perf_counter()
    resultado = ekf.filtrar(lote, ventanas, horizonte, theta, gases, config, regla)
    return resultado, time.perf_counter() - inicio


class Corridas:
    def __init__(self, raiz, trabajos, theta, gases, config, regla, carpeta, procesos):
        self.trabajos, self.theta, self.gases = trabajos, theta, gases
        self.config, self.regla, self.procesos = config, regla, procesos
        self.carpeta = Path(raiz) / carpeta
        self.carpeta.mkdir(parents=True, exist_ok=True)
        self.codigo = firma_codigo_ekf(raiz)
        self.resultados, self.registro = {}, []

    def obtener(self, pedidos):
        """pedidos: secuencia (paso_min, k_Q, lote). Guarda cada corrida al terminar."""
        pendientes = {}
        for paso, k, lab in dict.fromkeys(pedidos):
            clave = (float(paso), float(k), lab)
            if clave in self.resultados:
                continue
            config = replace(self.config, paso_h=float(paso) / 60, k_q=float(k))
            args = (*self.trabajos[lab], self.theta, self.gases, config, self.regla)
            firma = hashlib.sha256(self.codigo + pickle.dumps(args, protocol=5)).hexdigest()
            archivo = self.carpeta / (firma + '.pkl')
            if archivo.exists():
                with archivo.open('rb') as f:
                    resultado, segundos = pickle.load(f)
                self.resultados[clave] = resultado
                self.registro.append(dict(paso_min=paso, k_Q=k, lote=lab, segundos=segundos, cache=True))
            else:
                pendientes[clave] = (archivo, args)
        if pendientes:
            # Evita multiplicar hilos BLAS dentro de cada proceso hijo.
            anterior = {n: os.environ.get(n) for n in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS')}
            try:
                for n in anterior:
                    os.environ[n] = '1'
                with ProcessPoolExecutor(max_workers=min(self.procesos, len(pendientes))) as pool:
                    futuros = {pool.submit(_trabajo, *args): (clave, archivo)
                               for clave, (archivo, args) in pendientes.items()}
                    for futuro in as_completed(futuros):
                        clave, archivo = futuros[futuro]
                        resultado, segundos = futuro.result()
                        temporal = archivo.with_suffix('.tmp')
                        with temporal.open('wb') as f:
                            pickle.dump((resultado, segundos), f, protocol=5)
                        temporal.replace(archivo)
                        self.resultados[clave] = resultado
                        paso, k, lab = clave
                        self.registro.append(dict(paso_min=paso, k_Q=k, lote=lab, segundos=segundos, cache=False))
                        print(f'{lab}: paso {paso:g} min, k_Q={k:.5g}, {segundos:.1f} s', flush=True)
            finally:
                for n, valor in anterior.items():
                    if valor is None:
                        os.environ.pop(n, None)
                    else:
                        os.environ[n] = valor
        return {clave: self.resultados[clave] for clave in pedidos}

    def nis(self, paso, k, lotes):
        resultados = self.obtener([(paso, k, lab) for lab in lotes])
        return ekf.nis_medio(resultados.values())[0]
