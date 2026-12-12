"""Copia caches verificadas a la firma de codigo numerico (sin recalcular).

La firma anterior se conservo antes de agregar el experimento independiente.
Solo se permite esta migracion si los archivos numericos y las entradas siguen
identicos. No borra ni sobrescribe caches existentes con contenido distinto.
"""
import hashlib
import json
from pathlib import Path
import pickle
import shutil
import sys

sys.dont_write_bytecode = True
RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ/'src'))

import numpy as np
import scipy
from dataclasses import replace
from fermentacion import modelo, gas, ekf
from fermentacion.datos import cargar_config, lotes_validacion
from fermentacion.datos_lab025_027 import lotes_lab025_027
from fermentacion.comparacion_pasos import firma_codigo_ekf


def main():
    previo = json.loads((RAIZ/'tmp/firma_cache_pre_azucares.json').read_text(encoding='utf-8'))
    assert previo['entorno'] == [sys.version, np.__version__, scipy.__version__]
    for ruta, firma in previo['archivos'].items():
        if Path(ruta).name != 'comparacion_pasos.py':
            assert hashlib.sha256((RAIZ/ruta).read_bytes()).hexdigest() == firma, ruta
    anterior = bytes.fromhex(previo['firma_anterior'])
    actual = firma_codigo_ekf(RAIZ)
    c = cargar_config(RAIZ, 'ekf_comparacion_pasos.json')
    e = cargar_config(RAIZ, 'ekf.json')
    p = RAIZ/cargar_config(RAIZ, c['parametros_desde'])['parametros']
    theta, regla = modelo.cargar_parametros(p)
    gp = gas.cargar_gas(p)
    cfg = ekf.cargar_configuracion(RAIZ/'configs/ekf.json', p)
    val = lotes_validacion(RAIZ)
    val.update(lotes_lab025_027(RAIZ, validacion=val))
    labs = sorted(e['sintonia_k_Q']['lotes'] + e['sintonia_k_Q']['holdout'])
    registro = []

    def migrar(carpeta, entradas, prefijo=b''):
        payload = prefijo + pickle.dumps(entradas, protocol=5)
        origen = carpeta/(hashlib.sha256(anterior + payload).hexdigest()+'.pkl')
        destino = carpeta/(hashlib.sha256(actual + payload).hexdigest()+'.pkl')
        if not origen.is_file():
            return False
        if destino.exists():
            assert destino.read_bytes() == origen.read_bytes(), destino
        else:
            temporal = destino.with_suffix('.tmp')
            shutil.copyfile(origen, temporal)
            temporal.replace(destino)
        registro.append(dict(origen=str(origen.relative_to(RAIZ)), destino=str(destino.relative_to(RAIZ))))
        return True

    base = cfg.paso_h*60
    for lab in labs:
        lv = val[lab]
        for paso in c['pasos_min']:
            for k in {cfg.k_q, cfg.k_q if paso == base else cfg.k_q*base/paso}:
                nuevo = replace(cfg, paso_h=paso/60, k_q=float(k))
                args = (lv.lote, lv.ventanas_co2, lv.horizonte, theta, gp, nuevo, regla)
                existe = migrar(RAIZ/c['cache'], args)
                if paso == base and k == cfg.k_q:
                    assert existe, f'Falta referencia vigente de {lab}'
        migrar(RAIZ/'tmp/comparacion_modelo_ekf/abierto',
               (lv.lote, theta, gp, regla, cfg.tolerancias), b'abierto_gas_simular_v1')
    destino = RAIZ/'results/ekf_azucares/migracion_cache.json'
    destino.parent.mkdir(parents=True, exist_ok=True)
    destino.write_text(json.dumps(dict(firma_anterior=anterior.hex(), firma_numerica=actual.hex(),
                                      archivos=previo['archivos'], registros=registro), indent=2)+'\n', encoding='utf-8')
    print(f'Caches verificadas copiadas: {len(registro)}. Integraciones nuevas: 0.', flush=True)


if __name__ == '__main__':
    main()
