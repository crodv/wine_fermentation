"""Ventana principal del tablero de fermentación."""
import argparse
import os
from pathlib import Path
import sys


CARPETA = Path(__file__).resolve().parent
FERMENTADORES = ("F1", "F2", "F3")
PARAMETROS = "parametros_calibracion_secuencial.json"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prueba", action="store_true", help="Prueba local sin activar GPIO ni usar sensores")
    parser.add_argument("--datos", type=Path, help="Carpeta para los respaldos")
    parser.add_argument("--comprobar", action="store_true", help="Comprueba las dependencias y parámetros")
    args = parser.parse_args()
    for nombre in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[nombre] = "1"
    os.environ["SIMULADOR"] = "1" if args.prueba else "0"
    os.environ["SAMPLE_PERIOD_SEC"] = "10"
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    sys.dont_write_bytecode = True

    import balance
    from ekf_mediana import cargar_estimador
    from fuente_real import FuenteReal
    from gestor_ekf import GestorEKF
    from panel_real import AppReal
    from respaldos import Respaldos, leer_estados

    config = CARPETA / "configs"
    argumentos = dict(carpeta_configs=config, parametros=PARAMETROS)
    ajustes, mediana = cargar_estimador(**argumentos)
    nutricion = balance.cargar_nutricion(config)
    if args.comprobar:
        print(f"Configuración disponible. k_Q={ajustes.config.k_q:.6g}; mediana={mediana.minutos:g} min.")
        return 0
    salida = (args.datos or CARPETA / ("Pruebas" if args.prueba else "Datos")).resolve()
    if args.prueba and salida == (CARPETA / "Datos").resolve():
        parser.error("Utiliza una carpeta de pruebas independiente.")
    respaldos = Respaldos(salida)
    fuente = gestor = None
    try:
        documentos = leer_estados(salida)
        fuente = FuenteReal(salida / "Backup/lecturas_ekf.sqlite")
        gestor = GestorEKF(FERMENTADORES, argumentos, ajustes.config.ventana_h)
        os.chdir(salida)
        app = AppReal(fuente, gestor, respaldos, ajustes, mediana, PARAMETROS, nutricion, documentos)
        app.mainloop()
    finally:
        if gestor is not None:
            gestor.cerrar()
        if fuente is not None:
            fuente.db.close()
        respaldos.cerrar()
    return 0


if __name__ == "__main__":
    sys.exit(main())
