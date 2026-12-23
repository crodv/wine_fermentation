"""Arma la carpeta autónoma del replay para copiarla a la Raspberry.

    python gui_replay/armar_paquete.py

Se ejecuta en el PC, desde la raíz del repositorio y con el entorno
`fermentation`. Reúne el código, el EKF de `src/`, los archivos de `configs/`,
los respaldos CSV de LAB025–027 y las entradas de cada lote ya calculadas
(condiciones iniciales, pulso, horizonte y muestras). Genera
`gui_replay/paquete/gui_replay/` y `gui_replay/paquete/gui_replay.zip`.
Si cambia algo en `src/` o `configs/`, hay que volver a armarlo.
"""
import json
import shutil
import subprocess
import sys
import zipfile
from datetime import datetime
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
sys.path.insert(0, str(RAIZ / "src"))

GUI = RAIZ / "references/codigo_GUI/GUI_Final_corrected.py"
CODIGO = ["iniciar_replay.py", "panel_replay.py", "ventana_ekf.py", "ekf_en_linea.py", "replay.py",
          "ekf_intervenciones.py", "ekf_muestreos.py", "muestreos.py", "muestreo.json", "ventana_intervenciones.py",
          "CLAUDE.md", "requirements.txt"]
MODULOS = ["__init__.py", "modelo.py", "gas.py", "ekf.py", "datos.py", "intervenciones.py"]
CONFIGS = ["ekf.json", "datos_validacion.json", "co2_instrument.json"]
DETECCION = "experimentales/intervenciones_co2.json"      # parámetros para buscar las perturbaciones


def lotes_replay():
    """Entradas de LAB025–027, tal como las prepara `lotes_lab025_027`."""
    from fermentacion import gas
    from fermentacion.datos import cargar_config
    from fermentacion.datos_lab025_027 import lotes_lab025_027, preparar_lab025_027

    parametros = Path(cargar_config(RAIZ, "d_theta.json")["parametros"])
    ganancia = gas.cargar_gas(RAIZ / parametros).ganancia
    preparacion = preparar_lab025_027(RAIZ)
    inicial = preparacion["offline"].loc[preparacion["offline"]["sample"].eq(0)].set_index("lab")
    volumen = float(preparacion["config"]["modelo"]["volumen_L"])
    lotes = {}
    for lab, lv in lotes_lab025_027(RAIZ).items():
        t0 = preparacion["inoculacion"][lab].tz_localize(None)
        lotes[inicial.loc[lab, "Fermentador"]] = dict(
            lab=lab, inoculacion=t0.isoformat(sep=" "), inicio_h=float(lv.lote.tiempo[0]),
            horizonte_h=lv.horizonte, volumen_L=volumen, iniciales=lv.lote.iniciales,
            iniciales_heredadas=list(lv.iniciales_heredadas), pulsos=[list(p) for p in lv.lote.pulsos],
            ganancia_calibrada=ganancia,
            observaciones=lv.observaciones[["t_h", "estado", "valor"]].to_dict("records"))
    return parametros, dict(sorted(lotes.items()))


def muestreos_simulados(**cambios):
    """Pulsaciones simuladas de los muestreos y nutriciones históricos (`simular_muestreos.py`)."""
    import simular_muestreos
    from fermentacion import perturbaciones_co2 as pert
    from fermentacion.datos import cargar_config

    co2 = pert.leer_co2(RAIZ, cargar_config(RAIZ, "datos_lab025_027.json"))
    deteccion = cargar_config(RAIZ, DETECCION)["deteccion"]
    episodios = pert.caracterizar(co2, pert.eventos_registrados(RAIZ), deteccion)
    simulacion = json.loads((AQUI / "muestreo.json").read_text(encoding="utf-8"))["simulacion"]
    return simular_muestreos.tabla_eventos(co2, episodios, {**simulacion, **cambios}, deteccion)


def version():
    try:
        return subprocess.run(["git", "--no-optional-locks", "rev-parse", "--short", "HEAD"], cwd=RAIZ,
                              capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "desconocida"


def main():
    destino = AQUI / "paquete/gui_replay"
    parametros, lotes = lotes_replay()
    for sub in ("fermentacion", "configs", "datos"):     # `salidas/` se conserva
        shutil.rmtree(destino / sub, ignore_errors=True)
        (destino / sub).mkdir(parents=True)
    for n in CODIGO:
        shutil.copy2(AQUI / n, destino / n)
    shutil.copy2(GUI, destino / GUI.name)
    for n in MODULOS:
        shutil.copy2(RAIZ / "src/fermentacion" / n, destino / "fermentacion" / n)
    for n in [*CONFIGS, parametros.name]:
        shutil.copy2(RAIZ / "configs" / n, destino / "configs" / n)
    muestreos_simulados().to_csv(destino / "datos/muestreos_simulados.csv", index=False)
    respaldos = RAIZ / "data/original/natural/lab025_027/backups_mas_tiempo"
    for n in ("backup_global_co2.csv", "backup_global_temperatura.csv"):
        shutil.copy2(respaldos / n, destino / "datos" / n)
    contenido = dict(_origen="Generado por gui_replay/armar_paquete.py; no editar a mano.",
                     generado=datetime.now().isoformat(sep=" ", timespec="seconds"), commit=version(),
                     parametros=parametros.name, lotes=lotes)
    (destino / "datos/lotes_replay.json").write_text(
        json.dumps(contenido, indent=1, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    zip_ = AQUI / "paquete/gui_replay.zip"
    with zipfile.ZipFile(zip_, "w", zipfile.ZIP_DEFLATED) as z:
        for ruta in sorted(destino.rglob("*")):
            relativa = ruta.relative_to(destino)
            if ruta.is_file() and relativa.parts[0] != "salidas" and "__pycache__" not in relativa.parts:
                z.write(ruta, Path("gui_replay") / relativa)
    for f, i in lotes.items():
        print(f"{f} = {i['lab']}: inoculación {i['inoculacion']}, {i['horizonte_h']:.1f} h, "
              f"pulso a {i['pulsos'][0][0]:.1f} h, {len(i['observaciones'])} muestras")
    print(f"{destino}\n{zip_} ({zip_.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
