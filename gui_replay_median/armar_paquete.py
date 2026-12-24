"""Arma la carpeta autónoma del replay con mediana para copiarla a la Raspberry.

    python gui_replay_median/armar_paquete.py

Se ejecuta en el PC, desde la raíz del repositorio y con el entorno
`fermentation`. Reúne el código, el EKF de `src/`, los archivos de `configs/`,
los respaldos CSV de LAB025–027 y los datos de cada experimento (condiciones
iniciales, nutrición y muestras). Genera
`gui_replay_median/paquete/gui_replay_median/` y su `.zip`. No usa ni modifica
`gui_replay/`. Si cambia algo en `src/` o `configs/`, hay que volver a armarlo.
"""
import json
import shutil
import subprocess
import sys
import zipfile
from datetime import datetime, timedelta
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
NOMBRE = AQUI.name
sys.path[:0] = [str(RAIZ / "src"), str(AQUI)]

GUI = RAIZ / "references/codigo_GUI/GUI_Final_corrected.py"
CODIGO = ["iniciar_replay.py", "panel_replay.py", "dialogo_fermentacion.py", "dialogo_volumen.py", "ventana_ekf.py",
          "operacion.py", "balance.py", "respaldos.py", "gestor_ekf.py", "ekf_mediana.py", "ekf_en_linea.py", "replay.py",
          "CLAUDE.md", "requirements.txt"]
MODULOS = ["__init__.py", "modelo.py", "gas.py", "ekf.py", "datos.py", "datos_lab025_027.py", "replay_mediana.py"]
CONFIGS = ["ekf.json", "datos_validacion.json", "co2_instrument.json", "experimentales/mediana_media_co2.json"]
RESPALDOS = ("backup_global_co2.csv", "backup_global_temperatura.csv")


def carpeta_respaldos():
    from fermentacion.datos import cargar_config

    cfg = cargar_config(RAIZ, "datos_lab025_027.json")
    return RAIZ / cfg["carpeta"] / cfg["carpeta_respaldos"]


def parametros_calibracion():
    from fermentacion.datos import cargar_config

    return Path(cargar_config(RAIZ, "d_theta.json")["parametros"])


def experimentos_replay():
    """LAB025–027 por fermentador, tal como los prepara `lotes_lab025_027`."""
    from fermentacion.datos_lab025_027 import lotes_lab025_027, preparar_lab025_027

    preparacion = preparar_lab025_027(RAIZ)
    inicial = preparacion["offline"].loc[preparacion["offline"]["sample"].eq(0)].set_index("lab")
    volumen = float(preparacion["config"]["modelo"]["volumen_L"])
    experimentos = {}
    for lab, lv in lotes_lab025_027(RAIZ).items():
        t0 = preparacion["inoculacion"][lab].tz_localize(None).to_pydatetime()
        assert float(lv.lote.tiempo[0]) == 0., lab
        experimentos[inicial.loc[lab, "Fermentador"]] = dict(
            lab=lab, inoculacion=t0.isoformat(sep=" "), horizonte_h=lv.horizonte, volumen_L=volumen,
            iniciales=lv.lote.iniciales, iniciales_heredadas=list(lv.iniciales_heredadas),
            nutriciones=[dict(hora=(t0 + timedelta(seconds=round(3600. * t))).isoformat(sep=" "), masa_n_g=dosis * volumen)
                         for t, dosis in lv.lote.pulsos],
            observaciones=lv.observaciones[["t_h", "estado", "valor"]].to_dict("records"))
    return dict(sorted(experimentos.items()))


def version():
    try:
        return subprocess.run(["git", "--no-optional-locks", "rev-parse", "--short", "HEAD"], cwd=RAIZ,
                              capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "desconocida"


def main():
    destino = AQUI / "paquete" / NOMBRE
    parametros, experimentos = parametros_calibracion(), experimentos_replay()
    for sub in ("fermentacion", "configs/experimentales", "datos"):     # `salidas/` se conserva
        shutil.rmtree(destino / sub.split("/")[0], ignore_errors=True)
        (destino / sub).mkdir(parents=True)
    for viejo in destino.glob("*.py"):
        viejo.unlink()
    for n in CODIGO:
        shutil.copy2(AQUI / n, destino / n)
    shutil.copy2(GUI, destino / GUI.name)
    for n in MODULOS:
        shutil.copy2(RAIZ / "src/fermentacion" / n, destino / "fermentacion" / n)
    for n in [*CONFIGS, parametros.name]:
        shutil.copy2(RAIZ / "configs" / n, destino / "configs" / n)
    for n in ("ekf_mediana.json", "nutricion.json"):
        shutil.copy2(AQUI / "configs" / n, destino / "configs" / n)
    for n in RESPALDOS:
        shutil.copy2(carpeta_respaldos() / n, destino / "datos" / n)
    contenido = dict(_origen=f"Generado por {NOMBRE}/armar_paquete.py; no editar a mano.",
                     generado=datetime.now().isoformat(sep=" ", timespec="seconds"), commit=version(),
                     parametros=parametros.name, experimentos=experimentos)
    (destino / "datos/lotes_replay.json").write_text(
        json.dumps(contenido, indent=1, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    zip_ = AQUI / f"paquete/{NOMBRE}.zip"
    with zipfile.ZipFile(zip_, "w", zipfile.ZIP_DEFLATED) as z:
        for ruta in sorted(destino.rglob("*")):
            relativa = ruta.relative_to(destino)
            if ruta.is_file() and relativa.parts[0] != "salidas" and "__pycache__" not in relativa.parts:
                z.write(ruta, Path(NOMBRE) / relativa)
    for f, i in experimentos.items():
        print(f"{f} = {i['lab']}: inoculación {i['inoculacion']}, {i['horizonte_h']:.1f} h, "
              f"nutrición {i['nutriciones'][0]['hora']}, {len(i['observaciones'])} muestras")
    print(f"{destino}\n{zip_} ({zip_.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
