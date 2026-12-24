"""Respaldos en disco del EKF: cierres, eventos, estados y sesión.

En la carpeta de la sesión quedan:

- `Backup/backup_global_ekf.csv`: una fila por cierre de 30 min.
- `Backup/backup_global_eventos.csv`: inicios, extracciones, nutriciones, fallas,
  recuperaciones.
- `Backup/estados/<fermentador>_<lote>_<corrida>.json`: configuración, volumen,
  extracciones, nutriciones y estado completo del EKF de cada fermentación.
- `sesion.json`: hora simulada y velocidad del replay.

En cada cierre se escribe primero el CSV y después el estado. Si el programa se
corta entre ambos, al recuperar se repite ese cierre, sale el mismo resultado y la
fila no se vuelve a escribir, porque su clave ya existe. Una extracción se guarda
en el archivo de estado en el momento de confirmarla, sin esperar el cierre. Las
horas de los registros son siempre las del reloj simulado.
"""
from __future__ import annotations

import csv
import json
import os
import re
import time
from pathlib import Path

VERSION = 2                 # formato de los archivos; las sesiones de otra versión no se recuperan
ESTADOS = ("X", "N", "G", "F", "E", "Cd", "ln_g", "GF")
COLUMNAS_EKF = ["timestamp", "fermentador", "lote", "corrida", "cierre", "t_h",
                *ESTADOS, "ganancia", *(f"sd_{s}" for s in ESTADOS),
                "co2_medido", "co2_predicho", "co2_sin_ekf", "innovacion", "S", "NIS",
                "valida", "asimilada", "asimilacion", "lecturas", "temperatura", "volumen_L",
                *(f"{s}_sin_ekf" for s in ("X", "N", "G", "F", "E", "GF"))]
VOLUMEN = ["numero", "volumen_antes_L", "volumen_despues_L", "retirado_mL", "anadido_mL",
           "modalidad", "fda_g", "sfx_g", "n_g"]         # solo en extracciones y nutriciones
COLUMNAS_EVENTOS = ["timestamp", "fermentador", "lote", "corrida", "t_h", "evento", "detalle", *VOLUMEN]
ENTERAS = {"corrida", "cierre", "valida", "asimilada", "lecturas"}
TEXTO = {"timestamp", "fermentador", "lote", "asimilacion"}


def _a_disco(archivo):
    archivo.flush()
    os.fsync(archivo.fileno())


def escribir_atomico(ruta, texto):
    """Reemplaza el archivo completo: queda la versión anterior o la nueva, nunca una a medias."""
    ruta = Path(ruta)
    temporal = ruta.with_name(ruta.name + ".tmp")
    with open(temporal, "w", encoding="utf-8", newline="\n") as f:
        f.write(texto)
        _a_disco(f)
    for intento in range(5):
        try:
            os.replace(temporal, ruta)
            break
        except PermissionError:             # en Windows, si otro programa lo está leyendo
            if intento == 4:
                raise
            time.sleep(.05)
    if os.name == "posix":                  # el cambio de nombre también debe llegar al disco
        carpeta = os.open(ruta.parent, os.O_RDONLY)
        try:
            os.fsync(carpeta)
        finally:
            os.close(carpeta)


class TablaCSV:
    """CSV que solo crece y no repite claves."""

    def __init__(self, ruta, columnas, clave):
        self.ruta, self.columnas, self.clave = Path(ruta), columnas, clave
        self._reparar()
        self.claves = {self._clave(f) for f in self.leer()}

    def _reparar(self):
        """Quita una última línea a medio escribir (corte de luz o cierre forzado)."""
        if self.ruta.exists():
            contenido = self.ruta.read_bytes()
            if contenido and not contenido.endswith(b"\n"):
                with open(self.ruta, "r+b") as f:
                    f.truncate(contenido.rfind(b"\n") + 1)
                    _a_disco(f)

    def _clave(self, fila):
        return tuple(str(fila[c]) for c in self.clave)

    def leer(self):
        if not self.ruta.exists():
            return []
        with open(self.ruta, encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))

    def agregar(self, fila):
        """Escribe la fila si su clave es nueva. Devuelve si la escribió."""
        clave = self._clave(fila)
        if clave in self.claves:
            return False
        nuevo = not self.ruta.exists() or self.ruta.stat().st_size == 0
        with open(self.ruta, "a", encoding="utf-8", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if nuevo:
                w.writerow(self.columnas)
            w.writerow([fila[c] for c in self.columnas])
            _a_disco(f)
        self.claves.add(clave)
        return True


class SesionEnUso(RuntimeError):
    pass


def _tomar_bloqueo(carpeta):
    """Archivo bloqueado mientras siga abierto. El sistema lo suelta aunque el programa termine mal."""
    archivo = open(Path(carpeta) / "en_uso.lock", "a+b")
    try:
        if os.name == "nt":
            import msvcrt
            archivo.seek(0)
            msvcrt.locking(archivo.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(archivo, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        archivo.close()
        raise SesionEnUso(f"Otra ventana del replay está usando {carpeta}") from None
    return archivo


class Respaldos:
    """Archivos de una sesión. Solo un programa puede tenerla abierta."""

    def __init__(self, carpeta):
        self.carpeta = Path(carpeta)
        self.estados = self.carpeta / "Backup/estados"
        self.estados.mkdir(parents=True, exist_ok=True)
        self._bloqueo = _tomar_bloqueo(self.carpeta)
        self.ekf = TablaCSV(self.carpeta / "Backup/backup_global_ekf.csv", COLUMNAS_EKF, ("corrida", "cierre"))
        self.eventos = TablaCSV(self.carpeta / "Backup/backup_global_eventos.csv", COLUMNAS_EVENTOS,
                                ("timestamp", "corrida", "evento", "detalle", "numero"))

    def cerrar(self):
        self._bloqueo.close()

    # ----- estados -----
    def _ruta_estado(self, documento):
        lote = re.sub(r"[^\w-]+", "-", documento["lote"])
        return self.estados / f"{documento['fermentador']}_{lote}_{documento['corrida']:03d}.json"

    def guardar_estado(self, documento, ekf_json="null"):
        """`ekf_json`: estado del filtro ya convertido a texto por su proceso."""
        cabeza = json.dumps(documento, indent=1, ensure_ascii=False, allow_nan=False)
        escribir_atomico(self._ruta_estado(documento), f'{cabeza[:-2]},\n "ekf": {ekf_json}\n}}\n')

    def guardar_sesion(self, datos):
        escribir_atomico(self.carpeta / "sesion.json", json.dumps(datos, indent=1, ensure_ascii=False) + "\n")

    def cierres(self, corrida, hasta):
        """Filas de una corrida hasta el cierre `hasta`, con sus tipos."""
        convertir = {c: str if c in TEXTO else int if c in ENTERAS else float for c in COLUMNAS_EKF}
        filas = [{c: convertir[c](f[c]) for c in COLUMNAS_EKF} for f in self.ekf.leer() if int(f["corrida"]) == corrida]
        return sorted((f for f in filas if f["cierre"] <= hasta), key=lambda f: f["cierre"])


def leer_estados(carpeta):
    """Todas las fermentaciones guardadas en una sesión, por número de corrida."""
    documentos = [json.loads(r.read_text(encoding="utf-8")) for r in Path(carpeta).glob("Backup/estados/*.json")]
    return sorted(documentos, key=lambda d: d["corrida"])


def leer_sesion(carpeta):
    return json.loads((Path(carpeta) / "sesion.json").read_text(encoding="utf-8"))


def sesion_recuperable(salidas):
    """(carpeta, sesión, fermentaciones abiertas) de la sesión más reciente que quedó sin terminar, o None."""
    for ruta in sorted(Path(salidas).glob("*/sesion.json"), reverse=True):
        sesion = leer_sesion(ruta.parent)
        if sesion.get("terminada") or sesion.get("descartada"):
            continue
        try:
            _tomar_bloqueo(ruta.parent).close()
        except SesionEnUso:                 # abierta ahora en otra ventana
            continue
        abiertas = [d for d in leer_estados(ruta.parent)
                    if d["situacion"] != "finalizada" and d["version"] == VERSION]
        if abiertas:
            return ruta.parent, sesion, abiertas
    return None


def descartar_sesion(carpeta):
    """La sesión no se vuelve a ofrecer. Sus archivos se conservan."""
    escribir_atomico(Path(carpeta) / "sesion.json",
                     json.dumps({**leer_sesion(carpeta), "descartada": True}, indent=1, ensure_ascii=False) + "\n")
