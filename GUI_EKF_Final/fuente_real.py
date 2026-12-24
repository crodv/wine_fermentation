"""Lecturas válidas del tablero, persistentes e indexadas por hora."""
import sqlite3
import math
from collections import deque

import numpy as np


class FuenteReal:
    def __init__(self, ruta):
        self.db = sqlite3.connect(ruta)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.execute("""CREATE TABLE IF NOT EXISTS lecturas (
            canal TEXT, fermentador TEXT, s REAL, valor REAL,
            PRIMARY KEY(canal, fermentador, s))""")
        self.db.commit()
        self.pendientes = deque()

    def agregar(self, canal, fermentador, s, valor):
        if math.isfinite(valor):
            self.pendientes.append((canal, fermentador, s, valor))

    def guardar(self):
        if self.pendientes:
            with self.db:
                self.db.executemany("INSERT OR IGNORE INTO lecturas VALUES (?, ?, ?, ?)",
                                    self.pendientes)
            self.pendientes.clear()

    def _leer(self, canal, campo, fermentador, desde, hasta):
        filas = self.db.execute(
            "SELECT s, valor FROM lecturas WHERE canal=? AND fermentador=? AND s>? AND s<=? ORDER BY s",
            (canal, fermentador, desde, hasta)).fetchall()
        datos = np.asarray(filas, float).reshape(-1, 2)
        return {"s": datos[:, 0], campo: datos[:, 1]}

    def co2(self, fermentador, desde, hasta):
        return self._leer("CO2", "flow_sccm", fermentador, desde, hasta)

    def temperatura(self, fermentador, desde, hasta):
        return self._leer("T", "T", fermentador, desde, hasta)


    def cerrar(self):
        self.guardar()
        self.db.close()
