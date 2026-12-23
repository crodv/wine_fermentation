"""Rutas de la versión con mediana. Correr aparte de `tests/` y de `gui_replay/pruebas`:

    pytest gui_replay_median/pruebas
"""
import sys
from pathlib import Path

REPLAY = Path(__file__).resolve().parents[1]
RAIZ = REPLAY.parent
sys.path[:0] = [str(REPLAY), str(RAIZ / "src"), str(RAIZ / "references/codigo_GUI"), str(Path(__file__).parent)]
sys.path.append(str(RAIZ))          # para importar `gui_replay.ekf_en_linea`, el motor del notebook
