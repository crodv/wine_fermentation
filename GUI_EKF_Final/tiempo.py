"""Conversión entre fecha local y segundos del registro."""
from datetime import datetime, timedelta

ORIGEN = datetime(1970, 1, 1)


def a_segundos(momento):
    return (momento - ORIGEN).total_seconds()


def a_fecha(segundos):
    return ORIGEN + timedelta(seconds=float(segundos))
