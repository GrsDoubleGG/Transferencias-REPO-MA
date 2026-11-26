"""
Lectura de los CSV que genera descargar_horizons.py y conversion de fechas.

Convencion de tiempo del paquete: t = segundos desde J2000 (JD 2451545.0, TDB).
"""

import csv
import os
from datetime import datetime

import numpy as np

from .constantes import DIA, JD_J2000

CARPETA_DATOS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             "datos_horizons")


def jd_a_t(jd):
    return (np.asarray(jd, dtype=float) - JD_J2000) * DIA


def t_a_jd(t):
    return np.asarray(t, dtype=float) / DIA + JD_J2000


def fecha_a_t(fecha):
    """'AAAA-MM-DD' o datetime -> t. Ignora la diferencia TDB-UTC (~69 s)."""
    if isinstance(fecha, str):
        fecha = datetime.strptime(fecha, "%Y-%m-%d")
    return (fecha - datetime(2000, 1, 1, 12)).total_seconds()


def t_a_fecha(t):
    from datetime import timedelta
    return datetime(2000, 1, 1, 12) + timedelta(seconds=float(t))


def leer_vectores(ruta):
    """CSV de vectores de Horizons -> (t, r, v) con r, v de forma (n, 3)."""
    with open(ruta, newline="", encoding="utf-8") as f:
        filas = list(csv.DictReader(f))
    if not filas:
        raise ValueError(f"{ruta} esta vacio")
    jd = np.array([float(x["jd_tdb"]) for x in filas])
    r = np.array([[float(x[k]) for k in ("x_km", "y_km", "z_km")] for x in filas])
    v = np.array([[float(x[k]) for k in ("vx_kms", "vy_kms", "vz_kms")] for x in filas])
    return jd_a_t(jd), r, v


class InterpoladorHermite:
    """Interpolacion cubica de Hermite con posicion y velocidad en cada nodo.
    Con paso de 1 dia el error en posicion de un planeta es de metros."""

    def __init__(self, t, r, v):
        orden = np.argsort(t)
        self.t, self.r, self.v = t[orden], r[orden], v[orden]

    @property
    def rango(self):
        return self.t[0], self.t[-1]

    def __call__(self, t):
        t = np.asarray(t, dtype=float)
        if np.any(t < self.t[0]) or np.any(t > self.t[-1]):
            a, b = self.rango
            raise ValueError(f"t fuera del rango de los datos [{a:.0f}, {b:.0f}] s")
        k = np.clip(np.searchsorted(self.t, t) - 1, 0, len(self.t) - 2)
        t0, t1 = self.t[k], self.t[k + 1]
        h = (t1 - t0)[..., None]
        s = ((t - t0) / (t1 - t0))[..., None]
        p0, p1 = self.r[k], self.r[k + 1]
        m0, m1 = self.v[k] * h, self.v[k + 1] * h
        s2, s3 = s * s, s * s * s
        r = (2*s3 - 3*s2 + 1) * p0 + (s3 - 2*s2 + s) * m0 + (-2*s3 + 3*s2) * p1 + (s3 - s2) * m1
        dr = (6*s2 - 6*s) * p0 + (3*s2 - 4*s + 1) * m0 + (-6*s2 + 6*s) * p1 + (3*s2 - 2*s) * m1
        return r, dr / h


def hay_datos_planetas(carpeta=CARPETA_DATOS):
    from .constantes import ORDEN
    return all(os.path.exists(os.path.join(carpeta, f"vectores_{p}.csv")) for p in ORDEN)


def leer_mision(preset, carpeta=CARPETA_DATOS):
    """Archivos de una mision descargada con --mision <preset>."""
    base = os.path.join(carpeta, f"mision_{preset}")
    return {
        "helio": leer_vectores(base + "_helio.csv"),
        "planetocentrico": leer_vectores(base + "_planetocentrico.csv"),
        "planeta_helio": leer_vectores(base + "_planeta_helio.csv"),
    }
