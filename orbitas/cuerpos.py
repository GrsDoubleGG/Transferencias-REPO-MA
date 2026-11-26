"""
Cuerpos del sistema solar. Un Cuerpo guarda lo que distingue a cada tramo del
modelo: su mu, su radio, su esfera de influencia y donde esta en el tiempo t.

Tres formas de saber donde esta un planeta:
  modo="ideal"     orbitas circulares y coplanares (para el analisis a mano,
                   Hohmann y la mision de prueba)
  modo="medio"     elipses keplerianas 3D con los elementos medios J2000
  modo="horizons"  interpolando los CSV de JPL Horizons (para comparar con datos)
"""

import os

import numpy as np

from . import dos_cuerpos as dc
from .constantes import MU_SOL, ORDEN, PLANETAS, RADIO_SOL, UA, radio_soi
from .datos import CARPETA_DATOS, InterpoladorHermite, leer_vectores


class Cuerpo:
    def __init__(self, nombre, mu, radio, a=None, efemeride=None):
        """efemeride: funcion t -> (R, V) heliocentricas. None = fijo en el origen."""
        self.nombre = nombre
        self.mu = float(mu)
        self.radio = float(radio)
        self.a = a
        self._efemeride = efemeride

    @property
    def r_soi(self):
        return np.inf if self.a is None else radio_soi(self.a, self.mu)

    @property
    def n(self):
        """Movimiento medio heliocentrico [rad/s]."""
        return np.sqrt(MU_SOL / self.a**3)

    def estado(self, t):
        if self._efemeride is None:
            z = np.zeros(np.shape(t) + (3,))
            return z, z.copy()
        return self._efemeride(t)

    def __repr__(self):
        soi = "inf" if self.a is None else f"{self.r_soi:.3e} km"
        return f"Cuerpo({self.nombre}, mu={self.mu:.4e}, R={self.radio:.0f} km, SOI={soi})"


SOL = Cuerpo("sol", MU_SOL, RADIO_SOL)


def _efemeride_kepler(a, e, i, Omega, omega, M0):
    """Efemeride analitica: el planeta sigue su conica alrededor del Sol."""
    n = np.sqrt(MU_SOL / a**3)

    def efem(t):
        nu = dc.anomalia_verdadera(M0 + n * np.asarray(t, dtype=float), e) if e > 0 \
            else M0 + n * np.asarray(t, dtype=float)
        return dc.elementos_a_estado(a, e, i, Omega, omega, nu, MU_SOL)
    return efem


def planeta(nombre, modo="medio", carpeta=CARPETA_DATOS):
    p = PLANETAS[nombre]
    a = p["a"] * UA
    if modo == "ideal":
        # circular y en la ecliptica, con la misma longitud media en J2000
        efem = _efemeride_kepler(a, 0.0, 0.0, 0.0, 0.0, np.radians(p["L"]))
    elif modo == "medio":
        Om = np.radians(p["Omega"])
        w = np.radians(p["varpi"] - p["Omega"])
        M0 = np.radians(p["L"] - p["varpi"])
        efem = _efemeride_kepler(a, p["e"], np.radians(p["i"]), Om, w, M0)
    elif modo == "horizons":
        ruta = os.path.join(carpeta, f"vectores_{nombre}.csv")
        if not os.path.exists(ruta):
            raise FileNotFoundError(f"{ruta} no existe: corran descargar_horizons.py")
        efem = InterpoladorHermite(*leer_vectores(ruta))
    else:
        raise ValueError("modo debe ser 'ideal', 'medio' u 'horizons'")
    return Cuerpo(nombre, p["mu"], p["radio"], a=a, efemeride=efem)


def sistema_solar(modo="medio", nombres=ORDEN, carpeta=CARPETA_DATOS):
    """Diccionario nombre -> Cuerpo con los planetas pedidos."""
    return {n: planeta(n, modo, carpeta) for n in nombres}
