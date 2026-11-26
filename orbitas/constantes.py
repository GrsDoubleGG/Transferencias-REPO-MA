"""
Constantes del modelo. Unidades de todo el paquete: km, s, kg; angulos en grados
solo en las tablas de entrada (el codigo trabaja en radianes).

FUENTES (verificar cada valor antes de citarlo en el reporte):
  [1] JPL Solar System Dynamics, Astrodynamic Parameters
      https://ssd.jpl.nasa.gov/astro_par.html          (mu del Sol, UA)
  [2] JPL Solar System Dynamics, Planetary Physical Parameters
      https://ssd.jpl.nasa.gov/planets/phys_par.html   (mu y radios de planetas)
  [3] E. M. Standish, Keplerian Elements for Approximate Positions of the
      Major Planets, JPL, tabla 1 (1800-2050 d.C.)
      https://ssd.jpl.nasa.gov/planets/approx_pos.html (elementos medios J2000)

Los elementos de [3] son APROXIMADOS. Sirven para pruebas y para el modo
"ideal"; para comparar con una mision real usen los CSV de JPL Horizons
(ver descargar_horizons.py y datos.py).
"""

UA = 149_597_870.7          # km
DIA = 86_400.0              # s
ANIO = 365.25 * DIA         # s (anio juliano)
JD_J2000 = 2_451_545.0      # dia juliano de la epoca J2000 (TDB)

MU_SOL = 1.32712440018e11   # km^3/s^2   [1]
RADIO_SOL = 695_700.0       # km

# Elementos medios J2000 [3]: a [UA], e, i [deg], Omega [deg], varpi [deg], L [deg]
#   varpi = longitud del perihelio = Omega + omega
#   L     = longitud media         = varpi + M
# "tierra" usa los elementos del baricentro Tierra-Luna.
PLANETAS = {
    "mercurio": dict(id_horizons="199", mu=2.2032e4,     radio=2_439.7,
                     a=0.38709927,  e=0.20563593, i=7.00497902,
                     Omega=48.33076593,  varpi=77.45779628,  L=252.25032350),
    "venus":    dict(id_horizons="299", mu=3.24859e5,    radio=6_051.8,
                     a=0.72333566,  e=0.00677672, i=3.39467605,
                     Omega=76.67984255,  varpi=131.60246718, L=181.97909950),
    "tierra":   dict(id_horizons="399", mu=3.986004418e5, radio=6_378.137,
                     a=1.00000261,  e=0.01671123, i=-0.00001531,
                     Omega=0.0,          varpi=102.93768193, L=100.46457166),
    "marte":    dict(id_horizons="499", mu=4.282837e4,   radio=3_396.19,
                     a=1.52371034,  e=0.09339410, i=1.84969142,
                     Omega=49.55953891,  varpi=-23.94362959, L=-4.55343205),
    "jupiter":  dict(id_horizons="599", mu=1.26686534e8, radio=71_492.0,
                     a=5.20288700,  e=0.04838624, i=1.30439695,
                     Omega=100.47390909, varpi=14.72847983,  L=34.39644051),
    "saturno":  dict(id_horizons="699", mu=3.7931187e7,  radio=60_268.0,
                     a=9.53667594,  e=0.05386179, i=2.48599187,
                     Omega=113.66242448, varpi=92.59887831,  L=49.95424423),
    "urano":    dict(id_horizons="799", mu=5.793939e6,   radio=25_559.0,
                     a=19.18916464, e=0.04725744, i=0.77263783,
                     Omega=74.01692503,  varpi=170.95427630, L=313.23810451),
    "neptuno":  dict(id_horizons="899", mu=6.836529e6,   radio=24_764.0,
                     a=30.06992276, e=0.00859048, i=1.77004347,
                     Omega=131.78422574, varpi=44.96476227,  L=-55.12002969),
}

ORDEN = ["mercurio", "venus", "tierra", "marte",
         "jupiter", "saturno", "urano", "neptuno"]


def radio_soi(a_km, mu_planeta, mu_central=MU_SOL):
    """Radio de la esfera de influencia de Laplace: a (m_p/M)^(2/5).
    El cociente de masas es igual al cociente de los mu."""
    return a_km * (mu_planeta / mu_central) ** 0.4
