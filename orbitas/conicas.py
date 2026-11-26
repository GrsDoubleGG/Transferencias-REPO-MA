"""
Conicas empalmadas: transferencias, sobrevuelos y el simulador que encadena tramos.

Un tramo es un problema de dos cuerpos (dos_cuerpos.py) con el cuerpo que domina:
  fuera de toda esfera de influencia   -> Sol, origen en el Sol
  dentro de la esfera de un planeta    -> planeta, origen en el planeta
                                          (marco tratado como inercial)
Al cruzar el borde de una esfera se cambia de marco con Galileo:
  r_rel = r - R_p,   v_rel = v - V_p
"""

from dataclasses import dataclass, field

import numpy as np

from . import dos_cuerpos as dc
from .constantes import DIA, MU_SOL


# ---------------------------------------------------------------------------
# Formulas analiticas
# ---------------------------------------------------------------------------
def a_marco_planeta(r, v, R, V):
    return r - R, v - V


def a_marco_sol(r_rel, v_rel, R, V):
    return r_rel + R, v_rel + V


def hohmann(r1, r2, mu=MU_SOL):
    """Transferencia de Hohmann entre orbitas circulares coplanares r1 -> r2."""
    a_t = 0.5 * (r1 + r2)
    v1 = np.sqrt(mu / r1)
    v2 = np.sqrt(mu / r2)
    v_peri = np.sqrt(mu * (2 / r1 - 1 / a_t))
    v_apo = np.sqrt(mu * (2 / r2 - 1 / a_t))
    return dict(a_t=a_t, e_t=abs(r2 - r1) / (r1 + r2),
                v1=v1, v2=v2, v_peri=v_peri, v_apo=v_apo,
                dv1=v_peri - v1, dv2=v2 - v_apo,
                t_vuelo=np.pi * np.sqrt(a_t**3 / mu))


def angulo_fase(r1, r2, mu=MU_SOL):
    """Angulo que el planeta destino debe llevar de ventaja al salir [rad]."""
    t = hohmann(r1, r2, mu)["t_vuelo"]
    return np.pi - np.sqrt(mu / r2**3) * t


def dv_desde_parking(v_inf, mu_planeta, r_parking):
    """Impulso desde una orbita circular de estacionamiento para salir con v_inf."""
    return np.sqrt(v_inf**2 + 2 * mu_planeta / r_parking) - np.sqrt(mu_planeta / r_parking)


def sobrevuelo(v_inf, r_p, mu):
    """Hiperbola de sobrevuelo en el marco del planeta.
    Regresa e, delta (rad), b (parametro de impacto), dv = |Delta v| = 2 v_inf / e."""
    e = 1.0 + r_p * v_inf**2 / mu
    delta = 2.0 * np.arcsin(1.0 / e)
    b = r_p * np.sqrt(1.0 + 2.0 * mu / (r_p * v_inf**2))
    return dict(e=e, delta=delta, b=b, dv=2.0 * v_inf * np.sin(delta / 2), a=-mu / v_inf**2)


def rotar(vec, eje, angulo):
    """Rodrigues: gira vec un angulo alrededor del eje unitario."""
    k = eje / np.linalg.norm(eje)
    return (vec * np.cos(angulo) + np.cross(k, vec) * np.sin(angulo)
            + k * np.dot(k, vec) * (1 - np.cos(angulo)))


def angulo_entre(a, b):
    c = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.arccos(np.clip(c, -1.0, 1.0)))


# ---------------------------------------------------------------------------
# Simulador de conicas empalmadas
# ---------------------------------------------------------------------------
@dataclass
class Evento:
    tipo: str          # entrada, periapsis, salida, impacto, captura
    t: float
    cuerpo: str
    datos: dict = field(default_factory=dict)


@dataclass
class Resultado:
    t: np.ndarray
    r: np.ndarray            # posicion heliocentrica (n, 3)
    v: np.ndarray            # velocidad heliocentrica (n, 3)
    marco: np.ndarray        # "sol" o nombre del planeta
    energia_marco: np.ndarray  # energia especifica en el marco del tramo
    energia_sol: np.ndarray    # energia especifica heliocentrica
    eventos: list

    def eventos_de(self, tipo, cuerpo=None):
        return [e for e in self.eventos if e.tipo == tipo and (cuerpo is None or e.cuerpo == cuerpo)]


def _biseccion(g, a, b, tol=1e-3, max_iter=100):
    """Raiz de g en [a, b] con g(a) y g(b) de signo distinto."""
    ga = g(a)
    for _ in range(max_iter):
        m = 0.5 * (a + b)
        gm = g(m)
        if (gm > 0) == (ga > 0):
            a, ga = m, gm
        else:
            b = m
        if b - a < tol:
            break
    return 0.5 * (a + b)


class SimuladorEmpalmado:
    """Propaga una nave con conicas empalmadas.

    Dentro de cada tramo la propagacion es analitica (ecuacion de Kepler), asi
    que la energia del tramo se conserva a precision de maquina. El paso solo
    controla la deteccion de las esferas y la resolucion de la grafica."""

    def __init__(self, planetas, dt_max_sol=2 * DIA, dt_max_planeta=6 * 3600.0,
                 dt_min=60.0, margen=0.25):
        self.planetas = planetas
        self.dt_max_sol = dt_max_sol
        self.dt_max_planeta = dt_max_planeta
        self.dt_min = dt_min
        self.margen = margen   # fraccion del tiempo estimado al borde de la esfera

    def simular(self, t0, r0, v0, t_fin, excluir=(), parar_tras_periapsis=False):
        """r0, v0 heliocentricos. excluir: planetas que se ignoran hasta salir
        de su esfera (por ejemplo, el de salida)."""
        P = self.planetas
        t, r, v = float(t0), np.array(r0, float), np.array(v0, float)
        actual = None
        excl = set(excluir)
        T, RH, VH, MARCO, EM, ES, eventos = [], [], [], [], [], [], []
        v_in = None
        es_in = None

        def guardar(t, r, v, actual):
            if actual is None:
                rh, vh, em = r, v, dc.energia(r, v, MU_SOL)
                marco = "sol"
            else:
                R, V = P[actual].estado(t)
                rh, vh = r + R, v + V
                em = dc.energia(r, v, P[actual].mu)
                marco = actual
            T.append(t); RH.append(rh); VH.append(vh); MARCO.append(marco)
            EM.append(em); ES.append(dc.energia(rh, vh, MU_SOL))

        guardar(t, r, v, None)
        while t < t_fin - 1e-6:
            if actual is None:
                # ---------------- tramo heliocentrico ----------------
                dts = [self.dt_max_sol]
                for nom, p in P.items():
                    R, V = p.estado(t)
                    d = np.linalg.norm(r - R)
                    if nom in excl:
                        if d > 1.05 * p.r_soi:
                            excl.discard(nom)
                        continue
                    dts.append(self.margen * (d - p.r_soi) / max(np.linalg.norm(v - V), 1e-3))
                dt = float(np.clip(min(dts), self.dt_min, self.dt_max_sol))
                dt = min(dt, t_fin - t)
                r1, v1 = dc.propagar_kepler(r, v, MU_SOL, dt)

                entra = None
                for nom, p in P.items():
                    if nom in excl:
                        continue
                    R, V = p.estado(t + dt)
                    if np.linalg.norm(r1 - R) < p.r_soi:
                        entra = nom
                        break
                if entra is None:
                    t, r, v = t + dt, r1, v1
                    guardar(t, r, v, None)
                    continue

                p = P[entra]
                r_, v_, t_ = r, v, t

                def g(tau):
                    rk, _ = dc.propagar_kepler(r_, v_, MU_SOL, tau - t_)
                    return np.linalg.norm(rk - p.estado(tau)[0]) - p.r_soi
                te = _biseccion(g, t, t + dt)
                re, ve = dc.propagar_kepler(r, v, MU_SOL, te - t)
                R, V = p.estado(te)
                t, (r, v) = te, a_marco_planeta(re, ve, R, V)
                actual = entra
                v_in = v.copy()
                es_in = dc.energia(re, ve, MU_SOL)
                el = dc.estado_a_elementos(r, v, p.mu)
                rp = el["a"] * (1 - el["e"])
                eventos.append(Evento("entrada", t, entra, dict(
                    v_rel=v.copy(), v_helio=ve.copy(), V_planeta=V.copy(),
                    e=el["e"], rp=rp, v_inf=np.sqrt(max(2 * el["energia"], 0.0)))))
                guardar(t, r, v, actual)
                if rp < p.radio and np.dot(r, v) < 0:
                    eventos.append(Evento("impacto", t, entra, dict(rp=rp)))
                    break
                if el["e"] < 1:
                    eventos.append(Evento("captura", t, entra, dict(e=el["e"])))
            else:
                # ---------------- tramo planetario ----------------
                p = P[actual]
                dt = float(np.clip(0.05 * np.linalg.norm(r) / np.linalg.norm(v),
                                   self.dt_min, self.dt_max_planeta))
                dt = min(dt, t_fin - t)
                r1, v1 = dc.propagar_kepler(r, v, p.mu, dt)

                if np.dot(r, v) < 0 <= np.dot(r1, v1):
                    tp = t - dc.tiempo_desde_periapsis(r, v, p.mu)
                    rp_vec, vp_vec = dc.propagar_kepler(r, v, p.mu, tp - t)
                    eventos.append(Evento("periapsis", tp, actual, dict(
                        rp=float(np.linalg.norm(rp_vec)), vp=float(np.linalg.norm(vp_vec)),
                        r_vec=rp_vec, v_vec=vp_vec)))
                    if parar_tras_periapsis:
                        t, r, v = t + dt, r1, v1
                        guardar(t, r, v, actual)
                        break

                if np.linalg.norm(r1) > p.r_soi:
                    r_, v_, t_ = r, v, t

                    def g(tau):
                        return np.linalg.norm(dc.propagar_kepler(r_, v_, p.mu, tau - t_)[0]) - p.r_soi
                    ts = _biseccion(g, t, t + dt)
                    rs, vs = dc.propagar_kepler(r, v, p.mu, ts - t)
                    R, V = p.estado(ts)
                    rh, vh = a_marco_sol(rs, vs, R, V)
                    eventos.append(Evento("salida", ts, actual, dict(
                        v_rel_in=v_in, v_rel_out=vs.copy(), V_planeta=V.copy(),
                        v_helio_out=vh.copy(),
                        delta_soi=angulo_entre(v_in, vs),
                        de_sol=dc.energia(rh, vh, MU_SOL) - es_in)))
                    guardar(ts, rs, vs, actual)          # ultimo punto en el marco del planeta
                    excl.add(actual)
                    t, r, v, actual = ts, rh, vh, None
                    guardar(t, r, v, None)
                    continue
                t, r, v = t + dt, r1, v1
                guardar(t, r, v, actual)

        return Resultado(np.array(T), np.array(RH), np.array(VH), np.array(MARCO),
                         np.array(EM), np.array(ES), eventos)


# ---------------------------------------------------------------------------
# Diseno de una mision de prueba en el modelo ideal
# ---------------------------------------------------------------------------
def longitud(cuerpo, t):
    R = cuerpo.estado(t)[0]
    return float(np.arctan2(R[1], R[0]))


def ventana_hohmann(po, pd, t_ref=0.0, dr=0.0):
    """Primera salida despues de t_ref en la que una Hohmann po -> pd (orbitas
    circulares) llega cuando el destino esta en el afelio. Regresa (t0, hohmann)."""
    h = hohmann(po.a, pd.a + dr)
    num = np.pi + longitud(po, 0.0) - longitud(pd, 0.0) - pd.n * h["t_vuelo"]
    dn = pd.n - po.n
    sinodico = 2 * np.pi / abs(dn)
    k0 = np.floor((t_ref * dn - num) / (2 * np.pi)) - 2
    cand = (num + 2 * np.pi * (k0 + np.arange(6))) / dn
    t0 = cand[cand >= t_ref].min()
    h["periodo_sinodico"] = sinodico
    return t0, h


def asintotas(r, v, mu):
    """Vectores v_inf de llegada y de salida de la hiperbola que pasa por (r, v)."""
    el = dc.estado_a_elementos(r, v, mu)
    e = el["e"]
    if e <= 1:
        raise ValueError("no es hiperbola")
    v_inf = np.sqrt(2 * el["energia"])
    s, c = np.sqrt(1 - 1 / e**2), -1 / e        # sin y cos de nu_inf
    Q = dc._rotacion(el["Omega"], el["i"], el["omega"])
    d_in = Q @ np.array([s, e + c, 0.0])        # nu -> -nu_inf
    d_out = Q @ np.array([-s, e + c, 0.0])      # nu -> +nu_inf
    return (v_inf * d_in / np.linalg.norm(d_in), v_inf * d_out / np.linalg.norm(d_out))
# ---------------------------------------------------------------------------
def disenar_hohmann_sobrevuelo(sistema, origen, destino, rp_objetivo, t_ref=0.0,
                               lado=+1, tol=1e-4, max_iter=15, simulador=None):
    """Hohmann origen -> destino (planetas en modo 'ideal') apuntada para pasar
    con periapsis rp_objetivo [km] por el destino.

    El control es el radio del afelio de la transferencia: r2 = a_destino + dr.
    El momento de salida se elige para que el destino este en el afelio al
    llegar la nave. dr se ajusta por el metodo de la secante sobre el rp simulado.
    lado = +1 pasa por fuera de la orbita del destino, -1 por dentro."""
    po, pd = sistema[origen], sistema[destino]
    sim = simulador or SimuladorEmpalmado(sistema)

    def plan(dr):
        t0, h = ventana_hohmann(po, pd, t_ref, dr)
        R, V = po.estado(t0)
        return t0, R, V / np.linalg.norm(V) * h["v_peri"], h

    def rp_de(dr):
        t0, r0, v0, h = plan(dr)
        res = sim.simular(t0, r0, v0, t0 + 1.2 * h["t_vuelo"], excluir={origen},
                          parar_tras_periapsis=True)
        ent = res.eventos_de("entrada", destino)
        if not ent:
            return np.nan
        return ent[0].datos["rp"]

    v_inf = abs(np.sqrt(MU_SOL / pd.a) - hohmann(po.a, pd.a)["v_apo"])
    dr0 = lado * sobrevuelo(v_inf, rp_objetivo, pd.mu)["b"]
    x0, x1 = dr0, 1.1 * dr0
    f0, f1 = rp_de(x0) - rp_objetivo, rp_de(x1) - rp_objetivo
    for _ in range(max_iter):
        if abs(f1) < tol * rp_objetivo:
            break
        x0, x1 = x1, x1 - f1 * (x1 - x0) / (f1 - f0)
        f0, f1 = f1, rp_de(x1) - rp_objetivo
    t0, r0, v0, h = plan(x1)
    return dict(t0=t0, r0=r0, v0=v0, dr=x1, hohmann=h, rp=f1 + rp_objetivo,
                v_inf_estimada=v_inf)


def sobrevuelo_numerico(v_inf, r_p, mu, factor_distancia=1e6, rtol=1e-11):
    """Integra numericamente (DP45) un sobrevuelo que llega desde muy lejos con
    v_inf y parametro de impacto b, y mide el angulo de desviacion.

    La nave arranca en (-D, b, 0) moviendose en +x, con D = factor * max(b, mu/v_inf^2),
    y se detiene al volver a la misma distancia. Regresa delta_num, delta_an
    (calculado con la e exacta del estado inicial), rp_num y la trayectoria."""
    b = sobrevuelo(v_inf, r_p, mu)["b"]
    D = factor_distancia * max(b, mu / v_inf**2)
    r0 = np.array([-D, b, 0.0])
    v0 = np.array([np.sqrt(v_inf**2 + 2 * mu / np.linalg.norm(r0)), 0.0, 0.0])
    d0 = np.linalg.norm(r0)

    def parar(t, y):
        return y[0] > 0 and np.dot(y[:3], y[:3]) >= d0 * d0

    T, Y = dc.dp45(dc.derivada(mu), 0.0, np.concatenate((r0, v0)), 10 * D / v_inf,
                   rtol=rtol, atol=1e-8, dt0=D / v_inf * 1e-3, parar=parar)
    el = dc.estado_a_elementos(r0, v0, mu)
    return dict(delta_num=angulo_entre(v0, Y[-1, 3:]),
                delta_an=2 * np.arcsin(1 / el["e"]),
                rp_num=float(np.min(np.linalg.norm(Y[:, :3], axis=1))),
                rp_an=el["a"] * (1 - el["e"]), t=T, y=Y, pasos=len(T))
