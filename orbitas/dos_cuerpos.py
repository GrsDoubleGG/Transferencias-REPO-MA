"""
Nucleo del modelo: problema de dos cuerpos con parametro gravitacional mu generico.

    r'' = -mu r / r^3

Todo lo que esta aqui sirve igual para el Sol que para cualquier planeta:
solo cambia mu y el origen del marco. Unidades: km, s, rad.

Contenido
  aceleracion, energia, momento_angular       cantidades del guion (Pasos 0-4)
  kepler_eliptica, kepler_hiperbolica         ecuacion de Kepler (Newton-Raphson)
  estado_a_elementos, elementos_a_estado      vector de estado <-> elementos orbitales
  propagar_kepler                             solucion analitica en el tiempo
  rk4, dp45                                   integradores numericos (validacion)
"""

import numpy as np

_TOL_GEOM = 1e-11   # por debajo de esto, e = 0 o i = 0 se tratan como exactos


# ---------------------------------------------------------------------------
# Cantidades basicas
# ---------------------------------------------------------------------------
def aceleracion(r, mu):
    """Aceleracion gravitacional de dos cuerpos. r: (...,3) km -> km/s^2."""
    r = np.asarray(r, dtype=float)
    d = np.linalg.norm(r, axis=-1, keepdims=True)
    return -mu * r / d**3


def energia(r, v, mu):
    """Energia mecanica especifica eps = v^2/2 - mu/r  [km^2/s^2]."""
    r = np.asarray(r, dtype=float)
    v = np.asarray(v, dtype=float)
    return 0.5 * np.sum(v * v, axis=-1) - mu / np.linalg.norm(r, axis=-1)


def momento_angular(r, v):
    """Momento angular especifico h = r x v  [km^2/s]."""
    return np.cross(r, v)


def periodo(a, mu):
    """Tercera ley de Kepler, T = 2 pi sqrt(a^3/mu)  [s]."""
    return 2.0 * np.pi * np.sqrt(a**3 / mu)


def derivada(mu):
    """Lado derecho y' = f(t, y) con y = [x, y, z, vx, vy, vz]."""
    def f(t, y):
        r = y[:3]
        d3 = np.dot(r, r) ** 1.5
        return np.concatenate((y[3:], -mu * r / d3))
    return f


# ---------------------------------------------------------------------------
# Ecuacion de Kepler
# ---------------------------------------------------------------------------
def _envolver(M):
    return (M + np.pi) % (2.0 * np.pi) - np.pi


def kepler_eliptica(M, e, tol=1e-14, max_iter=60):
    """Resuelve M = E - e sin E para E (0 <= e < 1). Acepta arreglos."""
    M = _envolver(np.asarray(M, dtype=float))
    E = np.where(e < 0.8, M, np.pi * np.sign(M))
    for _ in range(max_iter):
        dE = (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        E = E - dE
        if np.all(np.abs(dE) < tol * (1.0 + np.abs(E))):
            return E
    res = np.max(np.abs(E - e * np.sin(E) - M))
    if res > 1e-10:
        raise RuntimeError(f"Kepler eliptica no convergio (residuo {res:.2e})")
    return E


def kepler_hiperbolica(M, e, tol=1e-14, max_iter=200):
    """Resuelve M = e sinh F - F para F (e > 1). Acepta arreglos."""
    M = np.asarray(M, dtype=float)
    # Arranque: cerca de F=0 la serie da F ~ (6M)^(1/3) si e ~ 1; lejos, asinh(M/e)
    F = np.where(np.abs(M) < 1.0, np.cbrt(6.0 * M / (1.0 + 5.0 * (e - 1.0))),
                 np.arcsinh(M / e))
    for _ in range(max_iter):
        dF = (e * np.sinh(F) - F - M) / (e * np.cosh(F) - 1.0)
        F = F - dF
        if np.all(np.abs(dF) < tol * (1.0 + np.abs(F))):
            return F
    res = np.max(np.abs(e * np.sinh(F) - F - M) / (1.0 + np.abs(M)))
    if res > 1e-10:
        raise RuntimeError(f"Kepler hiperbolica no convergio (residuo {res:.2e})")
    return F


def anomalia_media(nu, e):
    """Anomalia verdadera -> anomalia media (eliptica o hiperbolica)."""
    nu = np.asarray(nu, dtype=float)
    if e < 1.0:
        E = 2.0 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
        return E - e * np.sin(E)
    F = 2.0 * np.arctanh(np.sqrt((e - 1) / (e + 1)) * np.tan(nu / 2))
    return e * np.sinh(F) - F


def anomalia_verdadera(M, e):
    """Anomalia media -> anomalia verdadera, resolviendo Kepler."""
    if e < 1.0:
        E = kepler_eliptica(M, e)
        return 2.0 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    F = kepler_hiperbolica(M, e)
    return 2.0 * np.arctan(np.sqrt((e + 1) / (e - 1)) * np.tanh(F / 2))


# ---------------------------------------------------------------------------
# Elementos orbitales
# ---------------------------------------------------------------------------
def _rotacion(Omega, i, omega):
    """Matriz perifocal -> marco de referencia: R3(-Omega) R1(-i) R3(-omega)."""
    cO, sO = np.cos(Omega), np.sin(Omega)
    ci, si = np.cos(i), np.sin(i)
    cw, sw = np.cos(omega), np.sin(omega)
    return np.array([
        [cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci,  sO * si],
        [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
        [sw * si,                 cw * si,                  ci],
    ])


def elementos_a_estado(a, e, i, Omega, omega, nu, mu):
    """Elementos (a, e, i, Omega, omega, nu) -> (r, v).
    Sirve para elipse (a > 0) e hiperbola (a < 0). nu puede ser arreglo."""
    nu = np.asarray(nu, dtype=float)
    p = a * (1.0 - e * e)
    if p <= 0:
        raise ValueError("semilatus rectum p <= 0: revisar el signo de a")
    cn, sn = np.cos(nu), np.sin(nu)
    rr = p / (1.0 + e * cn)
    r_pf = np.stack([rr * cn, rr * sn, np.zeros_like(nu)], axis=-1)
    k = np.sqrt(mu / p)
    v_pf = np.stack([-k * sn, k * (e + cn), np.zeros_like(nu)], axis=-1)
    Q = _rotacion(Omega, i, omega)
    return r_pf @ Q.T, v_pf @ Q.T


def estado_a_elementos(r, v, mu):
    """(r, v) -> elementos orbitales. Angulos en rad.

    Casos especiales: si i = 0 (sin linea de nodos) se toma Omega = 0 y omega
    se mide desde el eje x; si e = 0 se toma omega = 0 y nu es el argumento de
    la latitud. Asi la ida y vuelta con elementos_a_estado siempre cierra."""
    r = np.asarray(r, dtype=float)
    v = np.asarray(v, dtype=float)
    rn = np.linalg.norm(r)
    h = np.cross(r, v)
    hn = np.linalg.norm(h)
    if hn < 1e-12 * rn * np.linalg.norm(v):
        raise ValueError("h = 0: trayectoria radial, no hay plano orbital")
    hu = h / hn
    eps = 0.5 * np.dot(v, v) - mu / rn
    e_vec = np.cross(v, h) / mu - r / rn
    e = np.linalg.norm(e_vec)
    i = np.arccos(np.clip(hu[2], -1.0, 1.0))

    N = np.array([-h[1], h[0], 0.0])
    Nn = np.linalg.norm(N)
    if Nn > _TOL_GEOM * hn:
        Nu = N / Nn
        Omega = np.arctan2(Nu[1], Nu[0]) % (2 * np.pi)
    else:
        Nu = np.array([1.0, 0.0, 0.0])
        Omega = 0.0

    def angulo(desde, hacia):
        return np.arctan2(np.dot(np.cross(desde, hacia), hu), np.dot(desde, hacia))

    ru = r / rn
    if e > _TOL_GEOM:
        eu = e_vec / e
        omega = angulo(Nu, eu) % (2 * np.pi)
        nu = angulo(eu, ru)
    else:
        e = 0.0
        omega = 0.0
        nu = angulo(Nu, ru)

    a = -mu / (2.0 * eps) if abs(e - 1.0) > 1e-12 else np.inf
    return dict(a=a, e=e, i=i, Omega=Omega, omega=omega, nu=nu,
                h=hn, energia=eps, p=hn * hn / mu, e_vec=e_vec, h_vec=h)


# ---------------------------------------------------------------------------
# Propagacion analitica
# ---------------------------------------------------------------------------
def propagar_kepler(r0, v0, mu, dt):
    """Estado despues de un tiempo dt (escalar o arreglo) siguiendo la conica.
    Regresa (r, v) con forma (3,) o (n, 3)."""
    el = estado_a_elementos(r0, v0, mu)
    e, a = el["e"], el["a"]
    if abs(e - 1.0) < 1e-9:
        raise ValueError("orbita parabolica: usar un integrador numerico")
    n = np.sqrt(mu / abs(a) ** 3)
    M = anomalia_media(el["nu"], e) + n * np.asarray(dt, dtype=float)
    nu = anomalia_verdadera(M, e)
    return elementos_a_estado(a, e, el["i"], el["Omega"], el["omega"], nu, mu)


def tiempo_desde_periapsis(r, v, mu):
    """Tiempo transcurrido desde el periapsis (negativo si aun no llega)."""
    el = estado_a_elementos(r, v, mu)
    n = np.sqrt(mu / abs(el["a"]) ** 3)
    return float(anomalia_media(el["nu"], el["e"]) / n)


# ---------------------------------------------------------------------------
# Integradores numericos
# ---------------------------------------------------------------------------
def rk4(f, t0, y0, dt, n_pasos):
    """Runge-Kutta 4 de paso fijo. Regresa (t, Y) con Y de forma (n+1, dim)."""
    y = np.array(y0, dtype=float)
    T = t0 + dt * np.arange(n_pasos + 1)
    Y = np.empty((n_pasos + 1, y.size))
    Y[0] = y
    for k in range(n_pasos):
        t = T[k]
        k1 = f(t, y)
        k2 = f(t + dt / 2, y + dt / 2 * k1)
        k3 = f(t + dt / 2, y + dt / 2 * k2)
        k4 = f(t + dt, y + dt * k3)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        Y[k + 1] = y
    return T, Y


# Tablero de Butcher de Dormand-Prince 5(4)
_C = np.array([0, 1/5, 3/10, 4/5, 8/9, 1, 1])
_A = [
    [],
    [1/5],
    [3/40, 9/40],
    [44/45, -56/15, 32/9],
    [19372/6561, -25360/2187, 64448/6561, -212/729],
    [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656],
    [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84],
]
_B5 = np.array([35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0])
_B4 = np.array([5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40])


def dp45(f, t0, y0, t_fin, rtol=1e-10, atol=1e-6, dt0=None, max_pasos=2_000_000,
         parar=None):
    """Dormand-Prince 5(4) de paso adaptativo.

    parar(t, y) -> bool : si regresa True se detiene despues de ese paso.
    Regresa (t, Y)."""
    t = float(t0)
    y = np.array(y0, dtype=float)
    dt = dt0 if dt0 is not None else (t_fin - t0) * 1e-6
    T, Y = [t], [y.copy()]
    k1 = f(t, y)
    for _ in range(max_pasos):
        if t >= t_fin:
            break
        dt = min(dt, t_fin - t)
        K = [k1]
        for s in range(1, 7):
            ys = y + dt * sum(a * K[j] for j, a in enumerate(_A[s]) if a != 0)
            K.append(f(t + _C[s] * dt, ys))
        K = np.array(K)
        y5 = y + dt * (_B5 @ K)
        err_vec = dt * ((_B5 - _B4) @ K)
        escala = atol + rtol * np.maximum(np.abs(y), np.abs(y5))
        err = np.sqrt(np.mean((err_vec / escala) ** 2))
        if err <= 1.0:
            t += dt
            y = y5
            k1 = K[6]          # FSAL: la ultima etapa es la primera del siguiente paso
            T.append(t)
            Y.append(y.copy())
            if parar is not None and parar(t, y):
                break
        fac = 0.9 * err ** (-0.2) if err > 0 else 5.0
        dt *= min(5.0, max(0.2, fac))
    else:
        raise RuntimeError("dp45: se alcanzo max_pasos")
    return np.array(T), np.array(Y)
