"""
Validacion del modelo ("que no explote").

Corre siete pruebas, imprime una tabla PASA/FALLA y guarda el tablero
figuras/validacion.png. Incluye las dos pruebas obligatorias del proyecto:
  (i)  caso limite con solucion analitica conocida (orbita circular, Hohmann,
       angulo de desviacion de la hiperbola);
  (ii) conservacion de energia y momento angular, graficando el error
       relativo contra el tiempo con dos tamanos de paso.

Uso:  python validacion.py
"""

import sys
import time

import numpy as np

from orbitas import conicas as cn
from orbitas import cuerpos as cu
from orbitas import dos_cuerpos as dc
from orbitas import estilo as es
from orbitas.constantes import ANIO, DIA, MU_SOL, PLANETAS, UA

RESULTADOS = []   # (prueba, valor medido, criterio, pasa)


def registrar(nombre, valor, criterio, pasa):
    RESULTADOS.append((nombre, valor, criterio, bool(pasa)))
    estado = "PASA " if pasa else "FALLA"
    print(f"  [{estado}] {nombre:<38s} {valor:<22s} {criterio}")


# ---------------------------------------------------------------------------
def prueba_kepler():
    M = np.linspace(-np.pi, np.pi, 4001)
    peor_e = 0.0
    for e in [0.0, 0.1, 0.5, 0.9, 0.99, 0.999]:
        E = dc.kepler_eliptica(M, e)
        res = np.angle(np.exp(1j * (E - e * np.sin(E) - M)))   # residuo modulo 2 pi
        peor_e = max(peor_e, np.max(np.abs(res)))
    M = np.linspace(-80, 80, 4001)
    peor_h = 0.0
    for e in [1.0001, 1.01, 1.2, 2.0, 10.0, 100.0]:
        F = dc.kepler_hiperbolica(M, e)
        peor_h = max(peor_h, np.max(np.abs(e * np.sinh(F) - F - M) / (1 + np.abs(M))))
    registrar("Kepler eliptica (residuo)", f"{peor_e:.1e} rad", "< 1e-12", peor_e < 1e-12)
    registrar("Kepler hiperbolica (residuo)", f"{peor_h:.1e}", "< 1e-12", peor_h < 1e-12)


def prueba_elementos():
    rng = np.random.default_rng(5)
    peor = 0.0
    for _ in range(5000):
        r = rng.normal(size=3) * UA * rng.uniform(0.2, 10)
        v = rng.normal(size=3) * rng.uniform(1, 40)
        el = dc.estado_a_elementos(r, v, MU_SOL)
        r2, v2 = dc.elementos_a_estado(el["a"], el["e"], el["i"], el["Omega"],
                                       el["omega"], el["nu"], MU_SOL)
        peor = max(peor, np.linalg.norm(r2 - r) / np.linalg.norm(r),
                   np.linalg.norm(v2 - v) / np.linalg.norm(v))
    registrar("Estado->elementos->estado", f"{peor:.1e} (rel.)", "< 1e-9", peor < 1e-9)


def prueba_circular():
    """Caso limite + conservacion con dos pasos: la Tierra en orbita circular."""
    r = UA
    vc = np.sqrt(MU_SOL / r)
    T = dc.periodo(r, MU_SOL)
    y0 = np.array([r, 0, 0, 0, vc, 0])
    f = dc.derivada(MU_SOL)
    e0 = dc.energia(y0[:3], y0[3:], MU_SOL)
    h0 = np.linalg.norm(dc.momento_angular(y0[:3], y0[3:]))
    curvas = {}
    for etiqueta, dt in [("dt = 1 d", DIA), ("dt = 0.5 d", DIA / 2)]:
        n = int(round(10 * T / dt))
        t, Y = dc.rk4(f, 0.0, y0, dt, n)
        err_e = np.abs(dc.energia(Y[:, :3], Y[:, 3:], MU_SOL) / e0 - 1)
        err_h = np.abs(np.linalg.norm(dc.momento_angular(Y[:, :3], Y[:, 3:]), axis=1) / h0 - 1)
        curvas[etiqueta] = (t, err_e, err_h, dt)
    # cierre despues de un periodo exacto (con el paso fino, interpolando el ultimo tramo)
    dt = DIA / 2
    n = int(T // dt)
    _, Y = dc.rk4(f, 0.0, y0, dt, n)
    _, Y2 = dc.rk4(f, n * dt, Y[-1], T - n * dt, 1)
    cierre = np.linalg.norm(Y2[-1, :3] - y0[:3]) / r
    # orden del metodo: error de posicion contra la solucion exacta r(cos wt, sin wt).
    # Con pasos de 1 d todavia pesa el error radial (~dt^5); con pasos mas finos
    # domina el error de fase y aparece el orden 4 del metodo.
    w = vc / r
    err_pos = {}
    for lab, dt in [("dt = 1 d", DIA / 4), ("dt = 0.5 d", DIA / 8)]:
        n = int(round(10 * T / dt))
        t, Y = dc.rk4(f, 0.0, y0, dt, n)
        exacta = r * np.array([np.cos(w * t[-1]), np.sin(w * t[-1]), 0.0])
        err_pos[lab] = np.linalg.norm(Y[-1, :3] - exacta) / r
    p_pos = np.log2(err_pos["dt = 1 d"] / err_pos["dt = 0.5 d"])
    e1 = curvas["dt = 1 d"][1][-1]
    e2 = curvas["dt = 0.5 d"][1][-1]
    p_ene = np.log2(e1 / e2)
    registrar("Circular: cierre tras T", f"{cierre:.1e} (rel.)", "< 1e-8", cierre < 1e-8)
    registrar("Energia tras 10 T", f"{e2:.1e} (rel.)", "< 1e-8", e2 < 1e-8)
    registrar("Orden RK4 posicion (6h/3h)", f"p = {p_pos:.2f}", "3.5 < p < 4.5", 3.5 < p_pos < 4.5)
    # En energia el RK4 pierde ~ (w dt)^6 / 72 por paso: el error global escala con dt^5
    registrar("Orden RK4 energia", f"p = {p_ene:.2f}", "4.5 < p < 5.5", 4.5 < p_ene < 5.5)
    return curvas


def prueba_kepler_vs_numerico():
    """La propagacion analitica (Kepler) contra la integracion numerica."""
    salida = {}
    peor = 0.0
    casos = [("elipse e=0.7", 3 * UA, 0.7, 3), ("hiperbola e=1.8", -2 * UA, 1.8, None)]
    for nombre, a, e, nper in casos:
        r0, v0 = dc.elementos_a_estado(a, e, 0.3, 1.0, 0.5, -0.4, MU_SOL)
        t_fin = nper * dc.periodo(a, MU_SOL) if nper else 2 * ANIO
        t, Y = dc.dp45(dc.derivada(MU_SOL), 0.0, np.concatenate((r0, v0)), t_fin,
                       rtol=1e-12, atol=1e-6)
        rk, _ = dc.propagar_kepler(r0, v0, MU_SOL, t)
        dif = np.linalg.norm(Y[:, :3] - rk, axis=1) / np.linalg.norm(rk, axis=1)
        salida[nombre] = (t, dif)
        peor = max(peor, dif.max())
    registrar("Kepler analitico vs DP45", f"{peor:.1e} (rel.)", "< 1e-7", peor < 1e-7)
    return salida


def prueba_desviacion():
    """Angulo de desviacion: integracion numerica vs delta = 2 arcsin(1/e)."""
    p = PLANETAS["jupiter"]
    rps = np.array([1, 1.5, 2, 3, 5, 8, 12, 20, 30]) * p["radio"]
    datos = {}
    peor = 0.0
    for vinf in [5.0, 10.0, 15.0]:
        num, an = [], []
        for rp in rps:
            r = cn.sobrevuelo_numerico(vinf, rp, p["mu"])
            num.append(r["delta_num"])
            an.append(r["delta_an"])
        num, an = np.array(num), np.array(an)
        datos[vinf] = (rps, num, an)
        peor = max(peor, np.max(np.abs(np.degrees(num - an))))
    registrar("Desviacion num. vs formula", f"{peor:.1e} deg", "< 1e-4 deg", peor < 1e-4)
    return datos


def prueba_hohmann():
    """La elipse de Hohmann integrada numericamente llega a r2 en t_vuelo."""
    r1, r2 = PLANETAS["tierra"]["a"] * UA, PLANETAS["jupiter"]["a"] * UA
    h = cn.hohmann(r1, r2)
    y0 = np.array([r1, 0, 0, 0, h["v_peri"], 0])
    _, Y = dc.dp45(dc.derivada(MU_SOL), 0.0, y0, h["t_vuelo"], rtol=1e-12, atol=1e-6)
    err_r = abs(np.linalg.norm(Y[-1, :3]) / r2 - 1)
    err_v = abs(np.linalg.norm(Y[-1, 3:]) / h["v_apo"] - 1)
    registrar("Hohmann: r(t_vuelo) = r2", f"{err_r:.1e} (rel.)", "< 1e-9", err_r < 1e-9)
    registrar("Hohmann: v(t_vuelo) = v_apo", f"{err_v:.1e} (rel.)", "< 1e-9", err_v < 1e-9)


def prueba_empalmada():
    """Mision Tierra -> Jupiter en el modelo ideal: energia por tramo y v_inf."""
    s = cu.sistema_solar("ideal")
    d = cn.disenar_hohmann_sobrevuelo(s, "tierra", "jupiter", 10 * PLANETAS["jupiter"]["radio"])
    sim = cn.SimuladorEmpalmado(s)
    res = sim.simular(d["t0"], d["r0"], d["v0"], d["t0"] + d["hohmann"]["t_vuelo"] + 6 * ANIO,
                      excluir={"tierra"})
    # tramos contiguos
    cortes = np.flatnonzero(res.marco[1:] != res.marco[:-1]) + 1
    peor = 0.0
    for seg in np.split(np.arange(len(res.t)), cortes):
        em = res.energia_marco[seg]
        peor = max(peor, np.ptp(em) / abs(em.mean()))
    sal = res.eventos_de("salida")[0].datos
    vin, vout = np.linalg.norm(sal["v_rel_in"]), np.linalg.norm(sal["v_rel_out"])
    err_v = abs(vout / vin - 1)
    err_rp = abs(d["rp"] / (10 * PLANETAS["jupiter"]["radio"]) - 1)
    registrar("Empalmadas: energia/tramo", f"{peor:.1e} (rel.)", "< 1e-10", peor < 1e-10)
    registrar("Empalmadas: |v_inf| in=out", f"{err_v:.1e} (rel.)", "< 1e-9", err_v < 1e-9)
    registrar("Empalmadas: apuntado rp", f"{err_rp:.1e} (rel.)", "< 1e-3", err_rp < 1e-3)
    return res


# ---------------------------------------------------------------------------
def tablero(curvas, kvn, desv, ruta="figuras/validacion.png"):
    import matplotlib.pyplot as plt
    es.aplicar()
    fig = es.figura(13, 7.6)
    es.barra(fig, "Validacion del modelo // conicas empalmadas",
             f"{sum(r[3] for r in RESULTADOS)}/{len(RESULTADOS)} pruebas pasan",
             "orbitas v0.1 // unidades km-s // integradores rk4 + dp45",
             "tema 05 // mecanica analitica // uach")
    W, H = 0.255, 0.33
    xs = [0.06, 0.385, 0.71]
    ys = [0.53, 0.10]

    # (a) energia con dos pasos
    ax = fig.add_axes([xs[0], ys[0], W, H])
    for (lab, (t, ee, eh, dt)), c in zip(curvas.items(), [es.TINTA, es.NARANJA]):
        es.linea_brillo(ax, t / ANIO, np.maximum(ee, 1e-17), color=c, lw=0.9, brillo=0.6)
        ax.plot([], [], color=c, label=lab)
    ax.set_yscale("log")
    ax.set_xlabel("t [anios]")
    ax.set_ylim(1e-14, None)
    ax.set_ylabel(r"|$\Delta\varepsilon$ / $\varepsilon_0$|")
    ax.legend(loc="lower right")
    es.hud(ax, "Energia, orbita circular", "A1", "RK4 // 2 pasos")

    # (b) momento angular
    ax = fig.add_axes([xs[1], ys[0], W, H])
    for (lab, (t, ee, eh, dt)), c in zip(curvas.items(), [es.TINTA, es.NARANJA]):
        es.linea_brillo(ax, t / ANIO, np.maximum(eh, 1e-17), color=c, lw=0.9, brillo=0.6)
        ax.plot([], [], color=c, label=lab)
    ax.set_yscale("log")
    ax.set_xlabel("t [anios]")
    ax.set_ylim(1e-14, None)
    ax.set_ylabel(r"|$\Delta h$ / $h_0$|")
    ax.legend(loc="lower right")
    es.hud(ax, "Momento angular", "A2", "RK4 // 2 pasos")

    # (c) Kepler vs numerico
    ax = fig.add_axes([xs[2], ys[0], W, H])
    for (lab, (t, dif)), c in zip(kvn.items(), [es.TINTA, es.AZUL]):
        ax.plot(t / ANIO, np.maximum(dif, 1e-17), color=c, lw=0.8, label=lab)
    ax.set_yscale("log")
    ax.set_xlabel("t [anios]")
    ax.set_ylabel(r"|$r_{num} - r_{Kepler}$| / r")
    ax.legend(loc="lower right")
    es.hud(ax, "Kepler vs integrador", "A3", "DP45 rtol 1e-12")

    # (d) desviacion
    ax = fig.add_axes([xs[0], ys[1], W, H])
    rj = PLANETAS["jupiter"]["radio"]
    for (vinf, (rps, num, an)), c in zip(desv.items(), [es.NARANJA, es.TINTA, es.AZUL]):
        rr = np.geomspace(1, 30, 200) * rj
        delta = np.degrees(cn.sobrevuelo(vinf, rr, PLANETAS["jupiter"]["mu"])["delta"])
        ax.plot(rr / rj, delta, color=c, lw=0.8, alpha=0.8)
        ax.plot(rps / rj, np.degrees(num), "o", ms=3.5, mfc="none", mec=c, mew=0.8,
                label=f"v_inf {vinf:.0f} km/s")
    ax.set_xscale("log")
    ax.set_xlabel(r"$r_p$ [radios de Jupiter]")
    ax.set_ylabel(r"$\delta$ [grados]")
    ax.legend(loc="upper right")
    es.hud(ax, "Desviacion: formula vs DP45", "B1", "Jupiter")

    # (e) error de la desviacion
    ax = fig.add_axes([xs[1], ys[1], W, H])
    for (vinf, (rps, num, an)), c in zip(desv.items(), [es.NARANJA, es.TINTA, es.AZUL]):
        ax.plot(rps / rj, np.maximum(np.abs(np.degrees(num - an)), 1e-14), "-o", color=c,
                ms=2.5, lw=0.6, label=f"v_inf {vinf:.0f}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$r_p$ [radios de Jupiter]")
    ax.set_ylabel(r"|$\delta_{num} - \delta_{an}$| [grados]")
    ax.legend(loc="upper right")
    es.hud(ax, "Error de la desviacion", "B2", "< 1e-4 deg")

    # (f) tabla
    ax = fig.add_axes([xs[2], ys[1], W, H])
    ax.set_axis_off()
    es.esquinas(ax)
    es.hud(ax, "Resultados", "B3", time.strftime("%Y-%m-%d"), rejilla=False, corchetes=False)
    filas = [(n, v, "", es.TINTA if p else es.NARANJA) for n, v, c, p in RESULTADOS]
    es.lectura(ax, 0.03, 0.95, filas, ancho=196, paso=10.4)
    for k, (_, _, _, p) in enumerate(RESULTADOS):
        ax.annotate("PASA" if p else "FALLA", xy=(0.04, 0.95), xycoords="axes fraction",
                    xytext=(212, -k * 10.4), textcoords="offset points", size=6,
                    color=es.AZUL if p else es.NARANJA, va="top")
    return es.guardar(fig, ruta)


def main():
    t0 = time.time()
    print("Validacion del modelo")
    prueba_kepler()
    prueba_elementos()
    curvas = prueba_circular()
    kvn = prueba_kepler_vs_numerico()
    desv = prueba_desviacion()
    prueba_hohmann()
    prueba_empalmada()
    ruta = tablero(curvas, kvn, desv)
    n_ok = sum(r[3] for r in RESULTADOS)
    print(f"\n{n_ok}/{len(RESULTADOS)} pruebas pasan  ({time.time() - t0:.1f} s)  -> {ruta}")
    sys.exit(0 if n_ok == len(RESULTADOS) else 1)


if __name__ == "__main__":
    main()
