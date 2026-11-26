"""
Figuras del proyecto con la estetica HUD.

Uso:
  python figuras.py                     # todas
  python figuras.py sistema hohmann     # solo algunas
  python figuras.py mision --destino saturno --rp 3 --fecha 2026-11-08

Figuras:
  sistema     sistema solar 3D en la fecha pedida
  hohmann     transferencia de Hohmann con angulo de fase (modelo ideal)
  sobrevuelo  familia de hiperbolas + diagrama vectorial en ambos marcos
  desviacion  delta(r_p, v_inf), ganancia de rapidez y su maximo
  mision      mision de prueba con conicas empalmadas (modelo ideal)
"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np

from orbitas import conicas as cn
from orbitas import cuerpos as cu
from orbitas import dos_cuerpos as dc
from orbitas import estilo as es
from orbitas.constantes import ANIO, DIA, MU_SOL, ORDEN, PLANETAS, UA
from orbitas.datos import fecha_a_t, hay_datos_planetas, t_a_fecha

SALIDA = "figuras"
NOMBRE = dict(mercurio="Mercurio", venus="Venus", tierra="Tierra", marte="Marte",
              jupiter="Júpiter", saturno="Saturno", urano="Urano", neptuno="Neptuno")
PIE_IZQ = "orbitas v0.1 // conicas empalmadas // ecliptica j2000"
PIE_DER = "tema 05 // mecanica analitica // uach"


def _ruta(nombre):
    return os.path.join(SALIDA, nombre)


def _fecha(t):
    return t_a_fecha(t).strftime("%Y-%m-%d")


# ---------------------------------------------------------------------------
# 1. Sistema solar 3D
# ---------------------------------------------------------------------------
def fig_sistema(fecha="2026-11-08", modo="auto", interior=False, exagerar_z=1.0,
                destacar="jupiter"):
    if modo == "auto":
        modo = "horizons" if hay_datos_planetas() else "medio"
    nombres = ORDEN[:4] if interior else ORDEN
    s = cu.sistema_solar(modo, nombres)
    orbitas = cu.sistema_solar("medio", nombres)     # forma completa de cada orbita
    t = fecha_a_t(fecha)

    fig = es.figura(13, 7.6)
    es.barra(fig, "Sistema solar // vista heliocentrica",
             f"{fecha} // {'jpl horizons' if modo == 'horizons' else 'elementos medios j2000'}",
             PIE_IZQ, PIE_DER)
    ax = fig.add_axes([-0.04, 0.02, 0.78, 0.94], projection="3d")
    es.ejes_3d(ax)

    rmax = max(PLANETAS[n]["a"] * (1 + PLANETAS[n]["e"]) for n in nombres)
    radios = [0.5, 1.0, 1.5, 2.0] if interior else [1, 5, 10, 20, 30]
    es.anillos(ax, radios, [f"{r:g} UA" for r in radios], z=0.0, r_marcas=rmax * 1.08)
    es.resplandor(ax, [0], [0], [0], color=es.NARANJA, tam=40)

    filas = []
    etiquetas = []
    for n in nombres:
        p = orbitas[n]
        T = dc.periodo(p.a, MU_SOL)
        tt = t + np.linspace(0, T, 721)
        R, _ = p.estado(tt)
        x, y, z = R[:, 0] / UA, R[:, 1] / UA, R[:, 2] / UA * exagerar_z
        color = es.NARANJA if n == destacar else (es.AZUL if n == "tierra" else es.TINTA)
        arriba = np.where(z >= 0, z, np.nan)
        ax.plot(x, y, z, color=color, lw=0.6, alpha=0.25)                 # parte bajo la ecliptica
        es.linea_brillo(ax, x, y, arriba, color=color, lw=0.8, brillo=0.7)  # parte sobre la ecliptica
        Rp, Vp = s[n].estado(t)
        px, py, pz = Rp[0] / UA, Rp[1] / UA, Rp[2] / UA * exagerar_z
        ax.plot([px, px], [py, py], [0, pz], color=color, lw=0.5, ls=":", alpha=0.8)
        ax.scatter([px], [py], [0], s=4, c=color, alpha=0.6, linewidths=0)
        es.resplandor(ax, [px], [py], [pz], color=color, tam=7 if n != destacar else 11)
        if interior or PLANETAS[n]["a"] > 2:
            etiquetas.append((px, py, pz, f"ID {PLANETAS[n]['id_horizons']} {NOMBRE[n]}", color))
        filas.append((NOMBRE[n], f"{np.linalg.norm(Rp) / UA:6.3f}", "UA"))
        filas.append(("  v  //  r_soi", f"{np.linalg.norm(Vp):5.2f} // {s[n].r_soi / 1e6:6.3f}",
                      "km/s // 1e6 km", es.TINTA_2))

    lim = rmax * 1.1
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim * 0.3, lim * 0.3)
    ax.set_box_aspect((1, 1, 0.3), zoom=1.55)
    ax.view_init(elev=27, azim=-58)
    for k, (px, py, pz, txt, c) in enumerate(etiquetas):
        dy = (16 + 6 * (k % 3)) * (1 if k % 2 == 0 else -1)
        es.etiqueta_3d(ax, px, py, pz, txt, color=c, dx=14, dy=dy)
    if not interior:
        es.etiqueta_3d(ax, 0, -1.6, 0, "sistema interior: ver fig. aparte", color=es.TENUE,
                       dx=-40, dy=-40)

    es.lectura(fig.axes[-1], 0.74, 0.86, filas, titulo=f"Estado al {fecha}", ancho=150,
               paso=10.5, sistema="figure")
    es.lectura(fig.axes[-1], 0.74, 0.86 - (len(filas) * 10.5 + 40) / (7.6 * 72),
               [("Marco", "eclip. J2000", ""), ("Origen", "Sol", ""),
                ("Escala Z", f"x{exagerar_z:g}", ""),
                ("Fuente", "Horizons" if modo == "horizons" else "Standish", "")],
               titulo="Referencia", ancho=150, paso=10.5, sistema="figure")
    return es.guardar(fig, _ruta("sistema_interior_3d.png" if interior else "sistema_solar_3d.png"))


# ---------------------------------------------------------------------------
# 2. Hohmann
# ---------------------------------------------------------------------------
def fig_hohmann(origen="tierra", destino="jupiter", fecha="2026-11-08", r_parking=6578.0):
    s = cu.sistema_solar("ideal", [origen, destino])
    po, pd = s[origen], s[destino]
    t0, h = cn.ventana_hohmann(po, pd, fecha_a_t(fecha))
    tl = t0 + h["t_vuelo"]
    Ro, Vo = po.estado(t0)
    Rd0, _ = pd.estado(t0)
    Rd1, _ = pd.estado(tl)
    v0 = Vo / np.linalg.norm(Vo) * h["v_peri"]
    tt = np.linspace(0, h["t_vuelo"], 400)
    rt, _ = dc.propagar_kepler(Ro, v0, MU_SOL, tt)
    tp = np.arange(0, h["t_vuelo"], 10 * DIA)
    rp_, _ = dc.propagar_kepler(Ro, v0, MU_SOL, tp)
    phi = (cn.longitud(pd, t0) - cn.longitud(po, t0)) % (2 * np.pi)

    fig = es.figura(13, 7.6)
    es.barra(fig, f"Transferencia de Hohmann // {NOMBRE[origen]} > {NOMBRE[destino]}",
             f"ventana {_fecha(t0)} // modelo ideal: orbitas circulares coplanares",
             PIE_IZQ, PIE_DER)
    ax = fig.add_axes([0.05, 0.08, 0.55, 0.8])
    ax.set_aspect("equal")
    ax.set_axis_off()
    r2 = pd.a / UA
    es.anillos(ax, [po.a / UA, r2], [es.mayus(NOMBRE[origen]), es.mayus(NOMBRE[destino])],
               r_marcas=r2 * 1.06, color=es.TENUE)
    es.resplandor(ax, [0], [0], color=es.NARANJA, tam=35)
    es.linea_brillo(ax, rt[:, 0] / UA, rt[:, 1] / UA, color=es.NARANJA, lw=1.2)
    es.particulas(ax, rp_[:, 0] / UA, rp_[:, 1] / UA, color=es.TINTA, s=3, zorder=4)

    # angulo de fase
    a_o = np.arctan2(Ro[1], Ro[0])
    arco = np.linspace(a_o, a_o + phi, 60)
    ra = r2 * 0.32
    ax.plot(ra * np.cos(arco), ra * np.sin(arco), color=es.TINTA_2, lw=0.7)
    for ang in (a_o, a_o + phi):
        ax.plot([0, r2 * np.cos(ang)], [0, r2 * np.sin(ang)], color=es.TENUE, lw=0.5, ls="--")
    am = a_o + phi / 2
    ax.text(ra * 1.12 * np.cos(am), ra * 1.12 * np.sin(am), f"φ {np.degrees(phi):.1f}°",
            size=7, color=es.TINTA, ha="center", va="center")

    for R, txt, c in [(Ro, f"{NOMBRE[origen]} t0", es.AZUL),
                      (Rd0, f"{NOMBRE[destino]} t0", es.TINTA_2),
                      (Rd1, f"{NOMBRE[destino]} llegada", es.NARANJA)]:
        es.resplandor(ax, [R[0] / UA], [R[1] / UA], color=c, tam=10)
        es.marcador(ax, R[0] / UA, R[1] / UA, txt, color=c, triangulo=False, dx=8, dy=-12)
    lim = r2 * 1.18
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    es.hud(ax, "Plano de la ecliptica", "02", "puntos cada 10 dias", rejilla=False)

    v_inf_salida = h["dv1"]
    filas = [
        ("r1", f"{po.a / UA:.4f}", "UA"), ("r2", f"{pd.a / UA:.4f}", "UA"),
        ("a transferencia", f"{h['a_t'] / UA:.4f}", "UA"), ("e transferencia", f"{h['e_t']:.4f}", ""),
        ("v circular r1", f"{h['v1']:.3f}", "km/s"), ("v perihelio", f"{h['v_peri']:.3f}", "km/s"),
        ("dv1 = v_inf salida", f"{h['dv1']:.3f}", "km/s", es.NARANJA),
        ("v afelio", f"{h['v_apo']:.3f}", "km/s"), ("v circular r2", f"{h['v2']:.3f}", "km/s"),
        ("dv2 = v_inf llegada", f"{h['dv2']:.3f}", "km/s", es.NARANJA),
        ("dv total", f"{h['dv1'] + h['dv2']:.3f}", "km/s"),
        ("tiempo de vuelo", f"{h['t_vuelo'] / DIA:.1f}", "dias"),
        ("", f"{h['t_vuelo'] / ANIO:.3f}", "anios"),
        ("angulo de fase", f"{np.degrees(phi):.2f}", "grados"),
        ("periodo sinodico", f"{h['periodo_sinodico'] / DIA:.1f}", "dias"),
    ]
    es.lectura(ax, 1.08, 0.97, filas, titulo="Parametros de la transferencia", ancho=170)
    dv_p = cn.dv_desde_parking(v_inf_salida, PLANETAS[origen]["mu"], r_parking)
    es.lectura(ax, 1.08, 0.24, [
        ("orbita de parking", f"{r_parking - PLANETAS[origen]['radio']:.0f}", "km alt."),
        ("dv inyeccion", f"{dv_p:.3f}", "km/s", es.NARANJA),
        ("salida", _fecha(t0), ""), ("llegada", _fecha(tl), "")],
        titulo=f"Salida desde {NOMBRE[origen]}", ancho=170)
    return es.guardar(fig, _ruta(f"hohmann_{origen}_{destino}.png"))


# ---------------------------------------------------------------------------
# 3. Sobrevuelo: hiperbolas + diagrama vectorial
# ---------------------------------------------------------------------------
def _mision(origen, destino, rp_radios, fecha, anios_despues=8.0):
    s = cu.sistema_solar("ideal")
    rp = rp_radios * PLANETAS[destino]["radio"]
    d = cn.disenar_hohmann_sobrevuelo(s, origen, destino, rp, t_ref=fecha_a_t(fecha))
    sim = cn.SimuladorEmpalmado(s)
    res = sim.simular(d["t0"], d["r0"], d["v0"],
                      d["t0"] + d["hohmann"]["t_vuelo"] + anios_despues * ANIO,
                      excluir={origen})
    return s, d, res


def fig_sobrevuelo(origen="tierra", destino="jupiter", rp_radios=10.0, fecha="2026-11-08"):
    s, d, res = _mision(origen, destino, rp_radios, fecha)
    p = s[destino]
    ent = res.eventos_de("entrada", destino)[0]
    per = res.eventos_de("periapsis", destino)[0]
    vi, vo = cn.asintotas(per.datos["r_vec"], per.datos["v_vec"], p.mu)
    _, V = p.estado(per.t)
    v_inf = np.linalg.norm(vi)
    R = p.radio

    fig = es.figura(13, 7.6)
    es.barra(fig, f"Sobrevuelo de {NOMBRE[destino]} // conica hiperbolica",
             f"v_inf {v_inf:.3f} km/s // periapsis {_fecha(per.t)}", PIE_IZQ, PIE_DER)

    # --- (a) familia de hiperbolas en el marco del planeta, llegando por la izquierda
    ax = fig.add_axes([0.05, 0.1, 0.42, 0.75])
    ax.set_aspect("equal")
    caja = 42.0
    es.anillos(ax, [5, 10, 20, 40], ["5 R", "10 R", "20 R", "40 R"], marcas=False)
    th = np.linspace(0, 2 * np.pi, 200)
    ax.fill(np.cos(th), np.sin(th), color=es.AZUL_OSC, zorder=4)
    ax.plot(np.cos(th), np.sin(th), color=es.AZUL, lw=0.8, zorder=5)
    familia = [1.5, 3, 6, 12, 25]
    for rpr in sorted(set(familia + [rp_radios])):
        an = cn.sobrevuelo(v_inf, rpr * R, p.mu)
        b = an["b"]
        r0 = np.array([-1e3 * caja * R, b, 0.0])
        v0 = np.array([np.sqrt(v_inf**2 + 2 * p.mu / np.linalg.norm(r0)), 0, 0])
        el = dc.estado_a_elementos(r0, v0, p.mu)
        nu_lim = np.arccos(np.clip((el["p"] / (caja * 1.5 * R) - 1) / el["e"], -1, 1))
        nu = np.linspace(-nu_lim, nu_lim, 600)
        rr, _ = dc.elementos_a_estado(el["a"], el["e"], el["i"], el["Omega"], el["omega"],
                                      nu, p.mu)
        x, y = rr[:, 0] / R, -rr[:, 1] / R    # espejo: pasa por debajo, gira hacia arriba
        if rpr == rp_radios:
            es.linea_brillo(ax, x, y, color=es.NARANJA, lw=1.3, zorder=6)
            num = cn.sobrevuelo_numerico(v_inf, rpr * R, p.mu, factor_distancia=2e3)
            yy = num["y"]
            m = np.linalg.norm(yy[:, :3], axis=1) < caja * 1.4 * R
            es.particulas(ax, yy[m, 0] / R, -yy[m, 1] / R, color=es.TINTA, s=6, zorder=7)
            k = np.argmin(np.linalg.norm(rr, axis=1))
            es.reticula(ax, x[k], y[k], color=es.NARANJA)
            es.marcador(ax, x[k], y[k], f"rp {rpr:g} R", color=es.NARANJA, triangulo=False,
                        dx=8, dy=6)
            # direcciones asintoticas desde el planeta y el angulo entre ellas
            delta = an["delta"]
            for ang, txt in [(0.0, "dir. v_inf in"), (delta, "dir. v_inf out")]:
                L = 34
                ax.plot([0, L * np.cos(ang)], [0, L * np.sin(ang)], color=es.TINTA_2,
                        lw=0.6, ls=(0, (4, 3)), zorder=5)
                ax.text(L * np.cos(ang), L * np.sin(ang), "  " + es.mayus(txt), size=5.5,
                        color=es.TINTA_2, ha="left" if np.cos(ang) > 0 else "right")
            arco = np.linspace(0, delta, 80)
            ax.plot(14 * np.cos(arco), 14 * np.sin(arco), color=es.TINTA, lw=0.8, zorder=6)
            ax.text(16.5 * np.cos(delta / 2), 16.5 * np.sin(delta / 2),
                    f"δ {np.degrees(delta):.1f}°", size=7.5, color=es.TINTA, zorder=7)
        else:
            ax.plot(x, y, color=es.TINTA_2, lw=0.6, alpha=0.75, zorder=5)
            dentro = np.flatnonzero((np.abs(x) < caja * 0.9) & (np.abs(y) < caja * 0.9))
            j = dentro[-1]
            ax.text(x[j], y[j], f" {rpr:g} R", size=5.5, color=es.TENUE, va="center",
                    clip_on=True)
    ax.annotate("", xy=(-caja * 0.62, -caja * 0.86), xytext=(-caja * 0.95, -caja * 0.86),
                arrowprops=dict(arrowstyle="-|>", color=es.TINTA, lw=0.8))
    ax.text(-caja * 0.95, -caja * 0.82, "v_inf llegada", size=6, color=es.TINTA_2)
    ax.set_xlim(-caja, caja); ax.set_ylim(-caja, caja)
    ax.set_xlabel(f"x [radios de {NOMBRE[destino]}]")
    ax.set_ylabel("y [radios]")
    es.hud(ax, "Marco del planeta", "03", "misma v_inf // o = DP45", rejilla=False)

    # --- (b) diagrama vectorial: V_planeta a lo largo de +x
    ang0 = np.arctan2(V[1], V[0])
    rot = np.array([[np.cos(-ang0), -np.sin(-ang0)], [np.sin(-ang0), np.cos(-ang0)]])
    V2, vi2, vo2 = rot @ V[:2], rot @ vi[:2], rot @ vo[:2]
    hi, ho = V2 + vi2, V2 + vo2
    ax2 = fig.add_axes([0.53, 0.32, 0.25, 0.53])
    ax2.set_aspect("equal")
    circ = V2[:, None] + v_inf * np.array([np.cos(th), np.sin(th)])
    ax2.plot(circ[0], circ[1], color=es.TENUE, lw=0.6, ls=(0, (1, 2)))

    def flecha(a, b, c, lw=1.2, ls="-"):
        ax2.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="-|>", color=c, lw=lw,
                                                          ls=ls, shrinkA=0, shrinkB=0,
                                                          mutation_scale=9))
    flecha((0, 0), V2, es.AZUL, 1.4)
    flecha(V2, hi, es.TINTA, 1.0, "--")
    flecha(V2, ho, es.TINTA, 1.0)
    flecha((0, 0), hi, es.NARANJA, 1.0, "--")
    flecha((0, 0), ho, es.NARANJA, 1.4)
    flecha(hi, ho, es.TINTA_2, 0.6, ":")
    for pto, txt, c, dx, dy in [(V2 * 0.8, "V planeta", es.AZUL, -10, -22),
                                ((V2 + hi) / 2, "v_inf in", es.TINTA, -10, -12),
                                ((V2 + ho) / 2, "v_inf out", es.TINTA, 6, 0),
                                (hi * 0.3, "v in (sol)", es.NARANJA, -10, -12),
                                (ho * 0.5, "v out (sol)", es.NARANJA, -40, 8),
                                ((hi + ho) / 2, "Δv", es.TINTA_2, -16, 4)]:
        ax2.annotate(es.mayus(txt), xy=pto, xytext=(dx, dy), textcoords="offset points",
                     size=5.8, color=c)
    m = max(np.abs(np.concatenate([V2, hi, ho, circ.ravel()]))) * 1.1
    ax2.set_xlim(-0.08 * m, m)
    ytop = max(ho[1], hi[1], V2[1] + v_inf) * 1.35
    ybot = min(ho[1], hi[1], V2[1] - v_inf) * 1.35
    ax2.set_ylim(ybot, ytop)
    ax2.set_xlabel("v paralela a V planeta [km/s]")
    ax2.set_ylabel("v perpendicular [km/s]")
    es.hud(ax2, "Velocidades", "04", "ambos marcos")

    dv = np.linalg.norm(vo - vi)
    sal = res.eventos_de("salida", destino)[0]
    an = cn.sobrevuelo(v_inf, per.datos["rp"], p.mu)
    filas = [("v_inf", f"{v_inf:.3f}", "km/s"), ("rp", f"{per.datos['rp'] / R:.3f}", "R"),
             ("rp", f"{per.datos['rp']:.0f}", "km"), ("e hiperbola", f"{an['e']:.4f}", ""),
             ("b impacto", f"{an['b'] / R:.3f}", "R"),
             ("delta (formula)", f"{np.degrees(an['delta']):.3f}", "grados", es.NARANJA),
             ("delta (asintotas)", f"{np.degrees(cn.angulo_entre(vi, vo)):.3f}", "grados"),
             ("|dv| = 2 v_inf / e", f"{dv:.3f}", "km/s", es.NARANJA),
             ("|V planeta|", f"{np.linalg.norm(V):.3f}", "km/s"),
             ("|v| sol antes", f"{np.linalg.norm(hi):.3f}", "km/s"),
             ("|v| sol despues", f"{np.linalg.norm(ho):.3f}", "km/s", es.NARANJA),
             ("d energia sol", f"{sal.datos['de_sol']:.2f}", "km2/s2")]
    es.lectura(ax2, 1.12, 1.0, filas, titulo="Lectura del sobrevuelo", ancho=135)
    es.lectura(ax2, -0.05, -0.23, [
        ("marco planeta", "|v_inf| entra = sale; solo gira δ", ""),
        ("marco sol", "v = V + v_inf; la suma cambia", ""),
        ("energia", "sale del momento del planeta", "")], ancho=250, paso=10)
    return es.guardar(fig, _ruta(f"sobrevuelo_{destino}.png"))


# ---------------------------------------------------------------------------
# 4. Desviacion y ganancia
# ---------------------------------------------------------------------------
def fig_desviacion(destino="jupiter", v_mision=None, rp_mision=None):
    p = PLANETAS[destino]
    R, mu = p["radio"], p["mu"]
    rr = np.geomspace(1, 100, 300)
    vinfs = [2.5, 5.0, 10.0, 15.0, 20.0]
    colores = [es.TENUE, es.TINTA_2, es.TINTA, es.AZUL, es.NARANJA]

    fig = es.figura(13, 7.6)
    es.barra(fig, f"Desviacion y ganancia // {NOMBRE[destino]}",
             f"mu {mu:.4e} km3/s2 // R {R:.0f} km", PIE_IZQ, PIE_DER)
    W, H, y0 = 0.26, 0.62, 0.17
    ax1 = fig.add_axes([0.06, y0, W, H])
    ax2 = fig.add_axes([0.385, y0, W, H])
    ax3 = fig.add_axes([0.71, y0, W, H])
    for vinf, c in zip(vinfs, colores):
        an = cn.sobrevuelo(vinf, rr * R, mu)
        es.linea_brillo(ax1, rr, np.degrees(an["delta"]), color=c, lw=0.9, brillo=0.5)
        es.linea_brillo(ax2, rr, an["dv"], color=c, lw=0.9, brillo=0.5)
        ax1.text(rr[-1] * 1.05, np.degrees(an["delta"][-1]), f"{vinf:g}", size=5.5, color=c,
                 va="center")
        ax2.plot([1], [an["dv"][0]], "o", ms=3, color=c)
        for rpr in [1, 3, 10, 30]:
            num = cn.sobrevuelo_numerico(vinf, rpr * R, mu, factor_distancia=1e4)
            ax1.plot([rpr], [np.degrees(num["delta_num"])], "o", ms=3.2, mfc="none",
                     mec=c, mew=0.7)
    if v_mision and rp_mision:
        an = cn.sobrevuelo(v_mision, rp_mision * R, mu)
        for ax, yv in [(ax1, np.degrees(an["delta"])), (ax2, an["dv"])]:
            es.reticula(ax, rp_mision, yv, color=es.NARANJA, tam=7)
            es.marcador(ax, rp_mision, yv, "mision", color=es.NARANJA, triangulo=False)
    for ax in (ax1, ax2):
        ax.set_xscale("log")
        ax.set_xlabel(f"rp [radios de {NOMBRE[destino]}]")
    ax1.set_ylabel("δ [grados]")
    ax2.set_ylabel("|Δv| [km/s]")
    es.hud(ax1, "Desviacion", "05", "o = DP45")
    es.hud(ax2, "Ganancia de rapidez", "06", "2 v_inf / e")
    ax1.text(0.04, 0.05, "NUMERO AL FINAL = V_INF [KM/S]", transform=ax1.transAxes, size=5.5,
             color=es.TENUE)

    # maximo absoluto: rp = R, Δv(v_inf) = 2 v_inf / (1 + R v_inf^2 / mu)
    vv = np.linspace(0.1, 3 * np.sqrt(mu / R), 400)
    dvm = 2 * vv / (1 + R * vv**2 / mu)
    vstar = np.sqrt(mu / R)
    es.linea_brillo(ax3, vv, dvm, color=es.NARANJA, lw=1.1)
    es.reticula(ax3, vstar, vstar, color=es.TINTA)
    ax3.axvline(vstar, color=es.TENUE, lw=0.5, ls="--")
    es.marcador(ax3, vstar, vstar, f"max {vstar:.1f} km/s", color=es.TINTA, triangulo=False,
                dx=8, dy=-14)
    ax3.set_xlabel("v_inf [km/s]")
    ax3.set_ylabel("|Δv| maxima (rp = R) [km/s]")
    ax3.set_ylim(0, vstar * 1.25)
    es.hud(ax3, "Maximo absoluto", "07", "rp = R")
    es.lectura(ax3, 0.4, 0.3, [
        ("v_inf optima", f"{vstar:.2f}", "km/s"),
        ("Δv maxima", f"{vstar:.2f}", "km/s", es.NARANJA),
        ("δ en el optimo", "60.00", "grados")], ancho=120)
    return es.guardar(fig, _ruta(f"desviacion_{destino}.png"))


# ---------------------------------------------------------------------------
# 5. Mision completa con conicas empalmadas
# ---------------------------------------------------------------------------
def fig_mision(origen="tierra", destino="jupiter", rp_radios=10.0, fecha="2026-11-08",
               anios_despues=8.0):
    s, d, res = _mision(origen, destino, rp_radios, fecha, anios_despues)
    p = s[destino]
    ent = res.eventos_de("entrada", destino)[0]
    sal = res.eventos_de("salida", destino)[0]
    per = res.eventos_de("periapsis", destino)[0]

    fig = es.figura(13, 7.6)
    es.barra(fig, f"Mision de prueba // {NOMBRE[origen]} > {NOMBRE[destino]} > espacio profundo",
             f"salida {_fecha(d['t0'])} // conicas empalmadas // modelo ideal",
             PIE_IZQ, PIE_DER)
    ax = fig.add_axes([0.03, 0.08, 0.5, 0.8])
    ax.set_aspect("equal")
    ax.set_axis_off()

    # orbitas antes y despues del sobrevuelo (conicas heliocentricas completas)
    i_ent = np.searchsorted(res.t, ent.t)
    i_sal = np.searchsorted(res.t, sal.t) + 1
    ri, vi_ = res.r[i_ent - 1], res.v[i_ent - 1]
    ro, vo_ = res.r[i_sal], res.v[i_sal]
    rmax = 1.0
    for r_, v_, c, ls in [(ri, vi_, es.TINTA_2, (0, (2, 3))), (ro, vo_, es.AZUL, (0, (2, 3)))]:
        el = dc.estado_a_elementos(r_, v_, MU_SOL)
        nu = np.linspace(-np.pi, np.pi, 720) if el["e"] < 1 else \
            np.linspace(-0.97, 0.97, 720) * np.arccos(-1 / el["e"])
        rr, _ = dc.elementos_a_estado(el["a"], el["e"], el["i"], el["Omega"], el["omega"], nu, MU_SOL)
        ax.plot(rr[:, 0] / UA, rr[:, 1] / UA, color=c, lw=0.6, ls=ls)
        rmax = max(rmax, np.max(np.linalg.norm(rr, axis=1)) / UA if el["e"] < 1 else 0)
    lim = min(max(rmax, np.max(np.linalg.norm(res.r, axis=1)) / UA) * 1.08, 40)

    nombres_vis = [n for n in ORDEN if PLANETAS[n]["a"] < lim]
    radios = [PLANETAS[n]["a"] for n in nombres_vis]
    es.anillos(ax, radios, None, r_marcas=lim * 0.98, color=es.REJILLA)
    for n in nombres_vis:
        if PLANETAS[n]["a"] > 4:
            a = PLANETAS[n]["a"]
            ax.text(a * np.cos(np.radians(-80)), a * np.sin(np.radians(-80)), es.mayus(NOMBRE[n]),
                    size=5, color=es.TENUE, ha="center")
    es.resplandor(ax, [0], [0], color=es.NARANJA, tam=30)

    # trayectoria por tramo
    cortes = np.flatnonzero(res.marco[1:] != res.marco[:-1]) + 1
    for seg in np.split(np.arange(len(res.t)), cortes):
        m = res.marco[seg[0]]
        c = es.NARANJA if m != "sol" else es.TINTA
        es.linea_brillo(ax, res.r[seg, 0] / UA, res.r[seg, 1] / UA, color=c, lw=1.0, zorder=5)
    # particulas cada 20 dias (densidad = rapidez lenta)
    tg = np.arange(res.t[0], res.t[-1], 20 * DIA)
    xg = np.interp(tg, res.t, res.r[:, 0]) / UA
    yg = np.interp(tg, res.t, res.r[:, 1]) / UA
    es.particulas(ax, xg, yg, color=es.TINTA, s=2.5, zorder=6)

    for t_ev, txt, c in [(d["t0"], f"lanzamiento {_fecha(d['t0'])}", es.AZUL),
                         (per.t, f"periapsis {_fecha(per.t)}", es.NARANJA),
                         (res.t[-1], f"fin {_fecha(res.t[-1])}", es.TINTA_2)]:
        k = np.argmin(np.abs(res.t - t_ev))
        es.reticula(ax, res.r[k, 0] / UA, res.r[k, 1] / UA, color=c, tam=7)
        es.marcador(ax, res.r[k, 0] / UA, res.r[k, 1] / UA, txt, color=c, triangulo=False,
                    dx=9, dy=-12)
    for n, tt, c in [(origen, d["t0"], es.AZUL), (destino, per.t, es.NARANJA)]:
        R, _ = s[n].estado(tt)
        es.resplandor(ax, [R[0] / UA], [R[1] / UA], color=c, tam=8)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    es.hud(ax, "Trayectoria heliocentrica", "08",
           "crema: tramo sol // naranja: dentro de la esfera", rejilla=False)

    # inset: tramo dentro de la esfera, marco del planeta
    axi = fig.add_axes([0.415, 0.12, 0.11, 0.18])
    axi.set_facecolor(es.PANEL)
    axi.set_aspect("equal")
    sel = res.marco == destino
    Rp, _ = p.estado(res.t[sel])
    rel = (res.r[sel] - Rp) / p.radio
    th = np.linspace(0, 2 * np.pi, 100)
    axi.fill(np.cos(th), np.sin(th), color=es.AZUL_OSC)
    axi.plot(np.cos(th), np.sin(th), color=es.AZUL, lw=0.6)
    es.linea_brillo(axi, rel[:, 0], rel[:, 1], color=es.NARANJA, lw=0.9)
    w = per.datos["rp"] / p.radio * 6
    axi.set_xlim(-w, w); axi.set_ylim(-w, w)
    axi.tick_params(labelsize=5)
    axi.set_xlabel(f"radios de {NOMBRE[destino]}", size=5.5)
    es.hud(axi, "Zoom", "8B", "", rejilla=True)

    # paneles de rapidez y energia
    t_an = (res.t - d["t0"]) / ANIO
    axv = fig.add_axes([0.6, 0.55, 0.36, 0.3])
    axe = fig.add_axes([0.6, 0.12, 0.36, 0.3])
    rap = np.linalg.norm(res.v, axis=1)
    es.linea_brillo(axv, t_an, rap, color=es.TINTA, lw=0.9, brillo=0.6)
    v_esc = np.sqrt(2 * MU_SOL / np.linalg.norm(res.r, axis=1))
    axv.plot(t_an, v_esc, color=es.TENUE, lw=0.7, ls="--")
    axv.text(t_an[-1], v_esc[-1], " escape", size=5.5, color=es.TENUE, va="center")
    es.linea_brillo(axe, t_an, res.energia_sol, color=es.NARANJA, lw=1.0)
    axe.axhline(0, color=es.TENUE, lw=0.6, ls="--")
    axe.text(t_an[0], 0, " ε = 0 (escape)", size=5.5, color=es.TENUE, va="bottom")
    for axx in (axv, axe):
        for tev in (ent.t, sal.t):
            axx.axvline((tev - d["t0"]) / ANIO, color=es.NARANJA_OSC, lw=0.8)
        axx.axvspan((ent.t - d["t0"]) / ANIO, (sal.t - d["t0"]) / ANIO, color=es.NARANJA,
                    alpha=0.06, lw=0)
    axv.set_ylabel("|v| heliocentrica [km/s]")
    axe.set_ylabel("ε heliocentrica [km²/s²]")
    axe.set_xlabel("t desde el lanzamiento [anios]")
    es.hud(axv, "Rapidez", "09", "marco sol")
    es.hud(axe, "Energia especifica", "10", "constante en cada tramo")
    es.lectura(axe, 0.45, 0.52, [
        ("dentro de la esfera", f"{(sal.t - ent.t) / DIA:.1f}", "dias"),
        ("salto de ε sol", f"{sal.datos['de_sol']:+.2f}", "km²/s²", es.NARANJA),
        ("v_inf (energia)", f"{ent.datos['v_inf']:.3f}", "km/s"),
        ("|v_rel| en el borde", f"{np.linalg.norm(ent.datos['v_rel']):.3f}", "km/s"),
        ("rp", f"{per.datos['rp'] / p.radio:.2f}", "R"),
        ("δ medido en el borde", f"{np.degrees(sal.datos['delta_soi']):.2f}", "grados")],
        ancho=150, paso=10)
    return es.guardar(fig, _ruta(f"mision_{origen}_{destino}.png"))


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("figuras", nargs="*", default=["todas"])
    ap.add_argument("--origen", default="tierra")
    ap.add_argument("--destino", default="jupiter")
    ap.add_argument("--rp", type=float, default=10.0, help="periapsis en radios del destino")
    ap.add_argument("--fecha", default="2026-11-08")
    ap.add_argument("--modo", default="auto", choices=["auto", "medio", "horizons"])
    ap.add_argument("--z", type=float, default=1.0, help="exageracion del eje z en el 3D")
    a = ap.parse_args()
    es.aplicar()
    pedir = set(a.figuras)
    todas = "todas" in pedir
    hechas = []
    if todas or "sistema" in pedir:
        hechas.append(fig_sistema(a.fecha, a.modo, False, a.z, a.destino))
        hechas.append(fig_sistema(a.fecha, a.modo, True, a.z, a.destino))
    if todas or "hohmann" in pedir:
        hechas.append(fig_hohmann(a.origen, a.destino, a.fecha))
    if todas or "sobrevuelo" in pedir:
        hechas.append(fig_sobrevuelo(a.origen, a.destino, a.rp, a.fecha))
    if todas or "desviacion" in pedir:
        _, _, res = _mision(a.origen, a.destino, a.rp, a.fecha, 0.5)
        ent = res.eventos_de("entrada", a.destino)[0]
        hechas.append(fig_desviacion(a.destino, ent.datos["v_inf"], a.rp))
    if todas or "mision" in pedir:
        hechas.append(fig_mision(a.origen, a.destino, a.rp, a.fecha))
    for h in hechas:
        print("  ->", h)


if __name__ == "__main__":
    main()
