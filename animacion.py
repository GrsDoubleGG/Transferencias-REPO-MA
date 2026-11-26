"""
Animacion de la mision de prueba (conicas empalmadas) con la estetica HUD.

Uso:
  python animacion.py                              # MP4 Tierra -> Jupiter, rp = 10 R
  python animacion.py --destino saturno --rp 3
  python animacion.py --gif --segundos 12          # GIF mas ligero
  python animacion.py --fps 30 --segundos 20 --dpi 120

La escena (clase Escena) tambien la usa interactivo.py.
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter

from orbitas import conicas as cn
from orbitas import cuerpos as cu
from orbitas import estilo as es
from orbitas.constantes import ANIO, DIA, MU_SOL, ORDEN, PLANETAS, UA
from orbitas.datos import fecha_a_t, t_a_fecha

NOMBRE = dict(mercurio="Mercurio", venus="Venus", tierra="Tierra", marte="Marte",
              jupiter="Júpiter", saturno="Saturno", urano="Urano", neptuno="Neptuno")


# ---------------------------------------------------------------------------
# Datos de la mision
# ---------------------------------------------------------------------------
def preparar(origen="tierra", destino="jupiter", rp_radios=10.0, fecha="2026-11-08",
             anios_despues=8.0, lado=+1):
    """Disena y simula la mision. Regresa un dict con todo lo que dibuja la escena."""
    s = cu.sistema_solar("ideal")
    rp = rp_radios * PLANETAS[destino]["radio"]
    d = cn.disenar_hohmann_sobrevuelo(s, origen, destino, rp, t_ref=fecha_a_t(fecha), lado=lado)
    res = cn.SimuladorEmpalmado(s).simular(
        d["t0"], d["r0"], d["v0"], d["t0"] + d["hohmann"]["t_vuelo"] + anios_despues * ANIO,
        excluir={origen})
    ent = res.eventos_de("entrada", destino)
    sal = res.eventos_de("salida", destino)
    per = res.eventos_de("periapsis", destino)
    return dict(s=s, d=d, res=res, origen=origen, destino=destino, rp_radios=rp_radios,
                ent=ent[0] if ent else None, sal=sal[0] if sal else None,
                per=per[0] if per else None,
                impacto=bool(res.eventos_de("impacto")))


def tiempos_de_cuadro(datos, n_cuadros, lento=10.0):
    """Tiempos de simulacion para cada cuadro. Dentro de la esfera el reloj va
    'lento' veces mas despacio para que el sobrevuelo se vea."""
    res = datos["res"]
    t = np.linspace(res.t[0], res.t[-1], 20000)
    peso = np.ones_like(t)
    if datos["ent"] is not None:
        t_sal = datos["sal"].t if datos["sal"] is not None else res.t[-1]
        peso[(t >= datos["ent"].t) & (t <= t_sal)] = lento
    s = np.concatenate(([0], np.cumsum(peso[1:] * np.diff(t))))
    return np.interp(np.linspace(0, s[-1], n_cuadros), s, t)


# ---------------------------------------------------------------------------
# Escena
# ---------------------------------------------------------------------------
class _Brillo:
    """Linea con halo actualizable (4 capas)."""

    def __init__(self, ax, color, lw=1.0, brillo=1.0, zorder=4, ls="-"):
        self.capas = [ax.plot([], [], color=color, lw=lw * k, alpha=a * brillo, zorder=zorder,
                              solid_capstyle="round", ls=ls)[0]
                      for k, a in [(7.0, 0.035), (4.0, 0.07), (2.2, 0.14)]]
        self.capas.append(ax.plot([], [], color=color, lw=lw, zorder=zorder + 0.1, ls=ls)[0])

    def set_data(self, x, y):
        for c in self.capas:
            c.set_data(x, y)

    @property
    def artistas(self):
        return self.capas


class Escena:
    def __init__(self, fig, datos, titulo=True, caja=(0.0, 1.0)):
        """caja = (y0, alto) en fraccion de figura: permite dejar espacio abajo
        para controles (interactivo.py)."""
        self.fig = fig
        self.caja = caja
        self.armar(datos, titulo)

    def _y(self, y):
        return self.caja[0] + y * self.caja[1]

    def _rect(self, x, y, w, h):
        return [x, self._y(y), w, h * self.caja[1]]

    def borrar(self):
        for a in (self.ax, self.az, self.ae):
            a.remove()
        if hasattr(self.fig, "_capa_hud"):
            self.fig._capa_hud.remove()
            del self.fig._capa_hud

    # ----------------------------------------------------------------- armado
    def armar(self, datos, titulo=True):
        self.datos = datos
        fig, res, s = self.fig, datos["res"], datos["s"]
        dest, orig = datos["destino"], datos["origen"]
        self.pd = s[dest]
        R = self.pd.radio
        if titulo:
            es.barra(fig, f"Mision en vivo // {NOMBRE[orig]} > {NOMBRE[dest]}",
                     "conicas empalmadas // modelo ideal",
                     "orbitas v0.1 // reloj lento dentro de la esfera de influencia",
                     "tema 05 // mecanica analitica // uach")

        # --- vista heliocentrica
        ax = self.ax = fig.add_axes(self._rect(0.04, 0.08, 0.48, 0.78))
        ax.set_aspect("equal")
        ax.set_axis_off()
        rmax_tray = np.max(np.linalg.norm(res.r, axis=1)) / UA
        self.lim_max = min(max(rmax_tray, self.pd.a / UA) * 1.12, 40)
        self.vis = [n for n in ORDEN if PLANETAS[n]["a"] < self.lim_max * 1.02]
        th = np.linspace(0, 2 * np.pi, 361)
        for n in self.vis:
            a = PLANETAS[n]["a"]
            c = es.NARANJA_OSC if n == dest else es.REJILLA
            ax.plot(a * np.cos(th), a * np.sin(th), color=c, lw=0.6, ls=(0, (1, 2)), zorder=1)
        es.resplandor(ax, [0], [0], color=es.NARANJA, tam=30)
        ax.plot(res.r[:, 0] / UA, res.r[:, 1] / UA, color=es.TENUE, lw=0.5, alpha=0.5,
                ls=(0, (2, 3)), zorder=2)                       # ruta completa, tenue
        self.estela = _Brillo(ax, es.TINTA, lw=1.1, zorder=5)
        self.estela_soi = _Brillo(ax, es.NARANJA, lw=1.3, zorder=6)
        self.planetas = {}
        for n in self.vis:
            c = es.NARANJA if n == dest else (es.AZUL if n == orig else es.TINTA_2)
            p = ax.scatter([0], [0], s=14 if n in (dest, orig) else 6, c=c, zorder=7,
                           linewidths=0)
            txt = ax.annotate(es.mayus(NOMBRE[n]), xy=(0, 0), xytext=(6, 5),
                              textcoords="offset points", size=5.5, color=c, zorder=7)
            self.planetas[n] = (p, txt)
        self.nave = ax.plot([], [], "o", ms=3.5, color=es.TINTA, zorder=9)[0]
        self.nave_ret = ax.plot([], [], "o", ms=11, mfc="none", mec=es.TINTA, mew=0.6,
                                zorder=9)[0]
        es.hud(ax, "Vista heliocentrica", "11", "plano de la ecliptica // UA", rejilla=False)

        # --- zoom en el marco del planeta
        az = self.az = fig.add_axes(self._rect(0.6, 0.6, 0.17, 0.28))
        az.set_aspect("equal")
        az.set_facecolor(es.PANEL)
        self.w_zoom = max(datos["rp_radios"] * 6, 15)
        az.set_xlim(-self.w_zoom, self.w_zoom)
        az.set_ylim(-self.w_zoom, self.w_zoom)
        th2 = np.linspace(0, 2 * np.pi, 100)
        az.fill(np.cos(th2), np.sin(th2), color=es.AZUL_OSC, zorder=3)
        az.plot(np.cos(th2), np.sin(th2), color=es.AZUL, lw=0.6, zorder=4)
        sel = res.marco == dest
        self.rel_soi = np.empty((0, 3))
        if sel.any():
            Rp, _ = self.pd.estado(res.t[sel])
            rel = self.rel_soi = (res.r[sel] - Rp) / R
            az.plot(rel[:, 0], rel[:, 1], color=es.TENUE, lw=0.6, ls=(0, (2, 2)))
        self.zoom_tray = _Brillo(az, es.NARANJA, lw=1.0, zorder=5)
        self.zoom_nave = az.plot([], [], "o", ms=3.5, color=es.TINTA, zorder=8)[0]
        self.zoom_txt = az.text(0.5, 0.06, "", transform=az.transAxes, ha="center", size=5.5,
                                color=es.TINTA_2)
        az.tick_params(labelsize=5)
        az.set_xlabel(f"radios de {NOMBRE[dest]}", size=5.5)
        es.hud(az, "Marco del planeta", "12", "")

        # --- energia
        ae = self.ae = fig.add_axes(self._rect(0.6, 0.12, 0.36, 0.33))
        ta = (res.t - res.t[0]) / ANIO
        ae.plot(ta, res.energia_sol, color=es.NARANJA_OSC, lw=0.8)
        self.e_hecha = _Brillo(ae, es.NARANJA, lw=1.0)
        self.e_cursor = ae.axvline(0, color=es.TINTA_2, lw=0.6)
        self.e_punto = ae.plot([], [], "o", ms=3.5, color=es.TINTA, zorder=6)[0]
        ae.axhline(0, color=es.TENUE, lw=0.6, ls="--")
        ae.set_xlim(ta[0], ta[-1])
        lo, hi = np.percentile(res.energia_sol, [0.5, 99.5])
        pad = 0.15 * (hi - lo)
        ae.set_ylim(min(lo, 0) - pad, max(hi, 0) + pad)
        ae.set_xlabel("t desde el lanzamiento [anios]")
        ae.set_ylabel("ε heliocentrica [km²/s²]")
        es.hud(ae, "Energia especifica", "13", "salta solo en el sobrevuelo")

        # --- lecturas actualizables
        self.filas = ["fecha", "t + dias", "marco", "|r| sol", "|v| sol", "ε sol",
                      f"dist. {NOMBRE[dest]}"]
        self.unidades = ["", "", "", "UA", "km/s", "km²/s²", "1e6 km"]
        self.valores = []
        x0, y0 = 0.795, self._y(0.875)
        capa = es.capa(fig)
        capa.text(x0, y0 + 0.012 * self.caja[1], "TELEMETRIA", family=es.FUENTE_TITULO, size=6.5,
                  color=es.TINTA)
        for k, (f, u) in enumerate(zip(self.filas, self.unidades)):
            y = y0 - (0.032 + k * 0.032) * self.caja[1]
            capa.text(x0, y, es.mayus(f), size=6, color=es.TENUE)
            self.valores.append(capa.text(x0 + 0.14, y, "", size=6.8, color=es.TINTA, ha="right"))
            capa.text(x0 + 0.145, y, u, size=5.5, color=es.TENUE)
        # barra de progreso
        capa.plot([0.6, 0.96], [self._y(0.53)] * 2, color=es.REJILLA, lw=2.0, solid_capstyle="butt")
        self.progreso = capa.plot([0.6, 0.6], [self._y(0.53)] * 2, color=es.NARANJA, lw=2.0,
                                  solid_capstyle="butt")[0]
        self.marca_soi = []
        if datos["ent"] is not None:
            for ev in (datos["ent"], datos["sal"]):
                if ev is None:
                    continue
                f = (ev.t - res.t[0]) / (res.t[-1] - res.t[0])
                capa.plot([0.6 + 0.36 * f] * 2, [self._y(0.522), self._y(0.538)], color=es.TINTA_2, lw=0.6)
        self.estado_txt = capa.text(0.6, self._y(0.545), "", size=6, color=es.TINTA_2)
        self.lim_actual = None

    # ------------------------------------------------------------- actualizar
    def actualizar(self, t):
        d, res = self.datos, self.datos["res"]
        dest = d["destino"]
        k = np.searchsorted(res.t, t)
        k = int(np.clip(k, 1, len(res.t) - 1))
        f = (t - res.t[k - 1]) / max(res.t[k] - res.t[k - 1], 1e-9)
        r = res.r[k - 1] + f * (res.r[k] - res.r[k - 1])
        v = res.v[k - 1] + f * (res.v[k] - res.v[k - 1])
        eps = res.energia_sol[k - 1] + f * (res.energia_sol[k] - res.energia_sol[k - 1])
        marco = res.marco[k]
        x, y = r[0] / UA, r[1] / UA

        hecho = res.r[:k] / UA
        hx = np.append(hecho[:, 0], x)
        hy = np.append(hecho[:, 1], y)
        self.estela.set_data(hx, hy)
        sel = res.marco[:k] == dest
        if sel.any():
            xs = np.where(sel, hecho[:, 0], np.nan)
            ys = np.where(sel, hecho[:, 1], np.nan)
            if marco == dest:
                xs, ys = np.append(xs, x), np.append(ys, y)
            self.estela_soi.set_data(xs, ys)
        else:
            self.estela_soi.set_data([], [])
        self.nave.set_data([x], [y])
        self.nave_ret.set_data([x], [y])

        for n, (p, txt) in self.planetas.items():
            Rn, _ = d["s"][n].estado(t)
            p.set_offsets([[Rn[0] / UA, Rn[1] / UA]])
            txt.xy = (Rn[0] / UA, Rn[1] / UA)

        # camara: abre el encuadre conforme la nave se aleja
        objetivo = max(self.pd.a / UA * 1.12, np.hypot(x, y) * 1.25, 1.6)
        objetivo = min(objetivo, self.lim_max)
        self.lim_actual = objetivo if self.lim_actual is None else \
            self.lim_actual + 0.08 * (objetivo - self.lim_actual)
        L = self.lim_actual
        self.ax.set_xlim(-L, L)
        self.ax.set_ylim(-L, L)

        # zoom jovicentrico
        Rp, Vp = self.pd.estado(t)
        rel = (r - Rp) / self.pd.radio
        dist = np.linalg.norm(r - Rp)
        if marco == dest:
            sel2 = (res.marco[:k] == dest)
            Rps, _ = self.pd.estado(res.t[:k][sel2])
            rr = (res.r[:k][sel2] - Rps) / self.pd.radio
            self.zoom_tray.set_data(np.append(rr[:, 0], rel[0]), np.append(rr[:, 1], rel[1]))
            dentro = abs(rel[0]) < self.w_zoom and abs(rel[1]) < self.w_zoom
            self.zoom_nave.set_data([rel[0]], [rel[1]]) if dentro else self.zoom_nave.set_data([], [])
            self.zoom_txt.set_text("DENTRO DE LA ESFERA")
            self.zoom_txt.set_color(es.NARANJA)
        else:
            self.zoom_nave.set_data([], [])
            pasado = d["sal"] is not None and t > d["sal"].t
            self.zoom_txt.set_text("SOBREVUELO COMPLETO" if pasado else
                                   f"EN RUTA // {dist / 1e6:,.1f} 1E6 KM")
            self.zoom_txt.set_color(es.TINTA_2)
            if pasado:
                self.zoom_tray.set_data(self.rel_soi[:, 0], self.rel_soi[:, 1])
            else:
                self.zoom_tray.set_data([], [])

        ta = (t - res.t[0]) / ANIO
        self.e_hecha.set_data((res.t[:k] - res.t[0]) / ANIO, res.energia_sol[:k])
        self.e_cursor.set_xdata([ta, ta])
        self.e_punto.set_data([ta], [eps])

        vals = [t_a_fecha(t).strftime("%Y-%m-%d"), f"{(t - res.t[0]) / DIA:7.1f}",
                es.mayus(NOMBRE.get(marco, "Sol")), f"{np.linalg.norm(r) / UA:7.3f}",
                f"{np.linalg.norm(v):7.3f}", f"{eps:8.2f}", f"{dist / 1e6:9.1f}"]
        for txt, val in zip(self.valores, vals):
            txt.set_text(val)
        self.valores[2].set_color(es.NARANJA if marco == dest else es.TINTA)
        fr = (t - res.t[0]) / (res.t[-1] - res.t[0])
        self.progreso.set_xdata([0.6, 0.6 + 0.36 * fr])
        etapa = ("TRANSFERENCIA" if d["ent"] is None or t < d["ent"].t else
                 "SOBREVUELO" if d["sal"] is None or t <= d["sal"].t else "ESCAPE / NUEVA ORBITA")
        self.estado_txt.set_text(f"FASE // {etapa}   {fr * 100:5.1f} %")


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--origen", default="tierra")
    ap.add_argument("--destino", default="jupiter")
    ap.add_argument("--rp", type=float, default=10.0)
    ap.add_argument("--fecha", default="2026-11-08")
    ap.add_argument("--anios", type=float, default=8.0, help="anios simulados tras la llegada")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--segundos", type=float, default=20.0)
    ap.add_argument("--dpi", type=int, default=120)
    ap.add_argument("--gif", action="store_true")
    ap.add_argument("--salida", default=None)
    a = ap.parse_args()

    es.aplicar()
    datos = preparar(a.origen, a.destino, a.rp, a.fecha, a.anios)
    if datos["impacto"]:
        print("Aviso: la nave choca con el planeta (rp menor que el radio).")
    n = int(a.fps * a.segundos)
    ts = tiempos_de_cuadro(datos, n)
    fig = es.figura(12.8, 7.2)
    esc = Escena(fig, datos)
    anim = FuncAnimation(fig, lambda i: esc.actualizar(ts[i]), frames=n, blit=False)
    ext = "gif" if a.gif else "mp4"
    ruta = a.salida or f"figuras/animacion_{a.origen}_{a.destino}.{ext}"
    if a.gif:
        writer = PillowWriter(fps=a.fps)
    else:
        writer = FFMpegWriter(fps=a.fps, codec="libx264", bitrate=-1,
                              extra_args=["-pix_fmt", "yuv420p", "-preset", "veryfast",
                                          "-crf", "20"])

    def avance(i, total):
        if i % max(1, total // 10) == 0:
            print(f"  cuadro {i}/{total}")
    anim.save(ruta, writer=writer, dpi=a.dpi, progress_callback=avance,
              savefig_kwargs=dict(facecolor=es.FONDO))
    plt.close(fig)
    print("  ->", ruta)


if __name__ == "__main__":
    main()
