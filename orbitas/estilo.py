"""
Estetica de interfaz sci-fi (HUD) para matplotlib.

Fondo casi negro con vineta, tinta crema, acento naranja quemado y azul acero.
Tipografias: B612 Mono (la fuente de las cabinas de Airbus) para numeros y
etiquetas, y Michroma para encabezados. Ambas con licencia SIL OFL, incluidas
en orbitas/fuentes/. Si no cargan, se usa DejaVu Sans Mono.

Uso tipico:
    from orbitas import estilo as es
    es.aplicar()
    fig = es.figura(12, 7)
    ax = fig.add_axes([...])
    es.hud(ax, "SOBREVUELO", "03", "MARCO JOVICENTRICO")
    es.linea_brillo(ax, x, y)
    es.guardar(fig, "salida.png")
"""

import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap

# ---------------------------------------------------------------------------
# Paleta
# ---------------------------------------------------------------------------
FONDO = "#060708"
FONDO_CENTRO = "#121519"
PANEL = "#0c0e10"
TINTA = "#e6e0d2"        # crema
TINTA_2 = "#a9a497"      # crema apagada
TENUE = "#5f5c56"        # gris calido
REJILLA = "#202327"
NARANJA = "#e2702e"
NARANJA_OSC = "#6b2f12"
AZUL = "#4f8799"
AZUL_OSC = "#1b3039"

PALETA = dict(fondo=FONDO, panel=PANEL, tinta=TINTA, tinta_2=TINTA_2, tenue=TENUE,
              rejilla=REJILLA, naranja=NARANJA, naranja_osc=NARANJA_OSC,
              azul=AZUL, azul_osc=AZUL_OSC)

FUENTE = "B612 Mono"
FUENTE_TITULO = "Michroma"
_CARPETA_FUENTES = os.path.join(os.path.dirname(__file__), "fuentes")


def mayus(texto):
    """Mayusculas sin tocar letras griegas (si no, delta se vuelve Delta y epsilon una E)."""
    return "".join(c if "\u0370" <= c <= "\u03ff" else c.upper() for c in str(texto))


def aplicar():
    """Registra las fuentes y ajusta rcParams. Llamar una vez al inicio."""
    for f in os.listdir(_CARPETA_FUENTES):
        if f.lower().endswith((".ttf", ".otf")):
            font_manager.fontManager.addfont(os.path.join(_CARPETA_FUENTES, f))
    mpl.rcParams.update({
        "figure.facecolor": FONDO,
        "savefig.facecolor": FONDO,
        "savefig.dpi": 220,
        "axes.facecolor": "none",
        "axes.edgecolor": TENUE,
        "axes.linewidth": 0.6,
        "axes.labelcolor": TINTA_2,
        "axes.labelsize": 7.5,
        "axes.titlesize": 8,
        "axes.unicode_minus": False,
        "axes.prop_cycle": mpl.cycler(color=[TINTA, NARANJA, AZUL, TINTA_2]),
        "font.family": [FUENTE, "DejaVu Sans Mono"],
        "font.size": 8,
        "text.color": TINTA,
        "mathtext.fontset": "custom",
        "mathtext.rm": FUENTE,
        "mathtext.it": FUENTE,
        "mathtext.bf": f"{FUENTE}:bold",
        "mathtext.cal": FUENTE,
        "mathtext.sf": FUENTE,
        "mathtext.tt": FUENTE,
        "mathtext.fallback": "stixsans",
        "xtick.color": TENUE, "ytick.color": TENUE,
        "xtick.labelcolor": TINTA_2, "ytick.labelcolor": TINTA_2,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.size": 3.5, "ytick.major.size": 3.5,
        "xtick.minor.size": 1.8, "ytick.minor.size": 1.8,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "grid.color": REJILLA, "grid.linestyle": ":", "grid.linewidth": 0.6,
        "legend.frameon": False, "legend.fontsize": 6.5, "legend.labelcolor": TINTA_2,
        "lines.linewidth": 1.1,
        "lines.solid_capstyle": "round",
    })


# ---------------------------------------------------------------------------
# Figura y marco
# ---------------------------------------------------------------------------
def figura(ancho=12.0, alto=7.0, vineta=True):
    fig = plt.figure(figsize=(ancho, alto))
    if vineta:
        fondo = fig.add_axes([0, 0, 1, 1], zorder=-100)
        y, x = np.mgrid[-1:1:400j, -1:1:400j]
        d = np.sqrt((x * 0.9) ** 2 + (y * 1.1) ** 2)
        cmap = LinearSegmentedColormap.from_list("vineta", [FONDO_CENTRO, FONDO])
        fondo.imshow(np.clip(d / 1.25, 0, 1), cmap=cmap, aspect="auto",
                     extent=(0, 1, 0, 1), interpolation="bicubic")
        fondo.set_axis_off()
    return fig


def barra(fig, titulo, derecha="", pie_izq="", pie_der=""):
    """Franja de estado arriba y abajo de la figura."""
    fig.text(0.02, 0.962, mayus(titulo), family=FUENTE_TITULO, size=10, color=TINTA,
             va="center")
    fig.text(0.98, 0.962, mayus(derecha), size=7, color=TINTA_2, va="center", ha="right")
    fig.add_artist(plt.Line2D([0.02, 0.98], [0.938, 0.938], color=TENUE, lw=0.5,
                              transform=fig.transFigure))
    fig.add_artist(plt.Line2D([0.02, 0.075], [0.938, 0.938], color=NARANJA, lw=2.2,
                              transform=fig.transFigure, solid_capstyle="butt"))
    fig.add_artist(plt.Line2D([0.02, 0.98], [0.045, 0.045], color=REJILLA, lw=0.5,
                              transform=fig.transFigure))
    fig.text(0.02, 0.025, mayus(pie_izq), size=6, color=TENUE, va="center")
    fig.text(0.98, 0.025, mayus(pie_der), size=6, color=TENUE, va="center", ha="right")


def esquinas(ax, largo=0.035, color=TINTA_2, lw=0.9):
    """Corchetes en las cuatro esquinas del area de datos."""
    alto = largo * ax.bbox.width / max(ax.bbox.height, 1)
    for x0, y0, sx, sy in [(0, 0, 1, 1), (1, 0, -1, 1), (0, 1, 1, -1), (1, 1, -1, -1)]:
        ax.plot([x0, x0 + sx * largo], [y0, y0], transform=ax.transAxes, color=color,
                lw=lw, clip_on=False, solid_capstyle="butt")
        ax.plot([x0, x0], [y0, y0 + sy * alto], transform=ax.transAxes, color=color,
                lw=lw, clip_on=False, solid_capstyle="butt")


def hud(ax, titulo, codigo="01", sub="", rejilla=True, corchetes=True, spines=False):
    """Viste un eje 2D: encabezado con etiqueta naranja, corchetes y rejilla."""
    for s in ax.spines.values():
        s.set_visible(spines)
        s.set_color(REJILLA)
    if rejilla:
        ax.grid(True)
    ax.tick_params(which="both", top=True, right=True)
    if corchetes:
        esquinas(ax)
    ax.annotate(f"{codigo}", xy=(0, 1), xycoords="axes fraction", xytext=(1, 9),
                textcoords="offset points", family=FUENTE_TITULO, size=6.5, color=FONDO,
                va="bottom", bbox=dict(boxstyle="square,pad=0.35", fc=NARANJA, ec="none"))
    ax.annotate(mayus(titulo), xy=(0, 1), xycoords="axes fraction", xytext=(24, 9),
                textcoords="offset points", family=FUENTE_TITULO, size=7.5, color=TINTA,
                va="bottom")
    if sub:
        ax.annotate(mayus(sub), xy=(1, 1), xycoords="axes fraction", xytext=(0, 9),
                    textcoords="offset points", size=6, color=TENUE, va="bottom", ha="right")
    ax.annotate("", xy=(1, 1), xycoords="axes fraction", xytext=(0, 1),
                arrowprops=dict(arrowstyle="-", color=REJILLA, lw=0.5,
                                shrinkA=0, shrinkB=0))


# ---------------------------------------------------------------------------
# Marcas
# ---------------------------------------------------------------------------
def linea_brillo(ax, x, y, z=None, color=TINTA, lw=1.0, brillo=1.0, zorder=3, **kw):
    """Linea con halo: capas anchas y transparentes debajo del trazo."""
    pts = (x, y) if z is None else (x, y, z)
    for ancho, alfa in [(7.0, 0.035), (4.0, 0.07), (2.2, 0.14)]:
        ax.plot(*pts, color=color, lw=lw * ancho, alpha=alfa * brillo,
                solid_capstyle="round", zorder=zorder - 0.5)
    return ax.plot(*pts, color=color, lw=lw, zorder=zorder, **kw)


def particulas(ax, x, y, z=None, color=TINTA, s=1.2, alfa=0.85, zorder=3, **kw):
    """Nube de puntos finos (rasterizada para no inflar los PDF)."""
    pts = (x, y) if z is None else (x, y, z)
    return ax.scatter(*pts, s=s, c=color, alpha=alfa, linewidths=0, zorder=zorder,
                      rasterized=True, **kw)


def resplandor(ax, x, y, z=None, color=NARANJA, tam=60, zorder=5):
    """Punto luminoso (Sol, planeta activo)."""
    pts = (x, y) if z is None else (x, y, z)
    for f, a in [(18, 0.03), (9, 0.06), (4, 0.12), (1.8, 0.3)]:
        ax.scatter(*pts, s=tam * f, c=color, alpha=a, linewidths=0, zorder=zorder)
    ax.scatter(*pts, s=tam * 0.5, c=TINTA, linewidths=0, zorder=zorder + 0.1)


def marcador(ax, x, y, texto, color=TINTA, dx=7, dy=5, triangulo=True, zorder=6):
    """Triangulo con etiqueta tipo 'ID 005 JUPITER'."""
    if triangulo:
        ax.plot([x], [y], marker="^", ms=4.5, color=color, mew=0, zorder=zorder)
    ax.annotate(mayus(texto), xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                size=6, color=color, zorder=zorder)


def etiqueta_3d(ax, x, y, z, texto, color=TINTA, dx=10, dy=12, size=5.8):
    """Etiqueta con linea guia para un punto 3D (proyecta a 2D con la vista actual).
    Llamar despues de fijar limites, box_aspect y view_init."""
    from mpl_toolkits.mplot3d import proj3d
    x2, y2, _ = proj3d.proj_transform(x, y, z, ax.get_proj())
    ax.annotate(mayus(texto), xy=(x2, y2), xytext=(dx, dy), textcoords="offset points",
                size=size, color=color, va="center",
                arrowprops=dict(arrowstyle="-", color=color, lw=0.4, alpha=0.7,
                                shrinkA=1, shrinkB=3))


def reticula(ax, x, y, color=TINTA, tam=9, zorder=6):
    """Circulo con cruz, para periapsis o puntos de interes."""
    ax.plot([x], [y], marker="o", ms=tam, mfc="none", mec=color, mew=0.8, zorder=zorder)
    ax.plot([x], [y], marker="+", ms=tam * 1.9, color=color, mew=0.5, alpha=0.6, zorder=zorder)


def capa(fig):
    """Eje transparente que cubre toda la figura, para texto en coordenadas de figura."""
    if not hasattr(fig, "_capa_hud"):
        c = fig.add_axes([0, 0, 1, 1], zorder=50)
        c.set_axis_off()
        c.set_xlim(0, 1); c.set_ylim(0, 1)
        fig._capa_hud = c
    return fig._capa_hud


def lectura(ax, x, y, filas, titulo=None, ancho=150, paso=11, sistema="axes",
            color_valor=TINTA):
    """Bloque de datos alineado: [(etiqueta, valor, unidad), ...].
    sistema='axes' o 'figure'. ancho y paso en puntos."""
    xyc = "axes fraction"
    obj = ax if sistema == "axes" else capa(ax.figure)
    dy0 = 0
    if titulo:
        obj.annotate(mayus(titulo), xy=(x, y), xycoords=xyc, xytext=(0, 0),
                     textcoords="offset points", family=FUENTE_TITULO, size=6.5,
                     color=TINTA, va="top")
        obj.annotate("", xy=(x, y), xycoords=xyc, xytext=(0, -12), textcoords="offset points",
                     arrowprops=dict(arrowstyle="-", color=TENUE, lw=0.5, shrinkA=0, shrinkB=0,
                                     relpos=(0, 0)))
        dy0 = 17
    for k, fila in enumerate(filas):
        etiqueta, valor = fila[0], fila[1]
        unidad = fila[2] if len(fila) > 2 else ""
        c = fila[3] if len(fila) > 3 else color_valor
        yy = -dy0 - k * paso
        obj.annotate(mayus(etiqueta), xy=(x, y), xycoords=xyc, xytext=(0, yy),
                     textcoords="offset points", size=6, color=TENUE, va="top")
        obj.annotate(valor, xy=(x, y), xycoords=xyc, xytext=(ancho, yy),
                     textcoords="offset points", size=6.5, color=c, va="top", ha="right")
        obj.annotate(unidad, xy=(x, y), xycoords=xyc, xytext=(ancho + 4, yy),
                     textcoords="offset points", size=5.5, color=TENUE, va="top")
    # linea guia del ancho entero (con offset no se puede: se marca con un trazo corto)


def anillos(ax, radios, etiquetas=None, z=None, color=REJILLA, lw=0.5, marcas=True,
            r_marcas=None, ang_etiqueta=np.radians(-38), color_texto=TENUE):
    """Anillos concentricos tipo radar (2D, o 3D si z no es None) con marcas de angulo."""
    th = np.linspace(0, 2 * np.pi, 361)
    en3d = z is not None
    for k, rad in enumerate(radios):
        x, y = rad * np.cos(th), rad * np.sin(th)
        if en3d:
            ax.plot(x, y, np.full_like(x, z), color=color, lw=lw, ls=(0, (1, 2)))
        else:
            ax.plot(x, y, color=color, lw=lw, ls=(0, (1, 2)), zorder=1)
        if etiquetas is not None:
            px, py = rad * np.cos(ang_etiqueta), rad * np.sin(ang_etiqueta)
            if en3d:
                ax.text(px, py, z, etiquetas[k], size=5.5, color=color_texto)
            else:
                ax.text(px, py, etiquetas[k], size=5.5, color=color_texto, zorder=2)
    if marcas:
        R = r_marcas or max(radios)
        for g in range(0, 360, 5):
            a = np.radians(g)
            l = 0.035 if g % 30 == 0 else 0.015
            xs = [R * np.cos(a), R * (1 + l) * np.cos(a)]
            ys = [R * np.sin(a), R * (1 + l) * np.sin(a)]
            c = TINTA_2 if g % 30 == 0 else TENUE
            if en3d:
                ax.plot(xs, ys, [z, z], color=c, lw=0.5)
            else:
                ax.plot(xs, ys, color=c, lw=0.5, zorder=1)
            if g % 30 == 0:
                tx, ty = R * 1.09 * np.cos(a), R * 1.09 * np.sin(a)
                if en3d:
                    ax.text(tx, ty, z, f"{g:03d}", size=5, color=color_texto,
                            ha="center", va="center")
                else:
                    ax.text(tx, ty, f"{g:03d}", size=5, color=color_texto, ha="center",
                            va="center", zorder=2)


def ejes_3d(ax):
    """Eje 3D sin paneles ni rejilla: el marco lo dibujan los anillos."""
    ax.set_facecolor("none")
    ax.set_axis_off()
    try:
        ax.set_proj_type("persp", focal_length=0.45)
    except TypeError:
        ax.set_proj_type("persp")


def guardar(fig, ruta, dpi=220):
    os.makedirs(os.path.dirname(os.path.abspath(ruta)), exist_ok=True)
    fig.savefig(ruta, dpi=dpi, facecolor=FONDO)
    plt.close(fig)
    return ruta
