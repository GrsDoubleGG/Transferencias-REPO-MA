"""
Ventana interactiva: escoge destino, periapsis, lado del paso y anio de salida,
presiona SIMULAR y mira la mision en vivo. Usa exactamente el modelo validado.

Uso:  python interactivo.py
(Necesita un backend con ventana: en Windows/Mac funciona tal cual; en Linux
puede requerir  pip install pyqt5  o tener Tk instalado.)
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
from matplotlib.widgets import Button, RadioButtons, Slider

import animacion as an
from orbitas import estilo as es
from orbitas.constantes import PLANETAS

DESTINOS = ["marte", "jupiter", "saturno", "urano", "neptuno"]
CAJA = (0.2, 0.8)          # la escena ocupa el 80 % superior; abajo van los controles
CUADROS = 600


def _estilo_slider(sl):
    sl.label.set_color(es.TINTA_2)
    sl.label.set_fontsize(6.5)
    sl.valtext.set_color(es.TINTA)
    sl.valtext.set_fontsize(6.5)


def _estilo_boton(b):
    b.label.set_color(es.TINTA)
    b.label.set_fontsize(7)
    b.label.set_family(es.FUENTE_TITULO)
    b.ax.set_facecolor(es.PANEL)
    for sp in b.ax.spines.values():
        sp.set_color(es.TENUE)


def _radio(ax, etiquetas, activo):
    ax.set_facecolor(es.PANEL)
    for sp in ax.spines.values():
        sp.set_color(es.REJILLA)
    try:
        rb = RadioButtons(ax, etiquetas, active=activo, activecolor=es.NARANJA,
                          label_props={"color": [es.TINTA_2] * len(etiquetas),
                                       "fontsize": [6.5] * len(etiquetas)},
                          radio_props={"edgecolor": [es.TENUE] * len(etiquetas)})
    except TypeError:                       # matplotlib < 3.7
        rb = RadioButtons(ax, etiquetas, active=activo, activecolor=es.NARANJA)
        for t in rb.labels:
            t.set_color(es.TINTA_2)
            t.set_fontsize(6.5)
    return rb


class App:
    def __init__(self):
        es.aplicar()
        self.fig = es.figura(13.5, 8.6)
        self.fig.canvas.manager.set_window_title("Asistencias gravitacionales // en vivo") \
            if self.fig.canvas.manager else None
        capa_ctrl = self.fig.add_axes([0, 0, 1, 1], zorder=-50)
        capa_ctrl.set_axis_off()
        capa_ctrl.plot([0.02, 0.98], [0.175, 0.175], color=es.REJILLA, lw=0.6)
        capa_ctrl.text(0.02, 0.155, "CONTROLES", family=es.FUENTE_TITULO, size=7,
                       color=es.TINTA)
        capa_ctrl.set_xlim(0, 1); capa_ctrl.set_ylim(0, 1)

        nombres = [an.NOMBRE[d] for d in DESTINOS]
        self.r_dest = _radio(self.fig.add_axes([0.02, 0.02, 0.1, 0.12]), nombres, 1)
        self.r_lado = _radio(self.fig.add_axes([0.135, 0.06, 0.08, 0.08]),
                             ["por fuera", "por dentro"], 0)
        self.s_rp = Slider(self.fig.add_axes([0.3, 0.11, 0.25, 0.02]), "rp [radios]", 1.0, 40.0,
                           valinit=10.0, color=es.NARANJA, track_color=es.REJILLA)
        self.s_anio = Slider(self.fig.add_axes([0.3, 0.07, 0.25, 0.02]), "salida desde",
                             2026, 2040, valinit=2026, valstep=1, color=es.AZUL,
                             track_color=es.REJILLA)
        self.s_vel = Slider(self.fig.add_axes([0.3, 0.03, 0.25, 0.02]), "velocidad", 0.25, 4.0,
                            valinit=1.0, color=es.TINTA_2, track_color=es.REJILLA)
        for sl in (self.s_rp, self.s_anio, self.s_vel):
            _estilo_slider(sl)
        self.b_sim = Button(self.fig.add_axes([0.62, 0.08, 0.1, 0.045]), "SIMULAR",
                            color=es.PANEL, hovercolor=es.NARANJA_OSC)
        self.b_pausa = Button(self.fig.add_axes([0.73, 0.08, 0.1, 0.045]), "PAUSA",
                              color=es.PANEL, hovercolor=es.AZUL_OSC)
        self.b_reinicio = Button(self.fig.add_axes([0.84, 0.08, 0.1, 0.045]), "REINICIO",
                                 color=es.PANEL, hovercolor=es.AZUL_OSC)
        for b in (self.b_sim, self.b_pausa, self.b_reinicio):
            _estilo_boton(b)
        self.aviso = capa_ctrl.text(0.62, 0.035, "", size=6.5, color=es.TINTA_2)
        self.b_sim.on_clicked(lambda _: self.simular())
        self.b_pausa.on_clicked(lambda _: self.pausa())
        self.b_reinicio.on_clicked(lambda _: self.reiniciar())

        self.escena = None
        self.pos = 0.0
        self.pausado = False
        es.barra(self.fig, "Asistencias gravitacionales // en vivo",
                 "conicas empalmadas // modelo ideal // reloj lento dentro de la esfera")
        self.simular()
        self.anim = FuncAnimation(self.fig, self._cuadro, interval=33, cache_frame_data=False)

    # ------------------------------------------------------------------
    def simular(self):
        destino = DESTINOS[[an.NOMBRE[d] for d in DESTINOS].index(self.r_dest.value_selected)]
        lado = +1 if self.r_lado.value_selected == "por fuera" else -1
        rp = float(self.s_rp.val)
        fecha = f"{int(self.s_anio.val)}-01-01"
        self.aviso.set_text("CALCULANDO...")
        self.fig.canvas.draw_idle()
        try:
            datos = an.preparar("tierra", destino, rp, fecha, anios_despues=8.0, lado=lado)
        except Exception as e:               # el apuntado puede no converger
            self.aviso.set_text(f"NO CONVERGIO: {e}"[:70])
            return
        if self.escena is not None:
            self.escena.borrar()
        self.escena = an.Escena(self.fig, datos, titulo=False, caja=CAJA)
        self.ts = an.tiempos_de_cuadro(datos, CUADROS)
        self.pos = 0.0
        ent = datos["ent"]
        msg = f"{an.NOMBRE[destino].upper()} // RP {rp:.1f} R // V_INF " + \
              (f"{ent.datos['v_inf']:.2f} KM/S" if ent else "--")
        if datos["impacto"]:
            msg = "IMPACTO: RP MENOR QUE EL RADIO DEL PLANETA"
        self.aviso.set_text(msg)
        self.escena.actualizar(self.ts[0])
        self.fig.canvas.draw_idle()

    def pausa(self):
        self.pausado = not self.pausado
        self.b_pausa.label.set_text("PLAY" if self.pausado else "PAUSA")

    def reiniciar(self):
        self.pos = 0.0
        if self.escena is not None:
            self.escena.lim_actual = None

    def _cuadro(self, _):
        if self.escena is None:
            return
        if not self.pausado:
            self.pos = (self.pos + self.s_vel.val) % CUADROS
            if self.pos < self.s_vel.val:
                self.escena.lim_actual = None
        self.escena.actualizar(self.ts[int(self.pos)])


def main():
    app = App()
    plt.show()
    return app


if __name__ == "__main__":
    main()
