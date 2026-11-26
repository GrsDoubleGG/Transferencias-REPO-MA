# Asistencias gravitacionales con cónicas empalmadas

Proyecto final de Mecánica Analítica, Tema 5 (UACH, Facultad de Ingeniería).

Modelo único de dos cuerpos con parámetro gravitacional μ genérico. En cada tramo manda un solo cuerpo: el Sol, o el planeta cuando la nave está dentro de su esfera de influencia. Al cruzar el borde de la esfera se cambia de marco con la transformación de Galileo.

## Instalación

```
pip install -r requirements.txt
```

Solo usa `numpy` y `matplotlib`; no hace falta `scipy`.

## Cómo reproducir todo

| Paso | Comando | Produce |
|---|---|---|
| 1. Validar el modelo | `python validacion.py` | Tabla PASA/FALLA en consola + `figuras/validacion.png` |
| 2. Figuras | `python figuras.py` | Las seis figuras en `figuras/` |
| 3. Datos reales (opcional) | `python descargar_horizons.py` | CSV de los 8 planetas en `datos_horizons/` |
| 4. Misión real (opcional) | `python descargar_horizons.py --mision voyager2_jupiter --solo-mision` | CSV de la nave y del planeta |
| 5. Animación | `python animacion.py` (o `--gif`, `--destino saturno --rp 3`) | `figuras/animacion_tierra_jupiter.mp4` |
| 6. Ventana interactiva | `python interactivo.py` | Ventana con destino, rp, lado, año y velocidad |

Si existen los CSV de los planetas, `figuras.py sistema` los usa automáticamente; si no, usa los elementos medios J2000.

Opciones de `figuras.py`:

```
python figuras.py mision --destino saturno --rp 3 --fecha 2026-11-08
python figuras.py sistema --z 5          # exagera el eje z (queda indicado en la figura)
python figuras.py hohmann --destino marte
```

`--rp` va en radios del planeta destino.

## Estructura

```
orbitas/
  constantes.py   μ, radios, elementos medios J2000, radio de la esfera de influencia
  dos_cuerpos.py  ecuación de movimiento, ε, h, ecuación de Kepler, elementos <-> estado,
                  propagación analítica, integradores RK4 y Dormand-Prince 5(4)
  cuerpos.py      class Cuerpo (μ, radio, r_SOI, estado(t)) en modo ideal/medio/horizons
  conicas.py      Hohmann, ángulo de fase, sobrevuelo analítico y numérico, asíntotas,
                  SimuladorEmpalmado, diseño de la misión de prueba
  datos.py        lectura de los CSV de Horizons, interpolación de Hermite, fechas
  estilo.py       estética HUD (paleta, fuentes, marcos, brillo, lecturas)
  fuentes/        B612 Mono y Michroma (SIL Open Font License)
validacion.py     las pruebas obligatorias y el tablero de validación
animacion.py      video de la misión (la escena también la usa interactivo.py)
interactivo.py    ventana en vivo con controles (matplotlib widgets)
web/              versión web interactiva: modelo.js es un port del modelo a JavaScript;
                  comparar.js lo verifica contra Python (node web/comparar.js)
figuras.py        las figuras del reporte y la presentación
descargar_horizons.py
```

La física (`dos_cuerpos`, `conicas`, `cuerpos`) nunca importa matplotlib. Toda la estética vive en `estilo.py`; para cambiar la paleta solo se editan las constantes de arriba de ese archivo.

## Convenciones

- Unidades: km, s, km/s. Los ángulos internos están en radianes.
- Tiempo: segundos desde J2000 (JD 2451545.0, TDB).
- Marco: eclíptica y equinoccio J2000, con origen en el Sol.

## Qué prueba `validacion.py`

1. Ecuación de Kepler, elíptica e hiperbólica: el residuo está a precisión de máquina.
2. Ida y vuelta estado → elementos → estado, con 5000 estados aleatorios.
3. **Caso límite:** la órbita circular cierra después de un periodo.
4. **Conservación:** el error relativo de ε y de h contra el tiempo, con dos pasos (1 d y 0.5 d).
   El orden medido en posición es 4, como corresponde al RK4. En energía es 5, porque el RK4 pierde aproximadamente (ω dt)⁶/72 por paso en un movimiento oscilatorio.
5. La propagación analítica de Kepler coincide con la integración numérica, para una elipse y una hipérbola.
6. **Caso límite:** el ángulo de desviación integrado numéricamente coincide con δ = 2 arcsin(1/e).
7. La elipse de Hohmann integrada llega a r₂ en el tiempo de vuelo.
8. Cónicas empalmadas: ε es constante en cada tramo, |v∞| de entrada es igual a |v∞| de salida y el apuntado alcanza el r_p pedido.

## Hipótesis y limitaciones (para la sección del reporte)

- **Un solo cuerpo a la vez.** El cambio de marco ocurre en el radio de Laplace, r_SOI = a (m_p/M)^(2/5). Dentro de la esfera, el planeta se trata como marco inercial.
- **Diferencia entre el borde y el infinito.** En el borde de la esfera, el potencial del planeta no es despreciable. Por ejemplo, para la misión de prueba en Júpiter, |v_rel| = 5.61 km/s en el borde, mientras que v∞ = 5.12 km/s calculado con la energía. Por eso el δ medido en el borde es distinto del δ asintótico.
- **Modo ideal.** Órbitas circulares y coplanares. Es el modelo del análisis a mano y de Hohmann.
- **Salida desde la Tierra.** La hipérbola de escape no se simula; la nave arranca en el centro de la Tierra con la velocidad heliocéntrica de Hohmann. El Δv desde una órbita de estacionamiento se estima con `dv_desde_parking`.
- **Elementos medios J2000** (Standish, JPL): son aproximados. Para comparar con una misión real se usan los CSV de Horizons.

## Fuentes de datos (verificar antes de citar)

- JPL SSD, Astrodynamic Parameters: https://ssd.jpl.nasa.gov/astro_par.html
- JPL SSD, Planetary Physical Parameters: https://ssd.jpl.nasa.gov/planets/phys_par.html
- E. M. Standish, Keplerian Elements for Approximate Positions of the Major Planets: https://ssd.jpl.nasa.gov/planets/approx_pos.html
- JPL Horizons API: https://ssd.jpl.nasa.gov/api/horizons.api

## Versión web

`web/asistencia.html` es la página interactiva (se arma con `app.html` + `modelo.js`). El modelo en JavaScript se verificó contra el de Python con cuatro misiones (Marte, Júpiter, Saturno y Neptuno). Las diferencias relativas son de 1e-8 o menores en t0, r_p, v∞, δ y el salto de energía. El código oficial del proyecto sigue siendo el de Python; la página es material de presentación.
