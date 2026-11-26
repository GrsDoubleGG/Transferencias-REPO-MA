#!/usr/bin/env python3
"""
descargar_horizons.py
Descarga efemerides de JPL Horizons (API oficial) para el Sol + 8 planetas
y, opcionalmente, para una mision espacial real durante un sobrevuelo.

Salida (carpeta ./datos_horizons/):
  vectores_<cuerpo>.csv    estado heliocentrico (x, y, z, vx, vy, vz) en km y km/s
  elementos_<cuerpo>.csv   elementos orbitales osculadores heliocentricos
  mision_<preset>_*.csv    vectores de la nave (heliocentricos y planetocentricos)
  consultas.json           parametros exactos de cada consulta (entregable del Tema 5)

Marco de referencia: ecliptica y equinoccio J2000 (ICRF), tiempo TDB.
Solo usa la biblioteca estandar de Python.

Uso:
  python descargar_horizons.py
  python descargar_horizons.py --inicio 2026-01-01 --fin 2040-01-01 --paso 1d
  python descargar_horizons.py --mision voyager2_jupiter
  python descargar_horizons.py --listar-misiones
"""

import argparse
import csv
import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

API = "https://ssd.jpl.nasa.gov/api/horizons.api"

# Codigos de Horizons (centro del planeta, no baricentro del sistema)
PLANETAS = {
    "mercurio": "199",
    "venus":    "299",
    "tierra":   "399",
    "marte":    "499",
    "jupiter":  "599",
    "saturno":  "699",
    "urano":    "799",
    "neptuno":  "899",
}

# Misiones con sobrevuelos documentados. Las fechas son del maximo
# acercamiento; la ventana se toma +/- 'dias' alrededor de ella.
# IDs de nave en Horizons: Voyager 1 = -31, Voyager 2 = -32,
# Galileo = -77, Cassini = -82, Juno = -61.
MISIONES = {
    "voyager1_jupiter": {"nave": "-31", "planeta": "599", "fecha": "1979-03-05", "dias": 60},
    "voyager2_jupiter": {"nave": "-32", "planeta": "599", "fecha": "1979-07-09", "dias": 60},
    "voyager2_saturno": {"nave": "-32", "planeta": "699", "fecha": "1981-08-26", "dias": 60},
    "voyager2_urano":   {"nave": "-32", "planeta": "799", "fecha": "1986-01-24", "dias": 60},
    "voyager2_neptuno": {"nave": "-32", "planeta": "899", "fecha": "1989-08-25", "dias": 60},
    "galileo_venus":    {"nave": "-77", "planeta": "299", "fecha": "1990-02-10", "dias": 20},
    "galileo_tierra1":  {"nave": "-77", "planeta": "399", "fecha": "1990-12-08", "dias": 20},
    "cassini_venus1":   {"nave": "-82", "planeta": "299", "fecha": "1998-04-26", "dias": 20},
    "cassini_tierra":   {"nave": "-82", "planeta": "399", "fecha": "1999-08-18", "dias": 20},
    "cassini_jupiter":  {"nave": "-82", "planeta": "599", "fecha": "2000-12-30", "dias": 60},
    "juno_tierra":      {"nave": "-61", "planeta": "399", "fecha": "2013-10-09", "dias": 20},
}

COLUMNAS_VECTORES = ["jd_tdb", "fecha_tdb", "x_km", "y_km", "z_km",
                     "vx_kms", "vy_kms", "vz_kms"]
COLUMNAS_ELEMENTOS = ["jd_tdb", "fecha_tdb", "e", "q_km", "i_deg", "Omega_deg",
                      "omega_deg", "Tp_jd", "n_deg_s", "M_deg", "nu_deg",
                      "a_km", "Q_km", "P_s"]

REGISTRO = []  # parametros de cada consulta, se guarda en consultas.json


def consultar(parametros):
    """Hace una consulta a la API y regresa el texto de resultado."""
    # Horizons pide los valores entre comillas simples
    p = {k: f"'{v}'" for k, v in parametros.items()}
    p["format"] = "json"
    url = API + "?" + urllib.parse.urlencode(p)
    req = urllib.request.Request(url, headers={"User-Agent": "mecanica-analitica-uach"})
    with urllib.request.urlopen(req, timeout=60) as r:
        datos = json.loads(r.read().decode("utf-8"))
    if "error" in datos:
        raise RuntimeError(datos["error"])
    REGISTRO.append({"url": url, "parametros": parametros,
                     "version_api": datos.get("signature", {}).get("version")})
    time.sleep(1.0)  # cortesia con el servidor
    return datos["result"]


def extraer_tabla(texto):
    """Toma las filas CSV entre $$SOE y $$EOE."""
    if "$$SOE" not in texto:
        # Horizons explica el problema en el propio texto (fuera de rango, ID invalido...)
        raise RuntimeError("Horizons no devolvio tabla:\n" + texto[-1500:])
    bloque = texto.split("$$SOE", 1)[1].split("$$EOE", 1)[0]
    filas = []
    for linea in bloque.strip().splitlines():
        campos = [c.strip() for c in linea.split(",")]
        campos = [c for c in campos if c != ""]  # Horizons deja una coma al final
        if campos:
            filas.append(campos)
    return filas


def base(cuerpo, centro, inicio, fin, paso):
    return {
        "COMMAND": cuerpo,
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "CENTER": centro,
        "START_TIME": inicio,
        "STOP_TIME": fin,
        "STEP_SIZE": paso,
        "REF_PLANE": "ECLIPTIC",
        "REF_SYSTEM": "ICRF",
        "OUT_UNITS": "KM-S",
        "CSV_FORMAT": "YES",
    }


def vectores(cuerpo, centro, inicio, fin, paso):
    p = base(cuerpo, centro, inicio, fin, paso)
    p.update({"EPHEM_TYPE": "VECTORS", "VEC_TABLE": "2", "VEC_LABELS": "NO"})
    return extraer_tabla(consultar(p))


def elementos(cuerpo, inicio, fin, paso):
    p = base(cuerpo, "500@10", inicio, fin, paso)
    p.update({"EPHEM_TYPE": "ELEMENTS"})
    return extraer_tabla(consultar(p))


def guardar(ruta, columnas, filas):
    with open(ruta, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(columnas)
        for fila in filas:
            w.writerow(fila[:len(columnas)])
    print(f"  {ruta}  ({len(filas)} filas)")


def fecha_mas(fecha, dias):
    from datetime import timedelta
    d = datetime.strptime(fecha, "%Y-%m-%d") + timedelta(days=dias)
    return d.strftime("%Y-%m-%d")


def main():
    ap = argparse.ArgumentParser(description="Descarga efemerides de JPL Horizons")
    ap.add_argument("--inicio", default="2026-01-01")
    ap.add_argument("--fin", default="2036-01-01")
    ap.add_argument("--paso", default="1d", help="ej. 1d, 6h, 30m")
    ap.add_argument("--salida", default="datos_horizons")
    ap.add_argument("--mision", default=None, help="nombre de un preset de MISIONES")
    ap.add_argument("--solo-mision", action="store_true",
                    help="no descargar los planetas, solo la mision")
    ap.add_argument("--listar-misiones", action="store_true")
    a = ap.parse_args()

    if a.listar_misiones:
        for k, v in MISIONES.items():
            print(f"{k:18s} nave {v['nave']:>4s}  planeta {v['planeta']}  {v['fecha']}")
        return

    os.makedirs(a.salida, exist_ok=True)

    if not a.solo_mision:
        print(f"Planetas, {a.inicio} a {a.fin}, paso {a.paso}")
        for nombre, cid in PLANETAS.items():
            guardar(os.path.join(a.salida, f"vectores_{nombre}.csv"),
                    COLUMNAS_VECTORES, vectores(cid, "500@10", a.inicio, a.fin, a.paso))
            guardar(os.path.join(a.salida, f"elementos_{nombre}.csv"),
                    COLUMNAS_ELEMENTOS, elementos(cid, a.inicio, a.fin, a.paso))

    if a.mision:
        m = MISIONES[a.mision]
        ini, fin = fecha_mas(m["fecha"], -m["dias"]), fecha_mas(m["fecha"], m["dias"])
        print(f"Mision {a.mision}: {ini} a {fin}")
        # Paso fino para resolver la hiperbola cerca del perapside
        guardar(os.path.join(a.salida, f"mision_{a.mision}_helio.csv"),
                COLUMNAS_VECTORES, vectores(m["nave"], "500@10", ini, fin, "1h"))
        guardar(os.path.join(a.salida, f"mision_{a.mision}_planetocentrico.csv"),
                COLUMNAS_VECTORES, vectores(m["nave"], f"500@{m['planeta']}", ini, fin, "10m"))
        guardar(os.path.join(a.salida, f"mision_{a.mision}_planeta_helio.csv"),
                COLUMNAS_VECTORES, vectores(m["planeta"], "500@10", ini, fin, "1h"))

    registro = {
        "descargado_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "marco": "Ecliptica J2000 (ICRF), centro Sol (500@10) salvo indicacion",
        "unidades": "km, km/s, grados, escala de tiempo TDB",
        "consultas": REGISTRO,
    }
    with open(os.path.join(a.salida, "consultas.json"), "w", encoding="utf-8") as f:
        json.dump(registro, f, indent=2, ensure_ascii=False)
    print(f"Listo. Parametros de consulta en {a.salida}/consultas.json")


if __name__ == "__main__":
    main()
