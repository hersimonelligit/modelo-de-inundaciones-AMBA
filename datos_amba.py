"""
Insumos para extender el modelo al primer cordón del conurbano (y La Matanza entera).

Solo insumos: relieve, límites, nombres de localidades y cursos de agua. Nada de
inundaciones observadas (ver README, "Regla anti-fuga").

  - Partidos/comunas y localidades: IGN, servicio WFS (wms.ign.gob.ar)
  - Cursos de agua perennes: IGN, WFS (solo para dibujar el mapa)
  - Relieve oficial: MDT 5 m del IGN (sectores AMBA 1.1-1.3, 2013). No se descarga
    directamente: se pide por mail a Asesoría Técnica del IGN (ver pedido_mdt_ign.md).
    Cuando llegue, va en datos/ign/.
  - Relieve interino: FABDEM V1-2 (Universidad de Bristol), Copernicus GLO-30 con
    edificios y vegetación removidos por aprendizaje automático. 30 m, licencia no
    comercial. Se baja solo la hoja S35W059 leyendo por rangos HTTP dentro del zip de
    10°x10° (865 MB), sin bajar el zip entero.
  - Relieve de prueba: Copernicus GLO-30 (Planetary Computer). Es un modelo de
    superficie (incluye techos y árboles): sirve para medir cuánto se equivoca un
    relieve global frente al oficial, no como resultado.

Uso:
    python datos_amba.py
"""

import json
from pathlib import Path

import requests

AQUI = Path(__file__).parent
DATOS = AQUI / "datos"
UA = {"User-Agent": "inundaciones-amba/0.2 (simulacion academica)"}

# lon/lat: CABA + primer cordón + La Matanza completa (Virrey del Pino, González Catán)
BBOX = (-58.85, -34.95, -58.20, -34.45)

# partidos del dominio (más las 15 comunas de CABA)
PARTIDOS = ["Vicente López", "San Isidro", "General San Martín", "Tres de Febrero",
            "Hurlingham", "Morón", "Ituzaingó", "La Matanza", "Lomas de Zamora", "Lanús",
            "Avellaneda", "Quilmes", "Almirante Brown", "Esteban Echeverría", "Ezeiza"]

WFS = ("https://wms.ign.gob.ar/geoserver/ows?service=wfs&version=2.0.0&request=GetFeature"
       "&outputFormat=application/json&srsName=EPSG:4326")
CAPAS_IGN = {
    "partidos.geojson": "ign:departamento",
    "localidades.geojson": "ign:sublocalidad_entidad_bahra",   # barrios/localidades (Virrey del Pino, etc.)
    "rios.geojson": "ign:lineas_de_aguas_continentales_perenne",
}
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"
FABDEM_ZIP = ("https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn/"
              "S40W060-S30W050_FABDEM_V1-2.zip")
FABDEM_HOJAS = ["S35W059"]          # 1°x1°: lat -35..-34, lon -59..-58 (cubre BBOX)


def wfs(capa, destino):
    if destino.exists():
        return
    o, s, e, n = BBOX
    url = f"{WFS}&typeNames={capa}&bbox={s},{o},{n},{e},urn:ogc:def:crs:EPSG::4326"
    print(f"  IGN {capa} ...")
    r = requests.get(url, headers=UA, timeout=600)
    r.raise_for_status()
    json.loads(r.text)                      # que sea GeoJSON válido
    destino.write_text(r.text, encoding="utf-8")


def copernicus():
    import planetary_computer as pc
    import pystac_client
    carpeta = DATOS / "copernicus"
    carpeta.mkdir(exist_ok=True)
    cat = pystac_client.Client.open(STAC, modifier=pc.sign_inplace)
    for it in cat.search(collections=["cop-dem-glo-30"], bbox=BBOX).items():
        destino = carpeta / f"{it.id}.tif"
        if destino.exists():
            continue
        print(f"  Copernicus {it.id} ...")
        r = requests.get(it.assets["data"].href, headers=UA, timeout=900)
        r.raise_for_status()
        destino.write_bytes(r.content)


class _ZipRemoto:
    """Archivo de solo lectura sobre HTTP con pedidos por rango, para que zipfile lea
    el índice y un único miembro de un zip remoto sin bajarlo entero."""

    def __init__(self, url):
        self.url, self.pos = url, 0
        h = requests.head(url, headers=UA, timeout=60, allow_redirects=True)
        h.raise_for_status()
        assert h.headers.get("Accept-Ranges") == "bytes", "el servidor no acepta rangos"
        self.size = int(h.headers["Content-Length"])
        self.bajado = 0

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = {0: off, 1: self.pos + off, 2: self.size + off}[whence]
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        fin = min(self.pos + n, self.size) - 1
        r = requests.get(self.url, headers={**UA, "Range": f"bytes={self.pos}-{fin}"}, timeout=600)
        r.raise_for_status()
        self.pos += len(r.content)
        self.bajado += len(r.content)
        return r.content


def fabdem():
    import shutil
    import zipfile
    carpeta = DATOS / "fabdem"
    carpeta.mkdir(exist_ok=True)
    faltan = [h for h in FABDEM_HOJAS if not (carpeta / f"{h}_FABDEM_V1-2.tif").exists()]
    if not faltan:
        return
    remoto = _ZipRemoto(FABDEM_ZIP)
    with zipfile.ZipFile(remoto) as z:
        for h in faltan:
            nombre = next(n for n in z.namelist() if n.endswith(f"{h}_FABDEM_V1-2.tif"))
            info = z.getinfo(nombre)
            print(f"  FABDEM {nombre} ({info.compress_size / 1e6:.0f} MB) ...")
            with z.open(info) as src, open(carpeta / Path(nombre).name, "wb") as dst:
                shutil.copyfileobj(src, dst, length=16 * 2**20)
    print(f"  bajados {remoto.bajado / 1e6:.0f} MB de {remoto.size / 1e6:.0f} MB del zip")


def main():
    DATOS.mkdir(exist_ok=True)
    (DATOS / "ign").mkdir(exist_ok=True)
    for nombre, capa in CAPAS_IGN.items():
        wfs(capa, DATOS / nombre)
    copernicus()
    fabdem()
    print("listo")


if __name__ == "__main__":
    main()
