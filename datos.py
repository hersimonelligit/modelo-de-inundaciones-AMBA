"""
Descarga (y cachea en ./datos) los insumos del modelo de inundación.

Solo insumos del modelo: relieve, red de drenaje y límites. Ningún dato de
inundaciones observadas (reclamos, imágenes de eventos, mapas de riesgo): esos se
usan únicamente en la validación final, ver README ("Regla anti-fuga").

  - Curvas de nivel de CABA cada 1 m (BA Data, "Elevación terreno")
  - Cuencas hidrográficas de CABA (BA Data)
  - Arroyos entubados y túneles aliviadores (BA Data)
  - Barrios de CABA (BA Data), para el límite de la ciudad

Uso:
    python datos.py
"""

import zipfile
from pathlib import Path

import requests

AQUI = Path(__file__).parent
DATOS = AQUI / "datos"
DATOS.mkdir(exist_ok=True)
UA = {"User-Agent": "inundaciones-amba/0.1 (simulacion academica)"}

BA = "https://cdn.buenosaires.gob.ar/datosabiertos/datasets"
FUENTES = {
    "curvas.zip": f"{BA}/secretaria-de-desarrollo-urbano/elevacion-terreno/curvas-de-nivel-zip.zip",
    "cuencas.geojson": f"{BA}/secretaria-de-desarrollo-urbano/cuencas/cuencas.geojson",
    "arroyos.zip": f"{BA}/secretaria-de-desarrollo-urbano/arroyos/arroyos_y_tuneles.zip",
    "barrios.geojson": f"{BA}/ministerio-de-educacion/barrios/barrios.geojson",
}


def bajar(url, destino):
    if destino.exists() and destino.stat().st_size > 0:
        return destino
    print(f"  bajando {destino.name} ...")
    r = requests.get(url, headers=UA, timeout=600)
    r.raise_for_status()
    destino.write_bytes(r.content)
    return destino


def descomprimir(zip_path, carpeta):
    carpeta = DATOS / carpeta
    if not carpeta.exists():
        with zipfile.ZipFile(zip_path) as z:
            z.extractall(carpeta)
    return carpeta


def main():
    for nombre, url in FUENTES.items():
        bajar(url, DATOS / nombre)
    descomprimir(DATOS / "curvas.zip", "curvas")
    descomprimir(DATOS / "arroyos.zip", "arroyos")
    print("listo")


if __name__ == "__main__":
    main()
