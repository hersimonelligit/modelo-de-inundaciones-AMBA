"""
Relieve del primer cordón del conurbano (+ CABA + La Matanza completa) a 15 m.

Fuentes, en orden de preferencia:
  - "ign": MDT 5 m del IGN (sectores AMBA 1.1-1.3, .img en datos/ign/). Oficial,
    precisión vertical submétrica. Se pide por mail (pedido_mdt_ign.md).
  - "fabdem": FABDEM V1-2 (30 m), Copernicus con edificios y vegetación removidos.
    Interino, no oficial.
  - "copernicus": Copernicus GLO-30 (30 m). Solo de prueba: es un modelo de SUPERFICIE
    (techos, árboles), con error vertical de metros en zonas urbanas.

Se remuestrea a 15 m promediando (con 5 m el llenado no entra en memoria para 2.000 km²).
Dentro de CABA se compara contra el relieve oficial del GCBA (relieve.py) para medir
el error de cada fuente: sesgo, RMSE y si aparecen los edificios.

Salidas:
  datos/relieve_amba_15m_<fuente>.tif, datos/relieve_amba_<fuente>.json
  figuras/relieve_amba_<fuente>_vs_caba.png

Uso:
    python relieve_amba.py                 # IGN si está en datos/ign/, si no FABDEM
    python relieve_amba.py --fuente copernicus
"""

import argparse
import glob
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from scipy import ndimage

from datos_amba import PARTIDOS

AQUI = Path(__file__).parent
DATOS = AQUI / "datos"
FIGURAS = AQUI / "figuras"
CRS = "EPSG:32721"
RES = 15.0
BORDE = 1500.0          # m alrededor de los partidos
FUENTES = ["ign", "fabdem", "copernicus"]      # orden de preferencia
NIVEL_RIO = 0.5         # m: celdas más bajas conectadas al borde = Río de la Plata (salida)


def archivos(fuente):
    if fuente == "ign":
        fs = sorted(glob.glob(str(DATOS / "ign" / "**" / "*.img"), recursive=True) +
                    glob.glob(str(DATOS / "ign" / "**" / "*.tif"), recursive=True))
    else:
        fs = sorted(glob.glob(str(DATOS / fuente / "*.tif")))
    return fs


def dominio():
    p = gpd.read_file(DATOS / "partidos.geojson").to_crs(CRS)
    sel = p[p.nam.isin(PARTIDOS) | p.nam.str.startswith("Comuna")]
    faltan = set(PARTIDOS) - set(sel.nam)
    assert not faltan, f"partidos no encontrados: {faltan}"
    return sel, sel.union_all().buffer(BORDE)


def grilla(geom):
    x0, y0, x1, y1 = geom.bounds
    x0, y1 = np.floor(x0 / RES) * RES, np.ceil(y1 / RES) * RES
    w, h = int(np.ceil((x1 - x0) / RES)), int(np.ceil((y1 - y0) / RES))
    return from_origin(x0, y1, RES, RES), (h, w)


def mosaico(fs, transform, shape):
    z = np.full(shape, np.nan, np.float32)
    for f in fs:
        with rasterio.open(f) as src:
            dst = np.full(shape, np.nan, np.float32)
            reproject(rasterio.band(src, 1), dst, dst_transform=transform, dst_crs=CRS,
                      src_nodata=src.nodata, dst_nodata=np.nan, resampling=Resampling.average)
        m = np.isnan(z) & np.isfinite(dst)
        z[m] = dst[m]
    return z


def marcar_rio(z, area_min_km2=1.0):
    """Lo bajo (< NIVEL_RIO) en manchas de más de 1 km² es el Río de la Plata o el
    Riachuelo/Reconquista en su desembocadura: sin dato (= salida del agua)."""
    bajo = np.isfinite(z) & (z < NIVEL_RIO)
    lab, n = ndimage.label(bajo)
    tam = np.bincount(lab.ravel()) * RES * RES / 1e6
    grandes = np.flatnonzero(tam >= area_min_km2)
    rio = np.isin(lab, grandes[grandes > 0])
    z = z.copy()
    z[rio] = np.nan
    return z, rio


def comparar_caba(z, transform, shape, fuente):
    """Diferencia contra el relieve oficial de CABA (solo donde hay curvas a <100 m)."""
    ref = np.full(shape, np.nan, np.float32)
    dist = np.full(shape, np.nan, np.float32)
    with rasterio.open(DATOS / "relieve_caba_5m.tif") as s:
        reproject(rasterio.band(s, 1), ref, dst_transform=transform, dst_crs=CRS,
                  src_nodata=s.nodata, dst_nodata=np.nan, resampling=Resampling.average)
    with rasterio.open(DATOS / "distancia_curva_5m.tif") as s:
        reproject(rasterio.band(s, 1), dist, dst_transform=transform, dst_crs=CRS,
                  src_nodata=s.nodata, dst_nodata=np.nan, resampling=Resampling.average)
    m = np.isfinite(z) & np.isfinite(ref) & (dist < 100)
    d = z[m] - ref[m]
    # pendiente-independiente: el error relativo entre puntos a 1 km (lo que importa
    # para saber hacia dónde corre el agua) se mide restando la media local
    k = int(1000 / RES) | 1
    loc = lambda a: a - ndimage.uniform_filter(np.where(m, a, 0), k) / np.maximum(
        ndimage.uniform_filter(m.astype(np.float32), k), 1e-6)
    dr = (loc(np.where(m, z, 0)) - loc(np.where(m, ref, 0)))[m]
    r = dict(n_celdas=int(m.sum()), sesgo_m=float(d.mean()), rmse_m=float(np.sqrt((d ** 2).mean())),
             p95_abs_m=float(np.percentile(np.abs(d), 95)),
             rmse_relativo_1km_m=float(np.sqrt((dr ** 2).mean())),
             correlacion=float(np.corrcoef(z[m], ref[m])[0, 1]))
    figura_comparacion(z, ref, m, transform, fuente, r)
    return r


def figura_comparacion(z, ref, m, transform, fuente, r):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    filas, cols = np.where(m)
    sl = (slice(filas.min(), filas.max() + 1), slice(cols.min(), cols.max() + 1))
    d = np.where(m, z - ref, np.nan)[sl]
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.8), gridspec_kw=dict(width_ratios=[1.25, 1]))
    lim = max(2.0, float(np.nanpercentile(np.abs(d), 95)))
    im = axs[0].imshow(d, cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest")
    axs[0].set_axis_off()
    cb = fig.colorbar(im, ax=axs[0], shrink=0.8, pad=0.01)
    cb.set_label(f"{fuente} − GCBA [m]"); cb.outline.set_visible(False)
    axs[0].set_title(f"Diferencia de cota dentro de CABA ({fuente} menos oficial)", fontsize=11, loc="left")
    ax = axs[1]
    ax.hist2d(ref[m], z[m], bins=120, cmap="Greys", cmin=1)
    lo, hi = np.nanmin(ref[m]), np.nanmax(ref[m])
    ax.plot([lo, hi], [lo, hi], color="#1a55a0", lw=1.2)
    ax.set_xlabel("cota oficial GCBA [m]"); ax.set_ylabel(f"cota {fuente} [m]")
    ax.set_title(f"sesgo {r['sesgo_m']:+.1f} m · RMSE {r['rmse_m']:.1f} m · "
                 f"r = {r['correlacion']:.2f}", fontsize=11, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURAS / f"relieve_amba_{fuente}_vs_caba.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fuente", choices=FUENTES, default=None)
    a = ap.parse_args()
    fuente = a.fuente or next(f for f in FUENTES if archivos(f))
    fs = archivos(fuente)
    assert fs, f"no hay archivos para la fuente {fuente}"
    print(f"fuente: {fuente} ({len(fs)} archivos)")

    partidos, geom = dominio()
    transform, shape = grilla(geom)
    print(f"grilla {shape[1]} x {shape[0]} a {RES:g} m")
    z = mosaico(fs, transform, shape)
    dentro = rasterize([geom], out_shape=shape, transform=transform, fill=0).astype(bool)
    z[~dentro] = np.nan
    z, rio = marcar_rio(z)

    comp = comparar_caba(z, transform, shape, fuente)
    perfil = dict(driver="GTiff", height=shape[0], width=shape[1], count=1, dtype="float32",
                  crs=CRS, transform=transform, nodata=-9999.0, compress="deflate",
                  predictor=3, tiled=True)
    with rasterio.open(DATOS / f"relieve_amba_15m_{fuente}.tif", "w", **perfil) as dst:
        dst.write(np.where(np.isfinite(z), z, -9999.0).astype(np.float32), 1)
    res = dict(fuente=fuente, archivos=[Path(f).name for f in fs], resolucion_m=RES,
               celdas_validas=int(np.isfinite(z).sum()), celdas_rio=int(rio.sum()),
               cota_p1_m=float(np.nanpercentile(z, 1)), cota_p99_m=float(np.nanpercentile(z, 99)),
               comparacion_caba=comp)
    (DATOS / f"relieve_amba_{fuente}.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")
    print(json.dumps(res, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
