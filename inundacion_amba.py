"""
Dónde se junta el agua en CABA + primer cordón + La Matanza, para las mismas lluvias
que inundacion.py (125, 159 y 300 mm), con el mismo escenario estático: sin desagües
ni infiltración, todo cae de golpe.

Usa el mejor relieve disponible (relieve_amba.py), en este orden:
  - ign: MDT 5 m oficial (cuando llegue el pedido al IGN);
  - fabdem: FABDEM 30 m, sin edificios ni vegetación. Interino: en las comunas de
    casas bajas de CABA tiene 0,9 m de error relativo (en 1 km) contra el relieve
    oficial. Las figuras salen marcadas como INTERINO;
  - copernicus: modelo de superficie, solo de prueba (marcado PROVISORIO).

Salidas:
  datos/profundidad_amba_<P>mm_<fuente>.tif, datos/inundacion_amba_<fuente>.json
  figuras/alturas_amba_<fuente>.png, figuras/inundacion_amba_<P>mm_<fuente>.png,
  figuras/inundacion_amba_matanza_<fuente>.png

Uso:
    python inundacion_amba.py              # mejor relieve disponible
    python inundacion_amba.py copernicus   # forzar una fuente
"""

import json
import unicodedata
from pathlib import Path

import geopandas as gpd
import numpy as np

from datos_amba import PARTIDOS
from inundacion import ALTURAS, EVENTOS, UMBRAL, _capa_agua, guardar, leer
from llenado import llenar

AQUI = Path(__file__).parent
DATOS = AQUI / "datos"
FIGURAS = AQUI / "figuras"
CRS = "EPSG:32721"

LOCALIDADES = ["Virrey del Pino", "González Catán", "Gregorio de Laferrere", "San Justo",
               "Isidro Casanova", "Ciudad Evita", "Ezeiza", "Monte Grande", "Lomas de Zamora",
               "Quilmes", "Avellaneda", "Lanús", "Morón", "Caseros", "San Martín", "Olivos"]
# recorte de La Matanza sur (lon/lat)
MATANZA_SUR = (-58.75, -34.90, -58.55, -34.72)


def _sin_tildes(s):
    return unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()


def capas():
    p = gpd.read_file(DATOS / "partidos.geojson").to_crs(CRS)
    p = p[p.nam.isin(PARTIDOS) | p.nam.str.startswith("Comuna")]
    caba = p[p.nam.str.startswith("Comuna")].union_all()
    prov = p[~p.nam.str.startswith("Comuna")]
    loc = gpd.read_file(DATOS / "localidades.geojson").to_crs(CRS)
    buscadas = {_sin_tildes(n): n for n in LOCALIDADES}
    loc["clave"] = loc.fna.map(_sin_tildes)
    loc = loc[loc.clave.isin(buscadas)].drop_duplicates("clave")
    loc["nombre"] = loc.clave.map(buscadas)
    rios = gpd.read_file(DATOS / "rios.geojson").to_crs(CRS)
    return prov, caba, loc, rios


def _sombra(z, transform):
    from matplotlib.colors import LightSource
    h, w = z.shape
    ext = (transform.c, transform.c + w * transform.a, transform.f + h * transform.e, transform.f)
    zf = np.where(np.isfinite(z), z, np.nanmin(z))
    s = LightSource(azdeg=315, altdeg=40).hillshade(zf, vert_exag=6, dx=transform.a, dy=transform.a)
    return ext, np.ma.masked_where(~np.isfinite(z), s)


def _contexto(ax, prov, caba, loc, rios, ext, etiquetas=True, recorte=None):
    rios.plot(ax=ax, color="#5fa1dc", lw=0.7, alpha=0.9)
    prov.boundary.plot(ax=ax, color="#ffffff", lw=0.7)
    gpd.GeoSeries([caba], crs=CRS).boundary.plot(ax=ax, color="#3a3a3a", lw=1.0)
    if etiquetas:
        for _, r in loc.iterrows():
            x, y = r.geometry.centroid.x, r.geometry.centroid.y
            if recorte and not (recorte[0] <= x <= recorte[1] and recorte[2] <= y <= recorte[3]):
                continue
            destacada = r.nombre == "Virrey del Pino"
            ax.plot(x, y, "o", ms=4 if destacada else 2.5, color="#3a3a3a")
            ax.annotate(r.nombre, (x, y), xytext=(4, 3), textcoords="offset points",
                        fontsize=8.5 if destacada else 7, color="#222" if destacada else "#444",
                        fontweight="bold" if destacada else "normal")
    lim = recorte or ext
    ax.set_xlim(lim[0], lim[1]); ax.set_ylim(lim[2], lim[3])
    ax.set_aspect("equal"); ax.set_axis_off()
    x0, y0 = lim[0] + (lim[1] - lim[0]) * 0.04, lim[2] + (lim[3] - lim[2]) * 0.04
    km = 5 if (lim[1] - lim[0]) > 30000 else 2
    ax.plot([x0, x0 + km * 1000], [y0, y0], color="#3a3a3a", lw=2.5, solid_capstyle="butt")
    ax.text(x0 + km * 500, y0 + (lim[3] - lim[2]) * 0.012, f"{km} km", ha="center", fontsize=8, color="#3a3a3a")


def _sello(fig, fuente):
    if fuente == "fabdem":
        fig.text(0.99, 0.985, "INTERINO · relieve FABDEM 30 m (no oficial, error ~1 m)",
                 ha="right", va="top", fontsize=9, color="#b35900",
                 bbox=dict(boxstyle="round,pad=0.3", fc="#fff4e5", ec="#b35900", lw=0.8))
    elif fuente != "ign":
        fig.text(0.5, 0.5, "PROVISORIO\nrelieve de superficie (techos y árboles)",
                 ha="center", va="center", fontsize=26, color="#c0392b", alpha=0.35,
                 rotation=30, fontweight="bold")


def figura_alturas(z, transform, fuente, ctx):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("alturas", ALTURAS)
    ext, sombra = _sombra(z, transform)
    fig, ax = plt.subplots(figsize=(10, 11))
    ax.imshow(sombra, cmap="gray", extent=ext, vmin=0, vmax=1, interpolation="bilinear")
    vmax = float(np.nanpercentile(z, 99))
    im = ax.imshow(np.ma.masked_invalid(z), cmap=cmap, vmin=0, vmax=vmax, extent=ext,
                   alpha=0.8, interpolation="bilinear")
    _contexto(ax, *ctx, ext)
    cb = fig.colorbar(im, ax=ax, shrink=0.5, pad=0.01)
    cb.set_label("cota [m]"); cb.outline.set_visible(False)
    ax.set_title(f"Alturas: CABA y primer cordón (relieve {fuente}, 15 m)", fontsize=13, loc="left")
    _sello(fig, fuente)
    fig.tight_layout()
    fig.savefig(FIGURAS / f"alturas_amba_{fuente}.png", dpi=130)
    plt.close(fig)


def figura_agua(z, prof, transform, fuente, ctx, titulo, archivo, recorte=None, nota=""):
    import matplotlib.pyplot as plt
    ext, sombra = _sombra(z, transform)
    fig, ax = plt.subplots(figsize=(10, 11))
    ax.imshow(sombra, cmap="gray", extent=ext, vmin=-0.4, vmax=1.3, interpolation="bilinear")
    im, cortes = _capa_agua(ax, prof, ext)
    _contexto(ax, *ctx, ext, recorte=recorte)
    cb = fig.colorbar(im, ax=ax, shrink=0.5, pad=0.01, ticks=cortes)
    cb.set_label("profundidad del agua [m]")
    cb.ax.set_yticklabels([f"{c:g}" for c in cortes[:-1]] + ["3+"])
    cb.outline.set_visible(False)
    ax.set_title(titulo, fontsize=13, loc="left")
    ax.text(0.0, -0.01, nota, transform=ax.transAxes, fontsize=8, color="#555", va="top")
    _sello(fig, fuente)
    fig.tight_layout()
    fig.savefig(FIGURAS / archivo, dpi=130)
    plt.close(fig)


def por_partido(prof, transform, prov, caba, area):
    """Área con agua > UMBRAL por partido (y CABA)."""
    from rasterio.features import rasterize
    zonas = list(prov.itertuples()) + [type("C", (), {"nam": "CABA", "geometry": caba})()]
    out = {}
    for i, zona in enumerate(zonas):
        m = rasterize([zona.geometry], out_shape=prof.shape, transform=transform, fill=0).astype(bool)
        out[zona.nam] = float(((prof > UMBRAL) & m).sum() * area / 1e6)
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def main():
    import matplotlib
    matplotlib.use("Agg")
    from pyproj import Transformer

    import sys
    if len(sys.argv) > 1:
        fuente = sys.argv[1]
    else:
        fuente = next(f for f in ("ign", "fabdem", "copernicus")
                      if (DATOS / f"relieve_amba_15m_{f}.tif").exists())
    z, transform, perfil = leer(f"relieve_amba_15m_{fuente}.tif")
    area = abs(transform.a * transform.e)
    prov, caba, loc, rios = ctx = capas()
    print(f"fuente {fuente}; figura de alturas ...")
    figura_alturas(z, transform, fuente, ctx)

    t = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)
    (x0, y0), (x1, y1) = t.transform(*MATANZA_SUR[:2]), t.transform(*MATANZA_SUR[2:])
    recorte = (x0, x1, y0, y1)

    pre = (None, None, None, None)
    res = {}
    for mm, fecha in EVENTOS:
        prof, info, pre = llenar(z, mm / 1000, area, *pre)
        guardar(prof, f"profundidad_amba_{mm}mm_{fuente}.tif", perfil)
        km2 = float((prof > UMBRAL).sum() * area / 1e6)
        partidos = por_partido(prof, transform, prov, caba, area)
        res[str(mm)] = dict(evento=fecha, area_inundada_km2=km2,
                            fraccion_lluvia_retenida=info["guardada_m3"] / info["lluvia_total_m3"],
                            area_inundada_por_partido_km2=partidos, **info)
        print(f"  {mm} mm: {km2:.1f} km² > {UMBRAL} m; retiene {res[str(mm)]['fraccion_lluvia_retenida']:.1%}")
        nota = (f"Peor caso estático: sin desagües ni infiltración. Agua de más de {UMBRAL * 100:.0f} cm en "
                f"{km2:.0f} km². Relieve {fuente} a 15 m.")
        figura_agua(z, prof, transform, fuente, ctx, f"{mm} mm de lluvia, como el {fecha}",
                    f"inundacion_amba_{mm}mm_{fuente}.png", nota=nota)
        if mm == 159:
            figura_agua(z, prof, transform, fuente, ctx,
                        "La Matanza sur (Virrey del Pino, González Catán), 159 mm",
                        f"inundacion_amba_matanza_{fuente}.png", recorte=recorte, nota=nota)

    (DATOS / f"inundacion_amba_{fuente}.json").write_text(
        json.dumps(dict(fuente=fuente, umbral_m=UMBRAL, eventos=res), indent=2, ensure_ascii=False),
        encoding="utf-8")


if __name__ == "__main__":
    main()
