"""
Relieve del terreno de CABA a 5 m, interpolado desde las curvas de nivel oficiales (1 m).

Método (interpolación entre curvas, no TIN):
  1. Se rasterizan las curvas. Funcionan como barreras: los píxeles sin curva se
     agrupan en "franjas" conectadas, cada una encerrada por curvas.
  2. Cada franja toca, en general, dos niveles (L y L+1). La cota de cada píxel es
     una interpolación lineal según la distancia a una y otra curva:
         z = z1 + (z2 - z1) * d1 / (d1 + d2)
     Si una franja toca más de dos niveles (curvas cortadas en el original), se usan
     las dos curvas de distinto nivel más cercanas.
  3. Una franja que toca un solo nivel L es un pozo o una loma encerrada por esa
     curva. Se decide cuál mirando las franjas del otro lado de la curva: si allá el
     terreno sube, adentro baja (pozo). Como la curva no dice cuánto, adentro se pone
     un cono de profundidad PROF_CERRADA (0,5 m por defecto, la mitad de la
     equidistancia). Es un supuesto: su efecto se mide en la fase de llenado.
  4. Validación cruzada: se rehace todo sin las curvas de cota impar y se compara
     con esas curvas omitidas.

Salidas (en ./datos):
  relieve_caba_5m.tif     cota del terreno [m], EPSG:32721, nodata = -9999
  distancia_curva_5m.tif  distancia a la curva más cercana [m] (confianza)
  relieve_caba.json       resumen y métricas de control
Figura: figuras/relieve_caba.png

Uso:
    python relieve.py
    python relieve.py --prof-cerrada 1.0 --sufijo _pc10   # sensibilidad al supuesto
"""

import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
from scipy import ndimage

AQUI = Path(__file__).parent
DATOS = AQUI / "datos"
FIGURAS = AQUI / "figuras"
FIGURAS.mkdir(exist_ok=True)

CRS = "EPSG:32721"          # UTM 21S
RES = 5.0                   # m
PROF_CERRADA = 0.5          # m, profundidad/altura supuesta de pozos y lomas encerrados
DIST_MAX = 250.0            # m, más lejos de toda curva no se interpola (sin dato)
NODATA = -9999.0


def cargar():
    curvas = gpd.read_file(DATOS / "curvas" / "Curvas de nivel" / "curvasdenivel_caba.shp",
                           on_invalid="ignore")
    curvas = curvas[curvas.geometry.notna() & ~curvas.geometry.is_empty]
    curvas = curvas.to_crs(CRS)[["COTA", "geometry"]]
    caba = gpd.read_file(DATOS / "barrios.geojson").to_crs(CRS).union_all()
    return curvas, caba


def grilla(caba):
    x0, y0, x1, y1 = caba.bounds
    x0, y1 = np.floor(x0 / RES) * RES - 50, np.ceil(y1 / RES) * RES + 50
    ancho = int(np.ceil((x1 - x0 + 50) / RES))
    alto = int(np.ceil((y1 - y0 + 50) / RES))
    return from_origin(x0, y1, RES, RES), (alto, ancho)


def rasterizar_curvas(curvas, transform, shape):
    """Raster con la cota de cada curva (-1 sin curva). all_touched => barrera 4-conexa."""
    orden = curvas.sort_values("COTA")
    return rasterize(((g, int(c)) for g, c in zip(orden.geometry, orden.COTA)),
                     out_shape=shape, transform=transform, fill=-1,
                     all_touched=True, dtype="int16")


def adyacencias(franja, nivel):
    """Pares (franja, nivel de curva) y (franja, componente de curva) vecinos (4-conexos)."""
    pares = []
    for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
        f = np.roll(franja, (dy, dx), axis=(0, 1))
        m = (f > 0) & (nivel >= 0)
        pares.append(np.stack([f[m], np.flatnonzero(m)], axis=1))
    return np.unique(np.concatenate(pares), axis=0)   # (franja, índice lineal del píxel de curva)


def interpolar(nivel, dentro):
    """Cota interpolada desde un raster de curvas. Devuelve (z, distancia a curva)."""
    es_curva = nivel >= 0
    # fuera de CABA también es barrera: si no, las franjas se conectan rodeando la ciudad
    franja, n_franjas = ndimage.label(~es_curva & dentro)   # estructura cruz = 4-conexo
    tam = np.bincount(franja.ravel())
    tam[0] = 0
    print(f"  {n_franjas} franjas entre curvas; la mayor ocupa "
          f"{tam.max() / dentro.sum():.1%} de CABA")

    pares = adyacencias(franja, nivel)
    pf, pix = pares[:, 0], pares[:, 1]
    pl = nivel.ravel()[pix]
    niveles = np.unique(nivel[es_curva])

    # tabla franja x nivel: ¿la franja toca una curva de ese nivel?
    toca = np.zeros((n_franjas + 1, int(niveles.max()) + 1), bool)
    toca[pf, pl] = True
    n_niv = toca.sum(1)

    # Pasada 1: la curva más cercana (entre las que toca la franja) y hacia dónde está.
    shape = nivel.shape
    filas, cols = np.indices(shape, dtype=np.int32)
    d1 = np.full(shape, np.inf, np.float32); z1 = np.zeros(shape, np.float32)
    v1y = np.zeros(shape, np.float32); v1x = np.zeros(shape, np.float32)
    d_cualquiera = np.full(shape, np.inf, np.float32)
    edt = {}
    for L in niveles:
        d, (iy, ix) = ndimage.distance_transform_edt(nivel != L, return_indices=True)
        d = d.astype(np.float32) * RES
        np.minimum(d_cualquiera, d, out=d_cualquiera)
        mejor = toca[franja, L] & (franja > 0) & (d < d1)
        d1[mejor], z1[mejor] = d[mejor], L
        v1y[mejor] = iy[mejor] - filas[mejor]
        v1x[mejor] = ix[mejor] - cols[mejor]

    # Pasada 2: la curva más cercana de otro nivel. En franjas que tocan más de dos
    # niveles (curvas cortadas en el original, sobre todo en la costa) se exige además
    # que esté del lado opuesto a la primera (producto escalar < 0): el píxel tiene que
    # quedar *entre* las dos curvas, no detrás de ambas.
    multi = (n_niv[franja] > 2) & (franja > 0)
    d2 = np.full(shape, np.inf, np.float32); z2 = np.zeros(shape, np.float32)
    d2_cualquier_lado = np.full(shape, np.inf, np.float32)
    z2_cualquier_lado = np.zeros(shape, np.float32)
    for L in niveles:
        d, (iy, ix) = ndimage.distance_transform_edt(nivel != L, return_indices=True)
        d = d.astype(np.float32) * RES
        ok = toca[franja, L] & (franja > 0) & (z1 != L)
        m = ok & (d < d2_cualquier_lado)
        d2_cualquier_lado[m], z2_cualquier_lado[m] = d[m], L
        opuesto = (iy - filas) * v1y + (ix - cols) * v1x < 0
        m = ok & (~multi | opuesto) & (d < d2)
        d2[m], z2[m] = d[m], L
    sin_opuesto = ~np.isfinite(d2) & np.isfinite(d2_cualquier_lado)
    d2[sin_opuesto], z2[sin_opuesto] = d2_cualquier_lado[sin_opuesto], z2_cualquier_lado[sin_opuesto]
    del filas, cols, v1y, v1x, d2_cualquier_lado, z2_cualquier_lado

    z = np.full(shape, np.nan, np.float32)
    dos = (n_niv[franja] >= 2) & (franja > 0) & np.isfinite(d2)
    z[dos] = z1[dos] + (z2[dos] - z1[dos]) * d1[dos] / (d1[dos] + d2[dos])

    # franjas de un solo nivel: pozo o loma
    una = np.flatnonzero(n_niv == 1)
    una = una[una > 0]
    signo = clasificar_cerradas(una, franja, nivel, pares, toca)
    s = np.zeros(n_franjas + 1, np.float32); s[una] = signo
    m1 = (n_niv[franja] == 1) & (franja > 0)
    # cono: 0 en la curva, ±PROF_CERRADA en el punto más lejano de la franja
    dmax = ndimage.maximum(d1, franja, index=np.arange(n_franjas + 1))
    dmax = np.asarray(dmax, np.float32); dmax[~np.isfinite(dmax) | (dmax <= 0)] = 1
    z[m1] = z1[m1] + s[franja[m1]] * PROF_CERRADA * d1[m1] / dmax[franja[m1]]

    z[es_curva] = nivel[es_curva]
    d_cualquiera[es_curva] = 0
    z[~dentro] = np.nan
    z[d_cualquiera > DIST_MAX] = np.nan
    return z, d_cualquiera, dict(franjas=int(n_franjas),
                                 franjas_un_nivel=int(len(una)),
                                 pozos=int((signo < 0).sum()), lomas=int((signo > 0).sum()),
                                 franjas_mas_de_dos_niveles=int((n_niv > 2).sum()),
                                 fraccion_caba_en_franjas_multinivel=float(multi.sum() / dentro.sum()))


def clasificar_cerradas(una, franja, nivel, pares, toca):
    """-1 = pozo, +1 = loma, 0 = indefinido, para franjas que tocan un único nivel."""
    # componentes de curva (8-conexas, por nivel): las franjas a ambos lados de una
    # misma componente son "vecinas a través de la curva"
    comp = np.zeros(nivel.shape, np.int32)
    base = 0
    for L in np.unique(nivel[nivel >= 0]):
        c, n = ndimage.label(nivel == L, structure=np.ones((3, 3)))
        comp[c > 0] = c[c > 0] + base
        base += n
    pc = comp.ravel()[pares[:, 1]]
    fc = np.unique(np.stack([pares[:, 0], pc], 1), axis=0)

    # para cada componente, las franjas que toca
    orden = np.argsort(fc[:, 1])
    fc = fc[orden]
    cortes = np.searchsorted(fc[:, 1], np.arange(base + 2))
    franjas_de_comp = lambda c: fc[cortes[c]:cortes[c + 1], 0]

    comps_de_franja = {}
    for f, c in fc:
        comps_de_franja.setdefault(f, []).append(c)

    niveles = np.arange(toca.shape[1])
    signo = np.zeros(len(una), np.float32)
    for i, f in enumerate(una):
        L = niveles[toca[f]][0]
        arriba = abajo = 0
        for c in comps_de_franja.get(f, []):
            for g in franjas_de_comp(c):
                if g == f or g == 0:
                    continue
                otros = niveles[toca[g]]
                arriba += (otros > L).sum()
                abajo += (otros < L).sum()
        if arriba > abajo:
            signo[i] = -1          # del otro lado sube -> adentro baja: pozo
        elif abajo > arriba:
            signo[i] = +1          # loma
    return signo


def guardar(arr, nombre, transform, nodata=NODATA):
    a = np.where(np.isfinite(arr), arr, nodata).astype(np.float32)
    with rasterio.open(DATOS / nombre, "w", driver="GTiff", height=a.shape[0], width=a.shape[1],
                       count=1, dtype="float32", crs=CRS, transform=transform, nodata=nodata,
                       compress="deflate", predictor=3, tiled=True) as dst:
        dst.write(a, 1)


def figura(z, transform, caba):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource

    arroyos = gpd.read_file(DATOS / "arroyos" / "arroyos_y_tuneles.shp").to_crs(CRS)
    cuencas = gpd.read_file(DATOS / "cuencas.geojson").to_crs(CRS)
    h, w = z.shape
    ext = (transform.c, transform.c + w * RES, transform.f - h * RES, transform.f)
    zf = np.where(np.isfinite(z), z, np.nanmin(z))
    sombra = LightSource(azdeg=315, altdeg=35).hillshade(zf, vert_exag=8, dx=RES, dy=RES)

    fig, ax = plt.subplots(figsize=(10, 10.5))
    ax.imshow(sombra, cmap="gray", extent=ext, alpha=1)
    im = ax.imshow(np.ma.masked_invalid(z), cmap="terrain", vmin=-2, vmax=30, extent=ext, alpha=0.65)
    cuencas.boundary.plot(ax=ax, color="k", lw=0.6, ls="--")
    arroyos.plot(ax=ax, color="#1f5fd6", lw=1.6)
    gpd.GeoSeries([caba], crs=CRS).boundary.plot(ax=ax, color="k", lw=1)
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
    ax.set_axis_off()
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.01)
    cb.set_label("cota del terreno [m]")
    ax.set_title("Relieve de CABA a 5 m (desde curvas de nivel GCBA)\n"
                 "azul: arroyos entubados · línea cortada: cuencas oficiales", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGURAS / "relieve_caba.png", dpi=130)
    plt.close(fig)


def control_arroyos(z, transform):
    """Chequeo de sentido común: los arroyos entubados deberían ir por el fondo de los valles.
    Compara la cota local relativa (z menos la media en 400 m) sobre los arroyos con
    la de todo el dominio."""
    arroyos = gpd.read_file(DATOS / "arroyos" / "arroyos_y_tuneles.shp").to_crs(CRS)
    arroyos = arroyos[~arroyos.tipo.str.contains("nel", case=False, na=False)]  # sin túneles
    m = rasterize(arroyos.geometry, out_shape=z.shape, transform=transform, fill=0).astype(bool)
    ok = np.isfinite(z)
    zf = np.where(ok, z, 0)
    k = int(400 / RES) | 1
    media = ndimage.uniform_filter(zf, k) / np.maximum(ndimage.uniform_filter(ok.astype(np.float32), k), 1e-6)
    rel = zf - media
    return dict(cota_relativa_arroyos_m=float(np.median(rel[m & ok])),
                cota_relativa_dominio_m=float(np.median(rel[ok])),
                fraccion_arroyo_bajo_media_local=float((rel[m & ok] < 0).mean()))


def main():
    import argparse
    global PROF_CERRADA
    ap = argparse.ArgumentParser()
    ap.add_argument("--prof-cerrada", type=float, default=PROF_CERRADA)
    ap.add_argument("--sufijo", default="", help="sufijo de los archivos de salida")
    ap.add_argument("--sin-validacion", action="store_true")
    args = ap.parse_args()
    PROF_CERRADA = args.prof_cerrada
    sfx = args.sufijo
    curvas, caba = cargar()
    transform, shape = grilla(caba)
    print(f"grilla {shape[1]} x {shape[0]} a {RES:g} m, {len(curvas)} curvas")
    dentro = rasterize([caba], out_shape=shape, transform=transform, fill=0).astype(bool)
    nivel = rasterizar_curvas(curvas, transform, shape)

    print("interpolando ...")
    z, dist, info = interpolar(nivel, dentro)

    guardar(z, f"relieve_caba_5m{sfx}.tif", transform)
    if args.sin_validacion:
        return

    print("validación cruzada (sin curvas de cota impar) ...")
    nivel_par = np.where(nivel % 2 == 0, nivel, -1).astype(np.int16)
    z_par, _, _ = interpolar(nivel_par, dentro)
    impar = (nivel >= 0) & (nivel % 2 == 1) & np.isfinite(z_par)
    err = z_par[impar] - nivel[impar]

    guardar(dist, "distancia_curva_5m.tif", transform)
    figura(z, transform, caba)

    resumen = dict(
        resolucion_m=RES, crs=CRS, prof_cerrada_m=PROF_CERRADA, dist_max_m=DIST_MAX,
        pixeles_caba=int(dentro.sum()),
        cobertura_caba=float((np.isfinite(z) & dentro).sum() / dentro.sum()),
        cota_min_m=float(np.nanmin(z)), cota_max_m=float(np.nanmax(z)),
        distancia_curva_mediana_m=float(np.median(dist[dentro])),
        distancia_curva_p95_m=float(np.percentile(dist[dentro], 95)),
        validacion_cruzada_equidistancia_2m=dict(
            n_pixeles=int(impar.sum()), sesgo_m=float(err.mean()),
            rmse_m=float(np.sqrt((err ** 2).mean())),
            p95_abs_m=float(np.percentile(np.abs(err), 95))),
        arroyos=control_arroyos(z, transform),
        **info,
    )
    (DATOS / "relieve_caba.json").write_text(json.dumps(resumen, indent=2, ensure_ascii=False),
                                              encoding="utf-8")
    print(json.dumps(resumen, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
