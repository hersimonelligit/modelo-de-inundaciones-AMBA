"""
Dónde se junta el agua en CABA para lluvias como las de tormentas que ya inundaron la ciudad.

Escenario: la lluvia total del evento cae de golpe, nada se infiltra y los desagües
no se llevan nada. El agua escurre por el relieve, llena los pozos, rebalsa y sale
de la ciudad por el río, el Riachuelo o el límite con la Provincia (llenado.py).
Es el peor caso estático, sin tiempos: muestra dónde termina quieta el agua.

Lluvias (solo el total, como dato de entrada; no se usan mapas de lo que se inundó):
  - 125 mm  tormenta del 12/3/2024 (Aeroparque, SMN; igualó el récord diario de 1994)
  - 159 mm  tormenta del 1-2/4/2013 (Observatorio Central, SMN, 24 h)
  - 300 mm  "lluvia del siglo", 30-31/5/1985 (más de 300 mm en el evento)

Salidas:
  datos/profundidad_<P>mm.tif, datos/inundacion.json
  figuras/alturas_caba.png, figuras/inundacion_<P>mm.png, figuras/inundacion_comparacion.png

Uso:
    python inundacion.py
"""

import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio

from llenado import llenar

AQUI = Path(__file__).parent
DATOS = AQUI / "datos"
FIGURAS = AQUI / "figuras"
CRS = "EPSG:32721"

EVENTOS = [
    (125, "12 de marzo de 2024"),
    (159, "1-2 de abril de 2013"),
    (300, "30-31 de mayo de 1985"),
]
UMBRAL = 0.10          # m: profundidad desde la que se cuenta como "inundado"
BARRIDO_MM = [2, 5, 10, 15, 20, 30, 40, 50, 75, 100, 125, 159, 200, 300]

# rampas de un solo tono, de claro a oscuro
ALTURAS = ["#f6f1e7", "#e9dcc0", "#d6c095", "#bf9f6c", "#a07a4a", "#7a5733", "#4f3620"]
AGUA = ["#d6e8f7", "#9cc7ec", "#5fa1dc", "#2f78c4", "#1a55a0", "#0d3770", "#061f45"]


def leer(nombre):
    with rasterio.open(DATOS / nombre) as s:
        return s.read(1, masked=True).filled(np.nan).astype(np.float64), s.transform, s.profile


def guardar(arr, nombre, perfil):
    p = dict(perfil); p.update(dtype="float32", nodata=-9999.0, compress="deflate", predictor=3)
    with rasterio.open(DATOS / nombre, "w", **p) as dst:
        dst.write(np.where(np.isfinite(arr), arr, -9999.0).astype(np.float32), 1)


def correr(z, area):
    """Corre todas las lluvias reusando la jerarquía de pozos."""
    pre = (None, None, None, None)
    out = {}
    for mm, _ in EVENTOS:
        prof, info, pre = llenar(z, mm / 1000, area, *pre)
        out[mm] = (prof, info)
    return out


def resumen(prof, info, area):
    m = prof > UMBRAL
    return dict(
        area_inundada_km2=float(m.sum() * area / 1e6),
        area_mas_de_50cm_km2=float((prof > 0.5).sum() * area / 1e6),
        prof_max_m=float(np.nanmax(prof)),
        prof_p95_inundado_m=float(np.percentile(prof[m], 95)) if m.any() else 0.0,
        fraccion_lluvia_retenida=info["guardada_m3"] / info["lluvia_total_m3"],
        **{k: v for k, v in info.items()},
    )


# ---------------------------------------------------------------- figuras

def _base(ax, z, transform, caba, barrios):
    from matplotlib.colors import LightSource
    h, w = z.shape
    ext = (transform.c, transform.c + w * transform.a, transform.f + h * transform.e, transform.f)
    zf = np.where(np.isfinite(z), z, np.nanmin(z))
    sombra = LightSource(azdeg=315, altdeg=40).hillshade(zf, vert_exag=10, dx=transform.a, dy=transform.a)
    sombra = np.ma.masked_where(~np.isfinite(z), sombra)
    return ext, sombra


def _marco(ax, ext, caba, barrios):
    barrios.boundary.plot(ax=ax, color="#ffffff", lw=0.35, alpha=0.8)
    gpd.GeoSeries([caba], crs=CRS).boundary.plot(ax=ax, color="#3a3a3a", lw=0.9)
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
    ax.set_aspect("equal"); ax.set_axis_off()
    # barra de escala 2 km
    x0, y0 = ext[0] + 600, ext[2] + 700
    ax.plot([x0, x0 + 2000], [y0, y0], color="#3a3a3a", lw=2.5, solid_capstyle="butt")
    ax.text(x0 + 1000, y0 + 220, "2 km", ha="center", va="bottom", fontsize=8, color="#3a3a3a")


def figura_alturas(z, transform, caba, barrios, arroyos):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("alturas", ALTURAS)
    cmap.set_bad("#ffffff")
    ext, sombra = _base(None, z, transform, caba, barrios)
    fig, ax = plt.subplots(figsize=(9, 9.6))
    ax.imshow(sombra, cmap="gray", extent=ext, vmin=0, vmax=1, interpolation="bilinear")
    im = ax.imshow(np.ma.masked_invalid(z), cmap=cmap, vmin=0, vmax=27, extent=ext,
                   alpha=0.78, interpolation="bilinear")
    _marco(ax, ext, caba, barrios)
    arroyos.plot(ax=ax, color="#2f78c4", lw=1.1, alpha=0.9)
    cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.01, ticks=range(0, 28, 3))
    cb.set_label("cota del terreno sobre el nivel del mar [m]")
    cb.outline.set_visible(False)
    ax.set_title("Alturas del terreno en CABA", fontsize=13, loc="left")
    ax.text(0.0, -0.02, "Relieve a 5 m interpolado desde las curvas de nivel del GCBA (cada 1 m). "
            "En azul, los arroyos entubados. En blanco, sin dato.",
            transform=ax.transAxes, fontsize=8, color="#555", va="top")
    fig.tight_layout()
    fig.savefig(FIGURAS / "alturas_caba.png", dpi=150)
    plt.close(fig)


def _capa_agua(ax, prof, ext):
    from matplotlib.colors import BoundaryNorm, ListedColormap
    cortes = [UMBRAL, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
    cmap = ListedColormap(AGUA)
    norm = BoundaryNorm(cortes, cmap.N)
    agua = np.ma.masked_where(~(prof > UMBRAL), np.minimum(prof, 2.99))
    return ax.imshow(agua, cmap=cmap, norm=norm, extent=ext, interpolation="nearest"), cortes


def figura_evento(z, prof, transform, caba, barrios, mm, fecha, r):
    import matplotlib.pyplot as plt
    ext, sombra = _base(None, z, transform, caba, barrios)
    fig, ax = plt.subplots(figsize=(9, 9.6))
    ax.imshow(sombra, cmap="gray", extent=ext, vmin=-0.4, vmax=1.3, interpolation="bilinear")
    im, cortes = _capa_agua(ax, prof, ext)
    _marco(ax, ext, caba, barrios)
    cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.01, ticks=cortes)
    cb.set_label("profundidad del agua [m]")
    cb.ax.set_yticklabels([f"{c:g}" for c in cortes[:-1]] + ["3+"])
    cb.outline.set_visible(False)
    ax.set_title(f"{mm} mm de lluvia, como el {fecha}", fontsize=13, loc="left")
    ax.text(0.0, -0.02,
            f"Peor caso estático: sin desagües ni infiltración. Agua de más de {UMBRAL * 100:.0f} cm "
            f"en {r['area_inundada_km2']:.1f} km² ({r['area_inundada_km2'] / AREA_CABA_KM2:.1%} de CABA); "
            f"máximo {r['prof_max_m']:.1f} m.",
            transform=ax.transAxes, fontsize=8, color="#555", va="top")
    fig.tight_layout()
    fig.savefig(FIGURAS / f"inundacion_{mm}mm.png", dpi=150)
    plt.close(fig)


def figura_comparacion(z, res, transform, caba, barrios, resumenes):
    import matplotlib.pyplot as plt
    ext, sombra = _base(None, z, transform, caba, barrios)
    fig, axs = plt.subplots(1, len(EVENTOS), figsize=(16, 6.4))
    for ax, (mm, fecha) in zip(axs, EVENTOS):
        ax.imshow(sombra, cmap="gray", extent=ext, vmin=-0.4, vmax=1.3, interpolation="bilinear")
        im, cortes = _capa_agua(ax, res[mm][0], ext)
        _marco(ax, ext, caba, barrios)
        r = resumenes[str(mm)]
        ax.set_title(f"{mm} mm · {fecha}\n{r['area_inundada_km2']:.1f} km² con más de "
                     f"{UMBRAL * 100:.0f} cm", fontsize=10.5, loc="left")
    cb = fig.colorbar(im, ax=axs, shrink=0.7, pad=0.01, ticks=cortes)
    cb.set_label("profundidad del agua [m]")
    cb.ax.set_yticklabels([f"{c:g}" for c in cortes[:-1]] + ["3+"])
    cb.outline.set_visible(False)
    fig.suptitle("Dónde se junta el agua en CABA (sin desagües ni infiltración)", x=0.01,
                 ha="left", fontsize=13)
    fig.savefig(FIGURAS / "inundacion_comparacion.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


def figura_barrido(barrido):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    estilos = {"0": ("#9cc7ec", "--"), "0.5": ("#1a55a0", "-"), "1": ("#061f45", ":")}
    for pc, filas in barrido.items():
        mm = [f["mm"] for f in filas]; a = [f["area_inundada_km2"] for f in filas]
        c, ls = estilos.get(pc, ("#1a55a0", "-"))
        ax.plot(mm, a, color=c, ls=ls, lw=2, marker="o", ms=4,
                label=f"pozos encerrados: {pc} m de profundidad supuesta")
    ax.set_ylim(0, None)
    for mm, fecha in EVENTOS:
        ax.axvline(mm, color="#999", lw=0.8)
        ultimo = mm == EVENTOS[-1][0]
        ax.text(mm, ax.get_ylim()[1] * 0.55, f"{mm} mm \n{fecha[-4:]} " if ultimo else f" {mm} mm\n {fecha[-4:]}",
                fontsize=7.5, color="#555", ha="right" if ultimo else "left")
    ax.set_xlabel("lluvia total [mm]")
    ax.set_ylabel(f"área con agua > {UMBRAL * 100:.0f} cm [km²]")
    ax.set_title("Los pozos de CABA se llenan con poca lluvia; el resto escurre afuera",
                 fontsize=11, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e5e5", lw=0.6)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIGURAS / "inundacion_vs_lluvia.png", dpi=150)
    plt.close(fig)


AREA_CABA_KM2 = 1.0


def main():
    global AREA_CABA_KM2
    import matplotlib
    matplotlib.use("Agg")

    z, transform, perfil = leer("relieve_caba_5m.tif")
    area = abs(transform.a * transform.e)
    caba = gpd.read_file(DATOS / "barrios.geojson").to_crs(CRS)
    barrios = caba
    caba_u = caba.union_all()
    AREA_CABA_KM2 = caba_u.area / 1e6
    arroyos = gpd.read_file(DATOS / "arroyos" / "arroyos_y_tuneles.shp").to_crs(CRS)

    print("figura de alturas ...")
    figura_alturas(z, transform, caba_u, barrios, arroyos)

    print("llenando ...")
    res = correr(z, area)
    resumenes = {}
    for mm, fecha in EVENTOS:
        prof, info = res[mm]
        r = resumen(prof, info, area)
        resumenes[str(mm)] = dict(evento=fecha, **r)
        guardar(prof, f"profundidad_{mm}mm.tif", perfil)
        figura_evento(z, prof, transform, caba_u, barrios, mm, fecha, r)
        print(f"  {mm} mm: {r['area_inundada_km2']:.2f} km² > {UMBRAL} m, "
              f"máx {r['prof_max_m']:.2f} m, retiene {r['fraccion_lluvia_retenida']:.1%}")
    figura_comparacion(z, res, transform, caba_u, barrios, resumenes)

    # Barrido de lluvias y sensibilidad al supuesto de profundidad de los pozos
    # encerrados por una sola curva (relieve.py --prof-cerrada)
    barrido = {}
    for sfx, pc in (("_pc00", 0.0), ("", 0.5), ("_pc10", 1.0)):
        f = DATOS / f"relieve_caba_5m{sfx}.tif"
        if not f.exists():
            continue
        zz = leer(f.name)[0]
        pre = (None, None, None, None)
        filas = []
        for mm in BARRIDO_MM:
            p, info, pre = llenar(zz, mm / 1000, area, *pre)
            filas.append(dict(mm=mm, area_inundada_km2=float((p > UMBRAL).sum() * area / 1e6),
                              volumen_retenido_hm3=info["guardada_m3"] / 1e6))
        barrido[f"{pc:g}"] = filas
        print(f"  pozos cerrados {pc} m:", [(r["mm"], round(r["area_inundada_km2"], 2)) for r in filas])
    figura_barrido(barrido)

    salida = dict(umbral_inundado_m=UMBRAL, area_caba_km2=AREA_CABA_KM2,
                  escenario="lluvia instantánea, sin infiltración ni desagües (peor caso estático)",
                  eventos=resumenes, barrido_por_prof_pozos_cerrados=barrido)
    (DATOS / "inundacion.json").write_text(json.dumps(salida, indent=2, ensure_ascii=False),
                                           encoding="utf-8")


if __name__ == "__main__":
    main()
