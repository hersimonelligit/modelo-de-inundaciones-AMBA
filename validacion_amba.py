"""
Fase 4, conurbano: frecuencia de inundación observada por radar vs simulaciones.

Igual que validacion.py, es parte de la validación final: el modelo no se toca
según lo que salga. Todo el diseño de abajo quedó fijo antes de cruzar datos.

1. Eventos (sin mirar mapas de inundación):
   - Lluvia diaria ERA5 (Open-Meteo), promedio de 4 puntos del dominio.
   - Cada pasada Sentinel-1 (RTC, Planetary Computer, 2015-2025) con 50 mm o
     más en los 3 días previos es un evento. Si dos pasadas caen a menos de
     3 días, se usa la primera.
   - Referencia seca: la pasada anterior de la misma órbita, dentro de 48 días,
     con menos de 5 mm en sus 5 días previos.

2. Agua nueva en cada evento (umbrales estándar de la bibliografía, no ajustados):
   - backscatter VV en dB, mediana 3x3, remuestreado a la grilla de 15 m;
   - agua si VV_post < -18 dB y VV_post - VV_pre < -3 dB;
   - se excluye agua permanente (VV_pre < -18 dB) y el río (sin relieve).
   Frecuencia observada = eventos con agua / eventos con dato.

3. Comparación con las simulaciones (FABDEM, 159 mm; los pozos ya están llenos,
   así que la lluvia exacta casi no cambia el área):
   - Por píxel: AUC de la profundidad modelada para separar píxeles con agua
     observada en al menos un evento del resto. Ganancia: P(obs | modelo con
     agua) / P(obs).
   - Referencia ingenua: el mismo AUC usando solo "cuanto más bajo, más agua"
     (cota del terreno con signo invertido). El modelo tiene que ganarle.
   - Por localidad (BAHRA, radio 2 km) y por partido: Spearman entre la
     fracción con agua modelada y la frecuencia observada media.
   Limitación conocida: el radar no ve agua entre edificios.

Control de calidad agregado DESPUÉS de la primera corrida (documentado en el
README, los resultados de esa corrida quedan en validacion_amba_sin_control.json):
la figura mostró una franja diagonal falsa en el borde de una pasada que cubría
solo el 8 % del dominio. Se descartan eventos con menos del 50 % de cobertura y
se recorta 500 m el borde de cada imagen. Es control de la observación; el
modelo y las métricas no cambian.

Uso:
    python validacion_amba.py
"""

import json
import urllib.request
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import Resampling, reproject
from scipy import ndimage, signal, stats

from inundacion import AGUA, CRS, DATOS, FIGURAS, UMBRAL, leer

S1 = DATOS / "observado" / "s1"
BBOX = (-58.85, -34.95, -58.20, -34.45)
PUNTOS = [(-34.60, -58.45), (-34.75, -58.60), (-34.75, -58.30), (-34.85, -58.50)]
P_EVENTO, P_SECO = 50.0, 5.0
VV_AGUA, CAIDA = -18.0, -3.0
R_LOC_M = 2000
COB_MIN = 0.5
MM = 159


# ---------- eventos ----------

def lluvia():
    f = DATOS / "observado" / "lluvia_era5.csv"
    if f.exists():
        return pd.read_csv(f, index_col=0, parse_dates=True).iloc[:, 0]
    ss = []
    for la, lo in PUNTOS:
        u = (f"https://archive-api.open-meteo.com/v1/archive?latitude={la}&longitude={lo}"
             "&start_date=2014-10-01&end_date=2025-11-30&daily=precipitation_sum"
             "&timezone=America%2FArgentina%2FBuenos_Aires")
        d = json.load(urllib.request.urlopen(u, timeout=120))["daily"]
        ss.append(pd.Series(d["precipitation_sum"], index=pd.to_datetime(d["time"])))
    p = pd.concat(ss, axis=1).mean(axis=1).rename("mm")
    p.to_csv(f)
    return p


def pasadas():
    import planetary_computer as pc
    import pystac_client
    cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",
                                    modifier=pc.sign_inplace)
    it = cat.search(collections=["sentinel-1-rtc"], bbox=BBOX, datetime="2014-10-01/2025-11-30").item_collection()
    filas = [dict(fecha=pd.Timestamp(i.datetime.date()), orb=i.properties["sat:relative_orbit"], item=i) for i in it]
    return pd.DataFrame(filas).sort_values("fecha").drop_duplicates(["fecha", "orb"])


def elegir_eventos(p, s):
    def suma(d, n):
        return float(p.loc[d - pd.Timedelta(days=n):d - pd.Timedelta(days=1)].sum())
    s = s.copy()
    s["p3"] = [suma(d, 3) for d in s.fecha]
    s["p5"] = [suma(d, 5) for d in s.fecha]
    ev = []
    for _, r in s[s.p3 >= P_EVENTO].iterrows():
        if ev and (r.fecha - ev[-1]["fecha"]).days < 3:
            continue
        pre = s[(s.orb == r.orb) & (s.fecha < r.fecha) & (s.fecha >= r.fecha - pd.Timedelta(days=48))
                & (s.p5 < P_SECO)]
        if pre.empty:
            continue
        q = pre.iloc[-1]
        ev.append(dict(fecha=r.fecha, orb=r.orb, p3=r.p3, item=r["item"], pre_fecha=q.fecha, pre_item=q["item"]))
    return ev


# ---------- radar ----------

def vv_db(item, perfil):
    """VV en dB en la grilla del modelo (cacheado)."""
    f = S1 / f"{item.id}_vv15.tif"
    if not f.exists():
        import planetary_computer as pc
        href = pc.sign(item.assets["vv"].href)
        dst = np.full((perfil["height"], perfil["width"]), np.nan, np.float32)
        with rasterio.open(href, OVERVIEW_LEVEL=0) as src:   # primer overview (20 m)
            reproject(rasterio.band(src, 1), dst, dst_transform=perfil["transform"], dst_crs=perfil["crs"],
                      src_nodata=src.nodata if src.nodata is not None else 0, dst_nodata=np.nan,
                      resampling=Resampling.average)
        dst[dst <= 0] = np.nan
        db = 10 * np.log10(dst)
        p = dict(perfil); p.update(dtype="float32", nodata=np.nan, compress="deflate", predictor=3, count=1)
        with rasterio.open(f, "w", **p) as o:
            o.write(db.astype(np.float32), 1)
    with rasterio.open(f) as s:
        db = s.read(1)
    ok = np.isfinite(db)
    med = ndimage.median_filter(np.where(ok, db, -30), size=3)
    return np.where(ok, med, np.nan)


def frecuencia(eventos, perfil, valido):
    n_agua = np.zeros(valido.shape, np.int16)
    n_dato = np.zeros(valido.shape, np.int16)
    resumen = []
    for e in eventos:
        post, pre = vv_db(e["item"], perfil), vv_db(e["pre_item"], perfil)
        borde = int(500 / abs(perfil["transform"].a))
        en_imagen = ndimage.binary_erosion(np.isfinite(post) & np.isfinite(pre), iterations=borde)
        dato = en_imagen & valido & (pre >= VV_AGUA)
        if dato.sum() < COB_MIN * valido.sum():
            print("descartado por cobertura:", e["fecha"].date(), flush=True)
            continue
        agua = dato & (post < VV_AGUA) & (post - pre < CAIDA)
        n_agua += agua
        n_dato += dato
        resumen.append(dict(fecha=str(e["fecha"].date()), referencia=str(e["pre_fecha"].date()), orbita=int(e["orb"]),
                            lluvia_3d_mm=round(e["p3"], 1), cobertura=float(dato.sum() / valido.sum()),
                            agua_nueva_km2=float(agua.sum() * abs(perfil["transform"].a) ** 2 / 1e6)))
        print(resumen[-1], flush=True)
    frec = np.where(n_dato > 0, n_agua / np.maximum(n_dato, 1), np.nan)
    return frec, n_agua, n_dato, resumen


# ---------- comparación ----------

def auc(score, y):
    pos, neg = score[y], score[~y]
    return float(stats.mannwhitneyu(pos, neg).statistic / (len(pos) * len(neg)))


def media_disco(arr, ok, r_celdas):
    y, x = np.ogrid[-r_celdas:r_celdas + 1, -r_celdas:r_celdas + 1]
    k = (x**2 + y**2 <= r_celdas**2).astype(float)
    num = signal.fftconvolve(np.where(ok, arr, 0.0), k, mode="same")
    den = signal.fftconvolve(ok.astype(float), k, mode="same")
    return np.where(den > 0.5, num / np.maximum(den, 1), np.nan)


def comparar(frec, n_dato, z, prof, tr):
    ok = np.isfinite(frec) & (n_dato >= 3) & np.isfinite(z)
    obs = frec > 0
    mod = np.where(np.isfinite(prof), prof, 0.0)
    rng = np.random.default_rng(0)
    idx = rng.choice(np.flatnonzero(ok), min(300000, ok.sum()), replace=False)
    o, m, zz = obs.ravel()[idx], mod.ravel()[idx], z.ravel()[idx]
    mojado = m >= UMBRAL
    res = dict(
        celdas_evaluadas=int(ok.sum()),
        frac_obs=float(o.mean()), frac_modelo=float(mojado.mean()),
        p_obs_si_modelo=float(o[mojado].mean()), p_obs_si_no_modelo=float(o[~mojado].mean()),
        ganancia=float(o[mojado].mean() / o.mean()),
        auc_modelo=auc(m, o), auc_cota_baja=auc(-zz, o),
        frec_media_si_modelo=float(frec.ravel()[idx][mojado].mean()),
        frec_media_si_no_modelo=float(frec.ravel()[idx][~mojado].mean()),
    )
    # por localidad y partido
    r = int(R_LOC_M / abs(tr.a))
    f_mod = media_disco((mod >= UMBRAL).astype(float), ok, r)
    f_obs = media_disco(np.nan_to_num(frec), ok, r)
    loc = gpd.read_file(DATOS / "localidades.geojson").to_crs(CRS)
    loc["geometry"] = loc.geometry.centroid
    fil, col = rasterio.transform.rowcol(tr, loc.geometry.x.values, loc.geometry.y.values)
    fil, col = np.asarray(fil), np.asarray(col)
    dentro = (fil >= 0) & (fil < z.shape[0]) & (col >= 0) & (col < z.shape[1])
    loc = loc[dentro].copy()
    loc["modelo"] = f_mod[fil[dentro], col[dentro]]
    loc["observado"] = f_obs[fil[dentro], col[dentro]]
    loc = loc.dropna(subset=["modelo", "observado"])
    rho, p = stats.spearmanr(loc.modelo, loc.observado)
    res["localidades"] = dict(n=len(loc), spearman=float(rho), p=float(p))
    loc[["fna", "nom_depto", "modelo", "observado"]].sort_values("observado", ascending=False).to_csv(
        DATOS / "validacion_amba_localidades.csv", index=False)

    from rasterio.features import geometry_mask
    part = gpd.read_file(DATOS / "partidos.geojson").to_crs(CRS)
    filas = []
    for _, pp in part.iterrows():
        mk = ~geometry_mask([pp.geometry], out_shape=z.shape, transform=tr) & ok
        if mk.sum() < 1000:
            continue
        filas.append(dict(partido=pp.get("nam", pp.get("fna", "")), modelo=float((mod[mk] >= UMBRAL).mean()),
                          observado=float(frec[mk].mean())))
    tp = pd.DataFrame(filas)
    rho, p = stats.spearmanr(tp.modelo, tp.observado)
    res["partidos"] = dict(n=len(tp), spearman=float(rho), p=float(p), tabla=tp.sort_values("observado", ascending=False).to_dict("records"))
    return res, loc, ok


def figura(frec, ok, prof, tr, loc, res, eventos):
    ext = [tr.c, tr.c + tr.a * frec.shape[1], tr.f + tr.e * frec.shape[0], tr.f]
    fig, axs = plt.subplots(1, 3, figsize=(19, 7.2), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
    from matplotlib.colors import ListedColormap
    for ax, arr, tit, cm, vmax in [
        (axs[0], np.where(ok & (frec > 0), frec, np.nan),
         f"Observado: frecuencia de agua nueva en {len(res['eventos'])} lluvias (Sentinel-1, 2016-2025)", "Reds", 0.5),
        (axs[1], np.where(prof >= UMBRAL, prof, np.nan), f"Simulado: {MM} mm, relieve FABDEM", ListedColormap(AGUA[1:]), 2)]:
        ax.imshow(np.where(np.isfinite(frec), 1, np.nan), extent=ext, cmap="Greys", vmin=0, vmax=5)
        im = ax.imshow(arr, extent=ext, cmap=cm, vmin=0, vmax=vmax)
        part = gpd.read_file(DATOS / "partidos.geojson").to_crs(CRS)
        part.boundary.plot(ax=ax, color="#555", lw=0.4)
        ax.set_title(tit, fontsize=10, loc="left"); ax.set_axis_off()
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        fig.colorbar(im, ax=ax, shrink=0.6, label="fracción de eventos" if ax is axs[0] else "profundidad [m]")
    ax = axs[2]
    ax.scatter(loc.modelo * 100, loc.observado * 100, s=12, c="#30638e", alpha=0.7)
    for _, r in loc.nlargest(8, "observado").iterrows():
        ax.annotate(r.fna, (r.modelo * 100, r.observado * 100), fontsize=7, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel("% con agua simulada (radio 2 km)")
    ax.set_ylabel("frecuencia media de agua observada (%)")
    ax.set_title(f"Localidades: Spearman {res['localidades']['spearman']:.2f}\n"
                 f"AUC píxel: modelo {res['auc_modelo']:.2f} vs 'más bajo' {res['auc_cota_baja']:.2f}",
                 fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURAS / "validacion_amba.png", dpi=120)
    plt.close(fig)


def main():
    S1.mkdir(parents=True, exist_ok=True)
    z, tr, perfil = leer("relieve_amba_15m_fabdem.tif")
    prof, _, _ = leer(f"profundidad_amba_{MM}mm_fabdem.tif")
    valido = np.isfinite(z)
    eventos = elegir_eventos(lluvia(), pasadas())
    print(f"{len(eventos)} eventos", flush=True)
    frec, n_agua, n_dato, resumen = frecuencia(eventos, perfil, valido)
    p = dict(perfil); p.update(dtype="float32", nodata=np.nan, compress="deflate", predictor=3)
    with rasterio.open(DATOS / "frecuencia_agua_s1.tif", "w", **p) as o:
        o.write(frec.astype(np.float32), 1)
    res, loc, ok = comparar(frec, n_dato, z, prof, tr)
    res["eventos"] = resumen
    figura(frec, ok, prof, tr, loc, res, eventos)
    (DATOS / "validacion_amba.json").write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "eventos"}, ensure_ascii=False, indent=1, default=float))


if __name__ == "__main__":
    main()
