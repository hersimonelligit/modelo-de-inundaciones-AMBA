"""
Fase 4: comparación del modelo con inundaciones observadas.

Es la única parte del proyecto que mira datos de inundaciones reales. El modelo
(relieves, llenado, lluvias) quedó fijo antes de escribir este archivo y no se
toca según lo que salga acá. El diseño de la comparación también quedó fijo
antes de cruzar los datos:

Modelos que se evalúan (sin cambios):
  - CABA: datos/profundidad_<P>mm.tif (relieve oficial GCBA, 5 m).
  - Conurbano: datos/profundidad_amba_<P>mm_fabdem.tif (relieve interino).

Observado:
  1. 12/3/2024, CABA. Reclamos al 147 (SUACI, BA Data) de categoría PLUVIALES
     con prestación "Intervención por calle anegada/inundada" o "Destape de
     sumidero(s)", ingresados del 12 al 14/3/2024, con coordenadas.
     Base de control: las mismas prestaciones en el resto de 2024, excluyendo
     del 5 al 25 de marzo. La base controla dónde hay sumideros y dónde la
     gente reclama.
  2. 2/4/2013, CABA. El archivo SUACI 2013 es una muestra sin reclamos pluviales,
     así que se usan las esquinas anegadas que nombra la prensa del día
     (Diario de Cuyo/DyN, 2/4/2013), geocodificadas con el normalizador USIG.
  3. 12/3/2024, conurbano. Solo hay localidades nombradas en la prensa del día
     (Meteored y Montevideo Portal, 12/3/2024). Comparación cualitativa.
  1985: no hay datos espaciales; no se valida.

Métricas (definidas antes de cruzar):
  - Predictor de cada punto: profundidad máxima modelada a menos de R = 100 m
    (los reclamos se geolocalizan en la dirección, no donde está el agua).
  - Acierto: predictor >= 0,10 m. Se reporta la tasa de acierto del evento,
    de la base y de puntos al azar uniformes en CABA (= fracción del área
    a menos de 100 m de agua modelada), con intervalos de Wilson al 95 %.
  - Ganancia (lift): acierto del evento / acierto al azar, y / acierto de la base.
  - AUC (Mann-Whitney) del predictor: evento vs azar y evento vs base.
  - Por barrio: Spearman entre reclamos del evento por km² y fracción del
    barrio con agua modelada.
  - Conurbano: para cada localidad nombrada, fracción con agua a menos de 2 km
    del punto de la localidad y su percentil entre las 241 localidades BAHRA
    del dominio.
  Las tres lluvias se usan con la del evento (125 mm para 2024, 159 mm para 2013).

Uso:
    python validacion.py
"""

import json
import urllib.parse
import urllib.request
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage, signal, stats

from inundacion import AGUA, CRS, DATOS, FIGURAS, UMBRAL, leer

OBS = DATOS / "observado"
R_M = 100
R_LOC_M = 2000
PRESTACIONES = [
    "Intervención por calle anegada/inundada",
    "Destape de sumideros",
    "Destape de sumidero/alcantarilla o boca de registro pluvial",
]
ESQUINAS_2013 = [  # Diario de Cuyo / DyN, 2/4/2013
    "Cabildo y Blanco Encalada",
    "Carranza y Santa Fe",          # "viaducto Carranza"
    "Cramer y Elcano",
    "Alvarez Thomas y La Pampa",
    "Libertador y Campos Salles",
    "Juan B. Justo y San Martin",
]
LOCALIDADES_2024 = {  # prensa del 12/3/2024 (conurbano)
    "Morón": "Meteored", "Ramos Mejía": "Meteored",
    "Valentín Alsina": "Meteored, Montevideo Portal", "Lanús": "Meteored, Montevideo Portal",
    "Gerli": "Montevideo Portal",
}
BARRIOS_2024 = ["Mataderos", "Villa Soldati", "Liniers", "Barracas", "Palermo", "Parque Avellaneda"]


# ---------- utilidades ----------

def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z**2 / n
    c = (p + z**2 / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / d
    return (c - h, c + h)


def disco(r_celdas):
    y, x = np.ogrid[-r_celdas:r_celdas + 1, -r_celdas:r_celdas + 1]
    return x**2 + y**2 <= r_celdas**2


def muestrear(arr, transform, xs, ys):
    fil, col = rasterio.transform.rowcol(transform, xs, ys)
    fil, col = np.asarray(fil), np.asarray(col)
    ok = (fil >= 0) & (fil < arr.shape[0]) & (col >= 0) & (col < arr.shape[1])
    out = np.full(len(xs), np.nan)
    out[ok] = arr[fil[ok], col[ok]]
    return out


def auc(pos, neg):
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    u = stats.mannwhitneyu(pos, neg, alternative="two-sided").statistic
    return float(u / (len(pos) * len(neg)))


def roc(pos, neg):
    um = np.unique(np.concatenate([pos, neg]))[::-1]
    tpr = [(pos >= t).mean() for t in um]
    fpr = [(neg >= t).mean() for t in um]
    return np.r_[0, fpr, 1], np.r_[0, tpr, 1]


def tasa(v):
    k, n = int((v >= UMBRAL).sum()), int(np.isfinite(v).sum())
    lo, hi = wilson(k, n)
    return dict(n=n, aciertos=k, tasa=k / n, ic95=[lo, hi])


# ---------- datos observados ----------

def reclamos_2024():
    b = pd.read_csv(OBS / "suaci_2024.csv", sep=";", dtype=str,
                    usecols=["categoria", "prestacion", "fecha_ingreso", "lat_wgs84", "long_wgs84"])
    b = b[(b.categoria == "PLUVIALES") & b.prestacion.isin(PRESTACIONES)].copy()
    b["fecha"] = pd.to_datetime(b.fecha_ingreso, dayfirst=True, errors="coerce")
    for c in ("lat_wgs84", "long_wgs84"):
        b[c] = pd.to_numeric(b[c].str.replace(",", "."), errors="coerce")
    b = b.dropna(subset=["fecha", "lat_wgs84", "long_wgs84"])
    g = gpd.GeoDataFrame(b, geometry=gpd.points_from_xy(b.long_wgs84, b.lat_wgs84), crs="EPSG:4326").to_crs(CRS)
    ev = g[(g.fecha >= "2024-03-12") & (g.fecha <= "2024-03-14")]
    base = g[(g.fecha < "2024-03-05") | (g.fecha > "2024-03-25")]
    return ev, base


def geocodificar(direcciones, cache):
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    out = {}
    for d in direcciones:
        url = ("https://servicios.usig.buenosaires.gob.ar/normalizar/?geocodificar=TRUE&srid=4326&direccion="
               + urllib.parse.quote(d))
        r = json.load(urllib.request.urlopen(url, timeout=30))
        caba = [x for x in r.get("direccionesNormalizadas", []) if x.get("cod_partido") == "caba"]
        if caba:
            c = caba[0]["coordenadas"]
            out[d] = dict(normalizada=caba[0]["direccion"], lon=float(c["x"]), lat=float(c["y"]))
        else:
            out[d] = None
    cache.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    return out


# ---------- comparación ----------

def caba_2024(res):
    prof, tr, _ = leer("profundidad_125mm.tif")
    z, _, _ = leer("relieve_caba_5m.tif")
    valido = np.isfinite(z)
    p0 = np.where(np.isfinite(prof), prof, 0.0)
    pred = ndimage.maximum_filter(p0, footprint=disco(int(R_M / abs(tr.a))))
    pred[~valido] = np.nan

    ev, base = reclamos_2024()
    pe = muestrear(pred, tr, ev.geometry.x.values, ev.geometry.y.values)
    pb = muestrear(pred, tr, base.geometry.x.values, base.geometry.y.values)
    rng = np.random.default_rng(0)
    idx = rng.choice(np.flatnonzero(valido), 20000, replace=False)
    pa = pred.ravel()[idx]

    te, tb, ta = tasa(pe), tasa(pb), tasa(pa)
    out = dict(
        reclamos_evento_total=len(ev), reclamos_base_total=len(base),
        evento=te, base=tb, azar=ta,
        lift_vs_azar=te["tasa"] / ta["tasa"], lift_vs_base=te["tasa"] / tb["tasa"],
        auc_evento_vs_azar=auc(pe, pa), auc_evento_vs_base=auc(pe, pb),
        prestaciones_evento=ev.prestacion.value_counts().to_dict(),
    )

    # por barrio
    br = gpd.read_file(DATOS / "barrios.geojson").to_crs(CRS)
    filas = []
    with rasterio.open(DATOS / "profundidad_125mm.tif") as s:
        from rasterio.features import geometry_mask
        for _, b in br.iterrows():
            m = ~geometry_mask([b.geometry], out_shape=prof.shape, transform=tr) & valido
            area_km2 = b.geometry.area / 1e6
            n_ev = int(ev.within(b.geometry).sum())
            n_b = int(base.within(b.geometry).sum())
            filas.append(dict(barrio=b.nombre.title(), area_km2=area_km2,
                              frac_agua=float((p0[m] >= UMBRAL).mean()) if m.any() else np.nan,
                              reclamos_evento=n_ev, reclamos_base=n_b,
                              evento_por_km2=n_ev / area_km2))
    tb_ = pd.DataFrame(filas)
    rho, pv = stats.spearmanr(tb_.evento_por_km2, tb_.frac_agua, nan_policy="omit")
    out["barrios_spearman"] = dict(rho=float(rho), p=float(pv), n=len(tb_))
    tb_["rank_frac_agua"] = tb_.frac_agua.rank(ascending=False).astype(int)
    out["barrios_prensa"] = tb_[tb_.barrio.str.lower().isin([b.lower() for b in BARRIOS_2024])][
        ["barrio", "frac_agua", "rank_frac_agua", "reclamos_evento"]].to_dict("records")
    tb_.sort_values("evento_por_km2", ascending=False).to_csv(DATOS / "validacion_barrios_2024.csv", index=False)
    res["caba_2024"] = out
    return dict(pred=pred, tr=tr, prof=prof, ev=ev, pe=pe, pb=pb, pa=pa, barrios=tb_, br=br)


def caba_2013(res):
    prof, tr, _ = leer("profundidad_159mm.tif")
    z, _, _ = leer("relieve_caba_5m.tif")
    p0 = np.where(np.isfinite(prof), prof, 0.0)
    pred = ndimage.maximum_filter(p0, footprint=disco(int(R_M / abs(tr.a))))
    pred[~np.isfinite(z)] = np.nan
    geo = geocodificar(ESQUINAS_2013, OBS / "esquinas_2013.json")
    azar = pred[np.isfinite(pred)]
    filas = []
    for d, g in geo.items():
        if g is None:
            filas.append(dict(esquina=d, geocodificada=None)); continue
        p = gpd.GeoSeries(gpd.points_from_xy([g["lon"]], [g["lat"]]), crs="EPSG:4326").to_crs(CRS)[0]
        v = muestrear(pred, tr, [p.x], [p.y])[0]
        filas.append(dict(esquina=d, geocodificada=g["normalizada"], prof_max_100m=float(v),
                          acierto=bool(v >= UMBRAL),
                          percentil=float((azar < v).mean() * 100) if np.isfinite(v) else None,
                          x=p.x, y=p.y))
    res["caba_2013"] = dict(esquinas=filas, azar_tasa=float((azar >= UMBRAL).mean()))
    return filas


def conurbano_2024(res):
    prof, tr, _ = leer("profundidad_amba_125mm_fabdem.tif")
    z, _, _ = leer("relieve_amba_15m_fabdem.tif")
    valido = np.isfinite(z)
    agua = (np.where(np.isfinite(prof), prof, 0) >= UMBRAL).astype(float)
    k = disco(int(R_LOC_M / abs(tr.a))).astype(float)
    num = signal.fftconvolve(agua * valido, k, mode="same")
    den = signal.fftconvolve(valido.astype(float), k, mode="same")
    frac = np.where(den > 0.5, np.clip(num, 0, None) / np.maximum(den, 1), np.nan)
    loc = gpd.read_file(DATOS / "localidades.geojson").to_crs(CRS)
    loc["geometry"] = loc.geometry.centroid
    loc["frac"] = muestrear(frac, tr, loc.geometry.x.values, loc.geometry.y.values)
    loc = loc[np.isfinite(loc.frac)]
    filas = []
    for nombre, fuente in LOCALIDADES_2024.items():
        m = loc[loc.fna.str.contains(nombre, case=False, na=False)]
        for _, r in m.iterrows():
            filas.append(dict(localidad=r.fna, fuente=fuente, frac_agua_2km=float(r.frac),
                              percentil=float((loc.frac < r.frac).mean() * 100)))
    res["conurbano_2024"] = dict(n_localidades=len(loc), localidades=filas,
                                 mediana_frac=float(loc.frac.median()))
    return filas


# ---------- figura ----------

def figura(d, esq):
    fig = plt.figure(figsize=(15, 7.5))
    ax = fig.add_axes([0.02, 0.05, 0.5, 0.88])
    prof, tr = d["prof"], d["tr"]
    ext = [tr.c, tr.c + tr.a * prof.shape[1], tr.f + tr.e * prof.shape[0], tr.f]
    z, _, _ = leer("relieve_caba_5m.tif")
    ax.imshow(np.where(np.isfinite(z), 1, np.nan), extent=ext, cmap="Greys", vmin=0, vmax=4)
    from matplotlib.colors import ListedColormap
    ax.imshow(np.ma.masked_less(prof, UMBRAL), extent=ext, cmap=ListedColormap(AGUA[2:]), vmin=0, vmax=1.5)
    d["br"].boundary.plot(ax=ax, color="white", lw=0.5)
    ax.scatter(d["ev"].geometry.x, d["ev"].geometry.y, s=9, c="#d1495b", ec="none",
               label=f"reclamos 147 por anegamiento/sumideros, 12-14/3/2024 (n={len(d['ev'])})")
    for e in esq:
        if e.get("x"):
            ax.scatter(e["x"], e["y"], marker="*", s=120, c="#edae49", ec="k", lw=0.5)
    ax.scatter([], [], marker="*", s=120, c="#edae49", ec="k", lw=0.5, label="esquinas anegadas citadas por la prensa, 2/4/2013")
    ax.legend(loc="lower left", fontsize=8, frameon=True)
    ax.set_title("Agua modelada (125 mm, azul) y anegamientos reales", fontsize=12, loc="left")
    ax.set_axis_off()

    ax2 = fig.add_axes([0.58, 0.55, 0.38, 0.38])
    for neg, lab, c in [(d["pa"], "vs puntos al azar", "#30638e"), (d["pb"], "vs reclamos de días normales", "#00798c")]:
        f, t = roc(d["pe"][np.isfinite(d["pe"])], neg[np.isfinite(neg)])
        ax2.plot(f, t, c=c, label=f"{lab} (AUC {auc(d['pe'], neg):.2f})")
    ax2.plot([0, 1], [0, 1], c="#999", lw=0.8, ls="--")
    ax2.set_xlabel("falsos positivos"); ax2.set_ylabel("aciertos")
    ax2.set_title("Curva ROC: profundidad modelada a < 100 m", fontsize=10, loc="left")
    ax2.legend(fontsize=8, loc="lower right")

    ax3 = fig.add_axes([0.58, 0.08, 0.38, 0.36])
    b = d["barrios"]
    ax3.scatter(b.frac_agua * 100, b.evento_por_km2, s=18, c="#30638e")
    for _, r in b.nlargest(6, "evento_por_km2").iterrows():
        ax3.annotate(r.barrio, (r.frac_agua * 100, r.evento_por_km2), fontsize=7, xytext=(3, 2), textcoords="offset points")
    ax3.set_xlabel("% del barrio con agua modelada")
    ax3.set_ylabel("reclamos del evento por km²")
    ax3.set_title("Por barrio", fontsize=10, loc="left")
    for a in (ax2, ax3):
        a.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURAS / "validacion_caba.png", dpi=130)
    plt.close(fig)


def main():
    res = {"radio_m": R_M, "umbral_m": UMBRAL}
    d = caba_2024(res)
    esq = caba_2013(res)
    conurbano_2024(res)
    figura(d, esq)
    (DATOS / "validacion.json").write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    print(json.dumps(res, ensure_ascii=False, indent=1, default=float))


if __name__ == "__main__":
    main()
