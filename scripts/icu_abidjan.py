"""
Îlots de chaleur urbains de surface (ICUS) et confort thermique dans le district d'Abidjan,
1986–2025, à partir de Landsat 4/5/7/8/9 (Collection 2, niveau 2), mis à jour chaque mois.

Sur le modèle des pages SMADI, semis et SEBAL : calcul planifié sur GitHub Actions, page statique
sur GitHub Pages, résultats agrégés gardés dans le dépôt. Données sans compte :
  - Landsat C2 L2 (température de surface ST, réflectances, QA_PIXEL) : Microsoft Planetary Computer ;
  - bâti et population : GHSL R2023A (GHS-BUILT-S, GHS-POP), époques de 5 ans, tuile R9_C18 ;
  - station Abidjan aéroport Félix Houphouët-Boigny (NOAA ISD 65578, dépôt public AWS) ;
  - limite du district : geoBoundaries CIV ADM1.

Méthode
  1. Six époques de saison sèche (décembre–mars), chacune composée de plusieurs dates (tableau
     EPOQUES) ; chemins 195 (lignes 056–057) et 196 (ligne 056), grille UTM 30N de 30 m.
  2. Pour chaque date : LST (K) ; masque nuages/ombres (QA_PIXEL bits 1–4) ; eau (bit 7 ou
     MNDWI > 0) ; référence rurale = médiane de la LST des pixels de terre peu bâtis
     (GHSL < 2 % de surface bâtie, NDVI > 0,3) ; anomalie ΔLST = LST − référence rurale.
  3. Composite d'époque = médiane des ΔLST par pixel (normalise capteurs, dates et climat du jour).
     Intensité de l'ICUS = ΔLST moyen des pixels urbains (GHSL ≥ 20 % de surface bâtie).
  4. UTFVI (Zhang et al., 2006 ; Liu et Zhang, 2011) sur le composite :
     Ts* = Tréf + ΔLST, UTFVI = (Ts* − moyenne(Ts*)) / Ts* ; six classes (< 0 « excellent » …
     > 0,020 « très mauvais »).
  5. Population exposée : GHS-POP de l'époque, sommée par classe d'UTFVI.
  6. Série : chaque date Landsat 8/9 du chemin 196 (91 % du district) depuis 2013, toutes saisons :
     intensité de l'ICUS, part du district en UTFVI « très mauvais », et confort thermique mesuré à la
     station à l'heure du passage (THI de Thom, Humidex, indice de chaleur NOAA).

Sorties : scripts/cache_icu/ (agrégats 90 m, série, GHSL recadré, station : dans le dépôt) ;
scripts/cache_icu_30m/ (local) ; docs/icu_abidjan.json, docs/cartes/*.png, docs/serie_icu_abidjan.csv.

Variables d'environnement : OUTDIR (défaut ../docs), MAX_SCENES (essais), SANS_EPOQUES=1 (ne met
à jour que la série : utilisé par la mise à jour mensuelle).
"""

import concurrent.futures as cf
import csv
import datetime as dt
import io
import json
import math
import os
import socket
import sys
import time
import urllib.request
import zipfile

socket.setdefaulttimeout(120)

import numpy as np

for _s in (sys.stdout, sys.stderr):
    try:
        _s.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, ValueError):
        pass

import rasterio
from rasterio import features
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.warp import reproject, transform_geom

ICI = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(ICI, "cache_icu")
CACHE30 = os.path.join(ICI, "cache_icu_30m")
OUTDIR = os.path.abspath(os.path.join(ICI, os.environ.get("OUTDIR", "../docs")))
ZONE_FICHIER = os.path.join(ICI, "abidjan.geojson")
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"

# ============================ PARAMÈTRES ======================================
CFG = {
    "crs": "EPSG:32630",
    "res": 30.0,
    "agg": 3,                    # 30 m × 3 = 90 m pour les agrégats du dépôt
    "nuages_max_scene": 60,      # % nuages STAC (filtre grossier)
    "min_clair": 0.25,           # part minimale du district dégagée pour garder une date
    "mois_secs": (12, 1, 2, 3),  # grande saison sèche
    "bati_urbain": 0.20,         # part bâtie GHSL d'un pixel « urbain » (≈ 300 km² en 2015)
    "bati_rural": 0.02,          # part bâtie GHSL d'un pixel « rural » (référence)
    "ref_min_px": 2000,          # pixels ruraux minimum pour la référence d'une date
    "max_dates_epoque": 15,      # dates les plus dégagées gardées par époque
    "dlst_min": -10.0,           # ΔLST plus froid : nuage résiduel non masqué, retiré (K)
    "debut_serie": "2013-04-01",
}
# époque : (premières et dernières saisons sèches, désignées par l'année de fin), époque GHSL
EPOQUES = {1986: (1985, 1988, 1985), 2000: (1998, 2002, 2000), 2010: (2009, 2011, 2010),
           2015: (2014, 2016, 2015), 2020: (2019, 2021, 2020), 2025: (2024, 2026, 2025)}
EMPRISES = {("195", "056"), ("195", "057"), ("196", "056")}
EMPRISES_SERIE = {("196", "056")}
UTFVI_SEUILS = [0.0, 0.005, 0.010, 0.015, 0.020]
UTFVI_NOMS = ["Excellent", "Good", "Normal", "Bad", "Worse", "Worst"]
DLST_SEUILS = [0.0, 2.0, 4.0, 6.0]
DLST_NOMS = ["< 0 K", "0–2 K", "2–4 K", "4–6 K", "≥ 6 K"]
STATION = "65578099999"         # Abidjan aéroport FHB (5,26° N ; 3,93° O)
GHSL = ("https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_{p}_GLOBE_R2023A/"
        "GHS_{p}_E{a}_GLOBE_R2023A_54009_100/V1-0/tiles/GHS_{p}_E{a}_GLOBE_R2023A_54009_100_V1_0_R9_C18.zip")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sauver_npz(chemin, **t):
    os.makedirs(os.path.dirname(chemin), exist_ok=True)
    tmp = chemin[:-4] + ".tmp.npz"
    np.savez_compressed(tmp, **t)
    os.replace(tmp, chemin)


ND16 = -32768                     # « pas de donnée » des rasters int16 du cache


def enc16(x, facteur):
    """float → int16 (× facteur), NaN → ND16 (évite tout débordement de l'entier)."""
    y = np.round(np.asarray(x, dtype="float64") * facteur)
    y = np.clip(y, -32767, 32767)
    y[~np.isfinite(y)] = ND16
    return y.astype("int16")


def dec16(a, facteur):
    y = a.astype("float32") / facteur
    y[a == ND16] = np.nan
    return y


def sauver_json(chemin, obj):
    os.makedirs(os.path.dirname(chemin), exist_ok=True)
    tmp = chemin + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, separators=(",", ":"))
    os.replace(tmp, chemin)


# ============================ GRILLE ==========================================
def grille():
    geom = json.load(open(ZONE_FICHIER, encoding="utf-8"))["features"][0]["geometry"]
    g = transform_geom("EPSG:4326", CFG["crs"], geom)
    xs, ys = [], []

    def parcours(c):
        if isinstance(c[0], (int, float)):
            xs.append(c[0]); ys.append(c[1])
        else:
            for e in c:
                parcours(e)
    parcours(g["coordinates"])
    r, a = CFG["res"], CFG["agg"]
    pas = r * a
    x0 = math.floor(min(xs) / pas) * pas - pas
    y1 = math.ceil(max(ys) / pas) * pas + pas
    nx = int(math.ceil((max(xs) + pas - x0) / pas)) * a
    ny = int(math.ceil((y1 - (min(ys) - pas)) / pas)) * a
    tr = from_origin(x0, y1, r, r)
    masque = features.rasterize([(g, 1)], out_shape=(ny, nx), transform=tr, fill=0, dtype="uint8").astype(bool)
    return {"transform": tr, "shape": (ny, nx), "masque": masque, "geom_utm": g, "geom_wgs": geom,
            "bornes": rasterio.transform.array_bounds(ny, nx, tr)}


def agreger(a, f=None):
    """Moyenne par blocs f × f (pixels sans donnée ignorés)."""
    f = f or CFG["agg"]
    ny, nx = a.shape
    b = a[: ny // f * f, : nx // f * f].astype("float32").reshape(ny // f, f, nx // f, f)
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        return np.nanmean(b, axis=(1, 3))


# ============================ GHSL ============================================
def ghsl(produit, annee, grid):
    """Part bâtie (0–1) ou population par pixel de 30 m, recadrée sur la grille (cache dans le dépôt)."""
    f = os.path.join(CACHE, "ghsl", f"{produit}_{annee}.npz")
    if os.path.exists(f):
        return np.load(f)["v"].astype("float32") / (1000.0 if produit == "BUILT_S" else 100.0)
    z = os.path.join(CACHE30, "ghsl", f"{produit}_{annee}.zip")
    if not os.path.exists(z):
        os.makedirs(os.path.dirname(z), exist_ok=True)
        url = GHSL.format(p=produit, a=annee)
        log("téléchargement GHSL", produit, annee)
        for essai in range(4):
            try:
                urllib.request.urlretrieve(url, z + ".tmp"); os.replace(z + ".tmp", z); break
            except Exception as e:
                log("   GHSL indisponible, essai", essai + 1, str(e)[:100]); time.sleep(30)
        else:
            raise RuntimeError("GHSL indisponible : " + url)
    with zipfile.ZipFile(z) as zz:
        tif = [n for n in zz.namelist() if n.endswith(".tif")][0]
        data = zz.read(tif)
    dst = np.zeros(grid["shape"], dtype="float32")
    from rasterio.warp import transform_bounds
    from rasterio.windows import from_bounds
    with rasterio.MemoryFile(data) as mf, mf.open() as src:
        bb = transform_bounds(CFG["crs"], src.crs, *grid["bornes"], densify_pts=21)
        win = from_bounds(bb[0] - 500, bb[1] - 500, bb[2] + 500, bb[3] + 500, transform=src.transform)
        win = win.round_offsets().round_lengths()
        arr = src.read(1, window=win).astype("float32")
        if src.nodata is not None:
            arr[arr == src.nodata] = 0
        arr[arr < 0] = 0
        reproject(arr, dst, src_transform=src.window_transform(win), src_crs=src.crs,
                  dst_transform=grid["transform"], dst_crs=CFG["crs"], resampling=Resampling.bilinear)
    if produit == "BUILT_S":
        v = np.clip(dst / 10000.0, 0, 1)                 # m² bâtis par cellule de 100 m → part
        sauver_npz(f, v=np.round(v * 1000).astype("uint16"))
        return v
    v = np.clip(dst, 0, None) * (CFG["res"] ** 2) / 10000.0   # habitants par cellule de 100 m → par pixel
    sauver_npz(f, v=np.round(v * 100).astype("uint32"))
    return v


# ============================ STATION (NOAA ISD) ==============================
def station_annee(annee):
    f = os.path.join(CACHE, "station", f"{annee}.json")
    if os.path.exists(f) and annee < dt.date.today().year:
        return json.load(open(f, encoding="utf-8"))
    url = f"https://noaa-global-hourly-pds.s3.amazonaws.com/{annee}/{STATION}.csv"
    try:
        txt = urllib.request.urlopen(url, timeout=120).read().decode("utf-8")
    except Exception as e:
        log("   station indisponible", annee, str(e)[:80])
        return json.load(open(f, encoding="utf-8")) if os.path.exists(f) else {}
    obs = {}
    for r in csv.DictReader(io.StringIO(txt)):
        t, td = r.get("TMP", "+9999"), r.get("DEW", "+9999")
        if t[:5] in ("+9999", "") or td[:5] in ("+9999", "") or t[-1] not in "01459" or td[-1] not in "01459":
            continue
        obs[r["DATE"][:16]] = [int(t[:5]) / 10.0, int(td[:5]) / 10.0]
    sauver_json(f, obs)
    return obs


def hum_rel(t, td):
    e = lambda x: 6.112 * math.exp(17.62 * x / (243.12 + x))
    return min(100.0, 100.0 * e(td) / e(t))


def thi_thom(t, rh):          # indice d'inconfort de Thom (°C)
    return t - 0.55 * (1 - 0.01 * rh) * (t - 14.5)


def humidex(t, td):
    return t + 0.5555 * (6.11 * math.exp(5417.7530 * (1 / 273.16 - 1 / (273.15 + td))) - 10)


def indice_chaleur(t, rh):    # NOAA (Rothfusz, ajustements), °C
    f = t * 9 / 5 + 32
    hi = 0.5 * (f + 61.0 + (f - 68.0) * 1.2 + rh * 0.094)
    if (hi + f) / 2 >= 80:
        hi = (-42.379 + 2.04901523 * f + 10.14333127 * rh - 0.22475541 * f * rh - 6.83783e-3 * f * f
              - 5.481717e-2 * rh * rh + 1.22874e-3 * f * f * rh + 8.5282e-4 * f * rh * rh - 1.99e-6 * f * f * rh * rh)
        if rh < 13 and 80 <= f <= 112:
            hi -= ((13 - rh) / 4) * math.sqrt((17 - abs(f - 95)) / 17)
        elif rh > 85 and 80 <= f <= 87:
            hi += ((rh - 85) / 10) * ((87 - f) / 5)
    return (hi - 32) * 5 / 9


def confort_passage(quand):
    """Observation la plus proche du passage (± 60 min) et maximum de la journée."""
    obs = station_annee(quand.year)
    meilleur, ecart = None, 61
    for m in range(-60, 61, 10):
        k = (quand + dt.timedelta(minutes=m)).strftime("%Y-%m-%dT%H:%M")
        for kk in (k, k[:14] + "00"):
            if kk in obs and abs(m) < ecart:
                meilleur, ecart = obs[kk], abs(m)
    jour = [v for k, v in obs.items() if k.startswith(quand.strftime("%Y-%m-%d"))]
    if not meilleur:
        return None
    t, td = meilleur
    rh = hum_rel(t, td)
    out = {"t_air": t, "td": td, "hr": round(rh, 1), "thi": round(thi_thom(t, rh), 2),
           "humidex": round(humidex(t, td), 2), "ic": round(indice_chaleur(t, rh), 2), "ecart_min": ecart}
    if jour:
        tmax = max(v[0] for v in jour)
        tdx = [v[1] for v in jour if v[0] == tmax][0]
        out.update({"t_max": tmax, "humidex_max": round(max(humidex(v[0], v[1]) for v in jour), 2),
                    "thi_max": round(max(thi_thom(v[0], hum_rel(*v)) for v in jour), 2)})
    return out


# ============================ LANDSAT =========================================
def actifs(it):
    st = "lwir11" if it.properties["platform"] in ("landsat-8", "landsat-9") else "lwir"
    return {"ST": st, "R": "red", "N": "nir08", "S": "swir16", "G": "green", "QA": "qa_pixel"}


def chercher(debut, fin, plateformes, emprises):
    import planetary_computer as pc
    import pystac_client
    for essai in range(6):
        try:
            cat = pystac_client.Client.open(STAC, modifier=pc.sign_inplace)
            s = cat.search(collections=["landsat-c2-l2"], intersects=grille_wgs(), datetime=f"{debut}/{fin}",
                           query={"eo:cloud_cover": {"lt": CFG["nuages_max_scene"]}, "platform": {"in": plateformes}})
            par = {}
            for it in s.items():
                k = (it.properties.get("landsat:wrs_path"), it.properties.get("landsat:wrs_row"))
                if k in emprises:
                    par.setdefault((it.datetime.date().isoformat(), k[0]), []).append(it)
            return dict(sorted(par.items()))
        except Exception as e:
            log("   catalogue STAC indisponible, essai", essai + 1, str(e)[:100]); time.sleep(60 * (essai + 1))
    raise RuntimeError("catalogue STAC indisponible")


def grille_wgs():
    return json.load(open(ZONE_FICHIER, encoding="utf-8"))["features"][0]["geometry"]


def lire_bande(href, grid, resampling):
    from rasterio.warp import transform_bounds
    from rasterio.windows import Window, from_bounds
    dst = np.zeros(grid["shape"], dtype=np.uint16)
    for essai in range(4):
        try:
            with rasterio.Env(GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="3", GDAL_HTTP_TIMEOUT="90",
                              GDAL_HTTP_CONNECTTIMEOUT="30", GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
                with rasterio.open(href) as src:
                    b = transform_bounds(CFG["crs"], src.crs, *grid["bornes"], densify_pts=21)
                    win = from_bounds(*b, transform=src.transform).round_offsets().round_lengths()
                    win = win.intersection(Window(0, 0, src.width, src.height))
                    arr = src.read(1, window=win)
                    reproject(source=arr, destination=dst, src_transform=src.window_transform(win), src_crs=src.crs,
                              dst_transform=grid["transform"], dst_crs=CFG["crs"], src_nodata=0, dst_nodata=0,
                              resampling=resampling)
            return dst
        except rasterio.errors.WindowError:
            return dst                                  # l'image ne recouvre pas la grille
        except Exception as e:
            log("   lecture échouée, essai", essai + 1, str(e)[:100]); time.sleep(5 * (essai + 1))
    raise RuntimeError("lecture impossible : " + href[:100])


def lire_date(items, grid):
    import planetary_computer as pc
    taches = []
    for it in items:
        for code, nom in actifs(it).items():
            taches.append((code, pc.sign(it.assets[nom].href.split("?")[0]),
                           Resampling.nearest if code == "QA" else Resampling.bilinear))
    out = {}
    with cf.ThreadPoolExecutor(max_workers=min(12, len(taches))) as ex:
        futs = {ex.submit(lire_bande, h, grid, rs): code for code, h, rs in taches}
        for f in cf.as_completed(futs):
            code, a = futs[f], f.result()
            out[code] = np.where(out[code] == 0, a, out[code]) if code in out else a
    return out


def produits_scene(b, grid, bati):
    """LST, masques, référence rurale et ΔLST d'une date."""
    qa = b["QA"].astype(np.int64)
    nuage = ((qa >> 1) & 1) | ((qa >> 2) & 1) | ((qa >> 3) & 1) | ((qa >> 4) & 1)
    st = b["ST"].astype("float32")
    valide = grid["masque"] & (st > 0) & (qa > 1) & (nuage == 0)
    refl = lambda x: x.astype("float32") * 2.75e-5 - 0.2
    r, n, s, g = refl(b["R"]), refl(b["N"]), refl(b["S"]), refl(b["G"])
    with np.errstate(all="ignore"):
        ndvi = (n - r) / (n + r)
        mndwi = (g - s) / (g + s)
    eau = (((qa >> 7) & 1) == 1) | (mndwi > 0)
    terre = valide & ~eau
    lst = st * 0.00341802 + 149.0
    lst[~valide] = np.nan
    clair = float(valide.sum()) / float(grid["masque"].sum())
    rural = terre & (bati < CFG["bati_rural"]) & (ndvi > 0.3)
    if rural.sum() < CFG["ref_min_px"]:
        return None
    tref = float(np.nanmedian(lst[rural]))
    dlst = lst - tref
    dlst[~terre] = np.nan
    dlst[dlst < CFG["dlst_min"]] = np.nan       # nuages fins résiduels (plus froids que toute surface)
    return {"lst": lst, "dlst": dlst, "ndvi": np.where(valide, ndvi, np.nan), "terre": terre, "eau": eau & valide,
            "clair": clair, "tref": tref}


def classes(v, seuils):
    c = np.digitize(v, seuils).astype("int8")
    c[~np.isfinite(v)] = -1
    return c


# ============================ ÉPOQUES =========================================
def epoque(e, grid):
    s0, s1, eg = EPOQUES[e]
    f = os.path.join(CACHE, "epoques", f"{e}.json")
    if os.path.exists(f):
        return json.load(open(f, encoding="utf-8"))
    plat = ["landsat-4", "landsat-5", "landsat-7"] if e < 2013 else ["landsat-8", "landsat-9"]
    if e == 2015:
        plat = ["landsat-8"]
    dates = {}
    for annee in range(s0, s1 + 1):          # saison sèche = décembre (année − 1) à mars (année)
        dates.update(chercher(f"{annee - 1}-12-01", f"{annee}-03-31", plat, EMPRISES))
    log(f"époque {e} : {len(dates)} dates candidates")
    bati = ghsl("BUILT_S", eg, grid)
    pile, refs, gardees = [], [], []
    candidates = sorted(dates.items(), key=lambda kv: min(i.properties["eo:cloud_cover"] for i in kv[1]))
    for (d, chemin), items in candidates:
        if len(gardees) >= CFG["max_dates_epoque"]:
            break
        try:
            p = produits_scene(lire_date(items, grid), grid, bati)
        except Exception as ex:
            log("   ", d, "illisible", str(ex)[:80]); continue
        if p is None or p["clair"] < CFG["min_clair"]:
            log("   ", d, chemin, "écartée", None if p is None else round(p["clair"], 2)); continue
        pile.append(p["dlst"].astype("float32")); refs.append(p["tref"])
        gardees.append({"date": d, "chemin": chemin, "capteur": items[0].properties["platform"],
                        "clair": round(p["clair"], 3), "tref": round(p["tref"] - 273.15, 2),
                        "icus": round(float(np.nanmean(p["dlst"][bati >= CFG["bati_urbain"]])), 2)})
        log("   ", d, chemin, items[0].properties["platform"], "clair", round(p["clair"], 2),
            "Tréf", round(p["tref"] - 273.15, 1), "°C", "ICUS", gardees[-1]["icus"], "K")
    if not pile:
        raise RuntimeError(f"aucune date exploitable pour l'époque {e}")
    with np.errstate(all="ignore"):
        dlst = np.nanmedian(np.stack(pile), axis=0)
        nobs = np.sum(np.isfinite(np.stack(pile)), axis=0).astype("uint8")
    del pile
    tref = float(np.median(refs))
    ts = tref + dlst
    terre = np.isfinite(dlst)
    utfvi = (ts - np.nanmean(ts[terre])) / ts
    pop = ghsl("POP", eg, grid)
    sauver_npz(os.path.join(CACHE30, "epoques", f"{e}.npz"), dlst=enc16(dlst, 100),
               utfvi=enc16(utfvi, 10000), nobs=nobs)
    sauver_npz(os.path.join(CACHE, "epoques", f"{e}_90m.npz"),
               dlst=enc16(agreger(dlst), 100),
               utfvi=enc16(agreger(utfvi), 10000),
               bati=np.round(agreger(bati) * 1000).astype("uint16"))
    px = CFG["res"] ** 2 / 1e6
    cu, cd = classes(utfvi, UTFVI_SEUILS), classes(dlst, DLST_SEUILS)
    urb = (bati >= CFG["bati_urbain"]) & terre
    st = {"epoque": e, "ghsl": eg, "dates": gardees, "n_dates": len(gardees), "tref_c": round(tref - 273.15, 2),
          "icus_k": round(float(np.nanmean(dlst[urb])), 2) if urb.any() else None,
          "icus_p90_k": round(float(np.nanpercentile(dlst[urb], 90)), 2) if urb.any() else None,
          "surface_terre_km2": round(float(terre.sum() * px), 1),
          "bati_km2": round(float(np.nansum(bati[grid["masque"]]) * px), 1),
          "urbain_km2": round(float((bati[grid["masque"]] >= CFG["bati_urbain"]).sum() * px), 1),
          "pop_totale": int(np.nansum(pop[grid["masque"]])),
          "utfvi_km2": {UTFVI_NOMS[k]: round(float((cu == k).sum() * px), 1) for k in range(6)},
          "dlst_km2": {DLST_NOMS[k]: round(float((cd == k).sum() * px), 1) for k in range(5)},
          "pop_utfvi": {UTFVI_NOMS[k]: int(np.nansum(pop[cu == k])) for k in range(6)},
          "dlst_par_bati": {f"{lo:.1f}-{hi:.1f}": round(float(np.nanmean(dlst[terre & (bati >= lo) & (bati < hi)])), 2)
                            for lo, hi in ((0, .05), (.05, .2), (.2, .5), (.5, .8), (.8, 1.01))
                            if (terre & (bati >= lo) & (bati < hi)).sum() > 100}}
    sauver_json(f, st)
    log(f"époque {e} : {len(gardees)} dates, ICUS {st['icus_k']} K, Worst {st['utfvi_km2']['Worst']} km²")
    return st


# ============================ DÉLIMITATION DE L'ÎLOT (SUHI) =====================
SUHI_NOMS = ["Hors îlot", "Îlot (> μ + 0,5σ)", "Îlot fort (> μ + σ)"]
GI_NOMS = ["Point froid (FDR 1 %)", "Point froid (FDR 5 %)", "Non significatif", "Point chaud (FDR 5 %)", "Point chaud (FDR 1 %)"]
GI_RAYON = 2            # voisinage de 5 × 5 pixels de 90 m (≈ 450 m)


def getis_ord(x):
    """Gi* de Getis et Ord (1992) à poids binaires sur une fenêtre carrée ; pixels sans donnée ignorés."""
    from scipy.ndimage import uniform_filter
    v = np.isfinite(x)
    n = v.sum()
    xb = float(np.nanmean(x)); sd = float(np.sqrt(np.nanmean(x ** 2) - xb ** 2))
    k = 2 * GI_RAYON + 1
    x0 = np.where(v, x, 0.0)
    sx = uniform_filter(x0, k, mode="constant") * k * k          # somme des voisins (le pixel inclus)
    sw = uniform_filter(v.astype("float64"), k, mode="constant") * k * k
    with np.errstate(all="ignore"):
        z = (sx - xb * sw) / (sd * np.sqrt((n * sw - sw ** 2) / (n - 1)))
    z[~v] = np.nan
    return z


def seuil_fdr(z, q):
    """Seuil |z| de Benjamini et Hochberg (1995) pour un taux de fausses découvertes q, appliqué aux
    tests locaux Gi* comme le proposent Caldas de Castro et Singer (2006) ; inf si rien n'est retenu."""
    from scipy.stats import norm
    p = np.sort(2 * norm.sf(np.abs(z[np.isfinite(z)])))
    m = p.size
    ok = np.nonzero(p <= q * np.arange(1, m + 1) / m)[0]
    return float(norm.isf(p[ok[-1]] / 2)) if ok.size else float("inf")


def suhi(e, grid):
    """Zones d'îlot (μ + 0,5σ et μ + σ de la scène composite, Ma et al., 2010) à 30 m,
    points chauds Gi* à 90 m, surfaces et population exposée. Ajouté au JSON de l'époque."""
    fj = os.path.join(CACHE, "epoques", f"{e}.json")
    st = json.load(open(fj, encoding="utf-8"))
    if "suhi" in st:
        return st
    f30 = os.path.join(CACHE30, "epoques", f"{e}.npz")
    if not os.path.exists(f30):
        return st
    z = np.load(f30)
    d = dec16(z["dlst"], 100)
    d[d < CFG["dlst_min"]] = np.nan              # nuages résiduels du composite
    terre = np.isfinite(d)
    # statistiques d'époque recalculées sur le composite filtré
    bati = ghsl("BUILT_S", EPOQUES[e][2], grid)
    tref = st["tref_c"] + 273.15
    ts = tref + d
    utfvi = (ts - np.nanmean(ts[terre])) / ts
    urb = (bati >= CFG["bati_urbain"]) & terre
    cu, cd = classes(utfvi, UTFVI_SEUILS), classes(d, DLST_SEUILS)
    popx = ghsl("POP", EPOQUES[e][2], grid)
    pxx = CFG["res"] ** 2 / 1e6
    st.update({"icus_k": round(float(np.nanmean(d[urb])), 2), "icus_p90_k": round(float(np.nanpercentile(d[urb], 90)), 2),
               "surface_terre_km2": round(float(terre.sum() * pxx), 1),
               "utfvi_km2": {UTFVI_NOMS[k]: round(float((cu == k).sum() * pxx), 1) for k in range(6)},
               "dlst_km2": {DLST_NOMS[k]: round(float((cd == k).sum() * pxx), 1) for k in range(5)},
               "pop_utfvi": {UTFVI_NOMS[k]: int(np.nansum(popx[cu == k])) for k in range(6)},
               "dlst_par_bati": {f"{lo:.1f}-{hi:.1f}": round(float(np.nanmean(d[terre & (bati >= lo) & (bati < hi)])), 2)
                                 for lo, hi in ((0, .05), (.05, .2), (.2, .5), (.5, .8), (.8, 1.01))
                                 if (terre & (bati >= lo) & (bati < hi)).sum() > 100},
               "filtre_nuages_px": int(np.sum(dec16(z["dlst"], 100) < CFG["dlst_min"]))})
    sauver_npz(os.path.join(CACHE, "epoques", f"{e}_90m.npz"), dlst=enc16(agreger(d), 100),
               utfvi=enc16(agreger(utfvi), 10000), bati=np.round(agreger(bati) * 1000).astype("uint16"))
    mu, sg = float(np.nanmean(d)), float(np.nanstd(d))
    zone = np.full(d.shape, -1, dtype="int8")
    zone[terre] = 0
    zone[terre & (d > mu + 0.5 * sg)] = 1
    zone[terre & (d > mu + sg)] = 2
    pop = ghsl("POP", EPOQUES[e][2], grid)
    px = CFG["res"] ** 2 / 1e6
    d90 = agreger(d)
    gi = getis_ord(d90.astype("float64"))
    ok = np.isfinite(gi)
    z05, z01 = seuil_fdr(gi, 0.05), seuil_fdr(gi, 0.01)
    cg = np.full(gi.shape, -1, dtype="int8")
    cg[ok] = np.digitize(gi[ok], [-z01, -z05, z05, z01]).astype("int8")
    brut = np.full(gi.shape, -1, dtype="int8")                # sans correction (95 % / 99 %), pour comparaison
    brut[ok] = np.digitize(gi[ok], [-2.576, -1.96, 1.96, 2.576]).astype("int8")
    pop90 = agreger(pop) * CFG["agg"] ** 2
    z90 = np.full(d90.shape, -1, dtype="int8")
    t90 = np.isfinite(d90)
    z90[t90] = 0; z90[t90 & (d90 > mu + 0.5 * sg)] = 1; z90[t90 & (d90 > mu + sg)] = 2
    sauver_npz(os.path.join(CACHE, "epoques", f"{e}_suhi_90m.npz"), zone=z90, gi=cg)
    px90 = (CFG["res"] * CFG["agg"]) ** 2 / 1e6
    st["suhi"] = {
        "mu_k": round(mu, 2), "sigma_k": round(sg, 2),
        "seuil_ilot_k": round(mu + 0.5 * sg, 2), "seuil_fort_k": round(mu + sg, 2),
        "zones_km2": {SUHI_NOMS[k]: round(float((zone == k).sum() * px), 1) for k in range(3)},
        "pop_zones": {SUHI_NOMS[k]: int(np.nansum(pop[zone == k])) for k in range(3)},
        "ilot_dans_urbain_pct": round(float(((zone >= 1) & (ghsl("BUILT_S", EPOQUES[e][2], grid) >= CFG["bati_urbain"])).sum()
                                            / max(1, (zone >= 1).sum()) * 100), 1),
        "gi_km2": {GI_NOMS[k]: round(float((cg == k).sum() * px90), 1) for k in range(5)},
        "pop_gi": {GI_NOMS[k]: int(np.nansum(pop90[cg == k])) for k in range(5)},
        "gi_seuils_z_fdr": {"q05": round(z05, 3), "q01": round(z01, 3)}, "gi_n_tests": int(ok.sum()),
        "gi_km2_sans_correction": {n: round(float((brut == k).sum() * px90), 1) for k, n in enumerate(
            ["Point froid 99 %", "Point froid 95 %", "Non significatif", "Point chaud 95 %", "Point chaud 99 %"])},
        "gi_rayon_m": int((2 * GI_RAYON + 1) * CFG["res"] * CFG["agg"] / 2)}
    sauver_json(fj, st)
    log(f"SUHI {e} : seuil {st['suhi']['seuil_ilot_k']} K, îlot {st['suhi']['zones_km2'][SUHI_NOMS[1]] + st['suhi']['zones_km2'][SUHI_NOMS[2]]:.0f} km², "
        f"points chauds FDR 1 % {st['suhi']['gi_km2'][GI_NOMS[4]]} km² (|z| > {z01:.2f})")
    return st


# ============================ SÉRIE 2013– ======================================
def serie(grid):
    f = os.path.join(CACHE, "serie.json")
    connues = json.load(open(f, encoding="utf-8")) if os.path.exists(f) else {}
    dates = chercher(CFG["debut_serie"], dt.date.today().isoformat(), ["landsat-8", "landsat-9"], EMPRISES_SERIE)
    nouvelles = [(k, v) for k, v in dates.items() if k[0] not in connues or connues[k[0]].get("statut") == "illisible"]
    log(f"série : {len(dates)} dates trouvées, {len(nouvelles)} nouvelles")
    # dates déjà calculées sans observation de station (fichier NOAA de l'année pas encore publié) : on complète
    for d, rec in connues.items():
        if not d.startswith("_") and rec.get("statut") == "ok" and not rec.get("station"):
            h, m = map(int, rec["heure_utc"].split(":"))
            obs = confort_passage(dt.datetime.fromisoformat(d) + dt.timedelta(hours=h, minutes=m))
            if obs:
                rec["station"] = obs
                log("   station complétée pour", d)
    sauver_json(f, connues)
    lim = int(os.environ.get("MAX_SCENES", "100000"))
    batis = {}
    for i, ((d, chemin), items) in enumerate(nouvelles[:lim]):
        eg = min((EPOQUES[e][2] for e in EPOQUES), key=lambda a: abs(a - int(d[:4])))   # époque GHSL la plus proche
        if eg not in batis:
            batis[eg] = ghsl("BUILT_S", eg, grid)
        bati = batis[eg]
        quand = items[0].datetime.replace(tzinfo=None)
        try:
            p = produits_scene(lire_date(items, grid), grid, bati)
        except Exception as ex:
            log("   ", d, "illisible", str(ex)[:80]); continue          # réessayée au prochain passage
        if p is None or p["clair"] < CFG["min_clair"]:
            connues[d] = {"statut": "écartée", "clair": None if p is None else round(p["clair"], 3)}
            sauver_json(f, connues); continue
        terre = p["terre"]
        ts = p["lst"]
        tm = float(np.nanmean(ts[terre]))
        utfvi = (ts - tm) / ts
        urb = terre & (bati >= CFG["bati_urbain"])
        rec = {"statut": "ok", "capteur": items[0].properties["platform"], "heure_utc": quand.strftime("%H:%M"),
               "clair": round(p["clair"], 3), "tref_c": round(p["tref"] - 273.15, 2),
               "lst_urbain_c": round(float(np.nanmean(ts[urb])) - 273.15, 2) if urb.any() else None,
               "icus_k": round(float(np.nanmean(p["dlst"][urb])), 2) if urb.any() else None,
               "utfvi_worst": round(float((utfvi[terre] > UTFVI_SEUILS[-1]).mean()), 4),
               "utfvi_bad_plus": round(float((utfvi[terre] > UTFVI_SEUILS[2]).mean()), 4),
               "ndvi_moy": round(float(np.nanmean(p["ndvi"][terre])), 3), "ghsl": eg,
               "station": confort_passage(quand)}
        connues[d] = rec
        sauver_json(f, connues)
        log(f"   [{i + 1}/{len(nouvelles)}]", d, "clair", rec["clair"], "ICUS", rec["icus_k"], "K",
            "THI", (rec["station"] or {}).get("thi"))
        if d >= connues.get("_derniere", ""):          # carte de la date la plus récente pour la page
            sauver_npz(os.path.join(CACHE, "derniere_90m.npz"),
                       dlst=enc16(agreger(p["dlst"]), 100))
            connues["_derniere"] = d
            sauver_json(f, connues)
    return connues


# ============================ PAGE =============================================
def cartes(grid, epoques):
    """Images PNG (90 m) par époque : ΔLST, UTFVI, bâti GHSL, pour la page."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import cm, colors
    os.makedirs(os.path.join(OUTDIR, "cartes"), exist_ok=True)
    masque = agreger(grid["masque"].astype("float32")) > 0.5
    pal_u = colors.ListedColormap(["#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#f46d43", "#a50026"])

    def png(arr, nom):
        import matplotlib.pyplot as plt
        plt.imsave(os.path.join(OUTDIR, "cartes", nom), arr)
    for e in epoques:
        z = np.load(os.path.join(CACHE, "epoques", f"{e}_90m.npz"))
        d = dec16(z["dlst"], 100)
        u = dec16(z["utfvi"], 10000)
        b = z["bati"].astype("float32") / 1000
        rgba = matplotlib.colormaps["RdYlBu_r"](colors.Normalize(-4, 10)(d)); rgba[~np.isfinite(d) | ~masque] = [0, 0, 0, 0]
        png(rgba, f"{e}_dlst.png")
        cu = np.digitize(u, UTFVI_SEUILS)
        rgba = pal_u(cu); rgba[~np.isfinite(u) | ~masque] = [0, 0, 0, 0]
        png(rgba, f"{e}_utfvi.png")
        rgba = matplotlib.colormaps["Greys"](np.clip(b, 0, 1)); rgba[~masque] = [0, 0, 0, 0]
        png(rgba, f"{e}_bati.png")
        fz = os.path.join(CACHE, "epoques", f"{e}_suhi_90m.npz")
        if os.path.exists(fz):
            zz = np.load(fz)
            pal_z = colors.ListedColormap(["#e7e1d6", "#f4a261", "#b5241b"])
            rgba = pal_z(np.clip(zz["zone"], 0, 2)); rgba[(zz["zone"] < 0) | ~masque] = [0, 0, 0, 0]
            png(rgba, f"{e}_suhi.png")
            pal_g = colors.ListedColormap(["#2166ac", "#92c5de", "#efe9df", "#f4a582", "#b2182b"])
            rgba = pal_g(np.clip(zz["gi"], 0, 4)); rgba[(zz["gi"] < 0) | ~masque] = [0, 0, 0, 0]
            png(rgba, f"{e}_gi.png")
    der = os.path.join(CACHE, "derniere_90m.npz")
    if os.path.exists(der):
        z = np.load(der)
        d = dec16(z["dlst"], 100)
        rgba = matplotlib.colormaps["RdYlBu_r"](colors.Normalize(-4, 10)(d)); rgba[~np.isfinite(d) | ~masque] = [0, 0, 0, 0]
        png(rgba, "derniere_dlst.png")


def publier(grid, epoques, serie_):
    os.makedirs(OUTDIR, exist_ok=True)
    cartes(grid, [e["epoque"] for e in epoques])
    lignes = []
    for d, r in sorted(serie_.items()):
        if d.startswith("_") or r.get("statut") != "ok":
            continue
        s = r.get("station") or {}
        lignes.append({"date": d, "capteur": r["capteur"], "clair": r["clair"], "tref_c": r["tref_c"],
                       "lst_urbain_c": r["lst_urbain_c"], "icus_k": r["icus_k"], "utfvi_worst": r["utfvi_worst"],
                       "utfvi_bad_plus": r["utfvi_bad_plus"], "ndvi_moy": r["ndvi_moy"],
                       "t_air": s.get("t_air"), "hr": s.get("hr"), "thi": s.get("thi"), "humidex": s.get("humidex"),
                       "ic": s.get("ic"), "t_max": s.get("t_max"), "humidex_max": s.get("humidex_max")})
    with open(os.path.join(OUTDIR, "serie_icu_abidjan.csv"), "w", newline="", encoding="utf-8") as fh:
        if lignes:
            w = csv.DictWriter(fh, fieldnames=list(lignes[0])); w.writeheader(); w.writerows(lignes)
    b = grid["bornes"]
    sauver_json(os.path.join(OUTDIR, "icu_abidjan.json"), {
        "genere": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "bornes_utm30n": [round(x) for x in b], "epoques": epoques, "serie": lignes,
        "derniere": serie_.get("_derniere"), "utfvi_seuils": UTFVI_SEUILS, "utfvi_noms": UTFVI_NOMS,
        "dlst_noms": DLST_NOMS, "suhi_noms": SUHI_NOMS, "gi_noms": GI_NOMS})
    log("page écrite :", len(epoques), "époques,", len(lignes), "dates de série")


def main():
    grid = grille()
    log("grille", grid["shape"], "pixels de 30 m ;", int(grid["masque"].sum() * 9e-4), "km² dans le district")
    eps = []
    for e in EPOQUES:
        f = os.path.join(CACHE, "epoques", f"{e}.json")
        if os.environ.get("SANS_EPOQUES") and not os.path.exists(f):
            continue
        epoque(e, grid)
        eps.append(suhi(e, grid))
    s = serie(grid)
    publier(grid, eps, s)


if __name__ == "__main__":
    main()
