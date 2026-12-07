"""Fig. S25 regenerated with bins that cover every plume (R1, 2026-12-07).

The original Fig. S25 (Diagnostics_Amazon_Objects.ipynb, cell 36) used fixed bins
np.arange(300, 3001, 300), so plumes that start less than 300 km or more than
3,000 km from the city were not plotted. This script re-implements, step by step,
the notebook pipeline used for Figs. 4 and S25:

  cell 4   CAMS plume objects (filtered_labels_<var>_onset_in_amazon.nc), with the
           same masking of the northeastern corner (thresholds 30 / 50 ug m-3);
  cell 18-24  station peak days: daily mean > seasonal 80th percentile, + 3-day lag
           (Cochabamba: all days of the season, no station-peak criterion);
  cell 26-27  objects_per_city: objects covering the city grid cell within +-3 days
           of a peak day, with > 3 cells in that window (spa_thr) and > 2 time
           steps with data (tim_thr);
  cell 30  onset location: mean of the latitude and longitude labels of the object
           at its first time step with data;
  cell 31-32  geodesic distance (WGS84) and 8-sector direction city -> onset.

Validation: the season x sector counts must equal those of Fig. 4.
Outputs:
  Figures_paper/R1_plume_onset_distances.csv   one row per plume and season
  Figures_paper/Distance_onset_to city_plumes.jpg  (copied to Manuscript/Figures_SI)
"""
import glob
import math
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyproj
import xarray as xr
from matplotlib.gridspec import GridSpec

R = "/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/"
SI = "/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Manuscript/Figures_SI/"
FIGNAME = "Distance_onset_to city_plumes.jpg"
SEAS = {"DJF": (12, 1, 2), "MAM": (3, 4, 5), "JJA": (6, 7, 8), "SON": (9, 10, 11)}
SPA_THR, TIM_THR, LAG, PC = 3, 2, 3, 0.8
THR = {"pm2p5": 30, "pm10": 50}

# Fig. 4 counts (season x sector N..NW) used for validation; Santiago has none.
FIG4 = {
    "Bogota": [[0, 0, 0, 0, 3, 1, 0, 0], [0, 0, 0, 1, 0, 0, 0, 0], [0, 0, 0, 4, 1, 0, 0, 0], [0, 0, 0, 4, 1, 0, 0, 0]],
    "SaoPaulo": [[0, 0, 0, 0, 0, 0, 0, 1], [0] * 8, [0, 0, 0, 0, 0, 0, 1, 4], [2, 0, 0, 0, 0, 0, 1, 7]],
    "Quito": [[0, 0, 0, 2, 5, 0, 0, 0], [0, 0, 1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0, 0, 0], [0, 0, 0, 6, 0, 0, 0, 0]],
    "Bolivia": [[0] * 8, [0] * 8, [0, 3, 1, 0, 0, 0, 0, 0], [2, 7, 1, 1, 0, 0, 0, 1]],
    "Vitoria": [[0] * 8, [0] * 8, [0] * 8, [0, 0, 0, 0, 0, 0, 1, 0]],
    "Guyana": [[0] * 8, [0, 0, 0, 0, 1, 2, 0, 0], [0] * 8, [0] * 8],
    "Montevideo": [[0] * 8, [0] * 8, [2, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0]],
    "Lima": [[1, 1, 0, 1, 0, 0, 0, 0], [0] * 8, [0, 8, 6, 0, 0, 0, 0, 0], [0, 8, 8, 0, 0, 0, 0, 0]],
    "Santiago": [[0] * 8] * 4,
}
SECTORS = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"]
LABEL = {"Bogota": "Bogotá", "SaoPaulo": "São Paulo", "Santiago": "Santiago", "Quito": "Quito",
         "Bolivia": "Cochabamba", "Vitoria": "Vitória", "Guyana": "Cayenne",
         "Montevideo": "Montevideo", "Lima": "Lima"}
COLOR = {"Bogota": "darkcyan", "SaoPaulo": "purple", "Santiago": "lightcoral", "Quito": "blue",
         "Bolivia": "k", "Vitoria": "red", "Guyana": "orange", "Montevideo": "skyblue", "Lima": "green"}


def sector(lon1, lat1, lon2, lat2):  # notebook calcBearing / calcNSEW
    dlon = lon2 - lon1
    x = math.cos(math.radians(lat2)) * math.sin(math.radians(dlon))
    y = (math.cos(math.radians(lat1)) * math.sin(math.radians(lat2))
         - math.sin(math.radians(lat1)) * math.cos(math.radians(lat2)) * math.cos(math.radians(dlon)))
    b = (math.degrees(math.atan2(x, y)) + 22.5) % 360
    return SECTORS[int(b / 45)]


def station_dates(city, var, months):
    """Notebook polluted_dates (+lag) for one season; Cochabamba: all season days."""
    if city == "Bolivia":
        d = pd.date_range("2013-01-01", "2023-12-31", freq="D")
        d = d[d.month.isin(months)]
        return d + pd.Timedelta(days=LAG)
    df = pd.read_csv(glob.glob(f"{R}Station_data/{var}_{city}.csv")[0], sep=";", parse_dates=True, index_col=0)
    col = f"{var}_{city}"
    df[col] = pd.to_numeric(df[col], errors="coerce")
    daily = df[[col]].resample("D").mean().loc["2013-01-01":"2023-12-31"]
    s = daily[daily.index.month.isin(months)]
    hi = s[s[col] > s[col].quantile(PC)]
    return hi.dropna().index + pd.Timedelta(days=LAG)


coords = pd.read_csv(f"{R}Station_data/CiudadesLL.csv").set_index("Ciudad")
geod = pyproj.Geod(ellps="WGS84")
rows = []
for var in ["pm2p5", "pm10"]:
    cities = ["Bolivia"] if var == "pm10" else [c for c in FIG4 if c != "Bolivia"]
    ds = xr.open_dataset(f"{R}filtered_labels_{var}_onset_in_amazon.nc")
    lat, lon, time = ds.latitude.values, ds.longitude.values, pd.DatetimeIndex(ds.time.values)
    obj = ds.Objects.values                     # coordinate: not affected by the masking
    val = ds[var].values
    LA, LO = np.meshgrid(lat, lon, indexing="ij")
    cond = (((LA > 0) & (LO > -50)) | ((LA > 7) & (LO > -59) & (LO < -50)))[None] & (val > THR[var])
    assert (~cond).any(axis=(1, 2)).all()       # where(..., drop=True) drops no time step
    good = (~cond) & (obj > 0) & np.isfinite(val)   # cells with data in amaz_obj
    # per time step: cell counts of each object, and objects with data
    cnt, first_data, ndata = {}, {}, {}
    for t in range(len(time)):
        o = obj[t]
        u, c = np.unique(o[o > 0], return_counts=True)
        for k, n in zip(u, c):
            cnt.setdefault(int(k), {})[t] = int(n)
        for k in np.unique(o[good[t]]):
            k = int(k)
            ndata[k] = ndata.get(k, 0) + 1
            first_data.setdefault(k, t)
    day = time.normalize()
    for city in cities:
        clat, clon = coords.loc[city, "Latitud"], coords.loc[city, "Longitud"]
        iy, ix = int(np.abs(lat - clat).argmin()), int(np.abs(lon - clon).argmin())
        at_city = obj[:, iy, ix]
        for sea, months in SEAS.items():
            tags = set()
            for d in station_dates(city, var, months):
                w = np.where((day >= d - pd.Timedelta(days=LAG)) & (day <= d + pd.Timedelta(days=LAG)))[0]
                if w.size == 0:
                    continue
                v = at_city[w]
                ids = np.unique(v[v > 0])
                if (v > 0).all():          # notebook: np.unique(...)[0:-1] drops the last id when no NaN
                    ids = ids[:-1]
                for k in ids:
                    k = int(k)
                    size = sum(cnt[k].get(t, 0) for t in w)
                    if size > SPA_THR and ndata.get(k, 0) > TIM_THR:
                        tags.add(k)
            for k in sorted(tags):
                t0 = first_data[k]
                rr, cc = np.where(obj[t0] == k)
                olat, olon = lat[np.unique(rr)].mean(), lon[np.unique(cc)].mean()
                _, _, dist = geod.inv(clon, clat, olon, olat)
                rows.append(dict(city=city, season=sea, var=var, object=k,
                                 onset_time=time[t0], onset_lat=round(float(olat), 3), onset_lon=round(float(olon), 3),
                                 distance_km=round(dist / 1000, 1), sector=sector(clon, clat, olon, olat)))
    print(var, "done")

df = pd.DataFrame(rows)
df.to_csv(f"{R}Figures_paper/R1_plume_onset_distances.csv", index=False)

# validation against Fig. 4
ok = True
for city, mat in FIG4.items():
    for i, sea in enumerate(SEAS):
        sub = df[(df.city == city) & (df.season == sea)]
        got = [int((sub.sector == s).sum()) for s in SECTORS]
        if got != mat[i]:
            ok = False
            print("MISMATCH", city, sea, got, mat[i])
print("Fig. 4 counts reproduced:", ok)

# summary
print(df.groupby(["city", "season"]).distance_km.agg(["count", "min", "median", "max"]).round(0))
print("all plumes: min %.0f km, max %.0f km" % (df.distance_km.min(), df.distance_km.max()))

# figure: same layout and colours as the original, bins covering all distances
top = int(np.ceil(df.distance_km.max() / 300.0) * 300)
bins = np.arange(0, top + 1, 300)
fig = plt.figure(figsize=(14, 14))
gs = GridSpec(4, 2, left=0.09, right=0.95, hspace=0.5, wspace=0.2, top=0.9, bottom=0.08)
for i, sea in enumerate(SEAS):
    ax = plt.subplot(gs[i])
    for city in FIG4:
        d = df[(df.city == city) & (df.season == sea)].distance_km.values
        if d.size:
            ax.hist(d, bins=bins, histtype="step", linewidth=2, alpha=0.75, color=COLOR[city],
                    label=f"{LABEL[city]} ({d.size})")
    ax.set_xlim(0, top)
    ax.yaxis.get_major_locator().set_params(integer=True)
    ax.set_ylabel("Number of plumes")
    ax.set_xlabel("Distance between plume onset and city (km)")
    ax.set_title(f"({'abcd'[i]}) {sea}", loc="left")
    ax.legend(frameon=False, loc="upper right", ncol=2)
out = f"{R}Figures_paper/{FIGNAME}"
plt.savefig(out, bbox_inches="tight", dpi=300)
if ok:
    shutil.copy(out, SI + FIGNAME)
    print("copied to", SI)
