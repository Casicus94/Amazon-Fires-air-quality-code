"""R2: unbiased observation test. Plume arrivals identified WITHOUT the station-peak
criterion (all days of each season, as for Cochabamba in Fig. 4), same size/duration
thresholds as Figs. 4/S25 (plume_distance_S25_R1.py). For each arrival day with
station data: station daily PM minus the station climatology of the same calendar month.
Outputs: Figures_paper/R2_arrivals_no_station_criterion.csv and
         Figures_paper/R2_station_anomaly_no_station_criterion.csv"""
import numpy as np, pandas as pd, xarray as xr
from scipy import stats
R = "/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/"
SPA_THR, TIM_THR, THR = 3, 2, {"pm2p5": 30, "pm10": 50}
CITIES = {"pm2p5": ["Bogota", "SaoPaulo", "Santiago", "Quito", "Vitoria", "Guyana", "Montevideo", "Lima"], "pm10": ["Bolivia"]}
co = pd.read_csv(R + "Station_data/CiudadesLL.csv").set_index("Ciudad")
rows = []
for var, cities in CITIES.items():
    ds = xr.open_dataset(R + f"filtered_labels_{var}_onset_in_amazon.nc")
    lat, lon, time = ds.latitude.values, ds.longitude.values, pd.DatetimeIndex(ds.time.values)
    obj = ds.Objects.values; val = ds[var].values
    LA, LO = np.meshgrid(lat, lon, indexing="ij")
    cond = (((LA > 0) & (LO > -50)) | ((LA > 7) & (LO > -59) & (LO < -50)))[None] & (val > THR[var])
    good = (~cond) & (obj > 0) & np.isfinite(val)
    ndata, size = {}, {}
    for t in range(len(time)):
        for k in np.unique(obj[t][good[t]]):
            ndata[int(k)] = ndata.get(int(k), 0) + 1
        u, c = np.unique(obj[t][obj[t] > 0], return_counts=True)
        for k, n in zip(u, c):
            size[int(k)] = size.get(int(k), 0) + int(n)
    for city in cities:
        iy = int(np.abs(lat - co.loc[city, "Latitud"]).argmin()); ix = int(np.abs(lon - co.loc[city, "Longitud"]).argmin())
        at = obj[:, iy, ix]
        for k in np.unique(at[at > 0]):
            k = int(k)
            # size within the arrival window is >= cells at the city; use total size and duration as filters
            if size[k] > SPA_THR and ndata.get(k, 0) > TIM_THR:
                t0 = np.where(at == k)[0][0]
                rows.append(dict(city=city, var=var, object=k, arrival=time[t0]))
arr = pd.DataFrame(rows)
arr.to_csv(R + "Figures_paper/R2_arrivals_no_station_criterion.csv", index=False)
out = []
for city, g in arr.groupby("city"):
    var = g["var"].iloc[0]
    st = pd.read_csv(R + f"Station_data/{var}_{city}.csv", sep=";", index_col=0, parse_dates=True)
    col = f"{var}_{city}"; st[col] = pd.to_numeric(st[col], errors="coerce")
    d = st[col].resample("D").mean(); clim = d.groupby(d.index.month).mean()
    days = g.arrival.dt.normalize()
    obs = d.reindex(days).values; anom = obs - clim.reindex(days.dt.month).values
    ok = np.isfinite(anom)
    w = stats.wilcoxon(anom[ok]) if ok.sum() >= 5 else None
    out.append(dict(city=city, n_arrivals=len(g), n_with_obs=int(ok.sum()),
                    mean_anomaly=round(np.nanmean(anom), 1) if ok.any() else np.nan,
                    median_anomaly=round(np.nanmedian(anom), 1) if ok.any() else np.nan,
                    frac_positive=round(float((anom[ok] > 0).mean()), 2) if ok.any() else np.nan,
                    wilcoxon_p=round(w.pvalue, 3) if w else np.nan))
df = pd.DataFrame(out); df.to_csv(R + "Figures_paper/R2_station_anomaly_no_station_criterion.csv", index=False)
pd.set_option("display.width", 200); print(df.to_string(index=False))
