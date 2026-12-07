"""R2 major comment 6: Montevideo JJA 2019 enhancement (95.5 ug m-3 in Fig. 6).
For every plume that reached each city (Figs. 4/S25 pipeline), compare at the arrival day:
  plume-object spatial mean (what Fig. 6 uses), CAMS at the city cell, CAMS 3x3 mean,
  station daily mean, and the station baseline (M=2).
Output: Figures_paper/R2_city_vs_plume_mean_at_arrival.csv"""
import numpy as np, pandas as pd, xarray as xr
R = "/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/"
pl = pd.read_csv(R + "Figures_paper/R1_plume_onset_distances.csv")
co = pd.read_csv(R + "Station_data/CiudadesLL.csv").set_index("Ciudad")
rows = []
for var in ["pm2p5", "pm10"]:
    sub = pl[pl["var"] == var]
    if sub.empty:
        continue
    ds = xr.open_dataset(R + f"filtered_labels_{var}_onset_in_amazon.nc")
    obj = ds.Objects.values; val = ds[var].values
    lat, lon, time = ds.latitude.values, ds.longitude.values, pd.DatetimeIndex(ds.time.values)
    for city, g in sub.groupby("city"):
        clat, clon = co.loc[city, "Latitud"], co.loc[city, "Longitud"]
        iy, ix = int(np.abs(lat - clat).argmin()), int(np.abs(lon - clon).argmin())
        st = pd.read_csv(R + f"Station_data/{var}_{city}.csv", sep=";", index_col=0, parse_dates=True)
        col = f"{var}_{city}"; st[col] = pd.to_numeric(st[col], errors="coerce")
        sd = st[col].resample("D").mean()
        try:
            base = pd.read_csv(R + f"Station_data/{city}_baseline_M2.csv")
        except FileNotFoundError:
            base = None
        for _, r in g.iterrows():
            k = int(r["object"])
            ts = np.where(obj[:, iy, ix] == k)[0]
            t0 = ts[0]
            m = obj[t0] == k
            plume_mean = np.nanmean(np.where(m, val[t0], np.nan))
            day = time[t0].normalize()
            dmask = (time.normalize() == day)
            city_cell = float(np.nanmean(val[dmask, iy, ix]))
            box = float(np.nanmean(val[dmask, iy - 1:iy + 2, ix - 1:ix + 2]))
            rows.append(dict(city=city, season=r["season"], object=k, arrival=time[t0],
                             plume_mean_at_arrival=round(float(plume_mean), 1),
                             cams_city_cell_daily=round(city_cell, 1), cams_3x3_daily=round(box, 1),
                             station_daily=round(float(sd.get(day, np.nan)), 1),
                             n_cells_plume=int(m.sum())))
df = pd.DataFrame(rows).sort_values(["city", "arrival"])
df.to_csv(R + "Figures_paper/R2_city_vs_plume_mean_at_arrival.csv", index=False)
pd.set_option("display.width", 200)
print(df.to_string(index=False))
