"""R2 major comment 6: enhancements AT THE CITIES during the plume arrivals (replaces old Fig. 6).

Old Fig. 6 = CAMS spatial mean of the whole plume object at arrival minus the station baseline -> a plume value,
not a city value (Montevideo JJA 2019: 95.5 ug m-3 while the station measured ~30).
Here, for every plume of Fig. 4 (R1_plume_onset_distances.csv; same pipeline):
  station_arr  : station daily mean on the arrival day (first time step at which the object covers the city cell)
  station_pres : station mean over all days on which the object covers the city cell
  cams_arr / cams_pres : CAMS PM at the city grid cell, same days
  baseline (Cusworth et al., 2018; Sect. 2.6): mean of the M=2 lowest Sunday-Saturday weekly means of the year,
            computed from the same series (station or CAMS city cell)
  clim     : same-calendar-month mean of the same series over all available years (removes the seasonal cycle)
Outputs (Figures_paper/): R2_city_enhancement_per_arrival.csv, R2_city_enhancement_summary.csv
"""
import numpy as np, pandas as pd, xarray as xr
from scipy import stats

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
pl = pd.read_csv(R + 'Figures_paper/R1_plume_onset_distances.csv')
co = pd.read_csv(R + 'Station_data/CiudadesLL.csv').set_index('Ciudad')
rng = np.random.default_rng(1)


def baseline_M2(daily):
    w = daily.resample('W-SAT').mean()          # Sunday-Saturday weeks
    return {y: w[w.index.year == y].nsmallest(2).mean() for y in sorted(set(w.dropna().index.year))}


rows = []
for var in ['pm2p5', 'pm10']:
    sub = pl[pl['var'] == var]
    ds = xr.open_dataset(R + f'filtered_labels_{var}_onset_in_amazon.nc')
    obj = ds.Objects.values
    val = ds[var].values
    lat, lon = ds.latitude.values, ds.longitude.values
    time = pd.DatetimeIndex(ds.time.values)
    for city, g in sub.groupby('city'):
        iy = int(np.abs(lat - co.loc[city, 'Latitud']).argmin())
        ix = int(np.abs(lon - co.loc[city, 'Longitud']).argmin())
        st = pd.read_csv(R + f'Station_data/{var}_{city}.csv', sep=';', index_col=0, parse_dates=True)
        sd = pd.to_numeric(st[f'{var}_{city}'], errors='coerce').resample('D').mean()
        cd = pd.Series(val[:, iy, ix], index=time).resample('D').mean()
        b_st, b_ca = baseline_M2(sd), baseline_M2(cd)
        clim_st = sd.groupby(sd.index.month).mean()
        clim_ca = cd.groupby(cd.index.month).mean()
        for _, r in g.iterrows():
            k = int(r['object'])
            ts = np.where(obj[:, iy, ix] == k)[0]
            d0 = time[ts[0]].normalize()
            days = pd.DatetimeIndex(sorted(set(time[ts].normalize())))
            st_arr, st_pres = sd.get(d0, np.nan), sd.reindex(days).mean()
            ca_arr, ca_pres = cd.get(d0, np.nan), cd.reindex(days).mean()
            y, m = d0.year, d0.month
            rows.append(dict(city=city, var=var, season=r['season'], year=y, object=k, arrival_day=d0.date(),
                             n_days_over_city=len(days), sector=r['sector'], distance_km=r['distance_km'],
                             station_arr=st_arr, station_pres=st_pres, cams_arr=ca_arr, cams_pres=ca_pres,
                             base_station=b_st.get(y, np.nan), base_cams=b_ca.get(y, np.nan),
                             clim_station=clim_st.get(m, np.nan) if sd.notna().any() else np.nan,
                             clim_cams=clim_ca.get(m, np.nan)))
df = pd.DataFrame(rows)
df['enh_station'] = df.station_arr - df.base_station          # Cusworth baseline, observed at the city
df['enh_cams'] = df.cams_arr - df.base_cams                    # same, CAMS at the city grid cell
df['anom_station'] = df.station_arr - df.clim_station          # above same-month climatology
df['anom_cams'] = df.cams_arr - df.clim_cams
df['enh_station_pres'] = df.station_pres - df.base_station
df.to_csv(R + 'Figures_paper/R2_city_enhancement_per_arrival.csv', index=False, float_format='%.2f')


def summarize(x):
    x = x.dropna().values
    if x.size == 0:
        return pd.Series(dict(n=0))
    boot = [rng.choice(x, x.size).mean() for _ in range(5000)] if x.size > 1 else [np.nan]
    p = stats.wilcoxon(x).pvalue if x.size >= 5 else np.nan
    return pd.Series(dict(n=x.size, mean=x.mean(), median=np.median(x), lo=np.percentile(boot, 2.5),
                          hi=np.percentile(boot, 97.5), min=x.min(), max=x.max(), frac_pos=(x > 0).mean(), p=p))


out = []
for col in ['enh_station', 'enh_cams', 'anom_station', 'anom_cams', 'enh_station_pres']:
    for city, g in df.groupby('city'):
        s = summarize(g[col]); s['city'] = city; s['metric'] = col; out.append(s)
    for sea in [['JJA', 'SON'], ['DJF', 'MAM']]:
        s = summarize(df[df.season.isin(sea)][col]); s['city'] = 'ALL ' + '+'.join(sea); s['metric'] = col; out.append(s)
    s = summarize(df[col]); s['city'] = 'ALL'; s['metric'] = col; out.append(s)
summ = pd.DataFrame(out)[['metric', 'city', 'n', 'mean', 'median', 'lo', 'hi', 'min', 'max', 'frac_pos', 'p']]
summ.to_csv(R + 'Figures_paper/R2_city_enhancement_summary.csv', index=False, float_format='%.3f')
pd.set_option('display.width', 220)
print(summ.round(2).to_string(index=False))
print('\nstation vs CAMS city cell on arrival days: r =',
      round(df[['station_arr', 'cams_arr']].dropna().corr().iloc[0, 1], 2))
