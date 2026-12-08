"""R2 final checks (8 Dec 2026), three robustness analyses with existing data.

(A) Test 3 with an independent index: instead of the annual number of Amazon hotspots, scale the 2020 avoided
    deaths with the population-weighted annual frequency-weighted PM2.5 of the Amazon-origin plumes (CAMS,
    Processed_R2/plume_fields_pm2p5.nc, fw_year), which accounts for where the smoke goes and where people live.
    Population: SEDAC 2020 (Health/), summed into the 0.75 deg CAMS cells.
(B) CO check of the plume days: CAMS total-column CO (TCCO) at the city grid cell on the PM2.5 plume days
    (same days as Fig. 6) minus the mean of the plume-free days of the same month and year.
(C) 2020 only: station increase on the 2020 plume days vs the WRF-Chem 2020 Amazonian-fire contribution of the
    month of each plume day (WRF-Chem output is available only as monthly means).
Output: printed tables and Figures_paper/R2_reviewer_checks_*.csv
"""
import numpy as np, pandas as pd, xarray as xr

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
rng = np.random.default_rng(1)
pd.set_option('display.width', 200)

# ---------------- (A) ----------------
pf = xr.open_dataset(R + 'Processed_R2/plume_fields_pm2p5.nc')
fw = pf['fw_year']                                     # year, latitude (desc), longitude
pop = xr.open_dataset(R + 'Health/SEDAC_2020_lonlat_ncregrid.nc')['pop']
P = pop.values
P = np.where(np.isfinite(P) & (P > 0), P, 0.0)
lat_c, lon_c = pf.latitude.values, pf.longitude.values
iy = np.abs(pop.lat.values[:, None] - lat_c[None, :]).argmin(1)
ix = np.abs(pop.lon.values[:, None] - lon_c[None, :]).argmin(1)
popc = np.zeros((lat_c.size, lon_c.size))
IY, IX = np.meshgrid(iy, ix, indexing='ij')
np.add.at(popc, (IY, IX), P)
print('population summed onto CAMS grid: %.0f M' % (popc.sum() / 1e6))
pw = (fw.fillna(0) * popc).sum(('latitude', 'longitude')) / popc.sum()
hs = pd.read_csv(R + 'Figures_paper/R1_hotspot_stats_annual.csv', index_col=0)
AV2020 = 33000.0
A = pd.DataFrame({'pw_plume_pm25': pw.to_series()})
A.index = A.index.astype(int)
A['rel2020_plume'] = A.pw_plume_pm25 / A.pw_plume_pm25.loc[2020]
A['avoided_plume_scaled'] = AV2020 * A.rel2020_plume
A['rel2020_hotspots'] = hs.inside_rel_2020.reindex(A.index).values
A['avoided_hotspot_scaled'] = AV2020 * A.rel2020_hotspots
print('\n(A) Test 3 with the population-weighted plume PM2.5')
print(A.round(3).to_string())
print('mean plume-scaled: %.0f | mean hotspot-scaled: %.0f | r(index) = %.2f' % (
    A.avoided_plume_scaled.mean(), A.avoided_hotspot_scaled.mean(), np.corrcoef(A.rel2020_plume, A.rel2020_hotspots)[0, 1]))
A.to_csv(R + 'Figures_paper/R2_reviewer_checks_test3_plume_index.csv', float_format='%.3f')

# ---------------- (B) ----------------
co = pd.read_csv(R + 'Station_data/CiudadesLL.csv').set_index('Ciudad')
dpm = xr.open_dataset(R + 'filtered_labels_pm2p5_onset_in_amazon.nc')
dco = xr.open_dataset(R + 'filtered_labels_tcco_onset_in_amazon.nc')
dp10 = xr.open_dataset(R + 'filtered_labels_pm10_onset_in_amazon.nc')  # Cochabamba: PM10 plumes
time = pd.DatetimeIndex(dpm.time.values)
rowsB = []
for city in ['Guyana', 'Bogota', 'Quito', 'Lima', 'Vitoria', 'SaoPaulo', 'Montevideo', 'Santiago', 'Bolivia']:
    jy = int(np.abs(dpm.latitude.values - co.loc[city, 'Latitud']).argmin())
    jx = int(np.abs(dpm.longitude.values - co.loc[city, 'Longitud']).argmin())
    obj = (dp10 if city == 'Bolivia' else dpm).Objects[:, jy, jx].values
    flag = pd.Series(obj > 0, index=time).resample('D').max().astype(bool)
    c = pd.Series(dco.tcco[:, jy, jx].values, index=pd.DatetimeIndex(dco.time.values)).resample('D').mean()
    d = pd.DataFrame({'co': c, 'plume': flag}).dropna()
    d['ym'] = d.index.to_period('M')
    ref = d[~d.plume].groupby('ym').co.agg(['mean', 'size'])
    ref = ref[ref['size'] >= 5]['mean']
    p = d[d.plume & d.ym.isin(ref.index)].copy()
    p['ref'] = p.ym.map(ref)
    p['exc'] = p.co - p.ref
    blocks = [b for _, b in p.groupby('ym')]
    if not blocks:
        print(city, 'no plume days'); continue
    rel = lambda bs: 100 * np.concatenate([b.exc.values for b in bs]).sum() / np.concatenate([b.ref.values for b in bs]).sum()
    bt = [rel([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))]) for _ in range(2000)] if len(blocks) > 1 else [np.nan]
    rowsB.append(dict(city=city, n_days=len(p), rel_pct=rel(blocks), lo=np.percentile(bt, 2.5), hi=np.percentile(bt, 97.5),
                      frac_pos=(p.exc > 0).mean()))
B = pd.DataFrame(rowsB)
print('\n(B) CAMS TCCO at the city cell on PM2.5 plume days vs plume-free days of the same month (%)')
print(B.round(1).to_string(index=False))
B.to_csv(R + 'Figures_paper/R2_reviewer_checks_tcco_plume_days.csv', index=False, float_format='%.2f')

# ---------------- (C) ----------------
dd = pd.read_csv(R + 'Figures_paper/R2_city_plume_vs_clean_days.csv', parse_dates=['day'])
dd = dd[(dd.source == 'station') & (dd.day.dt.year == 2020)]
W = R + 'WRF_Results/'
def mon(s, var='PM2_5', vname='PM2_5_DRY'):
    d = xr.open_dataset(W + f'{var}_{s}_monmean.nc')
    v = d[vname] if vname in d else d[list(d.data_vars)[-1]]
    return v.sel(XTIME=slice('2020-01-01', '2020-12-31')).isel(XTIME=slice(0, 12))
ref_m, am_m = mon('All_fires_active'), mon('No_amazon_fires')
LAT, LON = ref_m.XLAT.values, ref_m.XLONG.values
if LAT.ndim == 3:
    LAT, LON = LAT[0], LON[0]
rowsC = []
for city, g in dd.groupby('city'):
    j, i = np.unravel_index(((LAT - co.loc[city, 'Latitud']) ** 2 + (LON - co.loc[city, 'Longitud']) ** 2).argmin(), LAT.shape)
    amz = ref_m[:, j, i].values - am_m[:, j, i].values          # 12 months
    w = amz[g.day.dt.month.values - 1]
    rowsC.append(dict(city=city, n_days_2020=len(g), months=','.join(map(str, sorted(g.day.dt.month.unique()))),
                      station_increase_2020=g.excess.mean(), wrf_amazon_same_months=w.mean()))
C = pd.DataFrame(rowsC)
print('\n(C) 2020 plume days: station increase vs WRF-Chem Amazonian-fire contribution of the same months (ug m-3)')
print(C.round(1).to_string(index=False))
C.to_csv(R + 'Figures_paper/R2_reviewer_checks_2020_station_vs_wrf.csv', index=False, float_format='%.2f')
