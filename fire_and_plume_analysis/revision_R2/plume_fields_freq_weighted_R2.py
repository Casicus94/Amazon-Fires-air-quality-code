"""R2 (and R1 major comment 3): plume maps as frequency-weighted means.
Daily plume-masked CAMS field exactly as in Diagnostics_Amazon_Objects.ipynb (cell 4, incl. its NE filter for
PM2.5/PM10), then
  conditional mean  = mean over days with a plume at the grid cell (old Fig. 2, S12-S16, S18)
  freq.-weighted    = mean over ALL days, zero when no plume (new Fig. 2, S12-S16, S18)
  plume days        = number of days with a plume
for seasons (2013-2023), years, and the whole period. Saved to Processed_R2/plume_fields_<var>.nc"""
import numpy as np, xarray as xr
R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
thr = {'pm2p5': 30, 'pm10': 50}
for var in ['pm2p5', 'pm10', 'tcco']:
    ds = xr.open_dataset(R + f'filtered_labels_{var}_onset_in_amazon.nc')
    f = ds[var]
    if var in thr:
        c1 = (ds.latitude > 0) & (ds.longitude > -50) & (f > thr[var])
        c2 = (ds.latitude > 7) & (ds.longitude > -59) & (ds.longitude < -50) & (f > thr[var])
        f = f.where(~(c1 | c2))
    daily = f.where(ds.Objects > 0).resample(time='D').mean().load()
    zero = daily.fillna(0)
    has = daily.notnull()
    out = xr.Dataset()
    for name, grp in [('season', 'time.season'), ('year', 'time.year')]:
        out[f'cond_{name}'] = daily.groupby(grp).mean('time')
        out[f'fw_{name}'] = zero.groupby(grp).mean('time')
        out[f'days_{name}'] = has.groupby(grp).sum('time')
    out['cond_all'] = daily.mean('time'); out['fw_all'] = zero.mean('time'); out['days_all'] = has.sum('time')
    out.to_netcdf(R + f'Processed_R2/plume_fields_{var}.nc')
    s = out['fw_season']
    print(var, 'freq-weighted seasonal max:', {str(k): round(float(s.sel(season=k).max()), 1) for k in s.season.values},
          '| p99:', {str(k): round(float(s.sel(season=k).quantile(0.99)), 1) for k in s.season.values})
    print(var, 'conditional seasonal max:', {str(k): round(float(out['cond_season'].sel(season=k).max()), 1) for k in s.season.values})
    print(var, 'yearly fw max:', [round(float(v), 1) for v in out['fw_year'].max(('latitude', 'longitude')).values])
