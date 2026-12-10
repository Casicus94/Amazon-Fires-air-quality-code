"""Fig. 5 robustness with all plumes pooled (2026-12-08, final read).
Many composites of Fig. 5 contain few plumes, so we test the statement drawn from them
("the maximum of the plume mean does not coincide with the arrival; the plume is most concentrated
before, over the source regions") on the 104 individual plumes pooled over cities and seasons.
Same series as plot_fig5_composites_R2.py (24-h running mean of the plume-object mean, NE filter).
Output: Figures_paper/R2_fig5_pooled_check.csv"""
import numpy as np, pandas as pd, xarray as xr
from scipy import stats

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
pl = pd.read_csv(R + 'Figures_paper/R1_plume_onset_distances.csv')
co = pd.read_csv(R + 'Station_data/CiudadesLL.csv').set_index('Ciudad')
THR = {'pm2p5': 30, 'pm10': 50}
rows = []
for var, sub in pl.groupby('var'):
    ds = xr.open_dataset(R + f'filtered_labels_{var}_onset_in_amazon.nc')
    lat, lon = ds.latitude.values, ds.longitude.values
    obj = ds.Objects.values
    val = ds[var].values.copy()
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    ne = (((LA > 0) & (LO > -50)) | ((LA > 7) & (LO > -59) & (LO < -50)))[None] & (val > THR[var])
    val[ne] = np.nan
    for _, r in sub.iterrows():
        k, city = int(r['object']), r['city']
        iy = int(np.abs(lat - co.loc[city, 'Latitud']).argmin()); ix = int(np.abs(lon - co.loc[city, 'Longitud']).argmin())
        ts = np.where((obj == k).any(axis=(1, 2)))[0]
        t0 = np.where(obj[:, iy, ix] == k)[0][0]
        s = np.array([np.nanmean(np.where(obj[t] == k, val[t], np.nan)) for t in ts])
        s = pd.Series(s).rolling(8, center=True, min_periods=4).mean().values
        lag = (ts - t0) / 8.0                                   # days
        i0 = int(np.where(ts == t0)[0][0])
        before = s[:i0]
        rows.append(dict(city=city, season=r['season'], var=var, object=k,
                         days_before=float(-lag[0]), days_after=float(lag[-1]),
                         at_arrival=s[i0], max_before=np.nanmax(before) if np.isfinite(before).any() else np.nan,
                         lag_of_max=float(lag[int(np.nanargmax(s))]) if np.isfinite(s).any() else np.nan,
                         n_valid=int(np.isfinite(s).sum())))
d = pd.DataFrame(rows)
d.to_csv(R + 'Figures_paper/R2_fig5_pooled_check.csv', index=False, float_format='%.2f')

print('plumes without valid values:', d.lag_of_max.isna().sum())
h = d.dropna(subset=['max_before', 'at_arrival'])
d = d.dropna(subset=['lag_of_max'])
higher = (h.max_before > h.at_arrival)
print('plumes:', len(d), ' with time steps before the arrival:', len(h))
print('plume mean higher at some time before the arrival than at the arrival: %d of %d (%.0f%%)'
      % (higher.sum(), len(h), 100 * higher.mean()))
print('maximum of the whole plume series before the arrival: %d of %d (%.0f%%)'
      % ((d.lag_of_max < 0).sum(), len(d), 100 * (d.lag_of_max < 0).mean()))
print('median lag of the maximum: %.1f days (IQR %.1f to %.1f)' % (d.lag_of_max.median(), *d.lag_of_max.quantile([.25, .75])))
ratio = h.at_arrival / h.max_before
print('arrival / max before: median %.2f (IQR %.2f-%.2f)' % (ratio.median(), *ratio.quantile([.25, .75])))
print('sign test (max before > arrival), p = %.2g' % stats.binomtest(int(higher.sum()), len(h), 0.5, alternative='greater').pvalue)
print('Wilcoxon max_before vs arrival p = %.2g' % stats.wilcoxon(h.max_before, h.at_arrival, alternative='greater').pvalue)
for sea, g in d.groupby('season'):
    print(sea, len(g), 'max before arrival: %d' % (g.lag_of_max < 0).sum(), 'median lag %.1f' % g.lag_of_max.median())
print('pm10 (Cochabamba):', (d[d['var'] == 'pm10'].lag_of_max < 0).sum(), 'of', (d['var'] == 'pm10').sum())

# Null expectation of Sect. 3.3.2 ("about 40 would be expected if the maximum occurred at a random time"):
# if the maximum fell at a random time step, plume i would have its maximum before the arrival with probability
# f_i = fraction of its duration before the arrival; the expected count is sum(f_i) and the observed count is
# tested against this Poisson-binomial null by Monte Carlo (and normal approximation).
f = d.days_before / (d.days_before + d.days_after)
n_obs = int((d.lag_of_max < 0).sum())
sims = (np.random.default_rng(1).random((10**6, len(f))) < f.values).sum(1)
print('mean fraction of the duration before the arrival: %.2f; expected count %.1f; observed %d; '
      'Monte Carlo p = %.1g (0 of 1e6 -> p < 1e-6); normal approx. p = %.1g'
      % (f.mean(), f.sum(), n_obs, (sims >= n_obs).mean(),
         stats.norm.sf((n_obs - 0.5 - f.sum()) / np.sqrt((f * (1 - f)).sum()))))
