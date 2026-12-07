"""New Fig. 5 (R2 major comment 5, R1 comment on Fig. 5): composites of the spatial-mean PM of the plume objects
that reach each city, centred on the arrival (first time step at which the object covers the city grid cell).
Same plumes as Fig. 4 (R1_plume_onset_distances.csv) and same CAMS field and NE filter as the notebook (cell 4).
Changes with respect to the discussion version:
  * number of plumes (n) of each composite in the legend;
  * each plume series is smoothed with a centred 24-h running mean (8 x 3 h) to remove the diurnal cycle;
  * shading = bootstrap 95% interval of the composite mean (5000 resamples of the plumes);
  * the composite is drawn only at lags covered by at least two plumes (all lags if n = 1).
Outputs: Figures_paper/Composites_plume_arrival_R2.jpg, Figures_paper/R2_fig5_composite_stats.csv"""
import numpy as np, pandas as pd, xarray as xr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
pl = pd.read_csv(R + 'Figures_paper/R1_plume_onset_distances.csv')
co = pd.read_csv(R + 'Station_data/CiudadesLL.csv').set_index('Ciudad')
THR = {'pm2p5': 30, 'pm10': 50}
L = 120                                    # +-15 days of 3-hourly steps
rng = np.random.default_rng(1)
series = {}                                # (city, season) -> list of arrays on the lag grid
for var, sub in pl.groupby('var'):
    ds = xr.open_dataset(R + f'filtered_labels_{var}_onset_in_amazon.nc')
    lat, lon = ds.latitude.values, ds.longitude.values
    obj = ds.Objects.values
    val = ds[var].values.copy()
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    ne = (((LA > 0) & (LO > -50)) | ((LA > 7) & (LO > -59) & (LO < -50)))[None] & (val > THR[var])
    val[ne] = np.nan                                         # notebook NE filter
    for _, r in sub.iterrows():
        k, city = int(r['object']), r['city']
        iy = int(np.abs(lat - co.loc[city, 'Latitud']).argmin()); ix = int(np.abs(lon - co.loc[city, 'Longitud']).argmin())
        ts = np.where((obj == k).any(axis=(1, 2)))[0]
        t0 = np.where(obj[:, iy, ix] == k)[0][0]
        s = np.array([np.nanmean(np.where(obj[t] == k, val[t], np.nan)) for t in ts])
        s = pd.Series(s).rolling(8, center=True, min_periods=4).mean().values   # 24-h running mean
        grid = np.full(2 * L + 1, np.nan)
        lag = ts - t0
        ok = np.abs(lag) <= L
        grid[lag[ok] + L] = s[ok]
        series.setdefault((city, r['season']), []).append(grid)

name = {'SaoPaulo': 'São Paulo', 'Bolivia': 'Cochabamba', 'Guyana': 'Cayenne', 'Bogota': 'Bogotá', 'Vitoria': 'Vitória'}
color = {'Bogota': 'darkcyan', 'SaoPaulo': 'purple', 'Quito': 'blue', 'Lima': 'lightcoral', 'Guyana': 'orange',
         'Bolivia': 'k', 'Montevideo': 'skyblue', 'Vitoria': 'red'}
panels = [('(a) DJF', 'DJF', ['Bogota', 'SaoPaulo', 'Quito', 'Lima']),
          ('(b) MAM', 'MAM', ['Bogota', 'Quito', 'Guyana']),
          ('(c) JJA, northern cities', 'JJA', ['Bogota', 'Quito', 'Lima']),
          ('(d) JJA, southern cities', 'JJA', ['SaoPaulo', 'Bolivia', 'Montevideo']),
          ('(e) SON, northern cities', 'SON', ['Bogota', 'Quito', 'Lima']),
          ('(f) SON, southern cities', 'SON', ['SaoPaulo', 'Bolivia', 'Vitoria', 'Montevideo'])]
x = np.arange(-L, L + 1) / 8
rows = []
plt.rcParams.update({'font.size': 12})
fig, axs = plt.subplots(2, 3, figsize=(17, 9.5))
for ax, (ttl, sea, cities) in zip(axs.ravel(), panels):
    for c in cities:
        if (c, sea) not in series:
            continue
        M = np.array(series[(c, sea)])                     # plumes x lags
        n = M.shape[0]
        cnt = np.isfinite(M).sum(0)
        with np.errstate(all='ignore'):
            mean = np.nanmean(M, 0)
            show = cnt >= (2 if n > 1 else 1)
            mean = np.where(show, mean, np.nan)
            lab = f'{name.get(c, c)} (n = {n})' + (' PM$_{10}$' if c == 'Bolivia' else '')
            ax.plot(x, mean, color=color[c], lw=1.8, label=lab)
            if n > 1:
                B = np.array([np.nanmean(M[rng.integers(0, n, n)], 0) for _ in range(5000)])
                lo, hi = np.nanpercentile(B, 2.5, 0), np.nanpercentile(B, 97.5, 0)
                ax.fill_between(x, np.where(show, lo, np.nan), np.where(show, hi, np.nan), color=color[c], alpha=0.15,
                                lw=0)
        m_before = np.nanmax(np.where(x < 0, mean, np.nan)); m_after = np.nanmax(np.where(x > 0, mean, np.nan))
        i0 = L
        rows.append(dict(panel=ttl, city=c, season=sea, n=n, value_at_arrival=mean[i0],
                         max_before=m_before, lag_max_before=x[np.nanargmax(np.where(x < 0, mean, -np.inf))],
                         max_after=m_after, first_lag=x[show][0], last_lag=x[show][-1],
                         mean_m2_m1=np.nanmean(mean[(x >= -2) & (x < -1)]), mean_p1_p2=np.nanmean(mean[(x > 1) & (x <= 2)])))
    ax.axvline(0, color='k', ls=':')
    ax.set_title(ttl, loc='left', fontsize=13)
    ax.set_xlabel('Time relative to plume arrival (days)')
    ax.set_ylabel(r'Plume-mean PM ($\mu$g m$^{-3}$)')
    ax.legend(frameon=False, fontsize=11)
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(R + 'Figures_paper/Composites_plume_arrival_R2.jpg', dpi=300, bbox_inches='tight')
st = pd.DataFrame(rows)
st.to_csv(R + 'Figures_paper/R2_fig5_composite_stats.csv', index=False, float_format='%.1f')
pd.set_option('display.width', 220); print(st.round(1).to_string(index=False))
