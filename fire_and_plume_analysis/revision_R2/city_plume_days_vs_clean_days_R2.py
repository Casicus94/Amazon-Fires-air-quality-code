"""R2 major comment 6: how much does PM rise at the city when an Amazonian plume is over it?

Matched comparison, in absolute (ug m-3) and relative (%) terms:
  plume day   : any 3-h step of the day in which a CAMS plume object with onset in the Amazon
                (filtered_labels_<var>_onset_in_amazon.nc) covers the city grid cell; all such days are used,
                so the selection does not depend on the station observations
  clean days  : days of the SAME month and year with no plume object over the city cell
  excess      : station daily mean on the plume day minus the mean of the clean days of that month and year
                (removes the seasonal cycle and the year-to-year changes in local emissions; unlike a monthly
                climatology, the reference does not contain the plume days themselves)
  relative    : sum of excesses / sum of the clean-day references x 100
Only month-years with >=1 plume day and >=5 clean days with data are used. 95% intervals: bootstrap over
month-years (5000 resamples), because consecutive plume days are not independent.
The same metric is computed for the CAMS city grid cell.
Outputs (Figures_paper/): R2_city_plume_vs_clean_days.csv (per day), R2_city_plume_vs_clean_days_summary.csv
"""
import numpy as np, pandas as pd, xarray as xr

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
CITIES = {'pm2p5': ['Guyana', 'Bogota', 'Quito', 'Lima', 'Vitoria', 'SaoPaulo', 'Montevideo', 'Santiago'],
          'pm10': ['Bolivia']}
SEAS = {12: 'DJF', 1: 'DJF', 2: 'DJF', 3: 'MAM', 4: 'MAM', 5: 'MAM', 6: 'JJA', 7: 'JJA', 8: 'JJA', 9: 'SON', 10: 'SON', 11: 'SON'}
co = pd.read_csv(R + 'Station_data/CiudadesLL.csv').set_index('Ciudad')
rng = np.random.default_rng(1)
MIN_CLEAN = 5

rows = []
for var, cities in CITIES.items():
    ds = xr.open_dataset(R + f'filtered_labels_{var}_onset_in_amazon.nc')
    lat, lon, time = ds.latitude.values, ds.longitude.values, pd.DatetimeIndex(ds.time.values)
    for city in cities:
        iy = int(np.abs(lat - co.loc[city, 'Latitud']).argmin()); ix = int(np.abs(lon - co.loc[city, 'Longitud']).argmin())
        obj = ds.Objects[:, iy, ix].values
        cams = pd.Series(ds[var][:, iy, ix].values, index=time).resample('D').mean()
        flag = pd.Series(obj > 0, index=time).resample('D').max().astype(bool)
        st = pd.read_csv(R + f'Station_data/{var}_{city}.csv', sep=';', index_col=0, parse_dates=True)
        sd = pd.to_numeric(st[f'{var}_{city}'], errors='coerce').resample('D').mean().reindex(flag.index)
        d = pd.DataFrame({'station': sd, 'cams': cams, 'plume': flag})
        d['ym'] = d.index.to_period('M')
        for src in ['station', 'cams']:
            x = d.dropna(subset=[src])
            ref = x[~x.plume].groupby('ym')[src].agg(['mean', 'size'])
            ref = ref[ref['size'] >= MIN_CLEAN]['mean']
            p = x[x.plume & x.ym.isin(ref.index)]
            for day, r in p.iterrows():
                rows.append(dict(city=city, var=var, source=src, day=day.date(), ym=str(r.ym), season=SEAS[day.month],
                                 value=r[src], clean_ref=ref[r.ym]))
df = pd.DataFrame(rows)
df['excess'] = df.value - df.clean_ref
df.to_csv(R + 'Figures_paper/R2_city_plume_vs_clean_days.csv', index=False, float_format='%.2f')


def summarize(g):
    """Mean excess, relative excess and block-bootstrap (month-year) 95% intervals."""
    blocks = [b for _, b in g.groupby('ym')]
    def stat(bs):
        e = np.concatenate([b.excess.values for b in bs]); c = np.concatenate([b.clean_ref.values for b in bs])
        return e.mean(), 100 * e.sum() / c.sum()
    m, rel = stat(blocks)
    if len(blocks) > 1:
        bt = np.array([stat([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))]) for _ in range(5000)])
        lo, hi = np.percentile(bt, [2.5, 97.5], axis=0)
    else:
        lo = hi = [np.nan, np.nan]
    return dict(n_days=len(g), n_months=len(blocks), clean_ref=g.clean_ref.mean(), excess=m, excess_lo=lo[0],
                excess_hi=hi[0], rel_pct=rel, rel_lo=lo[1], rel_hi=hi[1], frac_pos=(g.excess > 0).mean())


out = []
for src in ['station', 'cams']:
    s = df[df.source == src]
    groups = [(c, '', g) for c, g in s.groupby('city')] + \
             [(c, 'JJA+SON', g[g.season.isin(['JJA', 'SON'])]) for c, g in s.groupby('city')] + \
             [('ALL', '', s), ('ALL', 'JJA+SON', s[s.season.isin(['JJA', 'SON'])]), ('ALL', 'DJF+MAM', s[s.season.isin(['DJF', 'MAM'])])]
    for c, sea, g in groups:
        if len(g):
            out.append(dict(source=src, city=c, seasons=sea or 'all', **summarize(g)))
o = pd.DataFrame(out)
o.to_csv(R + 'Figures_paper/R2_city_plume_vs_clean_days_summary.csv', index=False, float_format='%.3f')
pd.set_option('display.width', 220)
print(o.round(2).to_string(index=False))
