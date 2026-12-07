"""R2 major comment 6, robustness: the same city-level metrics as city_enhancement_R2.py for the plume arrivals
identified WITHOUT the station-peak criterion (R2_arrivals_no_station_criterion.csv, arrivals_without_station_criterion_R2.py),
so that the selection of the days does not depend on the station observations.
Output: Figures_paper/R2_city_enhancement_no_criterion_summary.csv (Table S2)"""
import numpy as np, pandas as pd
from scipy import stats
R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
arr = pd.read_csv(R + 'Figures_paper/R2_arrivals_no_station_criterion.csv', parse_dates=['arrival'])
rng = np.random.default_rng(1)
SEAS = {12: 'DJF', 1: 'DJF', 2: 'DJF', 3: 'MAM', 4: 'MAM', 5: 'MAM', 6: 'JJA', 7: 'JJA', 8: 'JJA', 9: 'SON', 10: 'SON', 11: 'SON'}
rows = []
for (city, var), g in arr.groupby(['city', 'var']):
    st = pd.read_csv(R + f'Station_data/{var}_{city}.csv', sep=';', index_col=0, parse_dates=True)
    sd = pd.to_numeric(st[f'{var}_{city}'], errors='coerce').resample('D').mean()
    w = sd.resample('W-SAT').mean()
    base = {y: w[w.index.year == y].nsmallest(2).mean() for y in sorted(set(w.dropna().index.year))}
    clim = sd.groupby(sd.index.month).mean()
    for _, r in g.iterrows():
        d0 = r['arrival'].normalize(); x = sd.get(d0, np.nan)
        rows.append(dict(city=city, season=SEAS[d0.month], day=d0.date(), station=x,
                         enh_station=x - base.get(d0.year, np.nan), anom_station=x - clim.get(d0.month, np.nan)))
df = pd.DataFrame(rows)
out = []
for col in ['enh_station', 'anom_station']:
    for key, g in list(df.groupby('city')) + [('ALL JJA+SON', df[df.season.isin(['JJA', 'SON'])]), ('ALL', df)]:
        x = g[col].dropna().values
        if x.size == 0:
            out.append(dict(metric=col, city=key, n_arrivals=len(g), n=0)); continue
        boot = [rng.choice(x, x.size).mean() for _ in range(5000)]
        out.append(dict(metric=col, city=key, n_arrivals=len(g), n=x.size, mean=x.mean(), lo=np.percentile(boot, 2.5),
                        hi=np.percentile(boot, 97.5), frac_pos=(x > 0).mean(),
                        p=stats.wilcoxon(x).pvalue if x.size >= 5 else np.nan))
o = pd.DataFrame(out)
o.to_csv(R + 'Figures_paper/R2_city_enhancement_no_criterion_summary.csv', index=False, float_format='%.3f')
pd.set_option('display.width', 200); print(o.round(2).to_string(index=False))
