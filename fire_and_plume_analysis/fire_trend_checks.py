"""Independent checks of the fire-trend figure (Trend_fires_countries.jpg).

(1) Country totals: linear regression of annual VIIRS detections (2013-2023) inside the
    Amazon part of each country  -> slope in fires yr^-1 (country-wide total).
(2) Hexagon level: same regression per hexagon of the map (gridsize=80, nearest hex centre)
    -> slope in fires yr^-1 hexagon^-1; checks the +-400 colour-bar cap.
Result: the regressions in Tendencies_fires_from_csv.ipynb are correct; the two panels
use different aggregation levels (per hexagon vs country total), which is why the
colour-bar range (+-400) and the panel annotations (e.g. Bolivia +21,407) differ.
Outputs: Figures_paper/fire_trends_country_slopes.csv, fire_trends_hexbin.csv
"""
import numpy as np, pandas as pd, scipy.stats as stats, geopandas as gpd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import cartopy.io.shapereader as shpreader
from scipy.spatial import cKDTree

path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
out_dir = f'{path}Figures_paper/'
fire = pd.read_csv(f'{path}Fires_south_america/fire_archive_SV-C2_508148.csv',
                   usecols=['latitude', 'longitude', 'acq_date']).dropna()
fire['year'] = pd.to_datetime(fire['acq_date']).dt.year

# ---- (1) country totals inside the Amazon ----
amazon = gpd.read_file(f'{path}Amazonas.shp').to_crs("EPSG:4326").dissolve()
countries = gpd.read_file(shpreader.natural_earth(resolution='10m', category='cultural',
                                                  name='admin_0_countries')).to_crs("EPSG:4326")
name_col = 'ADMIN' if 'ADMIN' in countries.columns else 'NAME'
keep = ['Brazil', 'Bolivia', 'Peru', 'Ecuador', 'Colombia', 'Venezuela', 'Guyana', 'Suriname', 'France']
country_amazon = gpd.overlay(countries[countries[name_col].isin(keep)], amazon, how='intersection')
country_amazon = country_amazon[[name_col, 'geometry']].rename(columns={name_col: 'country'})
xmin, ymin, xmax, ymax = country_amazon.total_bounds
f2 = fire[(fire.longitude.between(xmin, xmax)) & (fire.latitude.between(ymin, ymax))]
gdf = gpd.GeoDataFrame(f2[['year']], geometry=gpd.points_from_xy(f2.longitude, f2.latitude), crs="EPSG:4326")
joined = gpd.sjoin(gdf, country_amazon, how='inner', predicate='within')
wide = joined.groupby(['country', 'year']).size().unstack('country').fillna(0).astype(int).sort_index()
rows = []
for c in wide.columns:
    x, y = wide.index.values.astype(float), wide[c].values.astype(float)
    s, i, r, p, _ = stats.linregress(x, y)
    rows.append((c, s, p, y.mean(), 100 * s / y.mean(), r ** 2))
res = pd.DataFrame(rows, columns=['country', 'slope_fires_per_yr', 'pvalue', 'mean_annual', 'slope_pct_of_mean', 'r2'])
print(wide); print(res.to_string(index=False))
res.to_csv(f'{out_dir}fire_trends_country_slopes.csv', index=False)

# ---- (2) hexagon level ----
xmin, xmax, ymin, ymax = -82, -34.5, -53, 13
fb = fire[fire.longitude.between(xmin, xmax) & fire.latitude.between(ymin, ymax)].copy()
fig, ax = plt.subplots()
hb = ax.hexbin(fb.longitude, fb.latitude, gridsize=80, extent=(xmin, xmax, ymin, ymax), mincnt=1)
centres = hb.get_offsets(); plt.close(fig)
fb['hex_id'] = cKDTree(centres).query(fb[['longitude', 'latitude']].to_numpy(), k=1)[1]
counts = fb.groupby(['hex_id', 'year']).size().reset_index(name='n')
idx = pd.MultiIndex.from_product([np.arange(len(centres)), np.arange(fb.year.min(), fb.year.max() + 1)], names=['hex_id', 'year'])
counts = counts.set_index(['hex_id', 'year']).reindex(idx, fill_value=0).reset_index()
def trend(g):
    s, i, r, p, _ = stats.linregress(g.year.values.astype(float), g.n.values.astype(float))
    return pd.Series({'slope': s, 'pvalue': p})
hexdf = counts.groupby('hex_id').apply(trend, include_groups=False).reset_index()
hexdf['lon'], hexdf['lat'] = centres[hexdf.hex_id, 0], centres[hexdf.hex_id, 1]
s = hexdf.slope.values
print('hex slope min/max', s.min(), s.max(), '| n |slope|>400:', int((np.abs(s) > 400).sum()), 'of', len(s))
hexdf.to_csv(f'{out_dir}fire_trends_hexbin.csv', index=False)
