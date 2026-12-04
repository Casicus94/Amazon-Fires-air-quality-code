"""Reviewer 1, major comment 3: why Fig. 2 (plume PM2.5) looks patchy and how it compares with WRF-Chem (Fig. 7c / 7b).

Fig. 2 = seasonal mean of the daily plume-masked CAMS PM2.5, averaged ONLY over days with an Amazon-origin plume
(conditional mean), exactly as in Diagnostics_Amazon_Objects.ipynb (cell 4, incl. its NE filter).
Here we also compute
  N_days      : number of days with a plume at each grid cell
  freq-weighted mean : plume PM2.5 averaged over ALL days (0 when no plume) = conditional mean x N_days / days
and compare, for 2020, the annual freq-weighted plume PM2.5 with the WRF-Chem Amazon-fire contribution
(All fires - No Amazon fires, annual mean) and all-SA-fire contribution, block-averaged to the 0.75 deg CAMS grid.
Outputs: Figures_paper/R1_plume_vs_wrf_stats.csv, Figures_paper/R1_plume_conditional_vs_weighted.jpg
"""
import numpy as np, pandas as pd, xarray as xr
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cfeature
import geopandas as gpd

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
ds = xr.open_dataset(R + 'filtered_labels_pm2p5_onset_in_amazon.nc')
pm = ds['pm2p5']
c1 = (ds.latitude > 0) & (ds.longitude > -50) & (pm > 30)
c2 = (ds.latitude > 7) & (ds.longitude > -59) & (ds.longitude < -50) & (pm > 30)
pm = pm.where(~(c1 | c2))                       # same filter as the notebook (keeps grid; notebook drops)
obj = pm.where(ds.Objects > 0)
daily = obj.resample(time='D').mean().load()     # conditional daily plume PM (NaN = no plume)
has = daily.notnull()

rows = []
def summarize(sel, label):
    n = has.sel(time=sel).sum('time')
    nd = has.sel(time=sel).time.size
    cond = daily.sel(time=sel).mean('time')
    wmean = daily.sel(time=sel).fillna(0).sum('time') / nd
    return n, cond, wmean, nd

season_out = {}
for sea in ['DJF', 'MAM', 'JJA', 'SON']:
    sel = daily.time.dt.season == sea
    n, cond, wmean, nd = summarize(sel, sea)
    season_out[sea] = (n, cond, wmean)
    for name, (la, lo) in {'Cordoba': (-31.4, -64.2), 'Buenos Aires': (-34.6, -58.4)}.items():
        p = dict(latitude=la, longitude=lo, method='nearest')
        rows.append(('cell', sea, name, int(n.sel(**p)), float(cond.sel(**p)), float(wmean.sel(**p)), nd))
    # how much of the conditional-mean field comes from cells with few plume days
    m = cond.notnull()
    rows.append(('share_cells_lt10days', sea, 'domain', float(((n < 10) & m).sum() / m.sum()), np.nan, np.nan, nd))

# ---------------- 2020 comparison with WRF-Chem
y20 = daily.time.dt.year == 2020
n20, cond20, w20, nd20 = summarize(y20, '2020')
W = R + 'WRF_Results/'
def wrf(f):
    return xr.open_dataset(W + f).PM2_5_DRY.loc['2020-01-01':'2020-12-31'][0]
ref = wrf('PM2_5_All_fires_active_yearmean.nc')
am = ref - wrf('PM2_5_No_amazon_fires_yearmean.nc')
sa = ref - wrf('PM2_5_No_SA_fires_yearmean.nc')
lat = ref.XLAT.values.ravel(); lon = ref.XLONG.values.ravel()
glat = ds.latitude.values; glon = ds.longitude.values
ilat = np.abs(lat[:, None] - glat[None, :]).argmin(1); ilon = np.abs(lon[:, None] - glon[None, :]).argmin(1)
def block(a):
    s = np.zeros((glat.size, glon.size)); c = np.zeros_like(s)
    np.add.at(s, (ilat, ilon), a.values.ravel()); np.add.at(c, (ilat, ilon), 1)
    out = np.where(c > 20, s / np.maximum(c, 1), np.nan)
    return xr.DataArray(out, coords={'latitude': glat, 'longitude': glon}, dims=('latitude', 'longitude'))
am_g, sa_g = block(am), block(sa)

def corr(a, b, mask=None):
    k = np.isfinite(a.values) & np.isfinite(b.values)
    if mask is not None: k &= mask
    return stats.pearsonr(a.values[k], b.values[k])[0], stats.spearmanr(a.values[k], b.values[k])[0], int(k.sum())
fw = w20.where(n20 > 0)
cd = cond20
for lab, a in [('freq-weighted 2020', fw), ('conditional 2020', cd)]:
    for wl, b in [('WRF Amazon contribution', am_g), ('WRF all-SA contribution', sa_g)]:
        r, rs, n = corr(a, b)
        rows.append(('spatial_corr', lab, wl, r, rs, np.nan, n))
# multi-year (2013-2023) freq-weighted mean vs WRF 2020
nall, condall, wall, ndall = summarize(daily.time.notnull(), 'all')
for wl, b in [('WRF Amazon contribution', am_g), ('WRF all-SA contribution', sa_g)]:
    r, rs, n = corr(wall.where(nall > 0), b)
    rows.append(('spatial_corr', 'freq-weighted 2013-2023', wl, r, rs, np.nan, n))
    r, rs, n = corr(condall, b)
    rows.append(('spatial_corr', 'conditional 2013-2023', wl, r, rs, np.nan, n))

df = pd.DataFrame(rows, columns=['kind', 'a', 'b', 'v1', 'v2', 'v3', 'n'])
pd.set_option('display.width', 200); print(df.round(3))
df.to_csv(R + 'Figures_paper/R1_plume_vs_wrf_stats.csv', index=False)

# ---------------- figure: JJA/SON conditional vs freq-weighted vs N days, and 2020 vs WRF
geoms = gpd.read_file(R + 'Amazonas.shp').geometry
plt.rcParams.update({'font.size': 13})
fig, axs = plt.subplots(2, 4, figsize=(18, 13), subplot_kw={'projection': ccrs.PlateCarree()})
plt.subplots_adjust(wspace=0.08, hspace=0.12)
panels = [(season_out['JJA'][1], '(a) JJA, conditional mean', 'Reds', (0, 60)),
          (season_out['JJA'][2], '(b) JJA, freq.-weighted mean', 'Reds', (0, 20)),
          (season_out['JJA'][0], '(c) JJA, plume days', 'viridis', (0, 400)),
          (fw, '(d) 2020, freq.-weighted plume', 'Reds', (0, 20)),
          (season_out['SON'][1], '(e) SON, conditional mean', 'Reds', (0, 60)),
          (season_out['SON'][2], '(f) SON, freq.-weighted mean', 'Reds', (0, 20)),
          (season_out['SON'][0], '(g) SON, plume days', 'viridis', (0, 400)),
          (am_g, '(h) 2020, WRF-Chem Amazon fires', 'Reds', (0, 40))]
for ax, (f, t, cm, (vmin, vmax)) in zip(axs.ravel(), panels):
    im = ax.pcolormesh(f.longitude, f.latitude, f.where(f > 0), cmap=cm, vmin=vmin, vmax=vmax, transform=ccrs.PlateCarree())
    ax.add_feature(cfeature.COASTLINE, lw=0.5); ax.add_feature(cfeature.BORDERS, lw=0.3)
    ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', lw=1)
    ax.set_extent([-85, -32, -56, 14]); ax.set_title(t, fontsize=14, loc='left')
    cb = plt.colorbar(im, ax=ax, orientation='horizontal', shrink=0.85, pad=0.03, aspect=25)
    cb.set_label('PM$_{2.5}$ (µg m$^{-3}$)' if 'days' not in t else 'Plume days', fontsize=13); cb.ax.tick_params(labelsize=12)
plt.savefig(R + 'Figures_paper/Plume_conditional_vs_weighted.jpg', dpi=250, bbox_inches='tight')
print('saved figure')
