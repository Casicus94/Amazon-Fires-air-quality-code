"""R2 major comment 3 / R1 major comment 3: all plume maps of the paper as frequency-weighted means.
Uses Processed_R2/plume_fields_<var>.nc (plume_fields_freq_weighted_R2.py). Same layout and symbols as
Diagnostics_Amazon_Objects.ipynb (cells 11-13).
Outputs (Figures_paper/):
  Seas_pm2p5_freqw.jpg   new Fig. 2           Seas_pm10_freqw.jpg / Seas_tcco_freqw.jpg   new Figs. S12 / S13
  Year_<var>_freqw.jpg   new Figs. S14-S16    Composites_Full_PM_Hotspots_freqw.jpg        new Fig. S18
  Plume_conditional_vs_weighted_R2.jpg        new Fig. S17 (old Fig. 2 = conditional mean, plume days, 2020 vs WRF-Chem)
  R2_plume_maps_stats.csv                     numbers quoted in Sect. 3.2
"""
import numpy as np, pandas as pd, xarray as xr, geopandas as gpd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap
import cartopy.crs as ccrs, cartopy.feature as cfeature

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
OUT = R + 'Figures_paper/'
geoms = gpd.read_file(R + 'Amazonas.shp').geometry
coord = pd.read_csv(R + 'Station_data/CiudadesLL.csv')
coord = coord[~coord['Ciudad'].isin(['BuenosAires', 'Leticia'])]
DISPLAY = {'SaoPaulo': 'São Paulo', 'Bolivia': 'Cochabamba', 'Guyana': 'Cayenne', 'Bogota': 'Bogotá', 'Vitoria': 'Vitória'}
markers = ['o', '*', 's', 'v', '^', '>', '<', 'p', 'P', 'X', 'D', 'H', 'd']
cmap = LinearSegmentedColormap.from_list('', ['azure', 'lightblue', 'orange', 'red', 'darkred'])
F = {v: xr.open_dataset(R + f'Processed_R2/plume_fields_{v}.nc') for v in ['pm2p5', 'pm10', 'tcco']}
scale = {'pm2p5': 1, 'pm10': 1, 'tcco': 1000}           # notebook divides TCCO by 1000
label = {'pm2p5': r'PM$_{2.5}$ ($\mu$g m$^{-3}$)', 'pm10': r'PM$_{10}$ ($\mu$g m$^{-3}$)',
         'tcco': 'Total column CO (Tonnes m$^{-2}$)'}
# non-uniform levels so that the weak DJF/MAM plumes remain visible
lev_fw = {'pm2p5': np.array([0.1, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 12.5, 15, 20, 25, 30]),
          'pm10': np.array([0.1, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 15, 20, 25, 30, 40, 50]),
          'tcco': np.array([2, 5, 10, 20, 30, 40, 60, 80, 100, 125, 150, 200, 250, 300])}
from matplotlib.colors import BoundaryNorm
norm = lambda lev: BoundaryNorm(lev, 256, extend='max')

# ---------------- hotspots (Amazon only, as the grey contours of the notebook)
hs = xr.open_dataset(R + 'Hotspots_count_2013-2023_South_America_FIRMS.nc').Hotspots
la2, lo2 = np.meshgrid(hs.latitude, hs.longitude, indexing='ij')
pts = gpd.GeoDataFrame(geometry=gpd.points_from_xy(lo2.ravel(), la2.ravel()))
amask = pts.within(geoms.unary_union).values.reshape(la2.shape)
hs_seas = {s: (hs.where(hs.time.dt.season == s).sum('time') / 11).where(amask) for s in ['DJF', 'MAM', 'JJA', 'SON']}
hs_year = hs.groupby('time.year').sum('time').where(amask)
hs_mean_am = (hs.sum('time') / 11).where(amask)
hs_mean_sa = hs.sum('time') / 11


def cities(ax, legend=False):
    for k, city in enumerate(coord.Ciudad.values):
        c = coord[coord.Ciudad == city]
        ax.scatter(c.Longitud.values, c.Latitud.values, label=DISPLAY.get(city, city), marker=markers[k], s=60,
                   edgecolor='purple', facecolors='None', linewidth=1.5, zorder=3, transform=ccrs.PlateCarree())


def features(ax, extent=(-34.5, -82, -53, 13)):
    ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='forestgreen', facecolor='none', linewidth=2.0)
    ax.add_feature(cfeature.BORDERS, linewidth=0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth=0.75)
    ax.set_extent(extent)


def gl(ax, left, bottom):
    g = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, color='grey', alpha=0.3, linestyle=':', linewidth=0.3)  # very faint grid
    g.top_labels = False; g.right_labels = False
    g.left_labels = left; g.bottom_labels = bottom


# ---------------- seasonal maps: new Fig. 2, S12, S13
titles = ['(a) DJF', '(b) MAM', '(c) JJA', '(d) SON']
for var in ['pm2p5', 'pm10', 'tcco']:
    fw = F[var]['fw_season'] / scale[var]
    fig = plt.figure(figsize=(8, 12))
    gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])
    for i, s in enumerate(['DJF', 'MAM', 'JJA', 'SON']):
        ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
        t = fw.sel(season=s)
        im = ax.contourf(t.longitude, t.latitude, t.where(t > 0), transform=ccrs.PlateCarree(), cmap=cmap,
                         extend='max', levels=lev_fw[var], norm=norm(lev_fw[var]))
        h = hs_seas[s]
        c2 = ax.contour(h.longitude, h.latitude, h.where(h > 0), transform=ccrs.PlateCarree(), colors='#5B6770',
                        linewidths=0.75, levels=[100, 200, 500, 1000])
        ax.clabel(c2, fontsize=8, inline=1, fmt='%1.0f')
        cities(ax)
        if i == 0:
            ax.legend(ncol=4, bbox_to_anchor=(1.15, 1.3), loc='upper center', frameon=False, fontsize=12)
        ax.set_title(titles[i], loc='left')
        features(ax); gl(ax, i in (0, 2), i in (2, 3))
    cax = plt.subplot(gs[2, 0:])
    bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal')
    bar.set_label(label[var], fontsize=12)
    plt.savefig(OUT + f'Seas_{var}_freqw.jpg', bbox_inches='tight', dpi=300); plt.close()

# ---------------- yearly maps: new S14-S16
ytitles = [f'({c}) {y}' for c, y in zip('abcdefghijk', range(2013, 2024))]
for var in ['pm2p5', 'pm10', 'tcco']:
    fw = F[var]['fw_year'] / scale[var]
    fig = plt.figure(figsize=(9, 16))
    gs = GridSpec(5, 3, left=0.09, right=0.95, hspace=0.2, wspace=0.05, top=0.9, bottom=0.08,
                  height_ratios=[1, 1, 1, 1, 0.1])
    for i, y in enumerate(range(2013, 2024)):
        ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
        t = fw.sel(year=y)
        im = ax.contourf(t.longitude, t.latitude, t.where(t > 0), transform=ccrs.PlateCarree(), cmap=cmap,
                         extend='max', levels=lev_fw[var], norm=norm(lev_fw[var]))
        h = hs_year.sel(year=y)
        ax.contour(h.longitude, h.latitude, h.where(h > 0), transform=ccrs.PlateCarree(), colors='#5B6770',
                   linewidths=0.5, levels=[1000, 1500, 2000, 4000, 6000])
        cities(ax)
        if i == 1:
            ax.legend(ncol=5, bbox_to_anchor=(0.5, 1.38), loc='upper center', frameon=False, fontsize=10)
        ax.set_title(ytitles[i], loc='left')
        features(ax); gl(ax, i % 3 == 0, i >= 8)
    cax = plt.subplot(gs[4, 0:])
    bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal')
    bar.set_label(label[var], fontsize=12)
    plt.savefig(OUT + f'Year_{var}_freqw.jpg', bbox_inches='tight', dpi=300); plt.close()

# ---------------- new S18: 2013-2023 frequency-weighted PM2.5 / PM10 and hotspots
fig = plt.figure(figsize=(7, 12))
gs = GridSpec(5, 4, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08,
              height_ratios=[1, 0.05, 0.05, 1, 0.05])
for col, var, ttl, lev in [(0, 'pm2p5', '(a) PM$_{2.5}$', np.array([0.1, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 12])),
                           (2, 'pm10', '(b) PM$_{10}$', np.array([0.1, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 15, 20]))]:
    ax = plt.subplot(gs[0, col:col + 2], projection=ccrs.PlateCarree())
    t = F[var]['fw_all']
    im = ax.contourf(t.longitude, t.latitude, t.where(t > 0), transform=ccrs.PlateCarree(), cmap=cmap, extend='max',
                     levels=lev, norm=norm(lev))
    cities(ax)
    if col == 0:
        ax.legend(ncol=4, bbox_to_anchor=(1.05, 1.32), loc='upper center', frameon=False, fontsize=12)
    features(ax); gl(ax, col == 0, False); ax.set_title(ttl, loc='left')
    bar = plt.colorbar(im, cax=plt.subplot(gs[1, col:col + 2]), extend='max', orientation='horizontal')
    bar.set_label(r'$\mu$g m$^{-3}$', fontsize=12)
lev = np.array([1, 10, 25, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000])   # non-linear: hotspot counts are skewed
for col, h, ttl in [(0, hs_mean_am, '(c) Hotspots Amazon'), (2, hs_mean_sa, '(d) Hotspots South America')]:
    ax = plt.subplot(gs[3, col:col + 2], projection=ccrs.PlateCarree())
    im = ax.contourf(h.longitude, h.latitude, h.where(h > 0), transform=ccrs.PlateCarree(), cmap='Reds',
                     extend='max', levels=lev, norm=norm(lev))
    c2 = ax.contour(h.longitude, h.latitude, h.where(h > 0), transform=ccrs.PlateCarree(), colors='r',
                    levels=np.arange(0, 5001, 1000), linewidths=0.5)
    ax.clabel(c2, fontsize=8, inline=1, fmt='%1.0f')
    cities(ax); features(ax); gl(ax, col == 0, True); ax.set_title(ttl, loc='left')
bar = plt.colorbar(im, cax=plt.subplot(gs[4, 0:4]), extend='max', orientation='horizontal')
bar.set_label('Mean number of Hotspots', fontsize=12); bar.set_ticks(lev[::2])
plt.savefig(OUT + 'Composites_Full_PM_Hotspots_freqw.jpg', bbox_inches='tight', dpi=300); plt.close()

# ---------------- new S17: conditional mean (old Fig. 2), plume days, 2020 comparison with WRF-Chem
P = F['pm2p5']
y20_fw = P['fw_year'].sel(year=2020).where(P['days_year'].sel(year=2020) > 0)
W = R + 'WRF_Results/'
SCALE = 0.5   # same processing of the stored WRF-Chem fields as the station evaluation (Fig. S10) and Figs. 7, S9, S11
wrf = lambda f: SCALE * xr.open_dataset(W + f).PM2_5_DRY.loc['2020-01-01':'2020-12-31'][0]
ref = wrf('PM2_5_All_fires_active_yearmean.nc')
am = ref - wrf('PM2_5_No_amazon_fires_yearmean.nc')
glat, glon = P.latitude.values, P.longitude.values
lat, lon = ref.XLAT.values.ravel(), ref.XLONG.values.ravel()
ilat = np.abs(lat[:, None] - glat[None, :]).argmin(1); ilon = np.abs(lon[:, None] - glon[None, :]).argmin(1)
s_ = np.zeros((glat.size, glon.size)); c_ = np.zeros_like(s_)
np.add.at(s_, (ilat, ilon), am.values.ravel()); np.add.at(c_, (ilat, ilon), 1)
am_g = xr.DataArray(np.where(c_ > 20, s_ / np.maximum(c_, 1), np.nan), coords={'latitude': glat, 'longitude': glon},
                    dims=('latitude', 'longitude'))
all_fw = P['fw_all'].where(P['days_all'] > 0)


def pair(a, b):
    k = np.isfinite(a.values) & np.isfinite(b.values)
    return a.values[k], b.values[k]


x20, w20 = pair(y20_fw, am_g); xall, wall = pair(all_fw, am_g)
r20 = stats.pearsonr(x20, w20)[0]; rall = stats.pearsonr(xall, wall)[0]
xc, wc = pair(P['cond_year'].sel(year=2020), am_g); rc = stats.pearsonr(xc, wc)[0]
print(f'r(2020 freq-weighted, WRF Amazon) = {r20:.2f} (n={x20.size}); r(2013-2023 fw) = {rall:.2f}; '
      f'r(2020 conditional) = {rc:.2f}')

fig = plt.figure(figsize=(19, 16))
gs = GridSpec(3, 4, wspace=0.3, hspace=0.28)
for i, s in enumerate(['DJF', 'MAM', 'JJA', 'SON']):
    # non-linear levels (one colour per interval) so that the low values are resolved as well as the maxima
    for row, fld, lev, cm, lab in [(0, P['cond_season'], np.array([5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 100]), cmap, r'PM$_{2.5}$ ($\mu$g m$^{-3}$)'),
                                   (1, P['days_season'], np.array([1, 5, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500]), cmap, 'Number of plume days (2013–2023)')]:
        ax = fig.add_subplot(gs[row, i], projection=ccrs.PlateCarree())
        t = fld.sel(season=s)
        im = ax.contourf(t.longitude, t.latitude, t.where(t > 0), transform=ccrs.PlateCarree(), cmap=cm,
                         extend='max', levels=lev, norm=norm(lev))
        cities(ax); features(ax); gl(ax, i == 0, True)
        ax.set_title(f'({"abcdefgh"[row * 4 + i]}) {s}, ' + ('conditional mean' if row == 0 else 'plume days'),
                     loc='left', fontsize=13)
        if i == 3:
            cb = plt.colorbar(im, ax=ax, orientation='vertical', shrink=0.8, pad=0.03); cb.set_label(lab)
for j, (fld, ttl, lev) in enumerate([(y20_fw, '(i) Plume PM$_{2.5}$, 2020\n(CAMS, frequency-weighted)', lev_fw['pm2p5']),
                                     (am_g, '(j) Amazonian-fire PM$_{2.5}$, 2020\n(WRF-Chem)', lev_fw['pm2p5'])]):  # same levels as Fig. 2
    ax = fig.add_subplot(gs[2, j], projection=ccrs.PlateCarree())
    im = ax.contourf(fld.longitude, fld.latitude, fld.where(fld > 0), transform=ccrs.PlateCarree(), cmap=cmap,
                     extend='max', levels=lev, norm=norm(lev))
    cities(ax); features(ax); gl(ax, j == 0, True); ax.set_title(ttl, loc='left', fontsize=13)
    cb = plt.colorbar(im, ax=ax, orientation='horizontal', shrink=0.85, pad=0.06)
    cb.set_label(r'PM$_{2.5}$ ($\mu$g m$^{-3}$)')
h, l = fig.axes[0].get_legend_handles_labels()
fig.legend(h, l, ncol=9, loc='lower center', bbox_to_anchor=(0.5, 0.905), frameon=False, fontsize=13)
for j, (x, w, r, ttl, ylab) in enumerate([
        (x20, w20, r20, '(k) Plumes 2020\nvs WRF-Chem 2020', 'Plume PM$_{2.5}$ 2020, CAMS ($\\mu$g m$^{-3}$)'),
        (xall, wall, rall, '(l) Plumes, 2013–2023 mean\nvs WRF-Chem 2020',
         'Plume PM$_{2.5}$ 2013–2023 mean, CAMS ($\\mu$g m$^{-3}$)')]):
    ax = fig.add_subplot(gs[2, 2 + j])
    ax.scatter(w, x, s=6, alpha=0.5, color='firebrick')
    ax.set_xlabel(r'Amazonian-fire PM$_{2.5}$ 2020, WRF-Chem ($\mu$g m$^{-3}$)')
    ax.set_ylabel(ylab)
    ax.set_title(ttl, loc='left', fontsize=13)
    ax.text(0.04, 0.95, f'r = {r:.2f}', transform=ax.transAxes, va='top', fontsize=13,
            bbox=dict(facecolor='white', edgecolor='0.6', boxstyle='round,pad=0.3'))
    ax.grid(alpha=0.3)
plt.savefig(OUT + 'Plume_conditional_vs_weighted_R2.jpg', dpi=250, bbox_inches='tight'); plt.close()

# ---------------- numbers for Sect. 3.2
rows = []
for var in ['pm2p5', 'pm10']:
    for s in ['DJF', 'MAM', 'JJA', 'SON']:
        t = F[var]['fw_season'].sel(season=s)
        am_in = t.where(xr.DataArray(amask, coords=t.coords)).max()
        rows.append((var, 'fw_season_max', s, float(t.max()), float(t.quantile(0.99)), float(am_in)))
    for y in range(2013, 2024):
        t = F[var]['fw_year'].sel(year=y)
        # southernmost latitude where the yearly freq-weighted plume PM exceeds 1 ug m-3
        lat_ok = t.latitude.where((t > 1).any('longitude'), drop=True)
        rows.append((var, 'fw_year_max_and_southmost_lat_gt1', y, float(t.max()), float(lat_ok.min()),
                     float(t.where(t == t.max(), drop=True).latitude.values[0])))
for name, (la, lo) in {'Cordoba': (-31.4, -64.2), 'Buenos Aires': (-34.6, -58.4), 'Sao Paulo': (-23.55, -46.63)}.items():
    for s in ['JJA', 'SON']:
        p = dict(latitude=la, longitude=lo, method='nearest')
        rows.append(('pm2p5', f'cell_{name}', s, float(P['cond_season'].sel(season=s).sel(**p)),
                     float(P['fw_season'].sel(season=s).sel(**p)), float(P['days_season'].sel(season=s).sel(**p))))
rows.append(('pm2p5', 'spatial_r_WRF_Amazon', '2020 fw / 2013-2023 fw / 2020 cond', r20, rall, rc))
df = pd.DataFrame(rows, columns=['var', 'kind', 'key', 'v1', 'v2', 'v3'])
df.to_csv(OUT + 'R2_plume_maps_stats.csv', index=False)
pd.set_option('display.width', 200); print(df.round(2).to_string())
