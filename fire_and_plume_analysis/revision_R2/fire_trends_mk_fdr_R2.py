"""R2 major comment 9: trends of VIIRS fire detections 2013-2023 (new Fig. 9).
Changes with respect to the discussion version (Tendencies_fires_from_csv.ipynb):
  * only VIIRS detections of type 0 (presumed vegetation fire; FIRMS Readme), as in Sect. 2.1. The discussion
    version used all types, so static land sources (type 2: e.g. smelters and power plants in northern Chile),
    volcanoes (type 1) and offshore sources (type 3) entered the per-hexagon trends;
  * per hexagon: Mann-Kendall test (Kendall's tau of the annual counts against time) and Sen's slope, instead of
    the least-squares slope and t-test;
  * field significance: Benjamini-Hochberg false discovery rate over all tested hexagons, alpha_FDR = 0.10, which
    corresponds to a global level of about 0.05 for spatially correlated fields (Wilks, 2016);
  * map over all of South America (as in the discussion version) with the biogeographic Amazon outlined; the FDR is
    applied over all tested South American hexagons; hexagons with fewer than 10 detections per year on average are
    not tested (grey); counts are reported for South America and for the hexagons inside the Amazon;
  * two non-vegetated regions are excluded (not drawn): the Atacama Desert and arid Andes (17-32 S, west of 68 W),
    where the type-0 detections are almost only daytime, low-FRP detections that increase every year without a
    fire season (mines, smelters, industrial sites), and the Neuquen basin oil and gas field (37.5-38.5 S,
    68-69.5 W), where 82% of the detections are night-time with a median FRP of 1.2 MW (gas flares);
  * national totals: Sen slope and Mann-Kendall p value, as for the hexagons (8 Dec 2026: the panels b-i drew the
    least-squares line before; the least-squares slope is still written to the CSV).
Outputs (Figures_paper/): Trend_fires_countries_R2.jpg, R2_fire_trends_country.csv, R2_fire_trends_hex.csv,
                          R2_fire_trends_summary.txt
"""
import numpy as np, pandas as pd, geopandas as gpd, scipy.stats as stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.gridspec as gridspec
from matplotlib.ticker import ScalarFormatter
import cartopy.crs as ccrs, cartopy.feature as cfeature, cartopy.io.shapereader as shpreader
from scipy.spatial import cKDTree

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
OUT = R + 'Figures_paper/'
fire_all = pd.read_csv(R + 'Fires_south_america/fire_archive_SV-C2_508148.csv',
                       usecols=['latitude', 'longitude', 'acq_date', 'type']).dropna()
fire_all['type'] = pd.to_numeric(fire_all['type'], errors='coerce')   # read as text in some chunks
fire_all = fire_all.dropna(subset=['type'])
fire_all['year'] = pd.to_datetime(fire_all.acq_date).dt.year
YEARS = np.arange(2013, 2024)
amazon = gpd.read_file(R + 'Amazonas.shp').to_crs('EPSG:4326').dissolve()
log = []


def mk(y):
    """Mann-Kendall test = Kendall's tau of the series against time (ties corrected); Sen's slope."""
    tau, p = stats.kendalltau(YEARS, y)
    sen = stats.theilslopes(y, YEARS)[0]
    return tau, (p if np.isfinite(p) else 1.0), sen


def bh(p, q):
    """Benjamini-Hochberg: boolean array of discoveries at FDR level q."""
    p = np.asarray(p); n = p.size; o = np.argsort(p)
    thr = q * np.arange(1, n + 1) / n
    ok = p[o] <= thr
    k = np.where(ok)[0].max() + 1 if ok.any() else 0
    out = np.zeros(n, bool); out[o[:k]] = True
    return out


# ---------------- national totals inside the Amazon
countries = gpd.read_file(shpreader.natural_earth(resolution='10m', category='cultural', name='admin_0_countries'))
countries = countries.to_crs('EPSG:4326')
keep = ['Bolivia', 'Brazil', 'Colombia', 'Ecuador', 'Guyana', 'Peru', 'Suriname', 'Venezuela']
ca = gpd.overlay(countries[countries.ADMIN.isin(keep)], amazon, how='intersection')[['ADMIN', 'geometry']]
ca = ca.rename(columns={'ADMIN': 'country'})
xmin, ymin, xmax, ymax = ca.total_bounds
sub = fire_all[fire_all.longitude.between(xmin, xmax) & fire_all.latitude.between(ymin, ymax)]
g = gpd.GeoDataFrame(sub[['year', 'type']], geometry=gpd.points_from_xy(sub.longitude, sub.latitude), crs='EPSG:4326')
j = gpd.sjoin(g, ca, how='inner', predicate='within')
rows = []
for label, sel in [('type0', j['type'] == 0), ('all_types', j['type'] >= 0)]:
    wide = j[sel].groupby(['country', 'year']).size().unstack('country').reindex(YEARS).fillna(0)
    for c in keep:
        y = wide[c].values.astype(float)
        lr = stats.linregress(YEARS, y)
        tau, p_mk, sen = mk(y)
        rows.append(dict(selection=label, country=c, ols_slope=lr.slope, ols_p=lr.pvalue, mk_tau=tau, mk_p=p_mk,
                         sen_slope=sen, mean_annual=y.mean(), share_type0=np.nan))
    if label == 'type0':
        wide0 = wide
cty = pd.DataFrame(rows)
tot = j.groupby('country').size(); t0 = j[j['type'] == 0].groupby('country').size()
cty.loc[cty.selection == 'type0', 'share_type0'] = cty.loc[cty.selection == 'type0', 'country'].map(t0 / tot).values
cty.to_csv(OUT + 'R2_fire_trends_country.csv', index=False, float_format='%.4g')
log.append(cty.round(3).to_string(index=False))

# ---------------- hexagons (same layout as the discussion version: hexbin gridsize 80 over the map extent)
X0, X1, Y0, Y1 = -82, -34.5, -53, 13
f = fire_all[fire_all.longitude.between(X0, X1) & fire_all.latitude.between(Y0, Y1)]
fig, ax = plt.subplots()
centres = ax.hexbin(f.longitude, f.latitude, gridsize=80, extent=(X0, X1, Y0, Y1), mincnt=1).get_offsets()
plt.close(fig)
tree = cKDTree(centres)


def hex_counts(df):
    hid = tree.query(df[['longitude', 'latitude']].to_numpy(), k=1)[1]
    c = pd.DataFrame({'hex': hid, 'year': df.year.values}).groupby(['hex', 'year']).size()
    return c.unstack('year').reindex(columns=YEARS).fillna(0)


H0 = hex_counts(f[f['type'] == 0])                     # vegetation fires
Hall = hex_counts(f)                                # all types (discussion version)
inside = gpd.GeoSeries(gpd.points_from_xy(centres[:, 0], centres[:, 1]), crs='EPSG:4326').within(amazon.geometry.iloc[0]).values


def hex_trends(H):
    out = []
    for h, y in H.iterrows():
        y = y.values.astype(float)
        lr = stats.linregress(YEARS, y)
        tau, p_mk, sen = mk(y)
        out.append(dict(hex=h, lon=centres[h, 0], lat=centres[h, 1], amazon=inside[h], mean=y.mean(),
                        ols_slope=lr.slope, ols_p=lr.pvalue, mk_p=p_mk, sen=sen))
    return pd.DataFrame(out)


old = hex_trends(Hall)                              # what the discussion version tested (all SA, all types, OLS)
new = hex_trends(H0)
atac = new.lat.between(-32, -17) & (new.lon < -68)
vaca = new.lat.between(-38.5, -37.5) & new.lon.between(-69.5, -68)
new['excluded'] = atac | vaca
new['tested'] = (new['mean'] >= 10) & ~new.excluded
new['sig_fdr'] = False
new.loc[new.tested, 'sig_fdr'] = bh(new.loc[new.tested, 'mk_p'].values, 0.10)
new.to_csv(OUT + 'R2_fire_trends_hex.csv', index=False, float_format='%.4g')

nchile = lambda d: d.lat.between(-28, -17) & d.lon.between(-72, -67)
log.append(f"Discussion version: {len(old)} hexagons, OLS p<0.05: {(old.ols_p < 0.05).sum()} "
           f"({100 * (old.ols_p < 0.05).mean():.1f}%); in northern Chile box: {(nchile(old) & (old.ols_p < 0.05)).sum()}")
ty = f[f.latitude.between(-28, -17) & f.longitude.between(-72, -67)]['type'].value_counts(normalize=True)
log.append('Northern Chile box detection types (share): ' + ty.round(3).to_dict().__repr__())
nt = new[new.tested]
log.append(f"Excluded non-vegetated hexagons: Atacama/arid Andes {atac.sum()} (with mean>=10: {(atac & (new['mean'] >= 10)).sum()}), Neuquen gas field {vaca.sum()}")
for lab, d in [('South America', nt), ('inside Amazon', nt[nt.amazon]), ('outside Amazon', nt[~nt.amazon])]:
    log.append(f"New, {lab}: tested (mean>=10 detections/yr) {len(d)}; "
               f"MK p<0.05: {(d.mk_p < 0.05).sum()} ({100 * (d.mk_p < 0.05).mean():.1f}%); "
               f"MK + BH-FDR(0.10): {d.sig_fdr.sum()} ({100 * d.sig_fdr.mean():.1f}%); "
               f"of which positive: {(d.sig_fdr & (d.sen > 0)).sum()}, negative: {(d.sig_fdr & (d.sen < 0)).sum()}")
for c, (la0, la1, lo0, lo1) in {'Bolivia lowlands': (-18, -10, -69, -58), 'S Amazon Brazil (Para/MT/RO/AM)': (-14, -3, -66, -46),
                                'Cerrado/MATOPIBA (-15..-3, -50..-41)': (-15, -3, -50, -41), 'Gran Chaco (-28..-18, -66..-57)': (-28, -18, -66, -57),
                                'Llanos Colombia/Venezuela (2..10, -74..-62)': (2, 10, -74, -62), 'Northern Chile box': (-28, -17, -72, -67)}.items():
    s = nt[nt.lat.between(la0, la1) & nt.lon.between(lo0, lo1)]
    log.append(f"  {c}: tested {len(s)}, FDR-significant {s.sig_fdr.sum()} (positive {(s.sig_fdr & (s.sen > 0)).sum()})")
open(OUT + 'R2_fire_trends_summary.txt', 'w').write('\n'.join(log))
print('\n'.join(log))

# ---------------- figure
fig = plt.figure(figsize=(12, 10), dpi=300)
gs = gridspec.GridSpec(4, 3, width_ratios=[2, 1, 1], hspace=0.22, wspace=0.25)
axm = fig.add_subplot(gs[:, 0], projection=ccrs.PlateCarree())
axm.coastlines(resolution='10m', linewidth=0.5, zorder=10)
axm.add_feature(cfeature.BORDERS, linestyle='--', linewidth=0.3, zorder=11)
low = new[~new.tested & ~new.excluded]
axm.hexbin(low.lon, low.lat, C=np.zeros(len(low)), gridsize=80, extent=(X0, X1, Y0, Y1), cmap='Greys', vmin=-1,
           vmax=4, transform=ccrs.PlateCarree(), zorder=1)   # not tested (<10 detections/yr)
hb = axm.hexbin(nt.lon, nt.lat, C=nt.sen, gridsize=80, extent=(X0, X1, Y0, Y1), cmap='RdBu_r', vmin=-300,
                vmax=300, transform=ccrs.PlateCarree(), zorder=2)
s = nt[nt.sig_fdr]
axm.scatter(s.lon, s.lat, s=3, c='k', transform=ccrs.PlateCarree(), zorder=5)
axm.add_geometries(amazon.geometry, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=1.8,
                   zorder=8)   # Amazon outline drawn above the hexagons
axm.set_extent([X0, X1, Y0, Y1])
gl = axm.gridlines(draw_labels=True, linewidth=0.3, color='grey', alpha=0.3, linestyle=':', zorder=11)  # very faint grid
gl.top_labels = False; gl.right_labels = False
axm.set_title('(a) Fire trend (per hexagon)', loc='left')
cb = plt.colorbar(hb, ax=axm, shrink=0.8, pad=0.05, orientation='horizontal', extend='both')
cb.set_label('Sen slope (fire detections yr$^{-1}$ hexagon$^{-1}$)')
cr = cty[cty.selection == 'type0'].set_index('country')
for i, c in enumerate(keep):
    ax = fig.add_subplot(gs[i // 2, i % 2 + 1])
    y = wide0[c].values
    ts = stats.theilslopes(y, YEARS)               # Sen slope and its intercept (median of y - slope*x)
    ax.bar(YEARS, y, edgecolor='k', color='lightsteelblue', linewidth=0.8, width=0.8, alpha=0.9)
    ax.plot(YEARS, ts[0] * YEARS + ts[1], color='darkcyan', ls='--', lw=1.5)
    print(c, 'Sen slope %.2f, MK p %.4f' % (ts[0], cr.loc[c, 'mk_p']))
    ax.text(0.03, 0.95, f"Sen slope = {ts[0]:,.0f} yr$^{{-1}}$\nMK p = {cr.loc[c, 'mk_p']:.3f}",
            transform=ax.transAxes, ha='left', va='top', fontsize=8,
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.9, pad=2))
    ax.set_ylim(0, 1.32 * y.max())   # head room for the annotation
    fm = ScalarFormatter(useMathText=True); fm.set_powerlimits((3, 3)); ax.yaxis.set_major_formatter(fm)
    ax.grid(True, ls=':', alpha=0.25); ax.tick_params(labelsize=8)
    ax.set_title(f"({'bcdefghi'[i]}) {c}"); ax.set_ylabel('Fire detections')
    ax.set_xticks(YEARS); ax.set_xlim(2012.4, 2023.6)
    if i < 6:
        ax.tick_params(axis='x', labelbottom=False)
    else:
        ax.tick_params(axis='x', rotation=90); ax.set_xlabel('Year', fontsize=9)
plt.savefig(OUT + 'Trend_fires_countries_R2.jpg', dpi=300, bbox_inches='tight')
print('saved figure')
