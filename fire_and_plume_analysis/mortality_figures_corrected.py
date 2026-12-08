"""Corrected mortality figures: main Fig. 7 (PM25_and_Mortality_2x3.jpg) and SI per-capita map.

Uses the CORRECTED mort_NCD+LRI.nc (from Health_data_scripts_from_Brendan, 18 Aug 2026):
the earlier file gave ~100x too high baseline mortality for small overseas territories
(French Guiana ~5,400 deaths/100k instead of ~60).

Country masks use the UNSD variable of country_codes_lonlat.nc and UNSDCODE of
countries_list.txt (via MPIC_tools.read_country_list), NOT GBD: GBD gives all French
territories the same code (80), which merged French Guiana with Martinique, and the Dutch
Caribbean islands under one 'Netherlands' code.

A residual plausibility guard (>300 deaths/100k with >=500 people in the cell) removes
only a few cells at the domain edge (Costa Rica sliver).
Outputs (Figures_paper): PM25_and_Mortality_2x3.jpg, SI_mortality_per_capita.jpg,
                         mortality_corrected_by_country.csv
R2 (8 Dec 2026): the per-capita values (SI map, Fig. S28) divide by the 2020 national population of the UN World
Population Prospects 2024 (Population_WPP2024/), as Table 1; the regridded SEDAC grid overcounts some countries
(e.g. Colombia 63.2 vs 50.6 M) and is used only to distribute the deaths and as weights within each country.
"""
import sys
sys.path.insert(0, '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Scripts')
import matplotlib; matplotlib.use('Agg')
import numpy as np, pandas as pd, xarray as xr, geopandas as gpd
import matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap
import cartopy.crs as ccrs, cartopy.feature as cfeature
from MPIC_tools import read_country_list

path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
out_dir = f'{path}Figures_paper/'
geoms = gpd.read_file(f'{path}Amazonas.shp').geometry

SCALE = 0.5   # same processing of the stored WRF-Chem fields as in the station evaluation (Fig. S10) and Figs. S9, S11
def fix_wrf(ds):
    wrf = SCALE * ds.PM2_5_DRY.loc['2020-01-01':'2020-12-31']
    fixed = wrf.rename({"XTIME": "time", "south_north": "lat", "west_east": "lon"})
    return fixed.assign_coords({"lat": (("lat", "lon"), wrf["XLAT"].values),
                                "lon": (("lat", "lon"), wrf["XLONG"].values)})
wd = f'{path}WRF_Results/'
f_act = fix_wrf(xr.open_dataset(f'{wd}PM2_5_All_fires_active_yearmean.nc'))
nf_ama = fix_wrf(xr.open_dataset(f'{wd}PM2_5_No_amazon_fires_yearmean.nc'))
nf_sa = fix_wrf(xr.open_dataset(f'{wd}PM2_5_No_SA_fires_yearmean.nc'))

mortality_dataset = xr.open_dataset(f'{path}Health/mort_NCD+LRI.nc')
mort_dist = mortality_dataset['mort_dist']
pop = xr.open_dataset(f'{path}Health/SEDAC_2020_lonlat_ncregrid.nc')['pop']
codes = xr.open_dataset(f'{path}Health/country_codes_lonlat.nc')['UNSD']
names, ids = read_country_list(f'{path}Health/countries_list.txt')   # UNSD codes
names = [n.strip() for n in names]
WPP = pd.read_csv(f'{path}Population_WPP2024/WPP2024_population_2020_study_countries.csv').set_index('LocID').PopTotal.to_dict()

qa_bad = (xr.where(pop > 0, 100000 * mort_dist / pop, 0) > 300) & (pop >= 500)
mort_qa = mort_dist.where(~qa_bad)

mort_ave = xr.full_like(mort_dist, np.nan)       # country total, broadcast (panel e)
mort_pw = xr.full_like(mort_dist, np.nan)        # population-weighted (panel f)
mort_pc = xr.full_like(mort_dist, np.nan)        # deaths per 100,000 (SI map)
rows = []
for name, cid in zip(names, ids):
    m = (codes == cid) & (~qa_bad)
    tp = float((pop * m).sum())
    if cid == 0 or int(m.sum()) == 0 or tp <= 0:
        continue
    td = float((mort_qa * m).sum())
    pw = float((mort_qa * pop * m).sum() / tp)
    pop_nat = WPP.get(int(cid), tp)                 # UN WPP 2024 national population where available
    pc = 100000 * td / pop_nat
    mort_ave = xr.where(m, td, mort_ave); mort_pw = xr.where(m, pw, mort_pw)
    if tp >= 100000:
        mort_pc = xr.where(m, pc, mort_pc)
        rows.append((name, int(cid), td, pop_nat, pc, pw))
df = pd.DataFrame(rows, columns=['country', 'UNSD', 'attributable_deaths', 'population', 'deaths_per_100k', 'pop_weighted_mortality'])
df = df.sort_values('pop_weighted_mortality', ascending=False).reset_index(drop=True)
print(df.to_string(index=False)); df.to_csv(f'{out_dir}mortality_corrected_by_country.csv', index=False)

proj = ccrs.PlateCarree()
cmap_pm = LinearSegmentedColormap.from_list('', ['lightblue', 'orange', 'red', 'darkred'])
cmap_h = LinearSegmentedColormap.from_list('', ['white', 'red', 'darkred'])
cmap = plt.cm.gist_heat.reversed()
lv_g = [0, 1, 10, 50, 100, 500, 1000]
lv_c = [0, 100, 500, 1000, 2500, 5000, 7500, 10000, 25000, 50000, 75000, 100000]
lv_p = [0, 10, 25, 50, 75, 100, 250, 500, 750, 1000, 1500, 2000]
nrm = lambda lv: mpl.colors.BoundaryNorm(lv, 225)
lon, lat = mortality_dataset['lon'][:], mortality_dataset['lat'][:]

fig = plt.figure(figsize=(14, 10))
gs = GridSpec(2, 3, figure=fig, left=0.05, right=0.95, bottom=0.08, top=0.93, hspace=0.15, wspace=0.12)
ax = [fig.add_subplot(gs[r, c], projection=proj) for r in (0, 1) for c in (0, 1, 2)]
kw = dict(transform=proj, x="XLONG", y="XLAT", extend='max', add_colorbar=False)
# non-linear levels, one colour per interval, so that both the low values away from the fires and the maxima are
# resolved (land: reference median 8, p90 19, p99 33; contributions median 1-3, p90 12-14, p99 28-30 ug m-3)
lv_ref = [0, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50]
lv_fire = [0, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 40]
im1 = f_act[0].plot(ax=ax[0], levels=lv_ref, cmap=cmap_pm, **kw)
im2 = (f_act[0] - nf_ama[0]).plot(ax=ax[1], levels=lv_fire, cmap=cmap_h, **kw)
im3 = (f_act[0] - nf_sa[0]).plot(ax=ax[2], levels=lv_fire, cmap=cmap_h, **kw)
for a in ax[:3]:
    a.add_feature(cfeature.OCEAN, facecolor='w', zorder=1)   # sea-salt PM over the ocean is not discussed
cf4 = ax[3].contourf(lon, lat, mort_qa, norm=nrm(lv_g), levels=lv_g, cmap=cmap, transform=proj, extend='max')
cf5 = ax[4].contourf(lon, lat, mort_ave, norm=nrm(lv_c), levels=lv_c, cmap=cmap, transform=proj, extend='max')
cf6 = ax[5].contourf(lon, lat, mort_pw, norm=nrm(lv_p), levels=lv_p, cmap=cmap, transform=proj, extend='max')
for a in ax:
    a.add_feature(cfeature.COASTLINE, alpha=0.7); a.add_feature(cfeature.BORDERS, alpha=0.7)
    a.add_feature(cfeature.STATES, alpha=0.3)
    a.add_geometries(geoms, proj, edgecolor='darkcyan', facecolor='none', linewidth=1.5)
    gl = a.gridlines(draw_labels=True, linewidth=0.3, color='grey', linestyle=':', alpha=0.3)   # very faint grid
    gl.top_labels = False; gl.right_labels = False
    gl.xlabel_style = {'size': 10}; gl.ylabel_style = {'size': 10}
for a, t in zip(ax, ['(a) PM$_{2.5}$ Annual Mean (2020)', '(b) Contribution from Amazonian Fires',
                     '(c) Contribution from South American Fires', '(d) PM$_{2.5}$-Attributable Mortality',
                     '(e) Country-average Mortality', '(f) Population-weighted Mortality']):
    a.set_title(t, fontsize=14)
for a, im, lab in zip(ax, [im1, im2, im3, cf4, cf5, cf6],
                      [r'PM$_{2.5}$ ($\mu$g m$^{-3}$)'] * 3 + ['Mortality', 'Mortality', 'Population-weighted Mortality']):
    cb = fig.colorbar(im, ax=a, shrink=0.8, pad=0.03); cb.set_label(lab, fontsize=12); cb.ax.tick_params(labelsize=11)
plt.savefig(f'{out_dir}PM25_and_Mortality_2x3.jpg', dpi=300, bbox_inches='tight'); plt.close(fig)

lv = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90]
fig2 = plt.figure(figsize=(7, 8)); a = plt.subplot(1, 1, 1, projection=proj)
cf = a.contourf(lon, lat, mort_pc, norm=nrm(lv), levels=lv, cmap=cmap, transform=proj, extend='max')
a.add_feature(cfeature.COASTLINE, alpha=0.6); a.add_feature(cfeature.BORDERS, alpha=0.6, linewidth=1)
a.add_geometries(geoms, proj, edgecolor='darkcyan', facecolor='none', linewidth=1.5)
gl = a.gridlines(draw_labels=True, linewidth=0.3, color='grey', linestyle=':', alpha=0.3); gl.top_labels = False; gl.right_labels = False
a.set_title('PM$_{2.5}$-attributable mortality per capita', fontsize=13)
cb = fig2.colorbar(cf, ax=a, shrink=0.8, pad=0.05, orientation='horizontal'); cb.set_label('Deaths per 100,000 population (2020)', fontsize=11)
plt.savefig(f'{out_dir}SI_mortality_per_capita.jpg', dpi=300, bbox_inches='tight')
print('saved figures to', out_dir)
