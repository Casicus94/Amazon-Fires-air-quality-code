"""Reviewer 1 (ACP revision) - sensitivity tests of the fire-attributable mortality, without new simulations.

The published scenario mortality (Table 1) = baseline mortality x (PM_scenario / PM_reference) from WRF-Chem,
applied grid cell by grid cell (verified here: reproduces Table 1). Baseline mortality = GBD deaths x AF(C),
with C = ACAG 2020 annual-mean PM2.5 (variable PM25 in mort_NCD+LRI.nc) and AF from FUSION.

Tests
 (A) Non-linear ("subtraction") alternative: M_scen = GBD_dist * AF(C * r), r = PM_scen/PM_ref (WRF),
     with AF(C) recovered empirically from the file (AF = mort_dist / GBD_dist is a tight function of C).
 (B) COVID-19 / exposure: urban exposure 5, 10, 20 % higher than ACAG 2020 (i.e. undoing a possible lockdown
     reduction), for cells with population density > 1500 km-2; fire fraction r unchanged.
 (C) Baseline deaths: attributable deaths scale linearly with GBD baseline deaths (reported, not computed).
 (D) Representativeness of 2020: scaling of the Amazon-fire deaths with annual Amazon hotspot totals
     (R1_hotspot_stats_annual.csv from hotspot_stats_R1.py). Crude, assumes fire PM ~ hotspots.
Output: Fire_Amazon/Figures_paper/R1_health_sensitivity.csv (+ printout)
"""
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import griddata

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
W = R + 'WRF_Results/'

def wrf(f):
    return xr.open_dataset(W + f).PM2_5_DRY.loc['2020-01-01':'2020-12-31'][0]

ref, nam, nsa = (wrf(f'PM2_5_{s}_yearmean.nc') for s in ('All_fires_active', 'No_amazon_fires', 'No_SA_fires'))
m = xr.open_dataset(R + 'Health/mort_NCD+LRI.nc')
LON, LAT = np.meshgrid(m.lon.values, m.lat.values)
pts = np.c_[ref.XLONG.values.ravel(), ref.XLAT.values.ravel()]
rg = lambda a: griddata(pts, a.values.ravel(), (LON, LAT), method='nearest')
pref = rg(ref)
r = {'NoAm': rg(nam) / pref, 'NoSA': rg(nsa) / pref}

C = m.PM25.values
G = m.GBD_dist.values
MD = {'c': m.mort_dist.values, 'lo': m.mort_dist_min.values, 'hi': m.mort_dist_max.values}
pop = xr.open_dataset(R + 'Health/SEDAC_2020_lonlat_ncregrid.nc')['pop'].values
cc = xr.open_dataset(R + 'Health/country_codes_lonlat.nc')['UNSD'].values
ok = np.isfinite(C) & np.isfinite(G) & (G > 0) & np.isfinite(MD['c'])

# empirical AF(C) curves (central, lower, upper), 0.25 ug m-3 bins, monotone
bins = np.arange(0, np.nanmax(C) + 0.5, 0.25)
def af_curve(md):
    af = np.where(ok, md / np.where(G > 0, G, np.nan), np.nan)
    idx = np.digitize(C[ok], bins)
    med = pd.Series(af[ok]).groupby(idx).median()
    x = bins[med.index.values - 1] + 0.125
    y = np.maximum.accumulate(med.values)
    return lambda c: np.interp(c, np.r_[0, x], np.r_[0, y])
AF = {k: af_curve(v) for k, v in MD.items()}

# South-American countries in Table 1 (UNSD codes)
SA = {32: 'Argentina', 68: 'Bolivia', 76: 'Brazil', 152: 'Chile', 170: 'Colombia', 218: 'Ecuador',
      254: 'French Guiana', 328: 'Guyana', 591: 'Panama', 600: 'Paraguay', 604: 'Peru', 740: 'Suriname',
      858: 'Uruguay', 862: 'Venezuela'}
inSA = ok & np.isin(cc, list(SA))

def tot(x, msk=inSA):
    return float(np.nansum(np.where(msk, x, 0)))

rows = []
# reproduction checks
rows.append(('check', 'baseline from file', tot(MD['c']), tot(MD['lo']), tot(MD['hi'])))
rows.append(('check', 'baseline from empirical AF', tot(G * AF['c'](C)), tot(G * AF['lo'](C)), tot(G * AF['hi'](C))))
for s in ('NoAm', 'NoSA'):
    lin = [tot(MD[k] * r[s]) for k in ('c', 'lo', 'hi')]
    sub = [tot(G * AF[k](C * r[s])) for k in ('c', 'lo', 'hi')]
    base = [tot(MD[k]) for k in ('c', 'lo', 'hi')]
    rows.append((s, 'scenario, linear (published)', *lin))
    rows.append((s, 'scenario, subtraction (non-linear)', *sub))
    rows.append((s, 'avoided, linear (published)', *[b - x for b, x in zip(base, lin)]))
    rows.append((s, 'avoided, subtraction (non-linear)', *[b - x for b, x in zip(base, sub)]))

# (B) urban exposure +5/10/20 % (undo possible lockdown reduction); same fire fraction r
area = (111.32 ** 2) * np.abs(np.gradient(m.lat.values)).mean() * np.abs(np.gradient(m.lon.values)).mean() \
       * np.cos(np.deg2rad(LAT))
urban = (pop / area) > 1500
for f in (1.05, 1.10, 1.20):
    Cu = np.where(urban, C * f, C)
    base = tot(G * AF['c'](Cu))
    for s in ('NoAm', 'NoSA'):
        rows.append((s, f'avoided, linear, urban exposure x{f:.2f}', base - tot(G * AF['c'](Cu) * r[s]), np.nan, np.nan))
    rows.append(('base', f'baseline, urban exposure x{f:.2f}', base, np.nan, np.nan))

df = pd.DataFrame(rows, columns=['scenario', 'quantity', 'central', 'lower', 'upper'])

# per-country avoided deaths (Amazon), linear vs subtraction
pc = []
for code, name in SA.items():
    msk = inSA & (cc == code)
    b = tot(MD['c'], msk)
    pc.append((name, b, b - tot(MD['c'] * r['NoAm'], msk), b - tot(G * AF['c'](C * r['NoAm']), msk),
               float(urban[msk].sum())))
pcd = pd.DataFrame(pc, columns=['country', 'baseline', 'avoided_NoAm_linear', 'avoided_NoAm_subtraction',
                                'urban_cells'])

# (D) representativeness of 2020 (hotspot scaling)
try:
    yr = pd.read_csv(R + 'Figures_paper/R1_hotspot_stats_annual.csv', index_col=0)
    av = df[(df.scenario == 'NoAm') & (df.quantity == 'avoided, linear (published)')].central.iloc[0]
    yr['avoided_NoAm_scaled'] = av * yr.inside_rel_2020
    print(yr[['inside_amazon', 'inside_rel_2020', 'avoided_NoAm_scaled']].round(0))
    print('2013-2023 mean of scaled avoided deaths: %.0f' % yr.avoided_NoAm_scaled.mean())
except FileNotFoundError:
    pass

pd.set_option('display.width', 200)
print(df.round(0)); print(pcd.round(0))
print('urban cells (>1500 km-2):', int(urban[inSA].sum()), ' urban share of SA population: %.2f' %
      (np.nansum(np.where(inSA & urban, pop, 0)) / np.nansum(np.where(inSA, pop, 0))))
df.to_csv(R + 'Figures_paper/R1_health_sensitivity.csv', index=False)
pcd.to_csv(R + 'Figures_paper/R1_health_sensitivity_by_country.csv', index=False)
