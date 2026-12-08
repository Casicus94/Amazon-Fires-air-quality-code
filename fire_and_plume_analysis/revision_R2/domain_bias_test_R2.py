"""Test 4 extended to the whole domain (2026-12-08, last check before resubmission).
Reviewers can argue that a biased WRF-Chem PM2.5 near the fire regions, where most avoided deaths occur, makes the
simulated fire share too high or too low there (no surface observations are available there). Test 4 corrected only the cells
within 50 km of the 8 cities. Here every grid cell is corrected with the local annual WRF-Chem bias against ACAG,
b = WRF / ACAG - 1 (WRF-Chem values processed as in the station evaluation of Fig. S10 and in Figs. S9/S11, wrf_vs_acag_maps_R2.py),
with the same two extremes as Test 4:
  bias entirely in the non-fire PM2.5: f' = f (1 + b)
  bias entirely in the fire PM2.5:     f' = f (1 + b) - b
f' clipped to [0, 1]; exposure = ACAG (unchanged). Also a version that corrects only where WRF-Chem overestimates
(b > 0) and leaves the cells with b < 0 unchanged, and the population-weighted bias for reference.
Output: Figures_paper/R2_domain_bias_test.csv"""
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import griddata

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
SCALE = 0.5   # same processing of the stored WRF-Chem PM2.5 as in the model evaluation (validation script)


def wrf(f):
    return xr.open_dataset(R + 'WRF_Results/' + f).PM2_5_DRY.loc['2020-01-01':'2020-12-31'][0]


ref, nam, nsa = (wrf(f'PM2_5_{s}_yearmean.nc') for s in ('All_fires_active', 'No_amazon_fires', 'No_SA_fires'))
m = xr.open_dataset(R + 'Health/mort_NCD+LRI.nc')
LON, LAT = np.meshgrid(m.lon.values, m.lat.values)
pts = np.c_[ref.XLONG.values.ravel(), ref.XLAT.values.ravel()]
rg = lambda a: griddata(pts, a.values.ravel(), (LON, LAT), method='nearest')
pref = rg(ref)
fire = {'NoAm': 1 - rg(nam) / pref, 'NoSA': 1 - rg(nsa) / pref}
C, G, MD = m.PM25.values, m.GBD_dist.values, m.mort_dist.values
ok = np.isfinite(C) & np.isfinite(G) & (G > 0) & np.isfinite(MD) & (C > 0)
cc = xr.open_dataset(R + 'Health/country_codes_lonlat.nc')['UNSD'].values
pop = xr.open_dataset(R + 'Health/SEDAC_2020_lonlat_ncregrid.nc')['pop'].values
inSA = ok & np.isin(cc, [32, 68, 76, 152, 170, 218, 254, 328, 591, 600, 604, 740, 858, 862])

b = SCALE * pref / np.where(C > 0, C, np.nan) - 1          # local annual WRF-Chem bias against ACAG
b = np.where(inSA, b, 0.0)

# empirical FUSION AF(C), as in city_bias_uncertainty_R1.py
bins = np.arange(0, np.nanmax(C) + 0.5, 0.25)
af = np.where(ok, MD / np.where(G > 0, G, np.nan), np.nan)
idx = np.digitize(C[ok], bins)
med = pd.Series(af[ok]).groupby(idx).median()
xa = bins[med.index.values - 1] + 0.125; ya = np.maximum.accumulate(med.values)
AF = lambda c: np.interp(c, np.r_[0, xa], np.r_[0, ya])
base = G * AF(C)


def avoided(scen, mode, only_over=False):
    f = fire[scen].copy()
    bb = np.where(b > 0, b, 0.0) if only_over else b
    if mode == 'nonfire':
        f = f * (1 + bb)
    elif mode == 'fire':
        f = f * (1 + bb) - bb
    f = np.clip(f, 0, 1)
    return float(np.nansum(np.where(inSA, base * f, 0)))


rows = []
for scen in ('NoAm', 'NoSA'):
    r0 = avoided(scen, 'proportional')
    for mode in ('proportional', 'nonfire', 'fire'):
        for only in (False, True):
            v = avoided(scen, mode, only)
            rows.append((scen, mode, 'only b>0' if only else 'all cells', v, 100 * (v / r0 - 1)))
df = pd.DataFrame(rows, columns=['scenario', 'WRF bias assumption', 'cells corrected', 'avoided_deaths', 'change_pct'])
pd.set_option('display.width', 200)
print(df.round(1))

# where the Amazon-fire deaths occur and the bias there
w = np.where(inSA, base * np.clip(fire['NoAm'], 0, 1), 0)
wp = np.where(inSA, pop, 0)
print('bias weighted by Amazon-fire avoided deaths: median %.2f, mean %.2f' %
      (np.median(np.repeat(b[w > 0], 1)), np.nansum(b * w) / np.nansum(w)))
print('population-weighted bias over South America: %.2f' % (np.nansum(b * wp) / np.nansum(wp)))
for q in (0.25, 0.5, 0.75):
    s = np.argsort(b[w > 0]); cw = np.cumsum(w[w > 0][s]) / w.sum()
    print(f'death-weighted quantile {q}: b = {b[w > 0][s][np.searchsorted(cw, q)]:.2f}')
frac_over = np.nansum(np.where(b > 1, w, 0)) / np.nansum(w)
print('share of Amazon-fire avoided deaths in cells with b > 100%%: %.0f%%' % (100 * frac_over))
df.to_csv(R + 'Figures_paper/R2_domain_bias_test.csv', index=False)
