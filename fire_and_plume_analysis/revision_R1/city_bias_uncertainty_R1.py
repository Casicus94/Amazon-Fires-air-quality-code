"""Reviewer 1 - uncertainty of the avoided deaths from the city-level biases of ACAG and WRF-Chem (no new simulations).

For the 8 PM2.5 cities with stations, grid cells within RADIUS km of each city are corrected with that city's
monthly normalized mean bias (NMB, 2020; validation_{ACAG,WRF}_monthly.csv, WRF after the /2 storage correction):
 (E) exposure : C' = C / (1 + NMB_ACAG)                         (ACAG is the reference exposure)
 (F) fire share f = 1 - PM_scen/PM_ref from WRF-Chem. With T = F + N and O = T/(1 + b), b = NMB_WRF:
     - bias entirely in non-fire PM:  f' = f (1 + b)
     - bias entirely in fire PM:      f' = f (1 + b) - b
     - bias proportional to both:     f' = f          (published assumption)
     f' clipped to [0, 1].
Reports avoided deaths (no-Amazon-fires, no-SA-fires) for each combination, South America total.
Output: Fire_Amazon/Figures_paper/R1_city_bias_uncertainty.csv
"""
import numpy as np, pandas as pd, xarray as xr
from scipy.interpolate import griddata

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
RADIUS = 50.0  # km

def wrf(f):
    return xr.open_dataset(R + 'WRF_Results/' + f).PM2_5_DRY.loc['2020-01-01':'2020-12-31'][0]
ref, nam, nsa = (wrf(f'PM2_5_{s}_yearmean.nc') for s in ('All_fires_active', 'No_amazon_fires', 'No_SA_fires'))
m = xr.open_dataset(R + 'Health/mort_NCD+LRI.nc')
LON, LAT = np.meshgrid(m.lon.values, m.lat.values)
pts = np.c_[ref.XLONG.values.ravel(), ref.XLAT.values.ravel()]
rg = lambda a: griddata(pts, a.values.ravel(), (LON, LAT), method='nearest')
pref = rg(ref)
fire = {'NoAm': 1 - rg(nam) / pref, 'NoSA': 1 - rg(nsa) / pref}
C, G = m.PM25.values, m.GBD_dist.values
MD = m.mort_dist.values
ok = np.isfinite(C) & np.isfinite(G) & (G > 0) & np.isfinite(MD)
cc = xr.open_dataset(R + 'Health/country_codes_lonlat.nc')['UNSD'].values
pop = xr.open_dataset(R + 'Health/SEDAC_2020_lonlat_ncregrid.nc')['pop'].values
inSA = ok & np.isin(cc, [32, 68, 76, 152, 170, 218, 254, 328, 591, 600, 604, 740, 858, 862])

# empirical FUSION AF(C) (see health_sensitivity_R1.py)
bins = np.arange(0, np.nanmax(C) + 0.5, 0.25)
af = np.where(ok, MD / np.where(G > 0, G, np.nan), np.nan)
idx = np.digitize(C[ok], bins)
med = pd.Series(af[ok]).groupby(idx).median()
xa = bins[med.index.values - 1] + 0.125; ya = np.maximum.accumulate(med.values)
AF = lambda c: np.interp(c, np.r_[0, xa], np.r_[0, ya])

coords = pd.read_csv(R + 'Station_data/CiudadesLL.csv').set_index('Ciudad')
wb = pd.read_csv(R + 'Figures_paper/validation_WRF_monthly.csv', index_col=0)['NMB'] / 100
ab = pd.read_csv(R + 'Figures_paper/validation_ACAG_monthly.csv', index_col=0)['NMB'] / 100
key = {'Bogotá - Col': 'Bogota', 'Cayenne- Guy': 'Guyana', 'Lima - Per': 'Lima', 'Montevideo - Uru': 'Montevideo',
       'Quito - Ecu': 'Quito', 'Santiago - Chi': 'Santiago', 'São Paulo - Bra': 'SaoPaulo', 'Vitória - Bra': 'Vitoria'}

bW = np.zeros_like(C); bA = np.zeros_like(C); city_mask = np.zeros(C.shape, bool)
for lab, city in key.items():
    la, lo = coords.loc[city, 'Latitud'], coords.loc[city, 'Longitud']
    d = 6371 * np.sqrt((np.deg2rad(LAT - la)) ** 2 + (np.cos(np.deg2rad(la)) * np.deg2rad(LON - lo)) ** 2)
    k = d <= RADIUS
    bW[k] = wb[lab]; bA[k] = ab[lab]; city_mask |= k

def avoided(scen, exposure, frac_mode):
    Cx = C / (1 + bA) if exposure else C
    f = fire[scen]
    if frac_mode == 'nonfire': f = f * (1 + bW)
    elif frac_mode == 'fire':  f = f * (1 + bW) - bW
    f = np.clip(f, 0, 1)
    base = G * AF(Cx)
    return float(np.nansum(np.where(inSA, base * f, 0)))

rows = []
for scen in ('NoAm', 'NoSA'):
    for exposure in (False, True):
        for mode in ('proportional', 'nonfire', 'fire'):
            rows.append((scen, 'ACAG bias-corrected' if exposure else 'ACAG as is', mode, avoided(scen, exposure, mode)))
df = pd.DataFrame(rows, columns=['scenario', 'exposure', 'WRF bias assumption', 'avoided_deaths'])
for scen in ('NoAm', 'NoSA'):
    s = df[df.scenario == scen].avoided_deaths
    ref0 = df[(df.scenario == scen) & (df.exposure == 'ACAG as is') & (df['WRF bias assumption'] == 'proportional')].avoided_deaths.iloc[0]
    print(f'{scen}: reference {ref0:.0f}, range {s.min():.0f}-{s.max():.0f} ({100*(s.min()/ref0-1):+.0f}% to {100*(s.max()/ref0-1):+.0f}%)')
share_pop = np.nansum(np.where(inSA & city_mask, pop, 0)) / np.nansum(np.where(inSA, pop, 0))
share_av = np.nansum(np.where(inSA & city_mask, MD * fire['NoAm'], 0)) / np.nansum(np.where(inSA, MD * fire['NoAm'], 0))
print(f'cells within {RADIUS:.0f} km of the 8 cities: {share_pop:.1%} of SA population, {share_av:.1%} of Amazon-fire avoided deaths')
pd.set_option('display.width', 200); print(df.round(0))
df.to_csv(R + 'Figures_paper/R1_city_bias_uncertainty.csv', index=False)
