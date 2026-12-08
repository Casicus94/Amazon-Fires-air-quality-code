"""R2 major comment 6: WRF-Chem (2020) PM2.5 added by Amazonian and by all South American fires AT THE CITIES,
same fields as Fig. 7b,c (annual mean) and Figs. S26-S27 (monthly means), nearest WRF grid cell to the city
reference point (CiudadesLL.csv). PM10 for Cochabamba. Output: Figures_paper/R2_wrf_city_fire_contribution.csv
WRF-Chem values processed as in the station evaluation (Fig. S10) and Figs. 7, S9, S11, S26-S27 (SCALE)."""
import numpy as np, pandas as pd, xarray as xr
R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
W = R + 'WRF_Results/'
co = pd.read_csv(R + 'Station_data/CiudadesLL.csv')
co = co[~co.Ciudad.isin(['BuenosAires', 'Leticia'])]
SCALE = 0.5   # same processing of the stored WRF-Chem fields as in the station evaluation
rows = []
for var, vname in [('PM2_5', 'PM2_5_DRY'), ('PM10', 'PM10')]:
    def load(s, per):
        d = xr.open_dataset(W + f'{var}_{s}_{per}mean.nc')
        v = d[vname] if vname in d else d[list(d.data_vars)[-1]]
        v = v.sel(XTIME=slice('2020-01-01', '2020-12-31'))
        # the scenarios have slightly different mid-month time stamps: align the 12 months by position
        return SCALE * (v.isel(XTIME=slice(0, 12)) if per == 'mon' else v)
    ref_y, am_y, sa_y = (load(s, 'year')[0] for s in ['All_fires_active', 'No_amazon_fires', 'No_SA_fires'])
    ref_m, am_m, sa_m = (load(s, 'mon') for s in ['All_fires_active', 'No_amazon_fires', 'No_SA_fires'])
    LAT, LON = ref_y.XLAT.values, ref_y.XLONG.values
    for _, c in co.iterrows():
        if (var == 'PM10') != (c.Ciudad == 'Bolivia'):
            continue
        j, i = np.unravel_index(((LAT - c.Latitud) ** 2 + (LON - c.Longitud) ** 2).argmin(), LAT.shape)
        ref, amz, sa = float(ref_y[j, i]), float(ref_y[j, i] - am_y[j, i]), float(ref_y[j, i] - sa_y[j, i])
        mon_am = ref_m[:, j, i].values - am_m[:, j, i].values
        k = int(np.argmax(mon_am))
        rows.append(dict(city=c.Ciudad, var=var, annual_ref=ref, annual_amazon=amz, annual_allSA=sa,
                         share_amazon_pct=100 * amz / ref, share_allSA_pct=100 * sa / ref,
                         peak_month=pd.Timestamp(ref_m.XTIME.values[k]).month, peak_month_amazon=mon_am[k],
                         peak_month_share_pct=100 * mon_am[k] / float(ref_m[k, j, i]),
                         aug_oct_amazon=mon_am[7:10].mean()))
df = pd.DataFrame(rows)
df.to_csv(R + 'Figures_paper/R2_wrf_city_fire_contribution.csv', index=False, float_format='%.2f')
print(df.round(1).to_string(index=False))
