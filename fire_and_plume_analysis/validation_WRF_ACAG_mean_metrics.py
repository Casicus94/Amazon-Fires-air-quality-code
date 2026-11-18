"""WRF-Chem and ACAG vs station validation (monthly, 2020): per-station metrics + means.

Standalone version of the 'Validation stations and ACAG for 2020' section of
Test_model_diff_and_validate_WRF.ipynb. Reported results (8 PM2.5 stations):
  WRF : mean RMSE 12.79 ug/m3, mean Rho 0.32
  ACAG: mean RMSE  5.73 ug/m3, mean Rho 0.53
NOTE (unresolved, flagged to the author): the notebook compares WRF/2 against the
stations (val_city_mon.values/2) but ACAG unscaled, and the yearly-error cell uses
a different divisor (/3). Kept exactly as in the notebook here.
Outputs: Figures_paper/validation_{WRF,ACAG}_monthly.csv
"""
import glob, os
import numpy as np, pandas as pd, xarray as xr
from scipy import stats
from sklearn.metrics import mean_squared_error

path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
path_sta = f'{path}Fire_Amazon/'
path_data = f'{path}Fire_Amazon/WRF_Results/'
out_dir = f'{path}Fire_Amazon/Figures_paper/'

def errors(M, O, umbral):
    M_nan = np.nan_to_num(M, nan=np.nanmean(M))
    O_nan = np.nan_to_num(O, nan=np.nanmean(O))
    O_RAYA = np.nanmean(O)
    nmb = (np.nansum(M - O) / np.nansum(O)) * 100
    rmse = np.sqrt(mean_squared_error(O_nan, M_nan))
    fac2 = np.nansum((0.5 <= M / O) & (M / O <= 2)) / len(M) * 100
    ioa = 1 - (np.nansum((M - O) ** 2)) / np.nansum((np.abs(M - O_RAYA) + np.abs(O - O_RAYA)) ** 2)
    mb = np.nanmean((M - O))
    rho = stats.spearmanr(M_nan, O_nan)
    na = len([i for i in range(len(M)) if O[i] < umbral and M[i] > umbral])
    nb = len([i for i in range(len(M)) if O[i] > umbral and M[i] > umbral])
    nc = len([i for i in range(len(M)) if O[i] < umbral and M[i] < umbral])
    nd = nc
    hit = (nb / (nb + nd)) * 100 if nb + nd > 0 else 0
    far = (na / (na + nb)) * 100 if na + nb > 0 else 0
    poc = ((nb + nc) / (na + nb + nc + nd)) * 100 if na + nb + nc + nd > 0 else 0
    return (round(nmb, 2), round(rmse, 2), round(rho[0], 2), round(fac2, 2), round(ioa, 2),
            round(mb, 2), round(hit, 2), round(far, 2), round(poc, 2))

coord = pd.read_csv(f'{path_sta}Station_data/CiudadesLL.csv')

# WRF baseline monthly PM2.5 (2020), 2-D lat/lon attached as coordinates
f_act = xr.open_dataset(f'{path_data}PM2_5_All_fires_active_monmean.nc')
wrf = f_act.PM2_5_DRY.loc['2020-01-01':'2020-12-31']
wrf_fixed = wrf.rename({"XTIME": "time", "south_north": "lat", "west_east": "lon"})
wrf_fixed = wrf_fixed.assign_coords({"lat": (("lat", "lon"), wrf["XLAT"].values),
                                     "lon": (("lat", "lon"), wrf["XLONG"].values)})

# ACAG, already regridded to the WRF grid (cdo conservative) -> PM25_SA_2020_regrid_con.nc
ds_acag = xr.open_dataset(f'{path}Fire_Amazon/ACAG/PM25_SA_2020_regrid_con.nc')
ds_acag_fixed = ds_acag.copy().assign_coords({"lat": ("y", ds_acag.lat[:, 0].values),
                                              "lon": ("x", ds_acag.lon[0, :].values)})
ds_acag_fixed = ds_acag_fixed.rename({"sfc": "XTIME", "y": "lat", "x": "lon"})

files = sorted(glob.glob(f'{path_sta}Station_data/pm*.csv'))
files.remove(f'{path_sta}Station_data/pm2p5_Leticia.csv')
files.remove(f'{path_sta}Station_data/pm10_Bolivia.csv')   # PM10 not modelled here

country = [' - Col', '- Guy', ' - Per', ' - Uru', ' - Ecu', ' - Chi', ' - Bra', ' - Bra']
DISPLAY = {'SaoPaulo': 'São Paulo', 'Guyana': 'Cayenne', 'Bogota': 'Bogotá', 'Vitoria': 'Vitória'}
var_wrf = np.full((len(files), 9), np.nan)
var_acag = np.full((len(files), 9), np.nan)
xlabel = []

for i, filename in enumerate(files):
    city = os.path.basename(filename)[:-4].split('_', 1)[1]
    xlabel.append(f'{DISPLAY.get(city, city)}{country[i]}')
    ds = wrf_fixed
    ds_ac = ds_acag_fixed.PM25.where(ds_acag_fixed.PM25 > 0)

    df = pd.read_csv(filename, sep=';', parse_dates=True, index_col=0)
    df.index = df.index.floor('D')
    df = df[~df.index.duplicated(keep='first')]
    data_eval = df.sort_index().loc['2020-01-01 00:00:00':'2020-12-31 23:00:00']
    if city == 'Vitoria':
        data_eval['pm2p5_Vitoria'] = pd.to_numeric(data_eval['pm2p5_Vitoria'], errors='coerce')
    monthly_df = data_eval.resample('ME').mean()

    lon_c = float(coord[coord.Ciudad == city]['Longitud'].iloc[0])
    lat_c = float(coord[coord.Ciudad == city]['Latitud'].iloc[0])
    m_ds = ds.drop_vars(['lat', 'lon']).assign_coords(lat=("lat", np.unique(ds.lat.values)),
                                                       lon=("lon", np.unique(ds.lon.values)))
    v_wrf = m_ds.sel(lon=lon_c, lat=lat_c, method='nearest')
    a_ds = ds_ac.drop_vars(['lat', 'lon']).assign_coords(lat=("lat", np.unique(ds_ac.lat.values)),
                                                          lon=("lon", np.unique(ds_ac.lon.values)))
    v_ac = a_ds.sel(lon=lon_c, lat=lat_c, method='nearest')
    var_wrf[i, :] = errors(v_wrf.values / 2, np.array(monthly_df).flatten(), 10)
    var_acag[i, :] = errors(v_ac.values, np.array(monthly_df).flatten(), 10)

errores = ['NMB', 'RMSE', 'Rho', 'FAC2', 'IOA', 'MB', 'HIT', 'FAR', 'POC']
df_wrf = pd.DataFrame(var_wrf, columns=errores, index=xlabel)
df_acag = pd.DataFrame(var_acag, columns=errores, index=xlabel)
print(df_wrf, '\n', df_acag)
print(f"WRF  mean RMSE {df_wrf['RMSE'].mean():.2f}  mean Rho {df_wrf['Rho'].mean():.2f}")
print(f"ACAG mean RMSE {df_acag['RMSE'].mean():.2f}  mean Rho {df_acag['Rho'].mean():.2f}")
df_wrf.to_csv(f'{out_dir}validation_WRF_monthly.csv')
df_acag.to_csv(f'{out_dir}validation_ACAG_monthly.csv')
