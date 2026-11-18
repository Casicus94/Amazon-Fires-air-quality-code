"""CAMS vs station validation: per-station metrics and their means (mean RMSE, mean Rho).

Standalone version of Validation_stations_CAMS.ipynb (cells 1-4): same errors()
function and same station/year selection. Results reported for the manuscript:
  daily  : mean RMSE 17.36 ug/m3, mean Rho 0.37
  monthly: mean RMSE 13.83 ug/m3, mean Rho 0.63   (9 stations, Leticia excluded)

City names are parsed from the file basename (NOT fixed character offsets, which
break when the directory path length changes).
Outputs: Figures_paper/validation_CAMS_{daily,monthly}.csv
"""
import glob, os
import numpy as np, pandas as pd, xarray as xr
from scipy import stats
from sklearn.metrics import mean_squared_error

path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
out_dir = f'{path}Figures_paper/'

def fill_dates(df, year):
    df = df.reset_index(level=0)
    df.set_index('Fecha', drop=True, inplace=True)
    df.index = pd.to_datetime(df.index, format='%Y-%m-%d')
    idx = pd.date_range(f'{year}-01-01', f'{year}-12-31', freq='1D')
    df = df.reindex(idx, fill_value=np.nan)
    df['Fecha'] = df.index
    df.reset_index(drop=True, inplace=True)
    df.set_index('Fecha', drop=True, inplace=True)
    return df

def errors(M, O, umbral):
    M_nan = np.nan_to_num(M, nan=np.nanmean(M))
    O_nan = np.nan_to_num(O, nan=np.nanmean(O))
    M_RAYA, O_RAYA = np.nanmean(M), np.nanmean(O)
    nmb = (np.nansum(M - O) / np.nansum(O)) * 100
    rmse = np.sqrt(mean_squared_error(O_nan, M_nan))
    fac2 = np.nansum((0.5 <= M / O) & (M / O <= 2)) / len(M) * 100
    ioa = 1 - (np.nansum((M - O) ** 2)) / np.nansum((np.abs(M - O_RAYA) + np.abs(O - O_RAYA)) ** 2)
    mb = np.nanmean((M - O))
    rho = stats.spearmanr(M_nan, O_nan)
    na = len([i for i in range(len(M)) if O[i] < umbral and M[i] > umbral])
    nb = len([i for i in range(len(M)) if O[i] > umbral and M[i] > umbral])
    nc = len([i for i in range(len(M)) if O[i] < umbral and M[i] < umbral])
    nd = nc  # kept exactly as in the notebook
    hit = (nb / (nb + nd)) * 100 if nb + nd > 0 else 0
    far = (na / (na + nb)) * 100 if na + nb > 0 else 0
    poc = ((nb + nc) / (na + nb + nc + nd)) * 100 if na + nb + nc + nd > 0 else 0
    return (round(nmb, 2), round(rmse, 2), round(rho[0], 2), round(fac2, 2), round(ioa, 2),
            round(mb, 2), round(hit, 2), round(far, 2), round(poc, 2))

coord = pd.read_csv(f'{path}Station_data/CiudadesLL.csv')
files = sorted(glob.glob(f'{path}Station_data/pm*.csv'))
files.remove(f'{path}Station_data/pm2p5_Leticia.csv')

years = [2019, 2023, 2023, 2023, 2022, 2023, 2023, 2022, 2020]
thr = [30] + [10] * 9
var_mat_day = np.full((len(files), 9), np.nan)
var_mat_mon = np.full((len(files), 9), np.nan)
country = ['', ' - Col', '- Guy', ' - Per', ' - Uru', ' - Ecu', ' - Chi', ' - Bra', ' - Bra']
DISPLAY = {'SaoPaulo': 'São Paulo', 'Bolivia': 'Cochabamba', 'Guyana': 'Cayenne', 'Bogota': 'Bogotá', 'Vitoria': 'Vitória'}
xlabel = []

for i, filename in enumerate(files):
    city = os.path.basename(filename)[:-4].split('_', 1)[1]
    if city == 'Bolivia':
        ds = xr.open_dataset(f'{path}particulate_matter_10um_AMERICA.nc'); vari = 'pm10'
    else:
        ds = xr.open_dataset(f'{path}particulate_matter_2.5um_AMERICA.nc'); vari = 'pm2p5'
    xlabel.append(f'{DISPLAY.get(city, city)}{country[i]}')
    print(f'-----> Processing {city}')

    df = pd.read_csv(filename, sep=';', parse_dates=True, index_col=0)
    df.index = df.index.floor('D')
    df = df[~df.index.duplicated(keep='first')]
    data_eval = df.sort_index().loc[f'{years[i]}-01-01 00:00:00':f'{years[i]}-12-31 23:00:00']
    if city == 'Vitoria':
        data_eval['pm2p5_Vitoria'] = pd.to_numeric(data_eval['pm2p5_Vitoria'], errors='coerce')
    is_daily = (data_eval.index.to_series().diff().dropna() == pd.Timedelta(days=1)).all()
    daily_df = data_eval if is_daily else data_eval.resample('D').mean()
    daily_df = fill_dates(daily_df, years[i])
    monthly_df = data_eval.resample('ME').mean()

    ds_data = ds[vari].loc[f'{years[i]}-01-01':f'{years[i]}-12-31']
    daily_ds = ds_data.resample(time='D').mean()
    monthly_ds = ds_data.groupby('time.month').mean()
    lon_c = float(coord[coord.Ciudad == city]['Longitud'].iloc[0])
    lat_c = float(coord[coord.Ciudad == city]['Latitud'].iloc[0])
    val_day = daily_ds.sel(longitude=lon_c, latitude=lat_c, method='nearest')
    val_mon = monthly_ds.sel(longitude=lon_c, latitude=lat_c, method='nearest')
    var_mat_day[i, :] = errors(val_day.values * 1e9, np.array(daily_df).flatten(), thr[i])
    var_mat_mon[i, :] = errors(val_mon.values * 1e9, np.array(monthly_df).flatten(), thr[i])

errores = ['NMB', 'RMSE', 'Rho', 'FAC2', 'IOA', 'MB', 'HIT', 'FAR', 'POC']
df_day = pd.DataFrame(var_mat_day, columns=errores, index=xlabel)
df_mon = pd.DataFrame(var_mat_mon, columns=errores, index=xlabel)
print(df_day, '\n', df_mon)
print(f"Mean RMSE daily {df_day['RMSE'].mean():.2f}  monthly {df_mon['RMSE'].mean():.2f}")
print(f"Mean Rho  daily {df_day['Rho'].mean():.2f}  monthly {df_mon['Rho'].mean():.2f}")
df_day.to_csv(f'{out_dir}validation_CAMS_daily.csv')
df_mon.to_csv(f'{out_dir}validation_CAMS_monthly.csv')
