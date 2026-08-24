import pandas as pd
import xarray as xr
import numpy as np
import pdb
from scipy.spatial import cKDTree
import os

def create_empty_xr(ds):
    return xr.zeros_like(ds)

def create_empty_xr_year(ds, year):
    # Create a subset of the dataset for the specific year
    year_start = pd.Timestamp(f'{year}-01-01')
    year_end = pd.Timestamp(f'{year}-12-31')
    ds_year = ds.sel(date=slice(year_start, year_end))
    return xr.zeros_like(ds_year)
    
def find_closest(df, lat, lon): 
    dist = (df['latitude'] - lat).abs() + (df['longitude'] - lon).abs()
    return df.loc[dist.idxmin()]

def count_hotspots(ds, fecha, lat, lon, year):
    ds_year = create_empty_xr_year(ds, year)
    # Prepare the dataset
    nc_data = ds_year.copy()
    nc_data  = nc_data.groupby(nc_data.date.dt.strftime('%Y-%m-%d')).mean()
    nc_data['strftime'] = pd.to_datetime(nc_data.strftime.values)
    borrar_dataframe = nc_data.to_dataframe()
    borrar_dataframe = borrar_dataframe.reset_index(level=[0,1]).reset_index()
    fechas = pd.to_datetime(fecha)  # Ensure 'fechas' are in datetime format
    fechas_year = fechas[fechas.year == year]
    unique_dates = np.unique(fechas_year)
    for i,fecha in enumerate(fechas_year):
        if i % 2000 == 0:
            print('Number: '+str(i)+' of '+str(len(fechas_year)))
        cor_cerca = find_closest(borrar_dataframe,lat[i],lon[i])
        valor = borrar_dataframe[(borrar_dataframe['strftime'] == fecha) & 
                                 (borrar_dataframe['latitude'] == cor_cerca.latitude) & 
                                 (borrar_dataframe['longitude'] == cor_cerca.longitude)]
        borrar_dataframe.loc[valor.index,'pm2p5'] += 1
    
    borrar_dataframe = borrar_dataframe.rename({'strftime':'time'}, axis = 1)
    borrar_dataframe = borrar_dataframe.rename({'pm2p5':'Hotspots'}, axis = 1)
    ds = borrar_dataframe.set_index(['time', 'latitude', 'longitude']).to_xarray()
    ds.to_netcdf(f'{path}Hotspots_count_{year}_India.nc')
    return ds

def merge_yearly_files(path, start_year, end_year):
    files = [f'{path}Hotspots_count_{year}_India.nc' for year in range(start_year, end_year + 1)]
    datasets = [xr.open_dataset(file) for file in files if os.path.exists(file)]
    
    if datasets:
        combined_ds = xr.concat(datasets, dim='time')
        combined_ds.to_netcdf(f'{path}Hotspots_count_2013-2023_India_combined.nc')
        print('Merged all yearly files into a single NetCDF file.')
    else:
        print('No yearly files found to merge.')


#path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/India_fires/'

print('-------> Reading fires csv')
#df = pd.read_csv(f'{path}Fires_south_america/fire_archive_SV-C2_508148.csv', parse_dates = True, index_col = 5)
df = pd.read_csv(f'{path}fire_archive_SV-C2_550706.csv', parse_dates = True, index_col = 5)
df = df.loc['2013-01-01':'2023-12-31']
df = df.reset_index()
#df = df.where((df.bright_t31>310)&(df.confidence>0)).dropna()
#df = df.where(df.bright_t31>=290).dropna()
fechas = df['acq_date'].values
lon = df['longitude'].values
lat = df['latitude'].values

#pm2p5 = xr.open_dataset(f'{path}labels_2013-01-01-2023-12-31_pm2p5_90_40_20.nc')
pm2p5 = xr.open_dataset(f'{path}labels_2013-01-01-2023-12-31_pm2p5_97_10_India.nc')
pm2p5 = pm2p5.rename({'valid_time':'time'})
pm2p5.coords['date'] = pm2p5['time'].dt.floor('D')

tmp = pm2p5.groupby('date').mean()

ds = tmp

# Process data year by year
for year in range(2013, 2024):
    file_path = f'{path}Hotspots_count_{year}_India.nc'
    print(f'-------> Working on year: {year}')
    if not os.path.exists(file_path):
        count_hotspots(ds, fechas, lat, lon, year)
    else:
        print(f'File for year {year} already exists, skipping.')

# Merge all yearly files into one
merge_yearly_files(path, 2013, 2023)