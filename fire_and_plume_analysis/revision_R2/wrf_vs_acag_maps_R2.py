"""Figs. S9 and S11 (WRF-Chem vs ACAG, monthly and annual; WRF-Chem vs stations, annual) with the same
processing of the stored WRF-Chem PM2.5 as the station evaluation of Fig. S10 (values halved), so that the
three figures and the domain-wide bias test (domain_bias_test_R2.py) use the same simulated concentrations.
Code taken from Test_model_diff_and_validate_WRF.ipynb (cells 0, 2, 3, 21-26, 28-29, 31, 33, 37-39).
Panel d of Fig. S11 now compares the annual WRF-Chem mean with the annual station mean (as Fig. S10).
Outputs: Figures_paper/WRF_vs_ACAG_monthly.pdf, WRF_vs_ACAG_sta_yearly.pdf, R2_wrf_eval_halved_summary.csv"""
import matplotlib
matplotlib.use("Agg")


# ---- cell 0
import pandas as pd
import numpy as np
import xarray as xr
import pdb
import os
from netCDF4 import Dataset
import cartopy.io.shapereader as shpreader
import cartopy.crs as ccrs
from cartopy.feature import ShapelyFeature
import cartopy.feature as cfeature
import matplotlib.ticker as mticker
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pylab import *
from shapely.geometry.polygon import LinearRing
import geopandas as gpd
import glob
import cartopy.io.img_tiles as cimgt
from cartopy.io.img_tiles import OSM, GoogleTiles, GoogleWTS
from cartopy.io.img_tiles import StadiaMapsTiles
import cartopy
from shapely.geometry import LinearRing

# ---- cell 2
### Shape for the amazon
path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
path_figs = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Figures_paper/'
shapefile_path = f'{path}Fire_Amazon/Amazonas.shp'  # Update with your shapefile path
geoms = gpd.read_file(shapefile_path).geometry
path_sta = f'/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
coord = pd.read_csv(f'{path_sta}Station_data/CiudadesLL.csv')
coord = coord[~coord["Ciudad"].isin(["BuenosAires", "Leticia"])]   # study cities only (notebook cell 9)

# ---- cell 3 (monthly all-fires file only)
path_data = f'/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/WRF_Results/'
f_act_pm25_m = xr.open_dataset(f'{path_data}PM2_5_All_fires_active_monmean.nc')

# ---- cell 21
ds_acag = xr.open_dataset(f'{path}Fire_Amazon/ACAG/PM25_SA_2020_regrid_con.nc')

# ---- cell 22
# 1. Start with ds_acag
ds_acag_fixed = ds_acag.copy()

# 2. Extract 1D lat/lon from 2D arrays (assuming they're grid-aligned)
lat_1d = ds_acag.lat[:, 0].values  # shape (1043,)
lon_1d = ds_acag.lon[0, :].values  # shape (624,)

# 3. Assign as 1D coords and drop old 2D if needed
ds_acag_fixed = ds_acag_fixed.assign_coords({
    "lat": ("y", lat_1d),
    "lon": ("x", lon_1d)
})

# Rename dims to match wrf_2020
ds_acag_fixed = ds_acag_fixed.rename({
    "sfc": "XTIME",
    "y": "lat",
    "x": "lon"
})

# === Load WRF dataset ===
wrf_2020 = f_act_pm25_m.PM2_5_DRY.loc['2020-01-01':'2020-12-31']
wrf = wrf_2020  # or open it from NetCDF

# Rename dims to match ACAG
wrf_fixed = wrf.rename({
    "XTIME": "time",
    "south_north": "lat",
    "west_east": "lon"
})

# Assign 2D lat/lon as coordinates
wrf_fixed = wrf_fixed.assign_coords({
    "lat": (("lat", "lon"), wrf["XLAT"].values),
    "lon": (("lat", "lon"), wrf["XLONG"].values),
})

# same processing as the station evaluation (Fig. S10)
wrf_fixed = wrf_fixed / 2

# ---- cell 23
def error_3D(M,O,time):
    '''This code calculate 6 metrics to evaluate model performance.
    To use it, you only need to pass two xarrays, one is the model and
    the other one contain the observations.'''
    M_RAYA = M.mean(dim=time)
    O_RAYA = O.mean(dim=time)
    nmb = ((M-O).sum(dim=time)/O.sum(dim=time)) * 100
    rmse = ((((M-O)**2).sum(dim=time)/len(O))**(1/2))
    a = ((M - M_RAYA) * (O - O_RAYA)).sum(dim=time)
    b = (((M - M_RAYA)**2).sum(dim=time)*((O - O_RAYA)**2).sum(dim=time))**(1/2)
    r2 = (a/b)**2
    fac2 = ((M/O).where((0.5 <= M/O) & (M/O <= 2)).count(dim=time)/len(M))
    fac2 = fac2*100
    ioa = 1 - ((M - O)**2).sum(dim=time)/((np.abs(M - O_RAYA) + np.abs(O - O_RAYA))**2).sum(dim=time)
    mb = (M - O).mean(dim=time)
    
    return(nmb,rmse,r2,fac2,ioa,mb)

# ---- cell 24
M = wrf_fixed
O = ds_acag_fixed.PM25.where(ds_acag_fixed.PM25>0)
O = O.rename({'XTIME':'time'})
M = M.copy().assign_coords(time=np.arange(12))
O = O.copy().assign_coords(time=np.arange(12))


xr_nmb,xr_rmse,xr_r2,xr_fac2,xr_ioa,xr_mb = error_3D(M,O,'time')

# ---- cell 25
cmap = LinearSegmentedColormap.from_list('', ['lightblue','royalblue','orange','red'])
cmap_r = LinearSegmentedColormap.from_list('', ['red','orange','lightblue','royalblue','mediumblue'])
cmap_fac = LinearSegmentedColormap.from_list('', ['royalblue','lightblue','azure','orange','salmon',])
cmap_bi = LinearSegmentedColormap.from_list('', ['royalblue','lightblue','white','orange','red'])
tots = [xr_nmb,xr_rmse,xr_r2,xr_fac2,xr_ioa,xr_mb]
units = ['%','\u03bcg m$^{-3}$','','%','','\u03bcg m$^{-3}$','%','%','%']
errores = ['NMB','RMSE','R$^{2}$','FAC2','IOA','MB','HIT','FAR','POC']
title = ['(a)','(b)','(c)','(d)','(e)','(f)','(g)','(h)','(i)']
markers = ['o','*','s','v','^','>','<','p','P','X','D','H','d']

# colour limits set to the 1st-99th percentiles of the land values (NMB -95 to +72%, RMSE 2-44, MB -25 to +11 ug m-3)
levels = [np.arange(-100,100.1,10), np.arange(0,40.1,2.5), np.arange(0,1.01,0.1), 
          np.arange(0,100.1,5), np.arange(0,1.01,0.1), np.arange(-20,20.1,2.5)]
ticks = [np.arange(-100,100.1,25), np.arange(0,40.1,10), np.arange(0,1.01,0.2), 
          np.arange(0,100.1,10), np.arange(0,1.01,0.2), np.arange(-20,20.1,10)]
colors = [cmap_bi, cmap, cmap, cmap_fac, cmap_bi, cmap_bi]

crs = ccrs.PlateCarree()
location = [0,1,2]*2
expand = ['both','max','neither','neither','neither','both']

# ---- cell 26
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
# Plot the data with a Cartopy projection
fig = plt.figure(figsize=(15,15))
gs = GridSpec(6,3,left = 0.09, right = 0.95, hspace=0.175, wspace=0.1, top = 0.9, bottom = 0.08, 
              height_ratios = [1,0.05,0.05,1,0.01,0.05])

for i,tot in enumerate(tots):
    if i < 3:
        ax = plt.subplot(gs[0,location[i]], projection = crs)
    else:
        ax = plt.subplot(gs[3,location[i]], projection = crs)
    # Plot the data (replace 'xr_nmb' with your actual DataArray)
    im = plt.contourf(tot['lon'], tot['lat'], tot.where(xr_rmse!=0), transform = crs, levels = levels[i],
                      cmap = colors[i], extend = expand[i])
    
    # Add borders
    ax.add_feature(cfeature.BORDERS, linewidth=0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth=1)
    ax.add_feature(cfeature.OCEAN, zorder=1, facecolor = 'w')
    ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.5)

    for j,city in enumerate(coord.Ciudad.values):
        if city == 'Guyana':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cayenne', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5)
        elif city == 'Bolivia':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cochabamba', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5, zorder = 3)
        elif city == 'SaoPaulo':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'São Paulo', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5)
        elif city == 'BuenosAires':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Buenos Aires', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5)
        else:
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = DISPLAY.get(city, city), marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5, zorder = 3)
    
    plt.title(f'{title[i]} {errores[i]}', loc = 'left', fontsize = 12)
    # Optional: Add land, gridlines, etc.
    #ax.add_feature(cfeature.LAND, facecolor='lightgray', alpha=0.3)
    ax.set_extent([-85, -29, -60.6, 14.8], crs=ccrs.PlateCarree())  # fixed map extent (autoscaling differs between cartopy versions)
    gl = ax.gridlines(crs = crs, draw_labels = True, linewidth = 0.3, color='grey', alpha = 0.3, linestyle = ':')  # very faint dotted grid

    gl.xlabel_style = {'size': 12}; gl.ylabel_style = {'size': 12}
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False; gl.top_labels = False
    elif i == 1:
        gl.right_labels = False; gl.bottom_labels = False;  gl.left_labels = False; gl.top_labels = False
        plt.legend(ncol = 9, bbox_to_anchor = (0.5,1.24), loc = 'upper center', frameon = False, fontsize = 12)
    elif i == 2:
        gl.left_labels = False; gl.bottom_labels = False; gl.top_labels = False
    elif i == 3:
        gl.right_labels = False; gl.top_labels = False
    elif i == 4:
        gl.right_labels = False; gl.top_labels = False; gl.left_labels = False
    elif i == 5:
        gl.left_labels = False; gl.top_labels = False

    #### Colorbar
    if i < 3:
        cax = plt.subplot(gs[1,location[i]])
    else:
        cax = plt.subplot(gs[5,location[i]])
    bar = plt.colorbar(im, orientation='horizontal', cax = cax, shrink = 0.8, ticks = ticks[i])
    bar.set_label(units[i], fontsize = 12)
    bar.ax.tick_params(labelsize = 12)

plt.tight_layout()
plt.savefig(f'{path_figs}WRF_vs_ACAG_monthly.pdf', bbox_inches = 'tight', dpi = 300)
plt.close('all')


# ---- cell 28
def err_year(M,O):
    '''This code calculate 9 metrics to evaluate model performance.
    To use it, you only need to pass two arrays, one is the model and
    the other one contain the observations. Be careful with the null values
    and the type of data! It is also important to make a good selection for the
    threshold!, if not the results would not be correct'''
    from scipy import stats
    from sklearn.metrics import mean_squared_error
    M = np.nan_to_num(M,nan=np.nanmean(M))
    O = np.nan_to_num(O,nan=np.nanmean(O))
    nmb = ((M - O)/(O)) * 100
    rmse = np.sqrt((M-O)**2/1)
    mb = np.mean((M - O))
    return(mb,nmb,rmse)

def error_3D_year(M,O):
    '''This code calculate 3 metrics to evaluate model performance.
    To use it, you only need to pass two xarrays, one is the model and
    the other one contain the observations.'''
    nmb = ((M-O)/O) * 100
    rmse = (((M-O)**2)/1)**(1/2)
    mb = (M - O)
    return(mb,nmb,rmse)

def fill_dates(df,year):
    df  = df.reset_index(level=0)
    df.set_index('Fecha',drop=True,inplace=True)
    df.index = pd.to_datetime(df.index, format='%Y-%m-%d')
    idx = pd.date_range(f'{year}-01-01', f'{year}-12-31', freq = '1D')
    df = df.reindex(idx,fill_value=np.nan)
    df['Fecha'] = df.index
    df.reset_index(drop=True,inplace=True)
    df.set_index('Fecha',drop=True,inplace=True)
    return(df)

def errors(M,O, umbral):
    '''This code calculate 9 metrics to evaluate model performance.
    To use it, you only need to pass two arrays, one is the model and
    the other one contain the observations. Be careful with the null values
    and the type of data! It is also important to make a good selection for the
    threshold!, if not the results would not be correct'''
    import numpy as np
    from scipy import stats
    from sklearn.metrics import mean_squared_error
    #pdb.set_trace()
    M_nan = np.nan_to_num(M,nan=np.nanmean(M))
    O_nan = np.nan_to_num(O,nan=np.nanmean(O))
    M_RAYA = np.nanmean(M)
    O_RAYA = np.nanmean(O)
    nmb = (np.nansum(M - O)/np.nansum(O)) * 100
    rmse = np.sqrt(mean_squared_error(O_nan,M_nan))
    r2 = (np.nansum((M_nan - M_RAYA) * (O_nan - O_RAYA))/np.sqrt(np.nansum((M_nan - M_RAYA)**2) * np.nansum((O_nan - O_RAYA)**2)))**2
    #fac2 = len([i for i in  M/O  if 0.5 <= i and i <=2])/ len(M)
    fac2 = np.nansum((0.5 <= M/O) & (M/O <= 2)) / len(M)
    fac2 = fac2*100
    ioa = 1 - (np.nansum((M - O)**2))/np.nansum((np.abs(M - O_RAYA) + np.abs(O - O_RAYA))**2) 
    mb = np.nanmean((M - O))
    rho = stats.spearmanr(M_nan,O_nan)
    
    na = len([i for i in np.arange(0,len(M),1) if O[i] < umbral and M[i] > umbral])
    nb = len([i for i in np.arange(0,len(M),1) if O[i] > umbral and M[i] > umbral])
    nc = len([i for i in np.arange(0,len(M),1) if O[i] < umbral and M[i] < umbral])
    nd = len([i for i in np.arange(0,len(M),1) if O[i] < umbral and M[i] < umbral]) 
    
    if nb + nd > 0:  
        hit = (nb/(nb + nd))*100
    else:
        hit = 0
    if na + nb > 0:
        far = (na/(na + nb))*100
    else:
        far = 0
    if na + nb + nc + nd > 0:
        poc = ((nb + nc)/(na + nb + nc + nd))*100
    else:
        poc = 0
    return(round(nmb,2),round(rmse,2),round(rho[0],2),round(fac2,2),round(ioa,2),
           round(mb,2),round(hit,2),round(far,2),round(poc,2))

# ---- cell 29
files = sorted(glob.glob(f'{path_sta}Station_data/pm*.csv'))
files.remove(f'{path_sta}Station_data/pm2p5_Leticia.csv')
files.remove(f'{path_sta}Station_data/pm10_Bolivia.csv')

# ---- cell 31
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
### Year for the validation
years = [2020, 2020, 2020, 2020, 2020, 2020, 2020, 2020]
thr = [10]*9
var_mat_mon = np.ones((len(files),9))*np.nan
var_mat_ac_mon = np.ones((len(files),9))*np.nan
cities = []
country = [' - Col', '- Guy', ' - Per', ' - Uru', ' - Ecu', ' - Chi', ' - Bra', ' - Bra']
xlabel = []
val_city_save = []
val_city_station = []
val_city_acag = []

for i,filename in enumerate(files):
    ### First select the city strings (basename-based, robust to path length)
    city = os.path.basename(filename)[:-4].split('_', 1)[1]
    # Read netcdf from CAMS
    ds = wrf_fixed
    ds_ac = ds_acag_fixed.PM25.where(ds_acag_fixed.PM25>0)
    if city == 'Guyana':
        cities.append('Cayenne')
        xlabel.append(f'Cayenne{country[i]}')
    elif city == 'Bolivia':
        cities.append('Cochabamba')
        xlabel.append(f'Cochabamba{country[i]}')
    elif city == 'SaoPaulo':
        cities.append('São Paulo')
        xlabel.append(f'São Paulo{country[i]}')
    elif city == 'BuenosAires':
        cities.append('Buenos Aires')
        xlabel.append(f'Buenos Aires{country[i]}')
    else:
        cities.append(city)
        xlabel.append(f'{DISPLAY.get(city, city)}{country[i]}')
    
    print(f'-----------------------> Processing {city}')
    ## Read the csv for the station data
    df = pd.read_csv(f'{filename}', sep = ';', parse_dates = True, index_col = 0)
        
    ## Fix notation
    df.index = df.index.floor('D')
    ## Guyana has duplicates so better to be sure and remove them from all the datasets
    df = df[~df.index.duplicated(keep='first')]
    
    ## Select the year of interest
    data_eval = df.sort_index().loc[f'{years[i]}-01-01 00:00:00':f'{years[i]}-12-31 23:00:00']
    if city == 'Vitoria':
        data_eval['pm2p5_Vitoria'] = pd.to_numeric(data_eval['pm2p5_Vitoria'], errors='coerce')
    
    ## Check if data is daily, if not lets convert it
    time_diffs = data_eval.index.to_series().diff().dropna()
    is_daily = (time_diffs == pd.Timedelta(days=1)).all()
    
    if not is_daily:
        print("Data is not daily. Calculating daily mean.")
        # Resample to daily frequency and calculate the mean
        daily_df = data_eval.resample('D').mean()
    else:
        print("Data is already daily.")
        daily_df = data_eval
        
    ## Fix date notation and resample monthly
    #daily_df.index = daily_df.index.floor('D')
    daily_df = fill_dates(daily_df, years[i])
    monthly_df = data_eval.resample('ME').mean()
    val_city_station.append(np.mean(monthly_df))
    
    ## Select data of netcdf file and resample it!
    #ds_stacked = ds.stack(point=("lat", "lon"))

    # promote lat/lon as coordinate variables for "point"
    lat_1d = np.unique(ds.lat.values)
    lon_1d = np.unique(ds.lon.values)
    
    # Drop the existing 2D coords and reassign
    monthly_ds = ds.drop_vars(['lat', 'lon'])
    monthly_ds = monthly_ds.assign_coords(lat=("lat", lat_1d), lon=("lon", lon_1d))
    
    ## Select the point we need in the WRF model!      
    val_city_mon = monthly_ds.sel(lon=[coord[coord.Ciudad == city]['Longitud']], lat=[coord[coord.Ciudad == city]['Latitud']], method='nearest')
    val_city_mon = val_city_mon[:,0,0]
    val_city_save.append(np.mean(val_city_mon.values))

    ## Select the point we need in ACAG
    lat_1d_ac = np.unique(ds_ac.lat.values)
    lon_1d_ac = np.unique(ds_ac.lon.values)
    monthly_ds_ac = ds_ac.drop_vars(['lat', 'lon'])
    monthly_ds_ac = monthly_ds_ac.assign_coords(lat=("lat", lat_1d_ac), lon=("lon", lon_1d_ac))
    val_city_ac_mon = monthly_ds_ac.sel(lon=[coord[coord.Ciudad == city]['Longitud']], lat=[coord[coord.Ciudad == city]['Latitud']], method='nearest')
    val_city_ac_mon = val_city_ac_mon[:,0,0]
    val_city_acag.append(np.mean(val_city_ac_mon.values))
    
    
    ### Calculate errors
    var_mat_mon[i,:] = errors(val_city_mon.values, np.array(monthly_df).flatten(), thr[i])
    var_mat_ac_mon[i,:] = errors(val_city_ac_mon.values, np.array(monthly_df).flatten(), thr[i])

# ---- cell 33
err_tot_y = {}
errores = ['MB','NMB','RMSE']
pollutant = ['PM25']
err_mat = np.ones((3,len(cities)))*np.nan

for i,city in enumerate(cities):
    erro_year = {}
    M = val_city_save[i].mean()
    O = val_city_station[i].mean()
    err_mat[:,i] = err_year(M,O)
    erro_year[pollutant[0]] = err_mat
    df = pd.DataFrame.from_dict(erro_year[pollutant[0]])
    df.columns = cities
    err_tot_y[pollutant[0]] = df

# ---- cell 37
df_mb = pd.DataFrame(data = {'PM':err_tot_y['PM25'].loc[0]})
df_nmb = pd.DataFrame(data = {'PM':err_tot_y['PM25'].loc[1]})
df_rmse = pd.DataFrame(data = {'PM':err_tot_y['PM25'].loc[2]})

# ---- cell 38
M_year = wrf_fixed.mean(dim=['time'])
O_year = ds_acag_fixed.PM25.where(ds_acag_fixed.PM25>0).mean(dim='XTIME')

mb_y3D, nmb_y3D, rmse_y3D = error_3D_year(M_year,O_year)

# ---- cell 39
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
tots = [mb_y3D, rmse_y3D, nmb_y3D]
# colour limits set to the 1st-99th percentiles of the land values (MB -25 to +11, |MB| 0-26 ug m-3, NMB -95 to +72%)
levels = [np.arange(-20,20.1,2.5), np.arange(0,25.01,1.25), np.arange(-100,100.1,10)]
ticks = [np.arange(-20,20.1,10), np.arange(0,25.01,5), np.arange(-100,100.1,25)]
colors = [cmap_bi, cmap_bi, cmap_bi]
units = ['\u03bcg m$^{-3}$','\u03bcg m$^{-3}$', '%']
crs = ccrs.PlateCarree()
location = [0,1,2]*2
expand = ['both','max','both']
my_colors = ['k','red','darkblue']
errores = ['MB','RMSE','NMB']
title = ['(a)','(b)','(c)','(d)','(e)','(f)','(g)','(h)','(i)']
markers = ['o','*','s','v','^','>','<','p','P','X','D','H','d']

fig = plt.figure(figsize=(10,14))
gs = GridSpec(8,2,left = 0.09, right = 0.95, hspace=0.2, wspace=0.2, top = 0.9, bottom = 0.08, 
              height_ratios = [1,0.05,0.1,0.32,0.33,0.33,0.01,0.05])
for i,tot in enumerate(tots):
    if i < 2:
        ax = plt.subplot(gs[0,location[i]], projection = crs)
    else:
        ax = plt.subplot(gs[3:6,0], projection = crs)
    im = plt.contourf(tot['lon'], tot['lat'], tot.where(xr_rmse!=0), transform = crs, levels = levels[i],
                      cmap = colors[i], extend = expand[i])
    
    plt.title(f'{title[i]} {errores[i]}', loc = 'left', fontsize = 12)
    # Add borders
    ax.add_feature(cfeature.BORDERS, linewidth=0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth=1)
    ax.add_feature(cfeature.OCEAN, zorder=1, facecolor = 'w')
    ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.5)

    for j,city in enumerate(coord.Ciudad.values):
        if city == 'Guyana':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cayenne', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5)
        elif city == 'Bolivia':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cochabamba', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5, zorder = 3)
        elif city == 'SaoPaulo':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'São Paulo', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5)
        elif city == 'BuenosAires':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Buenos Aires', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5)
        else:
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = DISPLAY.get(city, city), marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 2.5, zorder = 3)
    
    ax.set_extent([-85, -29, -60.6, 14.8], crs=ccrs.PlateCarree())  # fixed map extent (autoscaling differs between cartopy versions)
    gl = ax.gridlines(crs = crs, draw_labels = True, linewidth = 0.3, color='grey', alpha = 0.3, linestyle = ':')  # very faint dotted grid
    gl.xlabel_style = {'size': 12}; gl.ylabel_style = {'size': 12}
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False; gl.top_labels = False
        plt.legend(ncol = 5, bbox_to_anchor = (1.23,1.23), loc = 'upper center', frameon = False, fontsize = 12)
    elif i == 1:
        gl.bottom_labels = False;  gl.left_labels = False; gl.top_labels = False
    elif i == 2:
        gl.right_labels = False; gl.top_labels = False
    #### Colorbar
    if i < 2:
        cax = plt.subplot(gs[1,location[i]])
    else:
        cax = plt.subplot(gs[7,0])
    bar = plt.colorbar(im, orientation='horizontal', cax = cax, shrink = 0.6, ticks = ticks[i])
    bar.set_label(units[i], fontsize = 12)
    bar.ax.tick_params(labelsize = 12)

ax = plt.subplot(gs[3,1])
pm_mb = df_mb.PM.dropna()
plt.bar(np.arange(1,len(pm_mb.index.values)+0.01), pm_mb, width=0.4, 
        color='lightsteelblue', edgecolor = 'k', label = 'PM$_{2.5}$')
plt.xticks(np.arange(1,len(pm_mb.index.values)+0.01),xlabel[0:], rotation = 90, fontsize = 12)
plt.grid(linestyle = ':', linewidth = 0.5)
plt.ylabel('MB (\u03bcg m$^{-3}$)', fontsize = 12, color = 'darkgrey')
ax.yaxis.label.set_color('k')
plt.yticks(fontsize=12)
ax.xaxis.set_major_formatter(NullFormatter())
plt.title('(d)', fontsize = 12, loc = 'left')
plt.legend(frameon = False, bbox_to_anchor = (0.5,1.28), loc = 'upper center', fontsize = 12, ncol = 2)
#plt.axhline(-10, color = 'red', linestyle = '--', linewidth = 1)
plt.axhline(10, color = 'red', linestyle = '--', linewidth = 1)
plt.yticks(fontsize = 12)

ax = plt.subplot(gs[4,1])
pm_nmb = df_nmb.PM.dropna()
plt.bar(np.arange(1,len(pm_nmb.index.values)+0.01), pm_nmb, width=0.4, 
        color='lightsteelblue', edgecolor = 'k')
plt.xticks(np.arange(1,len(pm_nmb.index.values)+0.01),xlabel, rotation = 90, fontsize = 12)
plt.grid(linestyle = ':', linewidth = 0.5)
#plt.yticks(np.arange(-30,20.01, 10), fontsize = 12)
plt.ylabel('NMB (%)', fontsize = 12)
plt.yticks(fontsize = 12)
ax.xaxis.set_major_formatter(NullFormatter())
plt.axhline(30, color = 'red', linestyle = '--', linewidth = 1)
#plt.ylim(-32,20)

ax = plt.subplot(gs[5,1])
pm_rmse = df_rmse.PM.dropna()
plt.bar(np.arange(1,len(pm_rmse.index.values)+0.01), pm_rmse, width=0.4, 
        color='lightsteelblue', edgecolor = 'k')
plt.xticks(np.arange(1,len(pm_mb.index.values)+0.01),xlabel[0:], rotation = 90, fontsize = 12)
plt.grid(linestyle = ':', linewidth = 0.5)
plt.yticks(fontsize = 12)
plt.ylabel('RMSE (\u03bcg m$^{-3}$)', fontsize = 12)
plt.axhline(15, color = 'red', linestyle = '--', linewidth = 1)

plt.savefig(f'{path_figs}WRF_vs_ACAG_sta_yearly.pdf', bbox_inches = 'tight', dpi = 300)



# ---- summary for the text
import pandas as pd
summ = pd.DataFrame(var_mat_mon, index=cities, columns=['NMB','RMSE','Rho','FAC2','IOA','MB','HIT','FAR','POC'])
summ['annual_NMB'] = err_tot_y['PM25'].loc[1].values
summ.to_csv(f'{path_figs}R2_wrf_eval_halved_summary.csv')
print(summ.round(2))
nmb = nmb_y3D.where(xr_rmse != 0)
area = np.cos(np.deg2rad(nmb['lat']))
for thr in (30, 50, 100):
    over = (nmb > thr) & np.isfinite(nmb)
    print(f'annual NMB > {thr}%: {float(area.where(over).sum()/area.where(np.isfinite(nmb)).sum()*100):.1f}% of the land area')
print('monthly NMB > 100%:', float(area.where((xr_nmb.where(xr_rmse!=0) > 100)).sum()/area.where(np.isfinite(xr_nmb.where(xr_rmse!=0))).sum()*100))
