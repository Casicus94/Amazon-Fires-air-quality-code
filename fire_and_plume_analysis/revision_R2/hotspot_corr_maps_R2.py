"""Fig. 1 (seasonal hotspots), Fig. S3 (annual hotspots), Fig. 3 and Figs. S21-S24 (correlations with hotspots and
with TCCO) from Diagnostics_Amazon_Objects.ipynb (cells 1-4, 6-8, 15-16), with non-linear colour levels for the
hotspot maps (one colour per interval, so that both the scattered detections and the maxima are visible) and a very
faint dotted grid. The correlations and their significance are computed exactly as in the notebook."""
import matplotlib
matplotlib.use("Agg")
# ---- cell 1
import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
import xskillscore as xs
import pdb
import geopandas as gpd
import pandas as pd
import glob
import datetime as dt
import pyproj
import math

# ---- cell 2
def mask_inside_amazon(lat, lon, geoms):
    # Convert lat, lon to a GeoDataFrame for checking
    points = gpd.GeoDataFrame(geometry=gpd.points_from_xy(lon, lat))
    # Check whether each point is inside the Amazon region
    mask = points.within(geoms.unary_union)
    return mask.values  # Convert to boolean array

## 2434 2766 3070

# ---- cell 3
path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
path_figs = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Figures_paper/'

shapefile_path = f'{path}Fire_Amazon/Amazonas.shp'  # Update with your shapefile path
geoms = gpd.read_file(shapefile_path).geometry
path_sta = f'/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
coord = pd.read_csv(f'{path_sta}Station_data/CiudadesLL.csv')
coord = coord[~coord["Ciudad"].isin(["BuenosAires", "Leticia"])]

fire_data = {}
### Fire calculation
ds_fire = xr.open_dataset(f'{path}Fire_Amazon/Hotspots_count_2013-2023_South_America_FIRMS.nc')

fire_data['mean'] = ds_fire.Hotspots.sum(dim = 'time')/11
fire_data['season'] = ds_fire.Hotspots.groupby('time.season').sum(dim='time')/11
fire_data['year'] = ds_fire.Hotspots.groupby('time.year').sum(dim='time')

for season, data in ds_fire.Hotspots.groupby('time.season'):
    # Store each season's data in the dictionary
    fire_data[f'fires_{season}'] = data

    # Get latitude and longitude arrays
    lat, lon = np.meshgrid(data.latitude, data.longitude, indexing='ij')
    
    # Create a mask to check if each point is inside the Amazon region
    amazon_mask = mask_inside_amazon(lat.ravel(), lon.ravel(), geoms).reshape(lat.shape)
    
    # Apply the mask to the fire data (keeping only data inside the Amazon region)
    fire_amazon = data.where(amazon_mask)
    
    # Store the filtered data in the dictionary
    fire_data[f'fires_{season}_only_amazon'] = fire_amazon

fire_data[f'fires_year_only_amazon'] = fire_data['year'].where(amazon_mask)

lat, lon = np.meshgrid(fire_data['mean'].latitude, fire_data['mean'].longitude, indexing='ij')
amazon_mask = mask_inside_amazon(lat.ravel(), lon.ravel(), geoms).reshape(lat.shape)
fire_amazon = fire_data['mean'].where(amazon_mask)
fire_data[f'fires_mean_only_amazon'] = fire_amazon

# ---- cell 4
varis = ['pm2p5','pm10','tcco']
amaz_obj = {}
threshold_value = [30,50]

for i,var in enumerate(varis):
    print(f'---> Running {var}')
    ### Pollution calculations
    ds_pm = xr.open_dataset(f'{path}Fire_Amazon/filtered_labels_{var}_onset_in_amazon.nc')
    if var == 'pm2p5' or var == 'pm10':
        # First condition: latitude > 0, longitude > -50, and variable greater than threshold
        condition_1 = (ds_pm.latitude > 0) & (ds_pm.longitude > -50) & (ds_pm[var] > threshold_value[i])
        # Second condition: latitude > 7, longitude between -55 and -50, and variable greater than threshold
        condition_2 = (ds_pm.latitude > 7) & (ds_pm.longitude > -59) & (ds_pm.longitude < -50) & (ds_pm[var] > threshold_value[i])
        # Combine both conditions with logical OR
        combined_condition = condition_1 | condition_2
        ds_pm = ds_pm.where(~combined_condition, drop=True)
    amaz_obj[f'{var}_amazon_objects'] = ds_pm[var].where(ds_pm.Objects>0)
    resample = amaz_obj[f'{var}_amazon_objects'].resample(time = 'D').mean()
    amaz_obj[f'{var}_amazon_composite'] = resample.mean(dim = 'time')
    amaz_obj[f'{var}_amazon_season'] = resample.groupby('time.season').mean(dim='time')
    amaz_obj[f'{var}_amazon_year'] = resample.groupby('time.year').mean(dim='time')
    for season, data in resample.groupby('time.season'):
        # Store each season's data in the dictionary
        amaz_obj[f'{var}_amazon_{season}'] = data

# ---- cell 6
import cartopy.io.shapereader as shpreader
import cartopy.crs as ccrs
from cartopy.feature import ShapelyFeature
import matplotlib.pyplot as plt
import cartopy.feature as cfeature
import matplotlib.ticker as mticker
from matplotlib.gridspec import GridSpec
from pylab import *
import matplotlib.colors as mcolors
from cartopy.io import shapereader
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns

# ---- cell 7
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
seasons = [fire_data['season'][0], fire_data['season'][2], fire_data['season'][1], fire_data['season'][3]]
titles = ['(a) DJF','(b) MAM','(c) JJA','(d) SON']
markers = ['o','*','s','v','^','>','<','p','P','X','D','H','d']

# Logarithmic levels for contour and colorbar
#lev = np.logspace(np.log10(1), np.log10(3000), num=150)  # Logarithmic scale for levels
#lev_con = np.logspace(np.log10(1), np.log10(3000), num=20)  # Logarithmic contour levels

lev = np.array([1, 10, 25, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000])   # non-linear: one colour per interval (hotspot counts are skewed)
lev_con = np.arange(0,3001,200)

# Set up figure and grid spec
fig = plt.figure(figsize=(8,12))
gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])

for i, tmp in enumerate(seasons):
    ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
    
    # Use LogNorm for logarithmic color scaling
    norm = mcolors.LogNorm(vmin=1, vmax=3000)
    
    im = plt.contourf(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      cmap='Reds', extend='max', levels=lev, norm=mcolors.BoundaryNorm(lev, 256, extend='max'))
    
    im2 = plt.contour(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      colors='darkred', linewidths=0.25, levels=lev_con)#, norm=norm)

    for j,city in enumerate(coord.Ciudad.values):
        if city == 'Guyana':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cayenne', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5)
        elif city == 'Bolivia':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cochabamba', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5, zorder = 3)
        elif city == 'SaoPaulo':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'São Paulo', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5)
        elif city == 'BuenosAires':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Buenos Aires', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5)
        else:
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = DISPLAY.get(city, city), marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5, zorder = 3)
    
    plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
    plt.title(titles[i], loc='left')

    # Add Amazon shapefile (add geometries with a green outline)
    ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.0)
    
    gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='grey', alpha = 0.3, linestyle = ':', linewidth = 0.3)  # very faint grid
    
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False; gl.top_labels = False
        plt.legend(ncol = 4, bbox_to_anchor = (1.15,1.3), loc = 'upper center', frameon = False, fontsize = 12)
    elif i == 1:
        gl.bottom_labels = False; gl.left_labels = False; gl.top_labels = False
    elif i == 2:
        gl.top_labels = False; gl.right_labels = False
    elif i == 3:
        gl.top_labels = False; gl.left_labels = False
    
    ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
    ax.add_feature(cfeature.OCEAN)
    ax.set_extent([-34.5, -82, -53, 13])

# Create colorbar at the bottom
cax = plt.subplot(gs[2, 0:])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', pad=0.05)

# Label for colorbar
bar.set_label('Mean number of Hotspots', fontsize=12)
bar_ticks = lev   # one tick per colour level
bar.set_ticks(bar_ticks)
bar.set_ticklabels([f'{int(tick):d}' for tick in bar_ticks])
plt.savefig(f'{path_figs}Seas_Hotspots_multiyear_mean.jpg', bbox_inches = 'tight', dpi = 300)


# ---- cell 8
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
titles = ['(a) 2013','(b) 2014','(c) 2015','(d) 2016','(e) 2017','(f) 2018','(g) 2019','(h) 2020','(i) 2021','(j) 2022','(k) 2023','(l)']

fire_years = []
for year in np.arange(0,11):
    fire_years.append(fire_data['year'][year])

# Logarithmic levels for contour and colorbar
#lev = np.logspace(np.log10(1), np.log10(3000), num=150)  # Logarithmic scale for levels
#lev_con = np.logspace(np.log10(1), np.log10(3000), num=20)  # Logarithmic contour levels

lev = np.array([1, 10, 50, 100, 250, 500, 1000, 1500, 2000, 3000, 4000, 6000, 8000, 10000])   # annual counts per cell: median 334, p90 2458, p99 7024; non-linear: one colour per interval (hotspot counts are skewed)
lev_con = np.arange(0,6001,2000)

# Set up figure and grid spec
fig = plt.figure(figsize=(9,16))
gs = GridSpec(5, 3, left=0.09, right=0.95, hspace=0.2, wspace=0.05, top=0.9, bottom=0.08, height_ratios=[1, 1, 1, 1, 0.1])

for i, tmp in enumerate(fire_years):
    ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
    
    # Use LogNorm for logarithmic color scaling
    norm = mcolors.LogNorm(vmin=1, vmax=3000)
    
    im = plt.contourf(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      cmap='Reds', extend='max', levels=lev, norm=mcolors.BoundaryNorm(lev, 256, extend='max'))
    
    im2 = plt.contour(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      colors='darkred', linewidths=0.25, levels=lev_con)#, norm=norm)

    for j,city in enumerate(coord.Ciudad.values):
        if city == 'Guyana':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cayenne', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5)
        elif city == 'Bolivia':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Cochabamba', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5, zorder = 3)
        elif city == 'SaoPaulo':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'São Paulo', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5)
        elif city == 'BuenosAires':
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = 'Buenos Aires', marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5)
        else:
            plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                        label = DISPLAY.get(city, city), marker = markers[j], s = 60, edgecolor = 'purple', facecolors = "None", 
                        linewidth = 1.5, zorder = 3)
    
    plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
    plt.title(titles[i], loc='left')

    # Add Amazon shapefile (add geometries with a green outline)
    ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.0)
    
    gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='grey', alpha = 0.3, linestyle = ':', linewidth = 0.3)  # very faint grid
    
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False; gl.top_labels = False
    elif i == 1:
        gl.bottom_labels = False; gl.left_labels = False; gl.right_labels = False; gl.top_labels = False
        plt.legend(ncol = 6, bbox_to_anchor = (0.5,1.35), loc = 'upper center', frameon = False, fontsize = 10)
    elif i == 2:
        gl.left_labels = False; gl.bottom_labels = False; gl.top_labels = False
    elif i == 3 or i == 6:
        gl.top_labels = False; gl.right_labels = False; gl.bottom_labels = False
    elif i == 4 or i == 7:
        gl.top_labels = False; gl.right_labels = False; gl.bottom_labels = False; gl.left_labels = False
    elif i ==5:
        gl.top_labels = False; gl.bottom_labels = False; gl.left_labels = False
    elif i == 8:
        gl.top_labels = False; gl.left_labels = False
    elif i == 9:
        gl.top_labels = False; gl.right_labels = False
    elif i == 10:
        gl.top_labels = False; gl.left_labels = False
    
    ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
    ax.add_feature(cfeature.OCEAN)
    ax.set_extent([-34.5, -82, -53, 13])

# Create colorbar at the bottom
cax = plt.subplot(gs[4, 0:])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', pad=0.05)

# Label for colorbar
bar.set_label('Total number of Hotspots', fontsize=12)
bar_ticks = lev   # one tick per colour level
bar.set_ticks(bar_ticks)
bar.set_ticklabels([f'{int(tick):d}' for tick in bar_ticks])
plt.savefig(f'{path_figs}Year_evo_Hotspots.jpg', bbox_inches = 'tight', dpi = 300)


# ---- cell 15
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
# Compute Pearson correlation coefficient
colorbar = ['PM$_{2.5}$', 'PM$_{10}$', 'Total column CO']


lev = [np.arange(-0.6,0.61,0.05), np.arange(-0.6,0.61,0.05), np.arange(-0.6,0.61,0.05)]
lev_con= [np.arange(-0.6,0.61,0.1), np.arange(-0.6,0.61,0.1), np.arange(-0.6,0.61,0.05)]

titles = ['(a) DJF','(b) MAM','(c) JJA','(d) SON']
cmap = LinearSegmentedColormap.from_list('', ['darkgoldenrod','w', 'darkcyan'])
seasons = ['DJF','MAM','JJA','SON']

for j,var in enumerate(varis):
    # Set up figure and grid spec
    fig = plt.figure(figsize=(8,12))
    gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])
    
    for i, season in enumerate(seasons):
        tmp = xs.pearson_r(amaz_obj[f'{var}_amazon_{season}'], fire_data[f'fires_{season}'], dim='time', skipna = True)
        tmp_s = xs.pearson_r_p_value(amaz_obj[f'{var}_amazon_{season}'], fire_data[f'fires_{season}'], dim='time', skipna = True)
        
        ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
        
        im = plt.contourf(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
                          cmap=cmap, extend='both', levels = lev[j])
        im1 = plt.contourf(tmp.longitude, tmp.latitude, tmp_s, transform = ccrs.PlateCarree(), 
                          levels = [0,0.05,0.1],colors = 'k',hatches=['...'],
                          alpha = 0, extend = 'min')
        for k,city in enumerate(coord.Ciudad.values):
            if city == 'Guyana':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cayenne', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            elif city == 'Bolivia':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cochabamba', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
            elif city == 'SaoPaulo':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'São Paulo', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            elif city == 'BuenosAires':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Buenos Aires', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            else:
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = DISPLAY.get(city, city), marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
        
        #im2 = plt.contour(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
        #                  colors='k', linewidths=0.25, levels = lev_con[j])
        
        plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
        plt.title(titles[i], loc='left')
    
        # Add Amazon shapefile (add geometries with a green outline)
        ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='forestgreen', facecolor='none', linewidth=2.0)
        
        gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='grey', alpha = 0.3, linestyle = ':', linewidth = 0.3)  # very faint grid
        
        if i == 0:
            gl.right_labels = False; gl.bottom_labels = False; gl.top_labels = False
            plt.legend(ncol = 4, bbox_to_anchor = (1.15,1.32), loc = 'upper center', frameon = False, fontsize = 12)
        elif i == 1:
            gl.bottom_labels = False; gl.left_labels = False; gl.top_labels = False
        elif i == 2:
            gl.top_labels = False; gl.right_labels = False
        elif i == 3:
            gl.top_labels = False; gl.left_labels = False
        
        ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
        ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
        #ax.add_feature(cfeature.OCEAN)
        ax.set_extent([-34.5, -82, -53, 13])
    
    # Create colorbar at the bottom
    cax = plt.subplot(gs[2, 0:])
    bar = plt.colorbar(im, cax=cax, orientation='horizontal', pad=0.05)
    
    # Label for colorbar
    bar.set_label(f'{colorbar[j]} - Hotspots (R Correlation)', fontsize=12)
    plt.savefig(f'{path_figs}Correlation_{var}_Hot_season.jpg', bbox_inches = 'tight', dpi = 300)
    
    plt.close()

# ---- cell 16
DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
# Compute Pearson correlation coefficient
colorbar = ['PM$_{2.5}$', 'PM$_{10}$']

lev = [np.arange(-1,1.01,0.1), np.arange(-1,1.01,0.1)]
lev_con= [np.arange(-1,1.01,0.2), np.arange(-1,1.01,0.2)]

varis_c = ['pm2p5','pm10']

titles = ['(a) DJF','(b) MAM','(c) JJA','(d) SON']
cmap = LinearSegmentedColormap.from_list('', ['darkgoldenrod','w', 'darkcyan'])
seasons = ['DJF','MAM','JJA','SON']

for j,var in enumerate(varis_c):
    # Set up figure and grid spec
    fig = plt.figure(figsize=(8,12))
    gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])
    
    for i, season in enumerate(seasons):
        tmp = xs.pearson_r(amaz_obj[f'{var}_amazon_{season}'], amaz_obj[f'tcco_amazon_{season}'], dim='time', skipna = True)
        tmp_s = xs.pearson_r_p_value(amaz_obj[f'{var}_amazon_{season}'], amaz_obj[f'tcco_amazon_{season}'], dim='time', skipna = True)
        
        ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
        
        im = plt.contourf(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
                          cmap=cmap, extend='both', levels = lev[j])
        im1 = plt.contourf(tmp.longitude, tmp.latitude, tmp_s, transform = ccrs.PlateCarree(), 
                          levels = [0,0.05,0.1],colors = 'k',hatches=['...'],
                          alpha = 0, extend = 'min')
        
        #im2 = plt.contour(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
        #                  colors='k', linewidths=0.25, levels = lev_con[j])

        for k,city in enumerate(coord.Ciudad.values):
            if city == 'Guyana':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cayenne', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            elif city == 'Bolivia':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cochabamba', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
            elif city == 'SaoPaulo':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'São Paulo', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            elif city == 'BuenosAires':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Buenos Aires', marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            else:
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = DISPLAY.get(city, city), marker = markers[k], s = 60, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
        
        plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
        plt.title(titles[i], loc='left')
    
        # Add Amazon shapefile (add geometries with a green outline)
        ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='forestgreen', facecolor='none', linewidth=2.0)
        
        gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='grey', alpha = 0.3, linestyle = ':', linewidth = 0.3)  # very faint grid
        
        if i == 0:
            gl.right_labels = False; gl.bottom_labels = False; gl.top_labels = False
            plt.legend(ncol = 4, bbox_to_anchor = (1.15,1.32), loc = 'upper center', frameon = False, fontsize = 12)
        elif i == 1:
            gl.bottom_labels = False; gl.left_labels = False; gl.top_labels = False
        elif i == 2:
            gl.top_labels = False; gl.right_labels = False
        elif i == 3:
            gl.top_labels = False; gl.left_labels = False
        
        ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
        ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
        #ax.add_feature(cfeature.OCEAN)
        ax.set_extent([-34.5, -82, -53, 13])
    
    # Create colorbar at the bottom
    cax = plt.subplot(gs[2, 0:])
    bar = plt.colorbar(im, cax=cax, orientation='horizontal', pad=0.05)
    
    # Label for colorbar
    bar.set_label(f'{colorbar[j]} - Total column CO (R Correlation)', fontsize=12)
    plt.savefig(f'{path_figs}Correlation_{var}_tcco_season.jpg', bbox_inches = 'tight', dpi = 300)
    plt.close()