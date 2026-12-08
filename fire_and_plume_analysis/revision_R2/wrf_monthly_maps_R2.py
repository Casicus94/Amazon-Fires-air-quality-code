"""Figs. S26-S27: monthly PM2.5 added by Amazonian and by all South American fires in WRF-Chem (2020), with the same
processing of the stored WRF-Chem fields as the station evaluation (Fig. S10) and Figs. 7, S9, S11; non-linear colour
levels (one colour per interval) so that weak months and the far field are resolved; very faint dotted grid.
Code from Test_model_diff_and_validate_WRF.ipynb (cells 0, 2, 3, 5, 12)."""
import matplotlib
matplotlib.use("Agg")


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

### Shape for the amazon
path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
path_figs = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Figures_paper/'
shapefile_path = f'{path}Fire_Amazon/Amazonas.shp'  # Update with your shapefile path
geoms = gpd.read_file(shapefile_path).geometry
path_sta = f'/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
coord = pd.read_csv(f'{path_sta}Station_data/CiudadesLL.csv')
coord = coord[~coord["Ciudad"].isin(["BuenosAires", "Leticia"])]   # study cities only (notebook cell 9)

path_data = f'/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/WRF_Results/'

### Yearly data
f_act_pm25_y = xr.open_dataset(f'{path_data}PM2_5_All_fires_active_yearmean.nc')
nf_ama_pm25_y = xr.open_dataset(f'{path_data}PM2_5_No_amazon_fires_yearmean.nc')
nf_sa_pm25_y = xr.open_dataset(f'{path_data}PM2_5_No_SA_fires_yearmean.nc')

f_act_pm10_y = xr.open_dataset(f'{path_data}PM10_All_fires_active_yearmean.nc')
nf_ama_pm10_y = xr.open_dataset(f'{path_data}PM10_No_amazon_fires_yearmean.nc')
nf_sa_pm10_y = xr.open_dataset(f'{path_data}PM10_No_SA_fires_yearmean.nc')

### Monthly data
f_act_pm25_m = xr.open_dataset(f'{path_data}PM2_5_All_fires_active_monmean.nc')
nf_ama_pm25_m = xr.open_dataset(f'{path_data}PM2_5_No_amazon_fires_monmean.nc')
nf_sa_pm25_m = xr.open_dataset(f'{path_data}PM2_5_No_SA_fires_monmean.nc')

f_act_pm10_m = xr.open_dataset(f'{path_data}PM10_All_fires_active_monmean.nc')
nf_ama_pm10_m = xr.open_dataset(f'{path_data}PM10_No_amazon_fires_monmean.nc')
nf_sa_pm10_m = xr.open_dataset(f'{path_data}PM10_No_SA_fires_monmean.nc')

# === Load WRF dataset for months!!! ===
f_act_pm25_m_2020 = f_act_pm25_m.PM2_5_DRY.loc['2020-01-01':'2020-12-31']
wrf = f_act_pm25_m_2020  # or open it from NetCDF

# Rename dims to match ACAG
f_act_pm25_m_fix = wrf.rename({
    "XTIME": "time",
    "south_north": "lat",
    "west_east": "lon"
})

# Assign 2D lat/lon as coordinates
f_act_pm25_m_fix = f_act_pm25_m_fix.assign_coords({
    "lat": (("lat", "lon"), wrf["XLAT"].values),
    "lon": (("lat", "lon"), wrf["XLONG"].values),
})


# === Load WRF dataset for months!!! ===
nf_ama_pm25_m_2020 = nf_ama_pm25_m.PM2_5_DRY.loc['2020-01-01':'2020-12-31']
wrf = nf_ama_pm25_m_2020  # or open it from NetCDF

# Rename dims to match ACAG
nf_ama_pm25_m_fix = wrf.rename({
    "XTIME": "time",
    "south_north": "lat",
    "west_east": "lon"
})

# Assign 2D lat/lon as coordinates
nf_ama_pm25_m_fix = nf_ama_pm25_m_fix.assign_coords({
    "lat": (("lat", "lon"), wrf["XLAT"].values),
    "lon": (("lat", "lon"), wrf["XLONG"].values),
})

# === Load WRF dataset for months!!! ===
nf_sa_pm25_m_2020 = nf_sa_pm25_m.PM2_5_DRY.loc['2020-01-01':'2020-12-31']
wrf = nf_sa_pm25_m_2020  # or open it from NetCDF

# Rename dims to match ACAG
nf_sa_pm25_m_fix = wrf.rename({
    "XTIME": "time",
    "south_north": "lat",
    "west_east": "lon"
})

# Assign 2D lat/lon as coordinates
nf_sa_pm25_m_fix = nf_sa_pm25_m_fix.assign_coords({
    "lat": (("lat", "lon"), wrf["XLAT"].values),
    "lon": (("lat", "lon"), wrf["XLONG"].values),
})

SCALE = 0.5   # same processing as the station evaluation
f_act_pm25_m_fix = SCALE * f_act_pm25_m_fix
nf_ama_pm25_m_fix = SCALE * nf_ama_pm25_m_fix
nf_sa_pm25_m_fix = SCALE * nf_sa_pm25_m_fix

markers = ['o','*','s','v','^','>','<','p','P','X','D','H','d']
size = 80
cmap = LinearSegmentedColormap.from_list('', ['white','red','darkred'])
bar = None
LV = [0, 0.5, 1, 2, 4, 6, 8, 10, 15, 20, 30, 40, 60, 80]   # land monthly contributions: median 0.3-1, p90 9-14, p99 64-71

DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
# Loop over two sets of 6 months: 0–5 and 6–11
months = [['Jan','Feb','Mar','Apr','May','Jun'],['Jul','Aug','Sep','Oct','Nov','Dec']]
saves = ['Jan-Jun', 'Jul-Dec']

count = 0 
for fig_index, month_range in enumerate([(0, 6), (6, 12)]):
    fig = plt.figure(figsize=(8, 9))  # Wider figure for 4 columns
    gs = GridSpec(3, 4, left=0.05, right=0.95, hspace=0.2, wspace=0.15, top=0.95, bottom=0.08)

    for idx, i in enumerate(range(*month_range)):
        row = idx // 2
        col_amazon = (idx % 2) * 2
        col_sa = col_amazon + 1

        # --- Panel A: Fires - No Fires Amazon ---
        ax1 = plt.subplot(gs[row, col_amazon], projection=ccrs.PlateCarree())
        da1 = f_act_pm25_m_fix[i,:,:] - nf_ama_pm25_m_fix[i,:,:]
        im1 = da1.plot(ax=ax1,
                       levels=LV,
                       cmap=cmap,
                       x="XLONG", y="XLAT",
                       extend='max',
                       add_colorbar=False)
        ax1.set_title(f'({chr(97+2*idx)}) {months[count][idx]} – Amazon', fontsize=9)
        ax1.add_feature(cfeature.BORDERS, linewidth=0.5)
        ax1.add_feature(cfeature.COASTLINE, linewidth=0.5)
        ax1.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.0)
        gl1 = ax1.gridlines(draw_labels=False, color='grey', alpha=0.3, linestyle=':', linewidth=0.3)
        pass  # (notebook leftover: label style of an earlier map)
        # Now set labels conditionally
        if col_amazon == 0:
            gl1.left_labels = True
        if col_amazon == 3:
            gl1.right_labels = True
        if row == 2:
            gl1.bottom_labels = True

        for j,city in enumerate(coord.Ciudad.values):
            if city == 'Guyana':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cayenne', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            elif city == 'Bolivia':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cochabamba', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
            elif city == 'SaoPaulo':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'São Paulo', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
            elif city == 'BuenosAires':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Buenos Aires', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            else:
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = DISPLAY.get(city, city), marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)

        # --- Panel B: Fires - No Fires SA ---
        ax2 = plt.subplot(gs[row, col_sa], projection=ccrs.PlateCarree())
        da2 = f_act_pm25_m_fix[i,:,:] - nf_sa_pm25_m_fix[i,:,:]
        im2 = da2.plot(ax=ax2,
                       levels=LV,
                       cmap=cmap,
                       x="XLONG", y="XLAT",
                       extend='max',
                       add_colorbar=False)
        ax2.set_title(f'({chr(97+2*idx+1)}) {months[count][idx]} – South America', fontsize=9)
        ax2.add_feature(cfeature.BORDERS, linewidth=0.5)
        ax2.add_feature(cfeature.COASTLINE, linewidth=0.5)
        ax2.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.0)
        gl2 = ax2.gridlines(draw_labels=False, color='grey', alpha=0.3, linestyle=':', linewidth=0.3)
        pass  # (notebook leftover: label style of an earlier map)
        if col_sa == 0:
            gl2.left_labels = True
        if col_sa == 3:
            gl2.right_labels = True
        if row == 2:
            gl2.bottom_labels = True

        for j,city in enumerate(coord.Ciudad.values):
            if city == 'Guyana':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cayenne', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            elif city == 'Bolivia':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Cochabamba', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
            elif city == 'SaoPaulo':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'São Paulo', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)
            elif city == 'BuenosAires':
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = 'Buenos Aires', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5)
            else:
                plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                            label = DISPLAY.get(city, city), marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                            linewidth = 1.5, zorder = 3)

    count+=1
    # --- Shared horizontal colorbar ---
    cbar_ax = fig.add_axes([0.1, 0.01, 0.8, 0.025])  # Adjusted for wide layout
    fig.colorbar(im2, cax=cbar_ax, orientation='horizontal',
                 label='PM$_{2.5}$ [$\mu$g m$^{-3}$]')

    # Optional suptitle
    # plt.suptitle(f'PM$_{{2.5}}$ Fire Impact – Months {month_range[0]+1} to {month_range[1]}', fontsize=14, y=0.99)
    plt.savefig(f'{path_figs}Monthly_WRF_{saves[fig_index]}_anomalies_fires_no_fires.jpg', bbox_inches = 'tight', dpi = 300)
    
    plt.close()
