"""Fig. S1 (study area, WRF-Chem domain D01, cities, hydrological Amazon Basin) from Test_model_diff_and_validate_WRF.ipynb
(cells 0, 2, 7-10) with a very faint dotted grid."""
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

path_data = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/WRF_Results/'
f_act_pm25_m = xr.open_dataset(f'{path_data}PM2_5_All_fires_active_monmean.nc')

lon_min = f_act_pm25_m.XLONG.min()
lon_max = f_act_pm25_m.XLONG.max()
lat_min = f_act_pm25_m.XLAT.min()
lat_max = f_act_pm25_m.XLAT.max()
a_lon = [lon_min, lon_max, lon_max, lon_min, lon_min]
a_lat = [lat_min, lat_min, lat_max, lat_max, lat_min]

# Create a LinearRing geometry
ring = LinearRing(list(zip(a_lon, a_lat)))

# Run the plotting function
# Load ETOPO1 dataset from the downloaded NetCDF file
import os
# ETOPO1 (download with wget). Use the first location that exists.
_etopo_candidates = ["../../Scripts/etopo1.nc",
                     "/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Amazon_org/02_DATOS/etopo1.nc"]
etopo_file = next(p for p in _etopo_candidates if os.path.exists(p))
etopo = xr.open_dataset(etopo_file)

# Extract elevation data within the region
lon_slice = slice(-90, -30)  # Longitude range
lat_slice = slice(-55, 16)   # Latitude range
#pdb.set_trace()
elevation = etopo.z.sel(lon=lon_slice, lat=lat_slice)
del(etopo)

path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
shapefile_path = f'{path}Fire_Amazon/Amazonas.shp'  # Update with your shapefile path
geoms = gpd.read_file(shapefile_path).geometry

coord = coord[~coord["Ciudad"].isin(["BuenosAires", "Leticia"])]

DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names
markers = ['o','*','s','v','^','>','<','p','P','X','D','H','d']
cmap_ter = LinearSegmentedColormap.from_list('', ['forestgreen','yellow','indianred','brown','w',])

size = 80
fig = plt.figure(figsize=(6,8))
gs = GridSpec(1,2,left = 0.09, right = 0.95, hspace=0.1, wspace=0.2, top = 0.9, bottom = 0.08, width_ratios = [1,0.05])
ax = plt.subplot(gs[0], projection=ccrs.PlateCarree())
ax.add_feature(cfeature.OCEAN, color = 'azure')
#ax.add_feature(cfeature.LAND)
#ax.add_feature(cfeature.RIVERS, facecolor = 'darkblue', linewidths = 1.25)
#tiler = EsriTerrain()

lon = elevation.lon.values
lat = elevation.lat.values
elev_values = elevation.values

contour = ax.contourf(lon, lat, elev_values, levels = np.arange(0,5001,200), cmap=cmap_ter, transform=ccrs.PlateCarree(), alpha = 0.75)#, linewidths = 0.75)

#ax.add_image(tiler, 7, interpolation='bilinear')
ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='darkcyan', facecolor='none', linewidth=2.5)  # same teal as the Amazon outline in the other figures
# Add geometry to map
ax.add_geometries([ring], crs=ccrs.PlateCarree(), facecolor='none', edgecolor='k', linewidth=2, linestyle='-')


# Offset for the label (in degrees)
offset_lon = 0.2   # small horizontal offset if needed
offset_lat = 0.2   # vertical offset to lift text above the corner

# Add "D01" label above top-left corner
ax.text(lon_min + offset_lon, lat_max + offset_lat,
        'D01', transform=ccrs.PlateCarree(),
        fontsize=12, fontweight='bold', color='k',
        ha='left', va='bottom')  # Align text nicely

for j,city in enumerate(coord.Ciudad.values):
    if city == 'Guyana':
        plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                    label = 'Cayenne', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                    linewidth = 2.5)
    elif city == 'Bolivia':
        plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                    label = 'Cochabamba', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                    linewidth = 2.5, zorder = 3)
    elif city == 'SaoPaulo':
        plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                    label = 'São Paulo', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                    linewidth = 2.5, zorder = 3)
    elif city == 'BuenosAires':
        plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                    label = 'Buenos Aires', marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                    linewidth = 2.5)
    else:
        plt.scatter(coord[coord.Ciudad == city].Longitud.values, coord[coord.Ciudad == city].Latitud.values,
                    label = DISPLAY.get(city, city), marker = markers[j], s = size, edgecolor = 'purple', facecolors = "None", 
                    linewidth = 2.5, zorder = 3)
ax.add_feature(cfeature.BORDERS, linewidth=0.5, linestyle = ':')
ax.add_feature(cfeature.COASTLINE, linewidth=1.5)
plt.legend(ncol = 4, bbox_to_anchor = (0.5,1.17), loc = 'upper center', frameon = False, fontsize = 12)

gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='grey', alpha = 0.3, linestyle = ':', linewidth = 0.3)  # very faint grid
gl.right_labels = False; gl.top_labels = False
gl.xlabel_style = {'size': 12}; gl.ylabel_style = {'size': 12}
#ax.set_extent([-34.5, -82, -53, 13])
move = 3
ax.set_extent([lon_min - move, lon_max + move, lat_min - move, lat_max + move], crs=ccrs.PlateCarree())

cax = plt.subplot(gs[1])
bar = plt.colorbar(contour, orientation='vertical', cax=cax, shrink = 0.6, ticks = np.arange(0,5000.1,1000))
bar.set_label('Elevation (m)', fontsize = 12)
bar.ax.tick_params(labelsize = 12)

plt.savefig(f'{path_figs}Study_area.pdf', bbox_inches = 'tight', dpi = 300)
plt.savefig(f'{path_figs}Study_area.jpg', bbox_inches = 'tight', dpi = 300)