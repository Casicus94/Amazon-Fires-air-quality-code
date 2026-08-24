#Brendan Steffens, March 12th, 2026
#Purpose is to plot the gridcell-level mortality and country level mortality and 
#population normalized country level mortality for the baseline Van Donkelaar mortality.
#=================================================================================
import matplotlib as mpl
import xarray as xr
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import glob
import argparse
import sys
sys.path.insert(0, '/work/mm0062/b302085')
from MPIC_tools import *
begin()
#=================================================================================
#Directories and files
figures_directory = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Figures/'
mortality_file    = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Health/mort_NCD+LRI.nc'
population_file   = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Health/SEDAC_2020_lonlat_ncregrid.nc'
population_dataset = xr.open_dataset(population_file)
population_data    = population_dataset['pop']
mortality_dataset  = xr.open_dataset(mortality_file)
mort_dist=mortality_dataset['mort_dist']
mort_ave=mortality_dataset['mort_ave']
#--------------------------------------------------------------------------------
#Countries info
country_codes_file_name  = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Health/country_codes_lonlat.nc'
country_codes_dataset    = xr.open_dataset(country_codes_file_name)
country_codes_data       = country_codes_dataset['UNSD']  # UNSD, not GBD: GBD groups small overseas territories under their metropole's code (e.g. France = French Guiana = 80)
countries_list_file_name = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Health/countries_list.txt'
country_names, country_IDs  = read_country_list(countries_list_file_name)
#---------------------------------------------------------------------------------
#Compute the population-weighted average mortality for each gridcell, and then sum over all gridcells to get the total mortality.
mort_ave_pop_weighted = xr.zeros_like(mort_ave)
#Now loop over the countries, and for each country, identify the gridcells that belong to that country, 
#and sum the population-weighted-mortality over those gridcells to get the 
#population-weighted-country-level mortality for that country, and then fill in the appropriate value in the mort_ave_pop_weighted array.
print('Calculating population-weighted-country-level mortality...')
for country_name, country_ID in zip(country_names, country_IDs):
    print(f'Processing {country_name}...')
    #Identify the gridcells that belong to this country
    country_gridcells = (country_codes_data == country_ID)
    #Calculate the population-weighted mortality for this country
    mort_ave_pop_weighted_country = (mort_dist * population_data * country_gridcells).sum(dim=['lat','lon']) / (population_data * country_gridcells).sum(dim=['lat','lon'])
    #Fill in the appropriate value in the mort_ave_pop_weighted array
    mort_ave_pop_weighted = xr.where(country_gridcells, mort_ave_pop_weighted_country, mort_ave_pop_weighted)
#=================================================================================
#Print the min, mean, and max of the mort_dist and mort_ave data.
print(f'mort_dist - Min: {int(np.min(mort_dist))}, Mean: {int(np.mean(mort_dist))}, Max: {int(np.max(mort_dist))}')
print(f'mort_ave - Min: {int(np.min(mort_ave))}, Mean: {int(np.mean(mort_ave))}, Max: {int(np.max(mort_ave))}')
#--------------------------------------------------------------------------------
#Print the min, mean, and max of the mort_ave_pop_weighted data.
print(f'mort_ave_pop_weighted - Min: {int(np.min(mort_ave_pop_weighted))}, Mean: {int(np.mean(mort_ave_pop_weighted))}, Max: {int(np.max(mort_ave_pop_weighted))}')
#===============================================================================
#PLOTTING: 1 row and 3 columns, with the first column being the gridcell-level mortality, 
#the second column being the country-level mortality, and the third column being 
#the population-weighted-country-level mortality.
#===============================================================================
linebreak('=')
print('Now plotting...')
linebreak('=')
# Set color maps and porperties 
proj = ccrs.PlateCarree()
transform = ccrs.PlateCarree()
cmap=plt.cm.gist_heat
cmap=cmap.reversed()
ncolors =225#It was 225 originally
gridcell_levels = [0,1,10,50,100,500,1000]
country_levels = [0,100,500,1000,2500,5000,7500,10000,25000,50000,75000,100000]
pop_weighted_levels = [0,10,25,50,75,100,250,500,750,1000,1500,2000]
gridcell_ticks = gridcell_levels
country_ticks =  country_levels
pop_weighted_ticks = pop_weighted_levels
gridcell_norm = mpl.colors.BoundaryNorm(gridcell_levels, ncolors)
country_norm = mpl.colors.BoundaryNorm(country_levels, ncolors)
pop_weighted_norm = mpl.colors.BoundaryNorm(pop_weighted_levels, ncolors)

#Figure and axis
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16, 6), subplot_kw={'projection': proj})

#Extracting longitude and latitude from the departments file
lon=mortality_dataset['lon'][:]
lat=mortality_dataset['lat'][:]

#The actual contour plot
mort_dist_cf = ax1.contourf(lon, lat, mort_dist, norm=gridcell_norm, levels=gridcell_levels, cmap=cmap, transform=transform, extend='max')
mort_ave_cf  = ax2.contourf(lon, lat, mort_ave,  norm=country_norm,  levels=country_levels,  cmap=cmap, transform=transform, extend='max')
mort_ave_pop_weighted_cf = ax3.contourf(lon, lat, mort_ave_pop_weighted,  norm=pop_weighted_norm,  levels=pop_weighted_levels,  cmap=cmap, transform=transform, extend='max')
#Colorbars
cbar_shrink=1
cbar1 = fig.colorbar(mort_dist_cf, ax=ax1, shrink=cbar_shrink, aspect=40, pad=0.07, orientation='vertical',ticks=gridcell_ticks)
cbar1.ax.tick_params(labelsize=13)
cbar1.set_label('Mortality', fontsize=15)

cbar2 = fig.colorbar(mort_ave_cf, ax=ax2, shrink=cbar_shrink, aspect=40, pad=0.07, orientation='vertical',ticks=country_ticks)
cbar2.ax.tick_params(labelsize=13)
cbar2.set_label('Mortality', fontsize=15)

cbar3 = fig.colorbar(mort_ave_pop_weighted_cf, ax=ax3, shrink=cbar_shrink, aspect=40, pad=0.07, orientation='vertical',ticks=pop_weighted_ticks)
cbar3.ax.tick_params(labelsize=13)
cbar3.set_label('Population-Weighted Mortality', fontsize=15)

for ax in (ax1,ax2,ax3):
    ax.add_feature(cfeature.COASTLINE, alpha=0.5)
    ax.add_feature(cfeature.BORDERS,alpha=0.5,linewidth=2)
    ax.add_feature(cfeature.STATES,alpha=0.5,linewidth=0.3)

    #Axes labels
    ax.set_xlabel('Longitude', fontsize=15)
    ax.set_ylabel('Latitude', fontsize=15)

#Tight layout
fig.tight_layout()

#Save figure
figure_name=f'{figures_directory}baseline_mortality.png'
print(f'Saving figure {figure_name}')
plt.savefig(figure_name)
linebreak('=')