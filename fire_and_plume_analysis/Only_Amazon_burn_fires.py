import xarray as xr
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import Point, box
from shapely.vectorized import contains
import os
import pdb
import sys

# Load the Amazon Rainforest Shapefile
path = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
amazon_shapefile = f'{path}Amazonas.shp'
amazon = gpd.read_file(amazon_shapefile)

# Load the NetCDF File
pollutant = sys.argv[1] #'pm2p5' 'pm10' 'co' 'tcco'
netcdf_file = f'{path}labels_2013-01-01-2023-12-31_{pollutant}_90_40_20.nc'
chunk_size = {'time':'auto'}

data = xr.open_dataset(netcdf_file)

# Convert NetCDF data to a Pandas DataFrame
# Assuming the NetCDF file has variables `latitude`, `longitude`, `time`, and `label_id`
var_name = [i for i in data.data_vars][0]

# Extract the Required Data Efficiently
latitudes = data['latitude']
longitudes = data['longitude']
data = data.rename({'valid_time':'time'})
times = data['time']
objects = data['Objects']
var_name = data[var_name]  

# Identify Initial Timestep for Each Object Efficiently
# Flatten the `Objects` array and create a mask for each time step
# Get unique object IDs excluding zero
obj_ids = np.unique(data.Objects.values)
obj_ids = obj_ids[obj_ids != 0]

obj_inside_amazon = []

# Get bounding box of Amazon shapefile
min_lon, min_lat, max_lon, max_lat = amazon.total_bounds

# Iterate over each unique object ID
for i, obj_id in enumerate(obj_ids):
    if i % 500 == 0:
        print(f'Label number {obj_id} ({i+1}/{len(obj_ids)})')
    
    # Compute the first time for the object
    first_time = data.where(data.Objects == obj_id).mean(dim=['latitude', 'longitude']).dropna(dim = 'time').time[0]
    
    # Get latitude and longitude for the given time
    lats = data.Objects.where(data.Objects == obj_id, drop = True).loc[first_time]
    lats = lats.where(lats.notnull(), drop = True).latitude.values
    longs = data.Objects.where(data.Objects == obj_id, drop = True).loc[first_time]
    longs = longs.where(longs.notnull(), drop = True).longitude.values
    
    # Check if we have enough points to make a meaningful assessment
    points = [Point(lon, lat) for lon, lat in zip(longs, lats)]

    # Filter points based on geographic criteria: latitude > 0 (north of equator) and longitude < -50° (east of 50°W)
    #points_in_exclusion_zone = [point for point in points if point.y > 0 and point.x < -50]
    
    # If a significant number of points are in the exclusion zone, skip this object
    #if len(points_in_exclusion_zone) / len(points) > 0.000:
        # Skip this object because it's mostly in the north/east exclusion zone
    #    continue
    
    # Otherwise, proceed with checking if it is inside the Amazon polygon
    inside_count = sum(amazon.contains(point) for point in points)
    
    # Calculate the percentage of points inside the Amazon polygon
    if inside_count.values[0] / len(points) >= 0.65:
        obj_inside_amazon.append(obj_id)

# Create a boolean mask for filtering
boolean_mask = data['Objects'].isin(obj_inside_amazon)

# Use xr.where() to apply the condition
# If condition is True, keep pm2p5 values; if False, set to 0
filtered_data = data.copy()
filtered_data['Objects'] = xr.where(boolean_mask, data['Objects'], 0)

filtered_data.to_netcdf(f'{path}filtered_labels_{pollutant}_onset_in_amazon.nc')
