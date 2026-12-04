"""Reviewer 1 (ACP revision) - hotspot statistics from the FIRMS VIIRS S-NPP grid.

(1) Seasonal share of hotspot detections inside / outside the biogeographic Amazon (Fig. 1 comment).
(2) Annual hotspot totals inside the Amazon, 2013-2023, and each year relative to 2020
    (how representative the WRF-Chem year 2020 is).
Inputs : Fire_Amazon/Hotspots_count_2013-2023_South_America_FIRMS.nc, Fire_Amazon/Amazonas.shp
Output : Fire_Amazon/Figures_paper/R1_hotspot_stats_{seasonal,annual}.csv
A cell counts as Amazonian if its centre falls inside the Amazon polygon (0.75 deg CAMS grid).
"""
import numpy as np, pandas as pd, xarray as xr, geopandas as gpd
from shapely.geometry import Point
from shapely.ops import unary_union

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
hs = xr.open_dataset(f'{R}Hotspots_count_2013-2023_South_America_FIRMS.nc').Hotspots
ama = unary_union(gpd.read_file(f'{R}Amazonas.shp').to_crs(4326).geometry)
LAT, LON = np.meshgrid(hs.latitude.values, hs.longitude.values, indexing='ij')
inside = np.vectorize(lambda y, x: ama.contains(Point(x, y)))(LAT, LON)
mask = xr.DataArray(inside, coords={'latitude': hs.latitude, 'longitude': hs.longitude},
                    dims=('latitude', 'longitude'))

tot = hs.sum(['latitude', 'longitude'])
ins = hs.where(mask).sum(['latitude', 'longitude'])

seas = pd.DataFrame({'total': tot.groupby('time.season').sum().to_series(),
                     'inside_amazon': ins.groupby('time.season').sum().to_series()})
seas['pct_inside'] = 100 * seas.inside_amazon / seas.total
seas = seas.loc[['DJF', 'MAM', 'JJA', 'SON']]
yr = pd.DataFrame({'total': tot.groupby('time.year').sum().to_series(),
                   'inside_amazon': ins.groupby('time.year').sum().to_series()})
yr['pct_inside'] = 100 * yr.inside_amazon / yr.total
yr['inside_rel_2020'] = yr.inside_amazon / yr.loc[2020, 'inside_amazon']
yr['total_rel_2020'] = yr.total / yr.loc[2020, 'total']
print(seas.round(1)); print(yr.round(3))
print('mean 2013-2023 inside/2020 = %.3f, min %.3f, max %.3f' %
      (yr.inside_rel_2020.mean(), yr.inside_rel_2020.min(), yr.inside_rel_2020.max()))
print('rank of 2020 (inside, descending):', int(yr.inside_amazon.rank(ascending=False)[2020]))
seas.to_csv(f'{R}Figures_paper/R1_hotspot_stats_seasonal.csv')
yr.to_csv(f'{R}Figures_paper/R1_hotspot_stats_annual.csv')
