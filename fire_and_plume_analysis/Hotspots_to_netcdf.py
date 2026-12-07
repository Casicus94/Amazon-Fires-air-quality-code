"""Grid VIIRS S-NPP 375 m active-fire detections (NASA FIRMS archive CSV) to the daily 0.75-degree
CAMS grid used in the study (latitude -56..14.5, longitude -85..-32.5, 95 x 71 cells).

Output: NetCDF with variable 'Hotspots' = number of detections per grid cell and day (2013-2023).
Each detection is assigned to the nearest grid-cell centre.

This replaces the earlier version of this script, which looped over the detections of each year
but took their coordinates from the first rows of the whole 2013-2023 archive (lat[i], lon[i] with
i counted within the year). Daily totals were therefore correct, but the positions were correct
only for 2013. The paper uses the corrected grid (Hotspots_count_2013-2023_South_America_FIRMS.nc).

Usage:
  python3 Hotspots_to_netcdf.py fire_archive_SV-C2_XXXX.csv output.nc [--types 0,1,2,3]
  --types: FIRMS detection types to keep (0 vegetation fire, 1 active volcano, 2 other static
           land source, 3 offshore). Default: all types.
"""
import argparse
import numpy as np
import pandas as pd
import xarray as xr

LAT0, LON0, STEP, NLAT, NLON = -56.0, -85.0, 0.75, 95, 71
T0, T1 = pd.Timestamp('2013-01-01'), pd.Timestamp('2023-12-31')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('out')
    ap.add_argument('--types', default='0,1,2,3')
    a = ap.parse_args()
    keep = [int(t) for t in a.types.split(',')]

    times = pd.date_range(T0, T1)
    out = np.zeros((len(times), NLAT, NLON), np.float32)
    cols = ['latitude', 'longitude', 'acq_date', 'type']
    for df in pd.read_csv(a.csv, usecols=cols, chunksize=2_000_000):
        df = df[df['type'].isin(keep)]
        t = (pd.to_datetime(df['acq_date']) - T0).dt.days.values
        # every array below is built from the same rows of the same chunk, so the date and
        # the position of each detection always belong together
        iy = np.floor((df['latitude'].values - LAT0) / STEP + 0.5).astype(int)
        ix = np.floor((df['longitude'].values - LON0) / STEP + 0.5).astype(int)
        ok = (t >= 0) & (t < len(times)) & (iy >= 0) & (iy < NLAT) & (ix >= 0) & (ix < NLON)
        np.add.at(out, (t[ok], iy[ok], ix[ok]), 1)

    da = xr.DataArray(out, dims=('time', 'latitude', 'longitude'), name='Hotspots',
                      coords={'time': times,
                              'latitude': (LAT0 + STEP * np.arange(NLAT)).astype('float32'),
                              'longitude': (LON0 + STEP * np.arange(NLON)).astype('float32')})
    da.attrs['long_name'] = 'VIIRS S-NPP 375 m active-fire detections per grid cell and day'
    da.to_dataset().to_netcdf(a.out)
    s = da.sum(['latitude', 'longitude']).to_series()
    print('annual totals:', s.groupby(s.index.year).sum().astype(int).to_dict())


if __name__ == '__main__':
    main()
