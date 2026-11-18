"""Statistics behind Fig. 3 / Figs. S20-S21: seasonal grid-point Pearson r between plume-masked pollutant
(CAMS, Amazon-origin objects, daily mean) and daily hotspot counts, for the OLD and the FIRMS hotspot grid.
Replicates cells 4 and 15 of Diagnostics_Amazon_Objects.ipynb. Reports share of valid cells with significant
(+)/(-) r, median significant r, and r around each city (3x3 cells)."""
import numpy as np, pandas as pd, xarray as xr, xskillscore as xs
P='/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
grids={'OLD':P+'Fire_Amazon/Hotspots_count_2013-2023_South_America_combined.nc','FIRMS':P+'Fire_Amazon/Hotspots_count_2013-2023_South_America_FIRMS.nc'}
coord=pd.read_csv(P+'Fire_Amazon/Station_data/CiudadesLL.csv'); coord=coord[~coord.Ciudad.isin(['BuenosAires','Leticia'])]
thr={'pm2p5':30,'pm10':50}
obj={}
for var in ['pm2p5','pm10','tcco']:
    ds=xr.open_dataset(f'{P}Fire_Amazon/filtered_labels_{var}_onset_in_amazon.nc')
    if var in thr:
        c1=(ds.latitude>0)&(ds.longitude>-50)&(ds[var]>thr[var]); c2=(ds.latitude>7)&(ds.longitude>-59)&(ds.longitude<-50)&(ds[var]>thr[var])
        ds=ds.where(~(c1|c2),drop=True)
    obj[var]=ds[var].where(ds.Objects>0).resample(time='D').mean()
rows=[]
for gname,g in grids.items():
    fire=xr.open_dataset(g)['Hotspots']
    for var,o in obj.items():
        for sea in ['DJF','MAM','JJA','SON']:
            a=o.where(o['time.season']==sea,drop=True); f=fire.where(fire['time.season']==sea,drop=True)
            a,f=xr.align(a,f,join='inner')
            r=xs.pearson_r(a,f,dim='time',skipna=True); p=xs.pearson_r_p_value(a,f,dim='time',skipna=True)
            v=np.isfinite(r); sp=(p<0.05)&(r>0); sn=(p<0.05)&(r<0)
            row=dict(grid=gname,var=var,season=sea,valid=int(v.sum()),sig_pos_pct=float(100*sp.sum()/v.sum()),sig_neg_pct=float(100*sn.sum()/v.sum()),
                     med_r_sigpos=float(r.where(sp).median()) if sp.sum() else np.nan)
            for _,c in coord.iterrows():
                sub=r.sel(latitude=slice(c.Latitud-1.2,c.Latitud+1.2),longitude=slice(c.Longitud-1.2,c.Longitud+1.2))
                row[c.Ciudad]=float(sub.mean())
            rows.append(row)
df=pd.DataFrame(rows); pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
print(df.round(2).to_string(index=False))
df.to_csv(P+'Fire_Amazon/Figures_paper/hotspot_correlation_stats_old_vs_firms.csv',index=False)
