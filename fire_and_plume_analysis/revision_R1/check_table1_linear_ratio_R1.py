"""Checks that Table 1 scenario mortality = baseline mortality x (WRF PM_scen / PM_ref), cell by cell."""
# Check how Table 1 scenario mortality relates to WRF PM ratio; implied fire fractions
import numpy as np, xarray as xr
from scipy.interpolate import griddata
R='/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
w=R+'WRF_Results/'
def ld(f):
    d=xr.open_dataset(w+f).PM2_5_DRY.loc['2020-01-01':'2020-12-31'][0]; return d
ref=ld('PM2_5_All_fires_active_yearmean.nc'); nam=ld('PM2_5_No_amazon_fires_yearmean.nc'); nsa=ld('PM2_5_No_SA_fires_yearmean.nc')
lat=ref.XLAT.values; lon=ref.XLONG.values
print('WRF extent lat',lat.min(),lat.max(),'lon',lon.min(),lon.max(),'shape',lat.shape)
m=xr.open_dataset(R+'Health/mort_NCD+LRI.nc')
LON,LAT=np.meshgrid(m.lon.values,m.lat.values)
pts=np.c_[lon.ravel(),lat.ravel()]
def rg(a): return griddata(pts,a.values.ravel(),(LON,LAT),method='nearest')
r_am=rg(nam)/rg(ref); r_sa=rg(nsa)/rg(ref); pref=rg(ref)
pop=xr.open_dataset(R+'Health/SEDAC_2020_lonlat_ncregrid.nc')['pop'].values
cc=xr.open_dataset(R+'Health/country_codes_lonlat.nc')['UNSD'].values
names={}; 
for l in open(R+'Health/countries_list.txt'):
    p=l.strip().split()
    if len(p)>=2 and p[0].isdigit(): names[int(p[0])]=' '.join(p[1:])
md=m.mort_dist.values
print('mort_dist total',np.nansum(md))
print('PM25 var in mort file: min/mean/max',np.nanmin(m.PM25.values),np.nanmean(m.PM25.values),np.nanmax(m.PM25.values))
tot={}
for c in ['Bolivia','Brazil','Peru','Colombia','Argentina','Chile','Paraguay']:
    ids=[k for k,v in names.items() if c.lower() in v.lower()]
    if not ids: print('no id',c); continue
    msk=np.isin(cc,ids)
    base=np.nansum(md[msk]); am=np.nansum((md*r_am)[msk]); sa=np.nansum((md*r_sa)[msk])
    pw=lambda x: np.nansum((x*pop)[msk])/np.nansum(pop[msk])
    print(f'{c:10s} base {base:9.0f} noAm(lin) {am:9.0f} noSA(lin) {sa:9.0f} | popw PMref {pw(pref):6.1f} fireAm frac {1-pw(rg(nam))/pw(pref):.2f} ACAG popw {pw(m.PM25.values):6.1f}')
msk=np.isfinite(md)
print('SA lin: base',np.nansum(md),'noAm',np.nansum(md*r_am),'noSA',np.nansum(md*r_sa))
