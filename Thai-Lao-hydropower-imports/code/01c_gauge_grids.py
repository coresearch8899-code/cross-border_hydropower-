"""Gauge-based monthly rainfall grids over the same areas, regional subsets from the IRI Data Library: GPCC full data v2018 (0.25 deg, to 2016)
and PREC/L (0.5 deg, to 2026). Writes raw/gpcc_monthly.csv and raw/precl_monthly.csv (mm per month). Usage: python 01c_gauge_grids.py [gpcc|precl]"""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import sys,io,requests,numpy as np,pandas as pd,xarray as xr
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import importlib;B=importlib.import_module('01b_rain_checks').B
U='https://iridl.ldeo.columbia.edu/SOURCES/';R='T/(Jan 1991)/(Dec 2026)/RANGEEDGES/X/97.5/108.5/RANGEEDGES/Y/8/28/RANGEEDGES/data.nc'
J={'gpcc':('.WCRP/.GCOS/.GPCC/.FDP/.version2018/.0p25/.prcp/','prcp',.125),'precl':('.NOAA/.NCEP/.CPC/.PRECL/.v1p0/.deg0p5/.rain/','rain',.25)}
def go(n):
    p,v,h=J[n];r=requests.get(U+p+R,timeout=110);r.raise_for_status();d=xr.load_dataset(io.BytesIO(r.content),decode_times=False);x=d[v];un=x.attrs.get('units')
    assert 'months since 1960' in d['T'].attrs['units'];t=pd.PeriodIndex([pd.Period('1960-01','M')+int(np.floor(k)) for k in d['T'].values]).to_timestamp();o={}
    for b,(a,c,e,f) in B.items():                 # cells that overlap the outer edge of the ERA5 boxes, weighted by overlap
        w=lambda g,lo,hi:np.clip(np.minimum(g+h,hi+.125)-np.maximum(g-h,lo-.125),0,None)
        W=np.outer(w(x.Y.values,a,c),w(x.X.values,e,f));z=x.transpose('T','Y','X').values.astype(float);z=np.where((z<0)|(z>1e4),np.nan,z);ok=~np.isnan(z);o[b]=np.nansum(z*W,(1,2))/(ok*W).sum((1,2))
    y=pd.DataFrame(o,index=t);y.index.name='t'
    if 'day' in un: y=y.mul(y.index.days_in_month,axis=0)
    y.round(2).to_csv(ROOT+f'raw/{n}_monthly.csv');print(n,un,y.shape,y.index[-1].date(),'mm/yr',(12*y.mean()).round(0).to_dict(),flush=True)
if __name__=='__main__':
    for n in sys.argv[1:] or J: go(n)
