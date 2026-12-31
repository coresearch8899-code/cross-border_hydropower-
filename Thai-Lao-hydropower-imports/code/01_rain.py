"""Daily ERA5 rainfall for boxes over the hydropower catchments, from the Open-Meteo archive on AWS.
Usage: python 01_rain.py   (writes raw/rain_daily.csv, mean mm/day per box, local time UTC+7)"""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import time,omfiles,numpy as np,pandas as pd,s3fs,sys
from concurrent.futures import ThreadPoolExecutor
B={ # lat0,lat1,lon0,lon1 (cell centres, 0.25 deg)
'bhumibol':(17.5,19.5,98.25,99.25),'sirikit':(18.0,19.25,100.5,101.0),'khwae':(14.75,16.0,98.5,99.0),
'phong':(16.5,17.0,101.75,102.25),'rajja':(9.0,9.25,98.5,98.75),
'theun':(17.5,18.5,104.5,105.25),'ngum':(18.75,19.75,102.75,103.75),'boloven':(14.75,15.25,106.5,107.0),'mekong':(19.75,21.25,100.75,102.5),
'sekong':(15.25,16.0,106.75,107.25),'lancang':(22.0,27.0,99.25,100.75)}
fs=s3fs.S3FileSystem(anon=True,client_kwargs={'region_name':'us-west-2'},config_kwargs={'max_pool_connections':40})
P='openmeteo/data/copernicus_era5/precipitation/'
def rd(n,b):
    a,c,d,e=B[b]
    for k in range(4):
        try:
            x=omfiles.OmFileReader.from_fsspec(fs,P+n)[round((a+90)*4):round((c+90)*4)+1,round((d+180)*4):round((e+180)*4)+1,:]
            return np.nanmean(np.where(np.isnan(x).all((0,1)),0,x),(0,1)) if not np.isnan(x).all() else np.full(x.shape[2],np.nan)
        except Exception as er: E=er; time.sleep(1)
    print(n,b,E,flush=True); return None
J=[(f'year_{y}.om',b,pd.Timestamp(y,1,1)) for y in range(1991,2022) for b in B]+[(f'chunk_{c}.om',b,pd.Timestamp('1970-01-01')+pd.Timedelta(hours=504*c)) for c in range(904,990) for b in B]
def f(j):
    x=rd(j[0],j[1]); 
    return None if x is None else pd.DataFrame({'t':pd.date_range(j[2],periods=len(x),freq='h'),'b':j[1],'p':x})
with ThreadPoolExecutor(24) as ex: r=[x for x in ex.map(f,J) if x is not None]
d=pd.concat(r).dropna().drop_duplicates(['t','b']); d['day']=(d.t+pd.Timedelta(hours=7)).dt.floor('D')
g=d.groupby(['day','b']).p.agg(['sum','count']).reset_index()
g[g['count']>=17].pivot(index='day',columns='b',values='sum').round(3).to_csv(ROOT+'raw/rain_daily.csv'); print('done',flush=True)
