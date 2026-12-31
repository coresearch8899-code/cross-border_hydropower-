"""Downloads for the rainfall sensitivity checks: CHIRPS v2.0 monthly box means (NOAA CoastWatch ERDDAP) and
GSOD daily station rainfall with report counts (NOAA NCEI). Writes raw/chirps_monthly.csv and raw/gsod_daily.csv."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import io,time,requests,pandas as pd
from concurrent.futures import ThreadPoolExecutor
B={'bhumibol':(17.5,19.5,98.25,99.25),'sirikit':(18.0,19.25,100.5,101.0),'khwae':(14.75,16.0,98.5,99.0),
'phong':(16.5,17.0,101.75,102.25),'rajja':(9.0,9.25,98.5,98.75),
'theun':(17.5,18.5,104.5,105.25),'ngum':(18.75,19.75,102.75,103.75),'boloven':(14.75,15.25,106.5,107.0),'mekong':(19.75,21.25,100.75,102.5),
'sekong':(15.25,16.0,106.75,107.25),'lancang':(22.0,27.0,99.25,100.75)}
E='https://coastwatch.pfeg.noaa.gov/erddap/griddap/chirps20GlobalMonthlyP05.csv?precip'
ST=[48300,48327,48328,48330,48351,48376,48450]
def get(u):
    for k in range(5):
        r=requests.get(u,timeout=120)
        if r.status_code==200: return r.text
        if r.status_code==404: return None
        time.sleep(3*(k+1))
    raise RuntimeError(f'{r.status_code} {u[:160]} {r.text[:200]}')
def chirps(j):                                   # cells within the outer edge of the ERA5 boxes
    b,(t0,t1)=j;a,c,d,e=B[b];q=.125-.025;s=2 if b=='lancang' else 1
    x=pd.read_csv(io.StringIO(get(f'{E}%5B({t0}):1:({t1})%5D%5B({a-q:.3f}):{s}:({c+q:.3f})%5D%5B({d-q:.3f}):{s}:({e+q:.3f})%5D')),skiprows=[1])
    x['t']=pd.to_datetime(x.time).dt.tz_localize(None).dt.to_period('M').dt.to_timestamp();return x.groupby('t').precip.mean().rename(b)
def gsod(j):
    s,y=j;t=get(f'https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/{y}/{s}099999.csv')
    if t is None: return None
    d=pd.read_csv(io.StringIO(t),dtype=str);return pd.DataFrame({'station':s,'day':d.DATE,'prcp_in':d.PRCP.astype(float),'flag':d.PRCP_ATTRIBUTES.str.strip(),'n_reports':d.TEMP_ATTRIBUTES.astype(float)})
def run_gsod():
    with ThreadPoolExecutor(5) as ex: g=[x for x in ex.map(gsod,[(s,y) for s in ST for y in range(2007,2025)]) if x is not None]
    pd.concat(g).to_csv(ROOT+'raw/gsod_daily.csv',index=False)
def run_chirps():
    P=[('1991-01-01','2002-12-01'),('2003-01-01','2014-12-01'),('2015-01-01','last')];J=[(b,p) for b in B for p in P]
    with ThreadPoolExecutor(4) as ex: r=list(ex.map(chirps,J))
    pd.concat([pd.concat([x for x in r if x.name==b]) for b in B],axis=1).round(2).to_csv(ROOT+'raw/chirps_monthly.csv')
if __name__=='__main__':
    with ThreadPoolExecutor(2) as ex: [f.result() for f in (ex.submit(run_gsod),ex.submit(run_chirps))]
    print(pd.read_csv(ROOT+'raw/chirps_monthly.csv').tail(3));print(pd.read_csv(ROOT+'raw/gsod_daily.csv').groupby('station').size())
