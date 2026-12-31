"""Rainfall data quality: station completeness, and the main regression with other rainfall sources. Writes data/rain_quality.json."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import sys,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
m=load();S='rain_th_s12';C=['dem','cap_hongsa'];O={}
ST={48300:('Mae Hong Son',None),48327:('Chiang Mai','bhumibol'),48328:('Lampang',None),48330:('Phrae',None),48351:('Uttaradit','sirikit'),48376:('Tak','bhumibol'),48450:('Kanchanaburi','khwae')}
days=pd.date_range('2007-01-01','2024-12-31');rd=pd.read_csv(ROOT+'raw/rain_daily.csv',index_col=0,parse_dates=True)
g=pd.read_csv(ROOT+'raw/gsod_daily.csv',parse_dates=['day']);g['mm']=g.prcp_in.where(g.prcp_in<99)*25.4
er=rd[['bhumibol','sirikit','khwae']].mean(axis=1).reindex(days);wetm=np.isin(days.month,range(5,11));Q={};gs={};gh={}
for s,(nm,_) in ST.items():
    x=pd.read_csv(ROOT+f'raw/ghcn_TH0000{s}.csv',header=None);x.index=pd.to_datetime(x[1].astype(str));x=x[~x.index.duplicated()]
    fl=x[5].notna();x.loc[fl,3]=np.nan;v=(x[3]/10).reindex(days);lis=v.notna();k=g[g.station==s].drop_duplicates('day').set_index('day').reindex(days)
    q=k.mm.copy();gs[s]=q;gh[s]=v
    un=~lis;c=un&q.notna()
    Q[s]={'name':nm,'listed_pct':100*lis.mean(),'listed_wet':100*lis[wetm].mean(),'listed_dry':100*lis[~wetm].mean(),'n_flagged':int(fl.loc['2007':'2024'].sum()),'era5_listed_wet':er[lis&(v>0)&wetm].mean(),'era5_listed_zero_wet':er[lis&(v==0)&wetm].mean(),'era5_unlisted_wet':er[un&wetm].mean(),
      'gsod_pct':100*q.notna().mean(),'gsod_report_pct':100*k.n_reports.notna().mean(),'unlisted_with_gsod':int(c.sum()),'of_which_dry':100*(q[c]<=.3).mean(),'mm_missed_share':100*q[c].sum()/max(q[c].sum()+v[q.notna()].sum(),1),'flags':k.flag.value_counts().to_dict()}
O['stations']=Q
def index(mon):                                    # monthly station totals -> standardised 12-month index
    a=[];
    for s in mon: k=mon[s];c=k.groupby(k.index.month);a.append(k-c.transform('mean'))
    r=pd.concat(a,axis=1).mean(axis=1).rolling(12,min_periods=12).mean();return (r-r.mean())/r.std()
def monthly(d,miss): 
    r=d.resample('MS').sum();return r.where(d.isna().resample('MS').sum()<=miss) if miss is not None else r
IDX={'ghcn_zero':index({s:monthly(v,None) for s,v in gh.items()})}
u={s:gh[s].fillna(gs[s]) for s in gh}                # GHCN where listed, otherwise GSOD; remaining gaps stay missing
O['union_complete_pct']={s:100*u[s].notna().mean() for s in u}
for miss in(3,5):
    mon={s:monthly(u[s]*1.,miss) for s in u};O[f'union_months_ok_{miss}']={s:100*float(mon[s].notna().mean()) for s in u}
    IDX[f'union_{miss}']=index(mon)
TH={'bhumibol':779.2,'sirikit':500,'khwae':1020,'phong':25.2,'rajja':240};LA={'theun':1896.3,'ngum':866,'boloven':480,'mekong':1220}
def wavg(d,w): return sum(d[k]*v for k,v in w.items())/sum(w.values())
def s12(x):
    r=x.rolling(12,min_periods=12).sum();b=r.loc['1992':'2025'].dropna();c=b.groupby(b.index.month);return (r-c.mean().reindex(r.index.month).values)/c.std().reindex(r.index.month).values
for n in('chirps','gpcc','precl'):
    ch=pd.read_csv(ROOT+f'raw/{n}_monthly.csv',index_col=0,parse_dates=True);IDX[n]=s12(wavg(ch,TH));m[n+'_la']=s12(wavg(ch,LA))
for k,v in IDX.items(): m[k]=v
M=m.loc['2011-03':'2025-12'].copy();O['index']={}
Y=['hydro','lao_hydro','imp','exp','fossil','gas','coal','re']
for k in IDX:
    d=M.dropna(subset=[k]);o={y:(lambda r:(-r.params[k],r.bse[k]))(ols(d,y,[k]+C)) for y in Y};o['n']=len(d);o['corr_era5']=float(d[[k,S]].corr().iloc[0,1]);O['index'][k]=o
O['joint']={}
for k,a,b in(('era5',S,'rain_la_s12'),('chirps','chirps','chirps_la'),('precl','precl','precl_la'),('gpcc','gpcc','gpcc_la')):
    d=M.dropna(subset=[a,b]);O['joint'][k]={y:(lambda r:(-r.params[a],r.bse[a],-r.params[b],r.bse[b]))(ols(d,y,[a,b]+C)) for y in('hydro','lao_hydro','imp')};O['joint'][k]['corr']=float(d[[a,b]].corr().iloc[0,1]);O['joint'][k]['n']=len(d)
O['period']={}
for k,a,b in(('era5',S,'rain_la_s12'),('chirps','chirps','chirps_la'),('precl','precl','precl_la')):
    O['period'][k]={}
    for nme,d in(('pre',M.loc[:'2019-10']),('post',M.loc['2019-11':])):
        d=d.dropna(subset=[a,b]);O['period'][k][nme]={w:{y:(lambda r:(-r.params[v],r.bse[v]))(ols(d,y,[v]+C)) for y in('hydro','lao_hydro','imp')} for w,v in(('thai',a),('lao',b))};O['period'][k][nme]['n']=len(d);O['period'][k][nme]['corr']=float(d[[a,b]].corr().iloc[0,1])
json.dump(O,open(D+'rain_quality.json','w'),indent=1,default=lambda v: float(v) if np.ndim(v)==0 else list(map(float,v)))
