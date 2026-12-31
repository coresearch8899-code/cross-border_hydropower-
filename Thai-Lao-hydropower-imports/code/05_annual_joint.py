"""Shared drought, catchment hedge values, annual regressions, ENSO, gas/CO2 conversions."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import sys,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
from scipy import stats
m=load();r=m[[c for c in m if c.startswith('r_') and c.count('_')==1]+['rain_th','rain_la']].copy()
yr=r.index.year+(r.index.month>=5);a=r.groupby(yr).sum(min_count=12).loc[1992:2026]   # May-April water years, labelled by end year
z=(a-a.mean())/a.std();n=len(z);rng=np.random.default_rng(1)
print('water years',n);out={}
for c in z.columns:
    if c=='rain_th':continue
    b=[np.corrcoef(*z.iloc[i][['rain_th',c]].values.T)[0,1] for i in(rng.integers(0,n,n) for _ in range(2000))]
    k=n//3;dry=z.rain_th.rank()<=k;pd_=(z[c].rank()<=k)[dry].mean();out[c]=(np.corrcoef(z.rain_th,z[c])[0,1],*np.percentile(b,[2.5,97.5]),pd_,z[c][dry].mean())
    print(c,np.round(out[c],2))
an=pd.read_csv(D+'annual_panel.csv',index_col=0).loc[2011:2025];mm=m.groupby(m.index.year)[['hydro','gas','coal','tot2','imp','exp','fossil']].sum();an=an.join(mm)
an['th12']=m.rain_th_s12[m.index.month==12].groupby(lambda t:t.year).first();an['la12']=m.rain_la_s12[m.index.month==12].groupby(lambda t:t.year).first()
print(an[['inflow_mcm','th12','la12','lao_cf','hydro','edl_export_gwh']].round(2).to_string())
for x in('inflow_mcm','th12','la12'):
    for s in(an,an.drop(2015)):
        p=stats.pearsonr(s[x],s.lao_cf);sp=stats.spearmanr(s[x],s.lao_cf);print(x,len(s),'lao_cf r=%.2f p=%.3f rho=%.2f p=%.3f'%(*p,*sp),' edl r=%.2f p=%.3f'%stats.pearsonr(s[x],s.edl_export_gwh))
dry=an.nsmallest(5,'inflow_mcm').index;wet=an.nlargest(5,'inflow_mcm').index
print('dry',list(dry),an.loc[dry,['lao_cf','edl_export_gwh']].mean().round(3).to_dict(),'wet',list(wet),an.loc[wet,['lao_cf','edl_export_gwh']].mean().round(3).to_dict())
e=[l.split() for l in open(ROOT+'raw/nino34.txt') if len(l.split())==13];e=pd.Series({pd.Timestamp(int(l[0]),i+1,1):float(l[i+1]) for l in e for i in range(12)});e=e[e>-90]
ws=e[(e.index.month>=6)&(e.index.month<=11)].groupby(lambda t:t.year+1).mean().loc[1992:2026]
for c in('rain_th','rain_la'): print('ENSO JJASON',c,'r=%.2f p=%.4f'%stats.pearsonr(ws.reindex(z.index),z[c]))
json.dump({'corr':out,'enso':{c:stats.pearsonr(ws.reindex(z.index),z[c])[:2] for c in('rain_th','rain_la')}},open(D+'joint.json','w'),default=float,indent=1);z.to_csv(D+'water_year_rain.csv');an.to_csv(D+'annual_analysis.csv')
