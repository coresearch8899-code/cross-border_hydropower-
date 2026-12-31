"""Main and robustness estimates. Effects are for a one-SD *drier* 12-month period (sign reversed), GWh per month."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import sys,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
import glob
m=load();M=m.loc['2011-03':'2025-12'].copy()
# gauge index
def gauge(ids):
    o=[]
    for s in ids:
        g=pd.read_csv(ROOT+f'raw/ghcn_{s}.csv',header=None,usecols=[1,3]);g.index=pd.to_datetime(g[1].astype(str));x=g[3]/10;x=x[~x.index.duplicated()]
        k=x.loc['2007':'2024'].resample('MS').sum()  # unlisted days count as dry (checked in 09_rain_quality.py); the archive is incomplete after 2024, so later months are not used
        g=k.loc['2007':'2024'].groupby(k.loc['2007':'2024'].index.month);o.append((k-g.mean().reindex(k.index.month).values).rename(s))
    a=pd.concat(o,axis=1,sort=True).mean(axis=1);r=a.rolling(12,min_periods=12).mean()*12;return (r-r.mean())/r.std()
M['gauge_th']=gauge(['TH000048300','TH000048327','TH000048328','TH000048330','TH000048351','TH000048376','TH000048450'])
M['eq_th']=M[['r_bhumibol_s12','r_sirikit_s12','r_khwae_s12']].mean(axis=1);M['eq_th']/=M.eq_th.std()
print('gauge corr',M[['gauge_th','rain_th_s12']].corr().round(2).values.tolist(),M.gauge_th.count())
Y=['hydro','lao_hydro','imp','exp','fossil','gas','coal','re'];S='rain_th_s12'
def row(d,s=S,ctrl=['dem','cap_hongsa'],**k):
    o={}
    for y in Y:
        r=ols(d,y,[s]+ctrl,**k);o[y]=(-r.params[s],r.bse[s],r.pvalues[s])
    o['n']=int(r.nobs);return o
R={'Baseline':row(M),'No demand control':row(M,ctrl=['cap_hongsa']),'Quadratic trend':row(M,trend=2),'HAC 24 lags':row(M,L=24),
'Excluding 2015':row(M[M.index.year!=2015]),'Before November 2019':row(M.loc[:'2019-10']),'From November 2019':row(M.loc['2019-11':]),
'Extended to October 2026':row(m.loc['2011-03':'2026-10']),'Equal catchment weights':row(M,'eq_th'),'Rain gauges (to 2024)':row(M.loc[:'2024'],'gauge_th'),'24-month rainfall':row(M,'rain_th_s24'),'6-month rainfall':row(M,'rain_th_s6'),
'Without lignite capacity control':row(M,ctrl=['dem']),'Lao rainfall index':row(M,'rain_la_s12')}
q=M.copy()
q2=q.join(pd.DataFrame({f'pm{i}':((q.index.month==i)&(q.index>='2019-11'))*1. for i in range(2,13)},index=q.index))
R['Season by fleet period']=row(q2,ctrl=['dem','cap_hongsa']+[f'pm{i}' for i in range(2,13)])
for k,v in R.items(): print(f'{k:28s}',' '.join(f'{y}={v[y][0]:.0f}({v[y][1]:.0f})' for y in Y),v['n'])
L={y:[] for y in Y}
for yr in range(2011,2026):
    v=row(M[M.index.year!=yr]); [L[y].append(v[y][0]) for y in Y]
print('leave-one-year',{y:(round(min(L[y])),round(max(L[y]))) for y in Y})
# placebo: circular shift of the rainfall index by whole years within 1992-2025
s=m.loc['1992':'2025',S];P={y:[] for y in Y}
for k in range(1,34):
    z=pd.Series(np.roll(s.values,12*k),index=s.index);d=M.copy();d['z']=z
    for y in Y: P[y].append(-ols(d,y,['z','dem','cap_hongsa']).params['z'])
B=R['Baseline'];pl={y:(sum(abs(x)>=abs(B[y][0]) for x in P[y])+1)/34 for y in Y};print('placebo p',pl)
# ratios to domestic hydro loss (IV) 
I={}
for y in['imp','lao_hydro','exp','fossil','gas']:
    b,se,F,n=iv(M,y,['hydro'],[S],['dem','cap_hongsa']);I[y]=(b[0],se[0],F,n)
print('IV per GWh of hydro',{k:tuple(np.round(v,2)) for k,v in I.items()})
A={}
d=M;c={y:ols(d,y,['rain_th_s12','rain_la_s12','dem','cap_hongsa']) for y in['lao_hydro','hydro','lcf']}
print('horse race',{y:[(round(-r.params[k],1),round(r.bse[k],1)) for k in('rain_th_s12','rain_la_s12')] for y,r in c.items()})
r=ols(M,'lcf',[S]);A['lcf_th']=(-r.params[S],r.bse[S]);r=ols(M,'lcf',['rain_la_s12']);A['lcf_la']=(-r.params['rain_la_s12'],r.bse['rain_la_s12']);print(A,M.lcf.mean())
json.dump({'R':R,'loo':{y:(min(L[y]),max(L[y])) for y in Y},'placebo':pl,'iv':I,'lcf':A},open(D+'results.json','w'),default=float,indent=1)
