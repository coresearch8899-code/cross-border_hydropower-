"""Catchment and portfolio comparisons with four rainfall products, with paired (block) bootstrap. Writes data/portfolio.json.
Shortfalls are in % of the mean; 'slope' is the % change in portfolio rainfall per SD of Thai rainfall (= correlation x CV)."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import sys,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
m=load();r=m[[c for c in m if c.startswith('r_') and c.count('_')==1]].rename(columns=lambda c:c[2:])
def wy(d): y=d.index.year+(d.index.month>=5);return d.groupby(y).sum(min_count=12).loc[1992:2026].dropna()
g=lambda n:wy(pd.read_csv(ROOT+f'raw/{n}_monthly.csv',index_col=0,parse_dates=True)[r.columns])
AR={'ERA5':wy(r),'CHIRPS':g('chirps'),'PRECL':g('precl'),'GPCC':g('gpcc')};AR.update({k+' common':AR[k].loc[1992:2016] for k in list(AR)})      # the 25 water years covered by all four
TH={'bhumibol':779.2,'sirikit':500,'khwae':1020,'phong':25.2,'rajja':240};now={'theun':1896.3,'ngum':866,'boloven':480,'mekong':1220};A=3407.3
P={'current':now,'signed':dict(now,mekong=4280,sekong=347.3),'signed_lancang':dict(now,mekong=2750,lancang=1530,sekong=347.3),'south':dict(now,boloven=480+A/2,sekong=A/2)}
def wavg(d,w): return sum(d[k]*v for k,v in w.items())/sum(w.values())
MN=['corr','third','fifth','cv','slope'];O={}
def met(T,x):                       # T (B,n), x (B,n) -> (B,5)
    n=T.shape[1];o=np.argsort(T,axis=1,kind='stable');mu=x.mean(1,keepdims=True);xp=100*(x/mu-1);s=np.take_along_axis(xp,o,1)
    c=((T-T.mean(1,keepdims=True))*(x-mu)).mean(1)/(T.std(1)*x.std(1));cv=xp.std(1,ddof=1);return np.c_[c,s[:,:n//3].mean(1),s[:,:n//5].mean(1),cv,c*cv]
q=lambda z:dict(zip(MN,np.percentile(z,[2.5,97.5],axis=0).T.tolist()))
for nm,a in AR.items():
    n=len(a);T=wavg(a,TH).values[None];V={k:wavg(a,w).values[None] for k,w in P.items()};V.update({'area_'+k:a[k].values[None] for k in ['theun','ngum','boloven','mekong','sekong','lancang']})
    o={'n':n,'years':[int(a.index[0]),int(a.index[-1])],'point':{k:dict(zip(MN,met(T,v)[0].tolist())) for k,v in V.items()},'thai':dict(zip(MN,met(T,T)[0].tolist()))}
    z=np.sort((T[0]-T[0].mean())/T[0].std(ddof=1));o['implied_fifth']={k:o['point'][k]['slope']*float(z[:n//5].mean()) for k in P}
    for L in(1,3,5):
        rng=np.random.default_rng(5);i=((rng.integers(0,n,(5000,-(-n//L)))[:,:,None]+np.arange(L))%n).reshape(5000,-1)[:,:n]
        B={k:met(T[0][i],v[0][i]) for k,v in V.items()};o[f'ci_L{L}']={k:q(v) for k,v in B.items()}
        o[f'diff_L{L}']={k:q(B[k]-B['current']) for k in('signed','signed_lancang','south')};o[f'diff_L{L}']['south_vs_signed']=q(B['south']-B['signed']);o[f'P_south_gain_L{L}']={k:float((B['south'][:,2]>B[k][:,2]).mean()) for k in('current','signed')}
    O[nm]=o
json.dump(O,open(D+'portfolio.json','w'),indent=1)
if __name__=='__main__':
    for nm,o in O.items():
        print(nm,o['n'],o['years'],'Thai',{k:round(v,2) for k,v in o['thai'].items()})
        for k in o['point']: print('   %-16s'%k,' '.join(f'{x}={o["point"][k][x]:6.2f}[{o["ci_L3"][k][x][0]:.2f},{o["ci_L3"][k][x][1]:.2f}]' for x in MN))
        for k in o['diff_L1']: print('   d %-16s'%k,' '.join(f'{x}[{o["diff_L1"][k][x][0]:.2f},{o["diff_L1"][k][x][1]:.2f}]' for x in MN),'| L3',' '.join(f'{x}[{o["diff_L3"][k][x][0]:.2f},{o["diff_L3"][k][x][1]:.2f}]' for x in MN[:3]))
        print('   implied fifth',{k:round(v,1) for k,v in o['implied_fifth'].items()})
