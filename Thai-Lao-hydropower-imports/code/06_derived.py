"""Derived quantities quoted in the text: shares, energy, gas, CO2, planned capacity and portfolio correlation."""
import os,sys,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
R=json.load(open(D+'results.json'));b={k:v[0] for k,v in R['R']['Baseline'].items() if k!='n'};o={}
need=-b['hydro']-b['imp']+b['exp'];o['need_gwh_month']=need
o['share_thai_hydro'],o['share_imports'],o['share_exports']=-b['hydro']/need,-b['imp']/need,b['exp']/need
o['annual_twh']={k:v*12/1000 for k,v in b.items()}
hv=560562e6/81377e6                      # scf per kWh, EGAT and IPP gas plants 2025 (EGAT annual report)
o['scf_per_kwh']=hv
se=R['R']['Baseline']['gas'][1]
for n,g in(('gas_central',b['gas']),('gas_lo',b['gas']-1.96*se),('gas_hi',b['gas']+1.96*se)):
    scf=g*12e6*hv; o[n]={'bcf':scf/1e9,'lng_mt':scf/1e9/48.0,'co2_mt':scf*1.0e-3*1.0551*56.1/1e9}   # 1,000 Btu/scf; 56.1 kg CO2/GJ
s=-R['lcf']['lcf_th'][0]/100;s=abs(R['lcf']['lcf_th'][0])/100
o['lost_twh_current']=4462*8.76*s/1000;o['lost_twh_planned']=3407.3*8.76*s/1000
m=load();r=m[[c for c in m if c.startswith('r_') and c.count('_')==1]+['rain_th']];yr=r.index.year+(r.index.month>=5)
a=r.groupby(yr).sum(min_count=12).loc[1992:2026];z=(a-a.mean())/a.std();T=z.rain_th
now={'r_theun':1896.3,'r_ngum':866,'r_boloven':480,'r_mekong':1220}
def port(w):
    x=sum(a[k]*v for k,v in w.items())/sum(w.values());x=(x-x.mean())/x.std();dry=T.rank()<=11
    return {'corr':float(np.corrcoef(T,x)[0,1]),'dry_mean_z':float(x[dry].mean())}
nw=dict(now);nw['r_mekong']+=3060;nw['r_sekong']=347.3
al=dict(now);al['r_mekong']+=3060/2;al['r_lancang']=3060/2;al['r_sekong']=347.3
so=dict(now);so['r_boloven']+=3407.3/2;so['r_sekong']=3407.3/2
o['portfolio']={'current':port(now),'planned, local rain':port(nw),'planned, half of mainstem from Lancang':port(al),'same MW in south':port(so)}
M=m.loc['2011-03':'2025-12'].copy();M['other']=M.hongsa+M.malaysia
q=ols(M,'other',['rain_th_s12','dem','cap_hongsa']);o['hongsa_malaysia_effect']=(-q.params['rain_th_s12'],q.bse['rain_th_s12'])
for f in(.95,1.05):
    M['x']=M.imp-M.hongsa*f-M.malaysia;q=ols(M,'x',['rain_th_s12','dem','cap_hongsa']);o[f'lao_hydro_yield_x{f}']=(-q.params['rain_th_s12'],q.bse['rain_th_s12'])
q=ols(M[M.index<'2015-06'],'imp',['rain_th_s12','dem']);o['imports_before_hongsa']=(-q.params['rain_th_s12'],q.bse['rain_th_s12'],int(q.nobs))
an=pd.read_csv(D+'annual_analysis.csv',index_col=0);x=sm.OLS(an.lao_cf*100,sm.add_constant(an.th12)).fit(cov_type='HC1');o['annual_cf_slope']=(x.params['th12'],x.bse['th12'])
mm=M.groupby(M.index.year).sum()
o['share_imports_2011']=float(m.loc['2011','imp'].sum()/m.loc['2011','tot2'].sum());o['share_imports_2025']=float(m.loc['2025','imp'].sum()/m.loc['2025','tot2'].sum())
o['mean_monthly']={k:float(M[k].mean()) for k in('hydro','lao_hydro','imp','exp','gas','fossil','tot2')}
o['z']={int(y):[round(float(T[y]),2)] for y in T.index}
json.dump(o,open(D+'derived.json','w'),default=float,indent=1);print(json.dumps(o,default=float,indent=0))
P={'current':now,'planned, local rain':nw,'planned, half of mainstem from Lancang':al,'same MW in south':so}
dry=T.rank()<=11
def short(w):
    x=sum(a[k]*v for k,v in w.items())/sum(w.values());return 100*(x[dry].mean()/x.mean()-1)
o['dry_third_rain_pct']={k:float(short(w)) for k,w in P.items()};o['dry_third_rain_pct_area']={k:float(100*(a[k][dry].mean()/a[k].mean()-1)) for k in a};o['cv_area']={k:float(100*a[k].std()/a[k].mean()) for k in a}
q5=T.rank()<=7;o['dry_fifth_rain_pct']={k:float(100*((sum(a[c]*v for c,v in w.items()))[q5].mean()/(sum(a[c]*v for c,v in w.items())).mean()-1)) for k,w in P.items()}
json.dump(o,open(D+'derived.json','w'),default=float,indent=1)
for k in('dry_third_rain_pct','dry_fifth_rain_pct','dry_third_rain_pct_area','cv_area'): print(k,{x:round(y,1) for x,y in o[k].items()})
