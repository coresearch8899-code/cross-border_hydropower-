"""Uncertainty and stress tests: direct tests of differences, joint block bootstrap of shares and ratios, metered Hongsa,
period differences, dry-year severity, held-out prediction. Writes data/uncertainty.json. Effects are per one-SD DRIER 12 months."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import sys,json;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
from scipy import stats
m=load();M=m.loc['2011-03':'2025-12'].copy();S='rain_th_s12';C=['dem','cap_hongsa'];O={}
def est(d,y,s=S,c=C,**k):
    r=ols(d,y,[s]+c,**k);b,se=-r.params[s],r.bse[s];return {'b':b,'se':se,'lo':b-1.96*se,'hi':b+1.96*se,'p':r.pvalues[s],'n':int(r.nobs)}
# 1. direct tests
m['imp_minus_hydro']=m.imp-m.hydro;m['lao_minus_hydro']=m.lao_hydro-m.hydro;m['imp_plus_hydro']=m.imp+m.hydro;m['net_minus_hydro']=m.netimp-m.hydro
m['hongsa_x']=m.hongsa_metered.where(m.hongsa_metered.notna(),m.hongsa);m['lao_hydro_metered']=m.imp-m.hongsa_x-m.malaysia
f=pd.read_csv(D+'hongsa_metered_monthly.csv',index_col=0,parse_dates=True).reindex(m.index);w=f.hongsa_gwh.notna()
m['lao_no_grid']=m.lao_hydro_metered.where(~w,m.lao_hydro_metered-f.laogrid_imp_gwh)                       # also without purchases from the domestic Lao grid
m['lao_all_metered']=m.lao_hydro_metered.where(~w,m.imp-f.hongsa_gwh-f.malaysia_gwh-f.laogrid_imp_gwh)   # Malaysia metered as well
m['lag1']=m[S].shift(1);M=m.loc['2011-03':'2025-12'].copy()
O['direct']={y:est(M,y) for y in('netimp','imp_minus_hydro','lao_minus_hydro','net_minus_hydro','imp_plus_hydro')}
O['lag1']={y:est(M,y,'lag1') for y in('hydro','lao_hydro','imp','exp','fossil','gas','coal','re')}
# 2. joint bootstrap (rows of all equations resampled together in circular blocks of months)
YY=['hydro','imp','exp','fossil','gas','lao_hydro'];W=X(M,[S]+C);j=list(W.columns).index(S);A=W.values.astype(float);Z=M[YY].values;n=len(M);rng=np.random.default_rng(11)
def fit(i): return -np.linalg.lstsq(A[i],Z[i],rcond=None)[0][j]
def quant(b):
    b=np.atleast_2d(b);need=-b[:,0]-b[:,1]+b[:,2];return np.c_[-b[:,0]/need,-b[:,1]/need,b[:,2]/need,(b[:,2]-b[:,1])/need,b[:,1]/b[:,0],b[:,3]/-b[:,0],need,b[:,1]-b[:,0]]
QN=['share_hydro','share_imports','share_exports','share_trade','ratio_imports','ratio_fossil','need','imp_minus_hydro']
O['point']=dict(zip(QN,map(float,quant(fit(np.arange(n)))[0])));O['boot']={}
for L in(6,12,24):
    B=[]
    for _ in range(5000):
        st=rng.integers(0,n,-(-n//L));B.append(fit(((st[:,None]+np.arange(L))%n).ravel()[:n]))
    q=quant(np.array(B));O['boot'][L]={k:list(np.percentile(q[:,i],[2.5,97.5])) for i,k in enumerate(QN)}
    O['boot'][L]['P_import_share_gt_hydro']=float((q[:,1]>q[:,0]).mean());O['boot'][L]['P_trade_gt_hydro']=float((q[:,3]>q[:,0]).mean());O['boot'][L]['beta']={y:list(np.percentile(np.array(B)[:,i],[2.5,97.5])) for i,y in enumerate(YY)}
# 3. Hongsa: metered replacement, error statistics, Monte Carlo of the monthly allocation
q=M.dropna(subset=['hongsa_metered']);x=q.hongsa-q.hongsa_metered
O['hongsa']={'mae':x.abs().mean(),'rmse':(x**2).mean()**.5,'max':x.abs().max(),'lao_metered':est(M,'lao_hydro_metered'),'lao_no_grid':est(M,'lao_no_grid'),'lao_all_metered':est(M,'lao_all_metered')}
g=M.dropna(subset=['hongsa_metered']);cp=g.cap_lao*g.h;yy=g.index.year
O['hongsa']['cf']={int(y):[float((g[v].groupby(yy).sum()/cp.groupby(yy).sum())[y]) for v in('lao_hydro_metered','lao_no_grid')] for y in(2023,2024)};O['hongsa']['grid']={int(y):[float(f.laogrid_imp_gwh.groupby(f.index.year).sum()[y]),float(f.laogrid_exp_gwh.groupby(f.index.year).sum()[y])] for y in(2023,2024)}
M['resid_metered']=M.hongsa_x+M.malaysia;O['hongsa']['hongsa_metered_effect']=est(M,'resid_metered')
rho=np.mean([np.corrcoef(g.values[:-1],g.values[1:])[0,1] for _,g in x.groupby(x.index.year)]);sd=x.std();O['hongsa']['rho1']=rho;O['hongsa']['sd']=sd
op=(M.cap_hongsa>0).values;yr=M.index.year.values;R1=max(rho,0);H=np.linalg.pinv(A)[j];T=[]
for _ in range(5000):
    e=np.zeros(n);u=rng.normal(size=n)*sd*np.sqrt(1-R1**2);e[0]=rng.normal()*sd
    for i in range(1,n): e[i]=R1*e[i-1]+u[i]
    e*=op
    for y in np.unique(yr[op]): k=(yr==y)&op;e[k]-=e[k].mean()          # annual totals are observed, so errors sum to zero in each year
    T.append(-H@(M.lao_hydro.values+e))
O['hongsa']['mc']={'mean':float(np.mean(T)),'sd':float(np.std(T)),'lo':float(np.percentile(T,2.5)),'hi':float(np.percentile(T,97.5))}
# 4. before and after November 2019
P={}
for y in('hydro','lao_hydro','imp','exp','netimp','fossil','gas','imp_plus_hydro'):
    a,b=est(M.loc[:'2019-10'],y),est(M.loc['2019-11':],y);d=b['b']-a['b'];s=(a['se']**2+b['se']**2)**.5
    M['rx']=M[S]*M.post;r=ols(M,y,[S,'rx']+C);P[y]={'pre':a,'post':b,'diff':d,'se':s,'lo':d-1.96*s,'hi':d+1.96*s,'p':2*stats.norm.sf(abs(d/s)),'int':-r.params['rx'],'int_se':r.bse['rx'],'int_p':r.pvalues['rx']}
O['period']=P
for i in(2,3,4): M[f'rr{i}']=M[S]*(M.regime==i)
r=ols(M,'imp',[S,'rr2','rr3','rr4']+C);O['by_fleet']={}
for i in(1,2,3,4):
    v=np.zeros(len(r.params));v[list(r.params.index).index(S)]=-1
    if i>1:v[list(r.params.index).index(f'rr{i}')]=-1
    t=r.t_test(v);O['by_fleet'][i]={'b':float(np.squeeze(t.effect)),'se':float(np.squeeze(t.sd)),'n':int((M.regime==i).sum()),'cap':float(M.cap_lao[M.regime==i].mean())}
f=r.f_test('rr2=0,rr3=0,rr4=0');O['by_fleet']['p_equal']=float(f.pvalue)
M['imp_per_gw']=M.lao_hydro/M.cap_lao*1000;O['lcf_period']={}
for nme,d in(('pre',M.loc[:'2019-10']),('post',M.loc['2019-11':])): O['lcf_period'][nme]=est(d,'lcf',c=[])
L='rain_la_s12';O['lao_rain_period']={nme:{'imp':est(d,'imp',L),'lao_hydro':est(d,'lao_hydro',L),'lcf':est(d,'lcf',L,[])} for nme,d in(('pre',M.loc[:'2019-10']),('post',M.loc['2019-11':]))}
# 5. severity: slope on the dry and wet side, and bins
Q={}
M['dry']=np.minimum(M[S],0);M['wet']=np.maximum(M[S],0)
for y in('hydro','imp','exp','netimp','fossil','lcf'):
    r=ols(M,y,['dry','wet']+(C if y!='lcf' else []));t=r.t_test('dry-wet=0');Q[y]={'dry':(-r.params['dry'],r.bse['dry']),'wet':(-r.params['wet'],r.bse['wet']),'p_equal':float(t.pvalue)}
bins={'below -1':M[S]<=-1,'-1 to -0.5':(M[S]>-1)&(M[S]<=-.5),'above 0.5':M[S]>.5};BB={'n':{k:int(v.sum()) for k,v in bins.items()},'years':{k:sorted(set(M.index.year[v])) for k,v in bins.items()}};BB['n']['reference']=int(n-sum(BB['n'].values()))
for i,k in enumerate(bins): M[f'b{i}']=bins[k]*1.
for y in('hydro','imp','exp','netimp','fossil'):
    r=ols(M,y,['b0','b1','b2']+C);BB[y]={k:(r.params[f'b{i}'],r.bse[f'b{i}']) for i,k in enumerate(bins)}
O['severity']=Q;O['bins']=BB
# 6. held-out prediction
E=m.loc['2011-03':'2026-10'].copy();tr=E.index<'2026';H6={}
def ho(y,cols,reg,trend,tr,te):
    W=X(E,cols,reg=reg,trend=trend);A=W[tr];A=A.loc[:,A.nunique()>1];A=sm.add_constant(A,has_constant='add');r=np.linalg.lstsq(A.values.astype(float),E.loc[tr,y].values,rcond=None)[0];B=W[te].copy();B['const']=1.;return B[A.columns].values.astype(float)@r
te=~tr
for y in('hydro','imp','netimp','fossil'):
    o=E.loc[te,y].values;p1=ho(y,[S]+C,True,1,tr,te);p0=ho(y,C,True,1,tr,te);H6[y]={'obs_mean':o.mean(),'pred_rain':p1.mean(),'pred_norain':p0.mean(),'rmse_rain':float(np.sqrt(((o-p1)**2).mean())),'rmse_norain':float(np.sqrt(((o-p0)**2).mean()))}
H6['rain_2026']=E.loc[te,S].round(2).tolist()
ew=[];roll=m.rain_th.rolling(12,min_periods=12).sum()
for y in range(2016,2027):
    c=roll.loc['1992':str(y-1)];k=c.groupby(c.index.month);E['past']=(roll-k.mean().reindex(roll.index.month).values)/k.std().reindex(roll.index.month).values   # climatology from earlier years only
    a=E.index.year<y;b=E.index.year==y;o=E.loc[b,'lcf'].values;p1=ho('lcf',['past'],False,0,a,b);p0=ho('lcf',[],False,0,a,b);ew.append([y,o.mean(),p1.mean(),p0.mean(),((o-p1)**2).mean(),((o-p0)**2).mean(),E.loc[b,'past'].mean()])
ew=pd.DataFrame(ew,columns=['year','obs','pred_rain','pred_norain','mse_rain','mse_norain','rain']);H6['expanding']=ew.round(2).to_dict('records')
H6['rmse_monthly']=[float(ew.mse_rain.mean()**.5),float(ew.mse_norain.mean()**.5)];H6['rmse_annual']=[float(((ew.obs-ew.pred_rain)**2).mean()**.5),float(((ew.obs-ew.pred_norain)**2).mean()**.5)];H6['years_better']=int((ew.mse_rain<ew.mse_norain).sum())
O['heldout']=H6
# 7. EPPO-EGAT reconciliation
a=pd.read_csv(D+'egat_annual.csv',index_col=0);g=m.groupby(m.index.year)[['imp','exp']].sum().loc[2011:2025];O['reconcile']={int(y):{'eppo':g.imp[y],'egat':a.laos_gwh[y]+a.malaysia_gwh[y],'diff':g.imp[y]-a.laos_gwh[y]-a.malaysia_gwh[y],'exp':g.exp[y],'edl':a.edl_export_gwh[y]} for y in g.index}
json.dump(O,open(D+'uncertainty.json','w'),indent=1,default=lambda v: float(v) if np.ndim(v)==0 else list(map(float,v)))
if __name__=='__main__': print(json.dumps(O,indent=None,default=lambda v: round(float(v),3)))
