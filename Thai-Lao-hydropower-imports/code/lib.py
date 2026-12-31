import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import pandas as pd,numpy as np,statsmodels.api as sm
D=ROOT+'data/'
def load():
    m=pd.read_csv(D+'monthly_panel.csv',index_col=0,parse_dates=True);h=m.index.days_in_month*24/1000
    m['h']=h;m['lcf']=m.lao_hydro/(m.cap_lao*h)*100
    m['fossil']=m.gas+m.coal+m.oil2+m.diesel2;m['fossil_nohong']=m.fossil
    m['dem']=m.tot2-m.exp;m['netimp']=m.imp-m.exp
    for n in [c for c in m if c.startswith('rain') or c.startswith('r_')]:
        for k in(3,6,12,24):
            x=m[n].rolling(k,min_periods=k).sum();g=x.loc['1992':'2025'].groupby(x.loc['1992':'2025'].index.month)
            mu,sd=g.mean(),g.std();m[f'{n}_s{k}']=(x-mu.reindex(x.index.month).values)/sd.reindex(x.index.month).values
    m['regime']=np.select([m.index<'2012-12',m.index<'2019-09',m.index<'2022-08'],[1,2,3],4)
    m['post']=(m.index>='2019-11')*1.
    return m
def X(d,cols,reg=True,trend=1,mfe=True):
    x=d[cols].copy()
    if mfe: x=x.join(pd.get_dummies(d.index.month,prefix='m',drop_first=True).set_index(d.index).astype(float))
    if reg and d.regime.nunique()>1: x=x.join(pd.get_dummies(d.regime,prefix='r',drop_first=True).astype(float))
    t=(d.index.year+d.index.month/12-2018)/10
    for p in range(1,trend+1): x[f't{p}']=t**p
    x=x.loc[:,x.nunique()>1]
    return sm.add_constant(x)
def ols(d,y,cols,L=12,**k):
    q=d.dropna(subset=[y]+cols);return sm.OLS(q[y],X(q,cols,**k)).fit(cov_type='HAC',cov_kwds={'maxlags':L,'use_correction':True})
def iv(d,y,endog,inst,ctrl=[],L=12,**k):
    q=d.dropna(subset=[y]+endog+inst+ctrl);W=X(q,ctrl,**k);Z=W.join(q[inst]);A=q[endog].join(W)
    Zv,Av,yv=Z.values.astype(float),A.values.astype(float),q[y].values
    Ah=Zv@np.linalg.lstsq(Zv,Av,rcond=None)[0];B=np.linalg.inv(Ah.T@Av);b=B@(Ah.T@yv);u=yv-Av@b
    s=Ah*u[:,None];S=s.T@s
    for l in range(1,L+1): G=s[l:].T@s[:-l];S+=(1-l/(L+1))*(G+G.T)
    n,kk=Av.shape;V=B@S@B.T*n/(n-kk)
    f=sm.OLS(q[endog[0]],sm.add_constant(Z,has_constant='skip')).fit(cov_type='HAC',cov_kwds={'maxlags':L,'use_correction':True})
    F=float(np.squeeze(f.f_test(','.join(f'{i}=0' for i in inst)).fvalue))
    return b[:len(endog)],np.sqrt(np.diag(V))[:len(endog)],F,n
