"""Builds the monthly analysis file: separates Lao hydropower from Hongsa lignite and attaches rainfall."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import pandas as pd,numpy as np
D=ROOT+'data/';m=pd.read_csv(D+'eppo_monthly.csv',index_col=0,parse_dates=True);a=pd.read_csv(D+'egat_annual.csv').set_index('year')
# 1. Hongsa: official fuel burn x yield calibrated on metered flows 2023-24
h=pd.read_csv(D+'hongsa_metered_monthly.csv',index_col=0,parse_dates=True).hongsa_gwh
hy=h.groupby(h.index.year).sum();yld=(hy/a.overseas_coal_mt.loc[hy.index]);Y=hy.sum()/a.overseas_coal_mt.loc[hy.index].sum()
dom=a.ipp_coal_mt/a.ipp_coal_gwh; k=dom.dropna().mean()
burn=a.overseas_coal_mt.copy()
tot={2017:18.43,2018:19.13,2019:18.17}                    # IPP total including overseas (annual reports)
for y,t in tot.items(): burn[y]=t-k*a.ipp_coal_gwh[y]
hon=burn*Y; hon[2015]=(491*(24*213)+491*24*60)*.80/1000   # assumed: units 1-2 from COD at 80% (no fuel data for 2015)
a['hongsa_gwh']=hon.fillna(0);a['lao_hydro_gwh']=a.laos_gwh-a.hongsa_gwh
# 2. contracted Lao hydropower capacity (MW) by commercial operation date
cap=pd.Series(0.,index=m.index)
for d,mw in [('1998-04',214),('1999-09',126),('2010-04',948),('2011-03',597),('2012-12',220),('2019-09',269),('2019-11',1220),('2019-12',354),('2022-08',514.3)]: cap[m.index>=d]+=mw
hcap=pd.Series(0.,index=m.index)
for d in('2015-06','2015-11','2016-03'): hcap[m.index>=d]+=491
m['cap_lao']=cap;m['cap_hongsa']=hcap;hrs=m.index.days_in_month*24/1000
a['cap_twh']=(cap*hrs).groupby(m.index.year).sum()/1000;a['lao_cf']=a.lao_hydro_gwh/1000/a.cap_twh
w=hcap*hrs;m['hongsa']=w/w.groupby(m.index.year).transform('sum').replace(0,np.nan)*m.index.year.map(a.hongsa_gwh);m['hongsa']=m.hongsa.fillna(0)
m.loc['2026','hongsa']=(w*a.hongsa_gwh.loc[2021:2025].sum()/w.loc['2021':'2025'].sum()).loc['2026']  # assumed for 2026
m['hongsa_metered']=h
m['malaysia']=m.index.year.map(a.malaysia_gwh)*m.index.days_in_month/np.where(m.index.is_leap_year,366,365);m['malaysia']=m.malaysia.fillna(110/12)
m['lao_hydro']=m.imp-m.hongsa-m.malaysia
# 3. rainfall, capacity-weighted
r=pd.read_csv(ROOT+'raw/rain_daily.csv',index_col=0,parse_dates=True).loc[:'2026-10-31'].resample('MS').sum(min_count=27)
TH={'bhumibol':779.2,'sirikit':500,'khwae':720+300,'phong':25.2,'rajja':240}
m['rain_th']=sum(r[k]*v for k,v in TH.items())/sum(TH.values())
LA={'theun':948+434+514.3,'ngum':597+269,'boloven':126+354,'mekong':1220}  # fixed end-of-sample weights (hydro PPAs)
m['rain_la']=sum(r[k]*v for k,v in LA.items())/sum(LA.values())
m['rain_la_nomek']=sum(r[k]*v for k,v in LA.items() if k!='mekong')/(sum(LA.values())-1220)
m.join(r.add_prefix('r_')).to_csv(D+'monthly_panel.csv');a.to_csv(D+'annual_panel.csv')
if __name__=='__main__':
    print('yield GWh/kt',yld.round(4).to_dict(),round(Y,1),'IPP burn kt/GWh',dom.dropna().round(4).to_dict())
    m2=m.groupby(m.index.year)[['hydro','gas','coal','tot2','imp']].sum()/1000
    print(a[['inflow_mcm','laos_gwh','hongsa_gwh','lao_hydro_gwh','cap_twh','lao_cf','edl_export_gwh']].join(m2.hydro).round(3).to_string())
    b=a.loc[2011:2025].join(m2);b['r_th']=m.rain_th.groupby(m.index.year).sum();b['r_la']=m.rain_la.groupby(m.index.year).sum()
    print(b[['inflow_mcm','hydro','lao_cf','r_th','r_la','edl_export_gwh','lao_hydro_gwh']].corr(method='pearson').round(2))
