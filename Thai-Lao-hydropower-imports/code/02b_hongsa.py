"""Metered flows 2023-2024 (Bunnak, 2025): monthly Hongsa output, Malaysian imports and trade with the domestic Lao grid (GWh).
Each file also holds the first hours of the next year, so only rows of the file's own year are kept. The Lao grid is labelled
EDL_* in the 2023 file and laos_* in the 2024 file. Writes data/hongsa_metered_monthly.csv and data/metered_coverage.json."""
import os,json;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import pandas as pd
LAO={2023:('EDL_IMP','EDL_EXP'),2024:('laos_IMP','laos_EXP')};o=[];Q={}
for y,(im,ex) in LAO.items():
    d=pd.read_csv(ROOT+f'raw/bunnak/system_{y}.csv',encoding='utf-8-sig');d['t']=pd.to_datetime(d.datetime,dayfirst=True,format='mixed');n=len(d);k=d.t.dt.year==y
    d=d[k];dup=int(d.t.duplicated().sum());d=d.drop_duplicates('t').set_index('t')
    d=d[['hongsa_IMP','malaysia_IMP',im,ex]].apply(pd.to_numeric,errors='coerce');d.columns=['hongsa_gwh','malaysia_gwh','laogrid_imp_gwh','laogrid_exp_gwh']
    blank=int(d.malaysia_gwh.isna().sum());d['malaysia_gwh']=d.malaysia_gwh.fillna(0)          # blank means no flow: with zeros the yearly sums match the EGAT totals
    h=d.groupby(d.index.floor('h')).mean();N=pd.date_range(f'{y}-01-01',f'{y}-12-31 23:00',freq='h');h=h.reindex(N)
    Q[y]={'rows':n,'rows_outside_year':int((~k).sum()),'duplicate_timestamps':dup,'malaysia_blank_rows':blank,'hours_expected':len(N),'hours_with_data':{c:int(h[c].notna().sum()) for c in h}}
    g=h.groupby(h.index.to_period('M').to_timestamp());o.append(g.mean().mul(g.size(),axis=0)/1000)       # monthly mean MW x hours in the month
o=pd.concat(o);o.index.name='t';o.round(1).to_csv(ROOT+'data/hongsa_metered_monthly.csv');json.dump(Q,open(ROOT+'data/metered_coverage.json','w'),indent=1)
print(json.dumps(Q));print(o.groupby(o.index.year).sum().round(0))
