"""Monthly panel from EPPO tables 5.2-1, 5.2-1M, 5.2-2, 5.2-2M, 5.5-1, 5.5-2 (GWh)."""
import os;ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/"
import xlrd,re,pandas as pd,numpy as np
R=ROOT+'raw/eppo/'
M='JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC'.split()
def num(x):
    try: return float(x)
    except: return np.nan
def t1(f):
    s=xlrd.open_workbook(R+f).sheet_by_index(0);y=None;o=[]
    for i in range(s.nrows):
        r=s.row_values(i);a=str(r[0]).strip()
        if re.fullmatch(r'(19|20)\d\d(\.0)?',a): y=int(float(a))
        elif a[:3].upper() in M and y and a.upper().strip() in M: o.append([pd.Timestamp(y,M.index(a[:3].upper())+1,1)]+[num(x) for x in r[1:]])
    return o
def wide(f,n):
    s=xlrd.open_workbook(R+f).sheet_by_index(0);o={}
    for i in range(s.nrows):
        a=str(s.cell_value(i,0)).strip()
        if re.fullmatch(r'(19|20)\d\d(\.0)?',a):
            for m in range(12):
                v=num(s.cell_value(i,m+1))
                if v==v: o[pd.Timestamp(int(float(a)),m+1,1)]=v
    return pd.Series(o,name=n)
C=['hydro','oil','egat_lig','egat_gas','diesel','geo','nre','imp','dedp','spp','ipp','vspp','total']
def lab(f):
    d=pd.DataFrame(t1(f)); d.columns=['t']+C[:d.shape[1]-1]; return d.set_index('t')
A=pd.concat([lab('T05_02_01-1.xls'),lab('T05_02_01.xls')]);A=A[~A.index.duplicated()]
K=['t','hydro2','oil2','coal','gas','diesel2','imp2','re','tot2']
def b26(f='T05_02_02.xls'):
    s=xlrd.open_workbook(R+f).sheet_by_index(0);y=None;o=[]
    for i in range(5,44):
        r=s.row_values(i)
        try: y=int(float(r[0]))
        except: pass
        if str(r[1]).strip() in M: o.append([pd.Timestamp(y,M.index(str(r[1]).strip())+1,1)]+[num(x) for x in r[2:10]])
    return pd.DataFrame(o,columns=K).set_index('t')
B=pd.DataFrame(t1('T05_02_02-1.xls')).iloc[:,:9].set_axis(K,axis=1).set_index('t');B=pd.concat([B,b26()]);B=B[~B.index.duplicated()]
d=A.join(B,how='outer').join(wide('T05_05_01.xls','imp3')).join(wide('T05_05_02.xls','exp'))
if __name__=='__main__':
    d.to_csv(ROOT+'data/eppo_monthly.csv')
    print(len(d),d.index.min(),d.index.max());print(d[['hydro','imp','imp3','exp','gas','coal','oil2','re','tot2','total']].groupby(d.index.year).sum().round(0).to_string())
    print(d.tail(12)[['hydro','imp','gas','coal','re','tot2','exp']].round(0))
    print('identity gap',(d[['hydro2','oil2','coal','gas','diesel2','imp2','re']].sum(axis=1)-d.tot2).abs().max())
