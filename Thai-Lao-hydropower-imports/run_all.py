"""Runs the analysis from the included raw and processed files, compares the results with data/reference/ and writes run_log.txt.
If raw/eppo/ holds the EPPO tables (code/00_eppo_download.py), data/eppo_monthly.csv is rebuilt from them first."""
import json,math,os,platform,subprocess,sys,time
from importlib.metadata import version
R=os.path.dirname(os.path.abspath(__file__));t=time.time()
L=open(os.path.join(R,'run_log.txt'),'w',encoding='utf-8')
def say(*a): s=' '.join(map(str,a));print(s,flush=True);L.write(s+'\n');L.flush()
say(time.strftime('%Y-%m-%d %H:%M'),'Python',platform.python_version(),platform.system(),platform.machine());say(', '.join(f'{p} {version(p)}' for p in('numpy','pandas','scipy','statsmodels','matplotlib')))
EP=os.path.exists(os.path.join(R,'raw','eppo','T05_02_01.xls'));say('EPPO tables:','rebuilt from raw/eppo' if EP else 'using the included data/eppo_monthly.csv')
STEPS=[['02_panel']]*EP+[['02b_hongsa'],['03_dataset'],['04_robust','05_annual_joint','10_portfolio'],['06_derived','08_uncertainty','09_rain_quality'],['07_figures']]   # scripts in one group run at the same time
for g in STEPS:
    ps=[(n,subprocess.Popen([sys.executable,os.path.join(R,'code',n+'.py')],stdout=subprocess.DEVNULL)) for n in g]
    for n,p in ps:
        if p.wait(): say(n,'failed');sys.exit(1)
        say(f'{n:18s} done at {time.time()-t:5.0f} s')
def flat(x,p=''):
    if isinstance(x,dict):
        for k,v in x.items(): yield from flat(v,p+'/'+str(k))
    elif isinstance(x,list):
        for i,v in enumerate(x): yield from flat(v,p+f'/{i}')
    else: yield p,x
bad=n=0
for f in ('results','joint','derived','uncertainty','rain_quality','portfolio','metered_coverage'):
    a,b=(dict(flat(json.load(open(os.path.join(R,'data',d,f+'.json'))))) for d in ('','reference'))
    assert a.keys()==b.keys(),f
    for k in a:
        n+=1;x,y=a[k],b[k]
        ok=x==y or (isinstance(x,(int,float)) and isinstance(y,(int,float)) and (math.isclose(x,y,rel_tol=1e-6,abs_tol=1e-6) or (math.isnan(x) and math.isnan(y))))
        if not ok: bad+=1;say('differs',f,k,x,y)
say(f'{n} values compared with data/reference, {bad} differ');sys.exit(bool(bad))
