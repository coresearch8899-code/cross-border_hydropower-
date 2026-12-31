"""Figures 1-4 (PDF and PNG)."""
import os,sys,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
import matplotlib as mpl;mpl.use('Agg');import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
F=ROOT+'figures/';os.makedirs(F,exist_ok=True)
BL,OR,AQ,INK,MU,GR='#257de0','#f47230','#00b894','#191919','#666666','#e4e4e4'
mpl.rcParams.update({'font.family':'Arial','font.size':8,'axes.edgecolor':'#9a9a9a','axes.linewidth':.6,'text.color':INK,'axes.labelcolor':INK,'xtick.color':MU,'ytick.color':MU,'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.titlesize':8.5,'axes.titleweight':'bold','axes.titlelocation':'left'})
def save(f,n): f.savefig(F+n+'.pdf',bbox_inches='tight');f.savefig(F+n+'.png',dpi=300,bbox_inches='tight');plt.close(f)
J=json.load(open(D+'joint.json'))['corr'];R=json.load(open(D+'results.json'))
B={'bhumibol':(17.5,19.5,98.25,99.25),'sirikit':(18,19.25,100.5,101),'khwae':(14.75,16,98.5,99),'phong':(16.5,17,101.75,102.25),'rajja':(9,9.25,98.5,98.75),
'theun':(17.5,18.5,104.5,105.25),'ngum':(18.75,19.75,102.75,103.75),'boloven':(14.75,15.25,106.5,107),'mekong':(19.75,21.25,100.75,102.5),'sekong':(15.25,16,106.75,107.25),'lancang':(22,27,99.25,100.75)}
TH=['bhumibol','sirikit','khwae','phong','rajja']
# ---------- Figure 1: map
g=json.load(open(ROOT+'raw/ne/c.geojson',encoding='utf-8'));rv=json.load(open(ROOT+'raw/ne/r.geojson',encoding='utf-8'))
f,a=plt.subplots(figsize=(5.0,6.6));a.set_facecolor('#f2f6fa')
for t in g['features']:
    G=t['geometry'];P=G['coordinates'] if G['type']=='MultiPolygon' else [G['coordinates']];nm=t['properties']['ADMIN']
    for p in P:
        x=np.array(p[0]);
        if x[:,0].max()<92 or x[:,0].min()>114 or x[:,1].max()<4 or x[:,1].min()>29: continue
        a.fill(x[:,0],x[:,1],fc={'Thailand':'#f1ece2','Laos':'#e6e9ee'}.get(nm,'#fafafa'),ec='#a8a8a8',lw=.6,zorder=1)
for t in rv['features']:
    if (t['properties'].get('name') or '') in('Mekong','Lancang','Lancang Jiang'):
        G=t['geometry'];
        for l in (G['coordinates'] if G['type']=='MultiLineString' else [G['coordinates']]): l=np.array(l);a.plot(l[:,0],l[:,1],color='#7fa9cf',lw=1.1,zorder=2)
cm=mpl.colors.LinearSegmentedColormap.from_list('b',['#dce9fa','#257de0','#0b3266']);no=mpl.colors.Normalize(0,.8)
for k,(y0,y1,x0,x1) in B.items():
    q=.125;c='#8b8274' if k in TH else cm(no(J['r_'+k][0]))
    a.add_patch(Rectangle((x0-q,y0-q),x1-x0+2*q,y1-y0+2*q,fc=c,ec=INK,lw=.6,zorder=3,alpha=.95))
L={'bhumibol':(97.9,18.5,'Bhumibol\n779 MW','right'),'sirikit':(100.15,17.25,'Sirikit 500 MW','center'),'khwae':(99.25,14.1,'Khwae Yai and\nKhwae Noi 1,020 MW','left'),'phong':(102.05,16.0,'Ubol Ratana 25 MW','center'),'rajja':(99.0,9.1,'Rajjaprabha 240 MW','left'),
'theun':(105.55,18.05,'Nam Theun\n1,896 MW, r = %.2f'%J['r_theun'][0],'left'),'ngum':(104.0,19.75,'Nam Ngum and Nam Ngiep\n866 MW, r = %.2f'%J['r_ngum'][0],'left'),'boloven':(107.3,14.55,'Boloven Plateau\n480 MW, r = %.2f'%J['r_boloven'][0],'left'),
'mekong':(102.8,21.35,'Northern Mekong\n1,220 MW (3,060 MW planned)\nr = %.2f'%J['r_mekong'][0],'left'),'sekong':(107.55,15.95,'Upper Sekong\n(347 MW planned)\nr = %.2f'%J['r_sekong'][0],'left'),'lancang':(101.05,24.6,'Lancang (upstream,\nChina), r = %.2f'%J['r_lancang'][0],'left')}
for k,(x,y,s,h) in L.items(): a.text(x,y,s,ha=h,va='center',fontsize=6.9,zorder=5,bbox=dict(fc='white',ec='none',alpha=.72,pad=.8))
a.text(102.2,15.15,'THAILAND',color=MU,fontsize=8,ha='center');a.text(105.55,16.75,'LAO PDR',color=MU,fontsize=6.2,ha='center')
a.set_xlim(95.3,112.2);a.set_ylim(7.6,27.6);a.set_aspect(1/np.cos(np.radians(17)));a.spines[['top','right']].set_visible(True)
a.set_xticks([96,100,104,108],['96°E','100°E','104°E','108°E']);a.set_yticks([10,15,20,25],['10°N','15°N','20°N','25°N'])
cb=f.colorbar(mpl.cm.ScalarMappable(no,cm),ax=a,shrink=.45,pad=.02);cb.set_label('Correlation of water-year rainfall with Thai index (r)');cb.outline.set_linewidth(.4)
a.add_patch(Rectangle((95.6,8.0),.5,.5,fc='#8b8274',ec=INK,lw=.6,zorder=5));a.text(96.25,8.25,'Thai catchment',fontsize=6.9,va='center',zorder=5)
save(f,'Figure_1')
# ---------- Figure 2: time series
m=load();y=m.groupby(m.index.year)[['lao_hydro','hongsa','malaysia','hydro']].sum()/1000;an=pd.read_csv(D+'annual_analysis.csv',index_col=0);y=y.loc[2011:2025]
f,ax=plt.subplots(3,1,figsize=(5.6,6.0),sharex=True,height_ratios=[1.7,1,1],layout='constrained')
a=ax[0];b=0
for c,co,l in(('lao_hydro',BL,'Lao hydropower (proxy)'),('hongsa',OR,'Hongsa lignite')):
    a.bar(y.index,y[c],bottom=b,color=co,width=.68,label=l,ec='white',lw=.8);b=b+y[c]
a.plot(y.index,y.hydro,color=INK,lw=1.6,marker='o',ms=4,mec='white',mew=.7,label='Thai hydropower');a.set_ylabel('TWh per year');a.legend(frameon=False,ncol=2,loc='upper left',fontsize=7.5);a.set_title('(a) Imports by source and Thai hydropower')
a=ax[1];a.plot(an.index,an.lao_cf*100,color=BL,lw=1.8,marker='o',ms=4.5,mec='white',mew=.7);a.set_ylabel('%');a.set_ylim(45,80);a.set_title('(b) Capacity factor of the Lao hydropower import proxy')
a=ax[2];a.bar(an.index,an.th12,width=.68,color=['#a9673c' if v<0 else '#5c86b8' for v in an.th12]);a.axhline(0,color=MU,lw=.6);a.set_ylabel('SD');a.set_title('(c) Rainfall over Thai catchments, January to December')
for a in ax:
    a.set_axisbelow(True);a.grid(axis='y',color=GR,lw=.5)
    for yy in an.index[an.th12<-.5]: a.axvspan(yy-.5,yy+.5,color='#f3ece4',zorder=0,lw=0)
ax[2].set_xticks(range(2011,2026,2));save(f,'Figure_2')
# ---------- Figure 3: effects
r=R['R'];b=dict(r['Baseline']);U=json.load(open(D+'uncertainty.json'));Q=json.load(open(D+'rain_quality.json'))['index'];b['netimp']=[U['direct']['netimp']['b'],U['direct']['netimp']['se']];f,ax=plt.subplots(1,2,figsize=(7.2,4.1),width_ratios=[1,1.1],layout='constrained')
V=[('hydro','Thai hydropower'),('imp','Total imports'),('lao_hydro','  of which Lao hydro (proxy)'),('exp','Exports'),('netimp','Net imports'),('gas','Gas'),('coal','Coal and lignite'),('re','Other renewables')]
a=ax[0]
for i,(k,l) in enumerate(V):
    v,s=b[k][:2];c=BL if k in('hydro','imp','lao_hydro','netimp') else OR if k in('gas','coal') else AQ if k=='exp' else MU
    a.plot([v-1.96*s,v+1.96*s],[i,i],color=c,lw=1.8);a.plot(v,i,'o',color=c,ms=6,mec='white',mew=.8);a.text(590,i,f'{v:+.0f}'.replace('-','−'),va='center',ha='right',fontsize=7.5)
a.axvline(0,color=MU,lw=.7);a.set_yticks(range(len(V)),[l for _,l in V]);a.invert_yaxis();a.set_xlim(-275,600);a.set_xlabel('Change in GWh per month (95% CI)');a.set_title('(a) Effect of a one-SD drier 12 months')
a=ax[1];S=[('Baseline','Baseline'),('No demand control','No demand control'),('Quadratic trend','Quadratic trend'),('Excluding 2015','Excluding 2015'),('Before November 2019','Before Nov 2019'),('From November 2019','From Nov 2019'),('Equal catchment weights','Equal catchment weights'),('Rain gauges (to 2024)','Rainfall: Thai stations (to 2024)'),('chirps','Rainfall: CHIRPS (to Feb 2025)'),('precl','Rainfall: PREC/L'),('Lao rainfall index','Lao rainfall index'),('6-month rainfall','6-month rainfall'),('24-month rainfall','24-month rainfall')]
for i,(k,l) in enumerate(S):
    v,s=(r[k]['imp'] if k in r else Q[k]['imp'])[:2];a.plot([v-1.96*s,v+1.96*s],[i,i],color=BL,lw=1.8);a.plot(v,i,'o',color=BL,ms=5.5,mec='white',mew=.8)
a.axvline(0,color=MU,lw=.7);a.set_yticks(range(len(S)),[l for _,l in S]);a.invert_yaxis();a.set_xlabel('Change in GWh per month (95% CI)');a.set_title('(b) Total imports under other choices')
for a in ax: a.set_axisbelow(True);a.grid(axis='x',color=GR,lw=.5)
save(f,'Figure_3')
# ---------- Figure 4
PF=json.load(open(D+'portfolio.json'));f,ax=plt.subplots(1,3,figsize=(7.6,3.7),width_ratios=[1,1.05,.95],layout='constrained')
a=ax[0];a.scatter(an.th12,an.lao_cf*100,s=34,color=BL,ec='white',lw=.8,zorder=3);k=np.polyfit(an.th12,an.lao_cf*100,1);x=np.array([-1.85,1.65]);a.plot(x,np.polyval(k,x),color=MU,lw=1,zorder=2)
off={2013:(4,3),2012:(6,-6),2025:(4,3),2014:(-24,0),2015:(4,3),2019:(4,4),2016:(5,-3),2020:(6,-2),2023:(-10,6),2021:(6,-1),2022:(5,1),2024:(-10,-9),2017:(4,1)}
for i in an.index: a.annotate(str(i),(an.th12[i],an.lao_cf[i]*100),xytext=off.get(i,(4,3)),textcoords='offset points',fontsize=6.8,color=MU)
a.set_xlim(-2,1.95);a.set_xlabel('Rainfall over Thai catchments (SD)');a.set_ylabel('Capacity factor of Lao hydropower proxy (%)');a.set_title('(a) Lao output and Thai rain')
PR=[('ERA5','ERA5',BL,'o'),('GPCC','GPCC (to 2016)',INK,'s'),('PRECL','PREC/L',OR,'D'),('CHIRPS','CHIRPS (to 2024)',AQ,'^')]
def dots(a,K,get,ci):
    for i,k in enumerate(K):
        for d,(p,l,c,mk) in enumerate(PR):
            y=i+(d-1.5)*.19;lo,hi=ci(p,k);a.plot([lo,hi],[y,y],color=c,lw=1.1,alpha=.75);a.plot(get(p,k),y,mk,color=c,ms=4,mec='white',mew=.5,label=l if i==0 else None)
a=ax[1];C=[('mekong','Northern Mekong'),('theun','Nam Theun'),('ngum','Nam Ngum,\nNam Ngiep'),('sekong','Upper Sekong'),('boloven','Boloven\nPlateau'),('lancang','Lancang\n(China)')]
dots(a,['area_'+k for k,_ in C],lambda p,k:PF[p]['point'][k]['corr'],lambda p,k:PF[p]['ci_L1'][k]['corr'])
a.axvline(0,color=MU,lw=.7);a.set_yticks(range(6),[x[1] for x in C]);a.set_ylim(5.6,-.6);a.set_xlim(-.45,1);a.set_xlabel('Correlation with Thai index');a.set_title('(b) Rain by catchment')
a=ax[2];K=[('current','Current\nfleet'),('signed','With signed\ncontracts'),('south','Same MW\nin the south')]
dots(a,[k for k,_ in K],lambda p,k:PF[p]['point'][k]['fifth'],lambda p,k:PF[p]['ci_L1'][k]['fifth'])
a.axvline(0,color=MU,lw=.7);a.set_yticks(range(3),[x[1] for x in K]);a.set_ylim(2.6,-.6);a.set_xlabel('Rain in the driest fifth of\nThai years, % from mean');a.set_title('(c) Severe Thai drought')
h,l=a.get_legend_handles_labels();f.legend(h,l,loc='outside lower center',ncol=4,frameon=False,fontsize=7.5)
for a in ax: a.set_axisbelow(True);a.grid(axis='x',color=GR,lw=.5)
save(f,'Figure_4')
