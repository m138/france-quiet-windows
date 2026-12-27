"""Relation between the opening size and the additional fall in room temperature on nights with open windows, under the night conditions of the national housing survey (CNL1). Writes calibration_cnl1.csv, which opening_uncertainty.py reads. usage: calibrate_cnl1.py cnl1dir wxdir outdir"""
import sys,os,re,glob,numpy as np,pandas as pd,statsmodels.formula.api as smf
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]; D,W,O=sys.argv[1:4]
L=pd.read_csv('data/cnl1_dep.csv',dtype=str).set_index('CODELIEU'); A=pd.read_csv(D+'/ml.csv',sep=';',encoding='latin-1',dtype=str,low_memory=False).set_index('CODELIEU')
T=pd.read_csv(D+'/tpt.txt',sep='\t',dtype={'IDN_PIECE':str}); T=T[T.IDN_PIECE.isin(['11','12','13','55'])]; T['t']=pd.to_datetime(T.DATE_HEURE); T=T[T.t.dt.month.between(5,9)]; T['p']=T.IDN_PIECE.map({'11':0,'12':1,'13':2,'55':3})
T=T[T.p==T.groupby('CODELIEU').p.transform('min')]; T['h']=(T.t-pd.Timedelta('2h')).dt.floor('30min'); T=T.groupby(['CODELIEU','h']).VALEUR.mean()   # legal time (summer time) to UTC
wx=pd.concat([pd.read_parquet(f) for f in glob.glob(W+'/*.parquet')]).reset_index(); wx['h']=pd.to_datetime(wx.AAAAMMJJHH.astype(str),format='%Y%m%d%H'); wx=wx.set_index(['dep','h'])['T']; R=[]
for c,x in T.groupby(level=0):
    x=x.droplevel(0).sort_index(); d=L.dep.get(c); 
    if d not in wx.index.get_level_values(0): continue
    w=wx.loc[d]
    for n in pd.date_range(x.index.min().normalize(),x.index.max().normalize()):
        a=x[n+pd.Timedelta('20h30min'):n+pd.Timedelta('21h30min')]; b=x[n+pd.Timedelta('28h30min'):n+pd.Timedelta('29h30min')]; m=x[n+pd.Timedelta('21h'):n+pd.Timedelta('29h')]; o=w[n+pd.Timedelta('21h'):n+pd.Timedelta('29h')]; pr=w[n-pd.Timedelta('3h'):n+pd.Timedelta('21h')]
        if len(a)>=2 and len(b)>=2 and len(m)>=15 and len(o)>=8 and len(pr)>=20: R.append(dict(home=c,night=n,month=n.month,t23=a.mean(),t7=b.mean(),tn=m.mean(),out=o.mean(),day=pr.mean()))
R=pd.DataFrame(R); R['win']=R.home.map(A.SOFN4); R['ac']=R.home.map(A.KCL1); R['apt']=(R.home.map(A.FC3)!='1')*1; R=R[R.win.isin(['0','1','2'])&~R.ac.isin(['1','2'])]; R['open']=(R.win=='2')*1; R['gap']=R.t23-R.out; R['d']=R.t7-R.t23; R['g8']=R.gap-8
R.to_csv(O+'/cnl1_nights.csv',index=False) if False else None
def rep(x,lab):
    m=smf.ols('d~open*g8',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); b,s=m.params,m.bse; f=lambda k:f'{b[k]:.2f} ({b[k]-1.96*s[k]:.2f}, {b[k]+1.96*s[k]:.2f})'
    r=dict(group=lab,homes_open=x[x.open==1].home.nunique(),homes_shut=x[x.open==0].home.nunique(),nights=len(x),night_out=round(x.out.mean(),1),t23_open=round(x[x.open==1].t23.mean(),1),t23_shut=round(x[x.open==0].t23.mean(),1),change_shut_at_gap8=f('Intercept'),extra_open_at_gap8=f('open'),slope_shut=f('g8'),slope_extra_open=f('open:g8')); return r
from multiprocessing import Pool
import rooms as r
ix=pd.date_range('2026-05-20 00:05','2026-08-31 23:55',freq='10min'); orig=r.solve; cap={}
def wrap(ta,*a,**k): o=orig(ta,*a,**k); cap['T'],cap['ta']=o[0],ta; return o
r.solve=wrap; CT=('lyon','rennes','lille','toulouse','paris','strasbourg','marseille')
def one(a):
    city,f=a; S=[]; H={}
    for sc in ('open','shut'):
        q,_=r.run(city,100,3,f'f{f}',(sc,)); H[sc]=q; Z=pd.DataFrame(cap['T'],index=ix); o=pd.Series(cap['ta'],index=ix)
        for n in pd.date_range('2026-06-01','2026-08-30',freq='3D'):
            s=lambda x,y,w:w[n+pd.Timedelta(x):n+pd.Timedelta(y)].mean(); t,e,u=s('20h30min','21h30min',Z),s('28h30min','29h30min',Z),s('21h','29h',o); S.append(pd.DataFrame(dict(home=city+Z.columns.astype(str),t23=t.values,d=(e-t).values,out=u,open=int(sc=='open'))))
    x,y=H['open'],H['shut']; S=pd.concat(S); S['f']=f; return S,dict(city=city,f=f,loss=(y.hw_mean-x.hw_mean).mean(),open=x.hw_mean.mean(),shut=y.hw_mean.mean(),h28o=(x.hw_h28).mean(),h28s=y.hw_h28.mean())
def at(x,lab):   # change on nights with 24 °C or more at 23:00 and 4-12 °C warmer than outdoors, standardized to a difference of 8 °C and a room temperature of 26 °C
    x=x[(x.t23>=24)&(x.t23-x.out).between(4,12)].copy(); x['g8']=x.t23-x.out-8; x['t26']=x.t23-26; m=smf.ols('d~open+g8+t26',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); b,s=m.params,m.bse; h=x[x.open==1].groupby('home').d.mean()
    return dict(case=lab,nights=len(x),homes_open=x[x.open==1].home.nunique(),homes_shut=x[x.open==0].home.nunique(),change_shut=b.Intercept,extra_open=b.open,lo=b.open-1.96*s.open,hi=b.open+1.96*s.open,open_home_p10=h.quantile(.1),open_home_p50=h.median(),open_home_p90=h.quantile(.9))
if __name__=='__main__':
    F=(.02,.05,.1,.2,.4,1.); M=R[R.month.between(6,9)]; Q=[at(M,'measured')]
    with Pool(4) as p: E=p.map(one,[(c,f) for f in F for c in CT],chunksize=1)
    S=pd.concat([e[0] for e in E]); L=pd.DataFrame([e[1] for e in E]).groupby('f')[['loss','open','shut','h28o','h28s']].mean()
    for f in F: Q.append({**at(S[S.f==f],f'model, opening x{f}'),**L.loc[f].to_dict()})
    Q=pd.DataFrame(Q).round(2); Q.to_csv(O+'/calibration_cnl1.csv',index=False); print(Q.to_string(index=False))
