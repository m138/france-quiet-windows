"""Room temperature calculation compared with the bedroom measurements of the first national housing survey (OQEI CNL1, 2003-2005, Licence Ouverte 2.0). Also provides the functions used by join_co2.py, validate4_within.py and eplus_within.py.
(1) Difference between nights with open and closed windows by two-hour period (23-01, 01-03, 03-05, 05-07 h).
(2) Subsamples (apartments and houses, indoor-outdoor difference below and above 8 °C at 23:00, June-July and August-September).
(3) Cooling on nights with closed windows (not fitted), and the cooling lost on heatwave nights when ventilation and heat capacity are changed to come closer to the measurements.
Nights: June to September, 24 °C or more in the bedroom at 23:00, 4-12 °C warmer than outdoors, dwellings without cooling. Standardized to a difference of 8 °C and a room temperature of 26 °C. Standard errors clustered by dwelling.
usage: validate2_cnl1.py cnl1dir wxdir outdir"""
import sys,os,glob,numpy as np,pandas as pd,statsmodels.formula.api as smf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); D,W,O=sys.argv[1:4]; SEG=[('23-1',21,23),('1-3',23,25),('3-5',25,27),('5-7',27,29)]; td=lambda h:pd.Timedelta(minutes=int(h*60))
def measured():
    L=pd.read_csv('data/cnl1_dep.csv',dtype=str).set_index('CODELIEU'); A=pd.read_csv(D+'/ml.csv',sep=';',encoding='latin-1',dtype=str,low_memory=False).set_index('CODELIEU')
    T=pd.read_csv(D+'/tpt.txt',sep='\t',dtype={'IDN_PIECE':str}); T=T[T.IDN_PIECE.isin(['11','12','13','55'])]; T['t']=pd.to_datetime(T.DATE_HEURE); T=T[T.t.dt.month.between(5,9)]; T['p']=T.IDN_PIECE.map({'11':0,'12':1,'13':2,'55':3})
    T=T[T.p==T.groupby('CODELIEU').p.transform('min')]; T['h']=(T.t-pd.Timedelta('2h')).dt.floor('30min'); T=T.groupby(['CODELIEU','h']).VALEUR.mean()
    wx=pd.concat([pd.read_parquet(f) for f in glob.glob(W+'/*.parquet')]).reset_index(); wx['h']=pd.to_datetime(wx.AAAAMMJJHH.astype(str),format='%Y%m%d%H'); wx=wx.set_index(['dep','h'])['T']; R=[]
    for c,x in T.groupby(level=0):
        x=x.droplevel(0).sort_index(); d=L.dep.get(c)
        if d not in wx.index.get_level_values(0): continue
        w=wx.loc[d]
        for n in pd.date_range(x.index.min().normalize(),x.index.max().normalize()):
            v=[x[n+td(h-.5):n+td(h+.5)] for h in (21,23,25,27,29)]; o=w[n+td(21):n+td(29)]
            if all(len(a)>=2 for a in v) and len(o)>=8: R.append(dict(home=c,night=n,month=n.month,out=o.mean(),**{f't{i}':a.mean() for i,a in enumerate(v)}))
    R=pd.DataFrame(R); R['win']=R.home.map(A.SOFN4); R['ac']=R.home.map(A.KCL1); R['apt']=(R.home.map(A.FC3)!='1')*1; R=R[R.win.isin(['0','1','2'])&~R.ac.isin(['1','2'])&R.month.between(6,9)].copy(); R['open']=(R.win=='2')*1; return R
import rooms as r
ix=pd.date_range('2026-05-20 00:05','2026-08-31 23:55',freq='10min'); orig=r.solve; cap={}; cases0=r.cases
def wrap(ta,*a,**k): o=orig(ta,*a,**k); cap['T'],cap['ta']=o[0],ta; return o
r.solve=wrap; CT=('lyon','rennes','lille','toulouse','paris','strasbourg','marseille'); VAR=dict(main={},ach025=dict(ach=.5),mass2=dict(slab=2,furn=2,concrete=1.5),ach025_mass2=dict(ach=.5,slab=2,furn=2,concrete=1.5),ach025_mass3=dict(ach=.5,slab=3,furn=3,concrete=2))
def one(a):
    city,v=a; fv='f0.05'
    if '@' in v: v0,fv=v.split('@'); m=VAR[v0]
    else: m=VAR[v]
    def cs(D_,top,var):
        c=cases0(D_,top,var)
        for k,f in m.items(): c[k]=c[k]*f
        return c
    r.cases=cs; S=[]; H={}
    for sc in ('open','shut'):
        q,_=r.run(city,100,3,fv,(sc,)); H[sc]=q; Z=pd.DataFrame(cap['T'],index=ix); o=pd.Series(cap['ta'],index=ix)
        for n in pd.date_range('2026-06-01','2026-08-30',freq='3D'):
            g=dict(home=city+Z.columns.astype(str),month=n.month,out=o[n+td(21):n+td(29)].mean(),open=int(sc=='open'),apt=1)
            for i,h in enumerate((21,23,25,27,29)): g[f't{i}']=Z[n+td(h-.5):n+td(h+.5)].mean().values
            S.append(pd.DataFrame(g))
    S=pd.concat(S); S['v']=v; return S,dict(v=v,city=city,loss=(H['shut'].hw_mean-H['open'].hw_mean).mean(),shut=H['shut'].hw_mean.mean(),open=H['open'].hw_mean.mean())
def at(x,dep='d'):
    x=x[(x.t0>=24)&(x.t0-x.out).between(4,12)].copy(); x['g8']=x.t0-x.out-8; x['t26']=x.t0-26; x['d']=x.t4-x.t0
    for i,(s,_,_) in enumerate(SEG): x['s'+str(i)]=x[f't{i+1}']-x[f't{i}']
    m=smf.ols(dep+'~open+g8+t26',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); b,s=m.params,m.bse
    return dict(nights=len(x),homes_open=x[x.open==1].home.nunique(),homes_shut=x[x.open==0].home.nunique(),shut=b.Intercept,shut_lo=b.Intercept-1.96*s.Intercept,shut_hi=b.Intercept+1.96*s.Intercept,extra=b.open,lo=b.open-1.96*s.open,hi=b.open+1.96*s.open)
if __name__=='__main__':
    from multiprocessing import Pool
    M=measured()
    if len(sys.argv)>4 and sys.argv[4]=='joint':   # (4) for each structure that comes closer to the measured cooling with closed windows, the opening is fitted again (measured difference -0.50, apartments only -0.63)
        VS=[f'{v}@f{f}' for v in VAR for f in (.05,.08,.12)]
        with Pool(4) as p: E=p.map(one,[(c,v) for v in VS for c in CT],chunksize=1)
        S=pd.concat([e[0] for e in E]); L=pd.DataFrame([e[1] for e in E]).groupby('v',sort=False)[['loss','shut','open']].mean(); J=pd.DataFrame([dict(structure=v.split('@')[0],opening=float(v.split('@f')[1]),**{k:at(S[S.v==v])[k] for k in ('shut','extra')},heatwave_loss=L.loss[v]) for v in VS]); K=[]
        for v,g in J.groupby('structure',sort=False):
            for tg in (-.499,-.630): f=np.interp(-tg,-g.extra.values,g.opening.values); K.append(dict(structure=v,target_extra=tg,opening=f,shut=np.interp(f,g.opening,g['shut']),heatwave_loss=np.interp(f,g.opening,g.heatwave_loss),extrapolated=bool(-tg>(-g.extra).max() or -tg<(-g.extra).min())))
        J.round(3).to_csv(O+'/validation2_joint_grid.csv',index=False); K=pd.DataFrame(K).round(3); K.to_csv(O+'/validation2_joint.csv',index=False); pd.set_option('display.width',250); print(J.round(3).to_string(index=False)); print(K.to_string(index=False)); sys.exit()
    with Pool(4) as p: E=p.map(one,[(c,v) for v in VAR for c in CT],chunksize=1)
    S=pd.concat([e[0] for e in E]); L=pd.DataFrame([e[1] for e in E]).groupby('v',sort=False)[['loss','shut','open']].mean(); S0=S[S.v=='main']; Q=[]
    gap=lambda x:x.t0-x.out
    SUB=[('all',lambda x:x.t0>-99),('flats',lambda x:x.apt==1),('houses',lambda x:x.apt==0),('gap under 8',lambda x:gap(x)<8),('gap 8 or more',lambda x:gap(x)>=8),('Jun-Jul',lambda x:x.month<=7),('Aug-Sep',lambda x:x.month>=8)]
    for lab,f in SUB:
        Q.append(dict(check='subset',case=lab,source='measured',**at(M[f(M)])))
        if lab!='houses': Q.append(dict(check='subset',case=lab,source='model',**at(S0[f(S0)])))
    for i,(s,_,_) in enumerate(SEG):
        for src,x in (('measured',M),('model',S0)): Q.append(dict(check='time of night',case=s,source=src,**at(x,'s'+str(i))))
    for v in VAR: Q.append(dict(check='shut-window cooling',case=v,source='model',**at(S[S.v==v]),**L.loc[v].add_prefix('heatwave_').to_dict()))
    Q=pd.DataFrame(Q).round(3); Q.to_csv(O+'/validation2_cnl1.csv',index=False); pd.set_option('display.width',250); print(Q.to_string(index=False))
