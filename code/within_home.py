"""Comparison of nights within the same dwelling. Bedrooms of CNL1; CO2 rise below 200 ppm = well-ventilated night (V=1). Difference in the fall in room temperature from 23:00 to 07:00.
(1) Ordinary regression and dwelling fixed effects by sample. (2) Within-between (Mundlak). (3) Indoor-outdoor difference, fall in outdoor temperature, and wind. usage: within_home.py co2n.parquet wxdir outdir"""
import sys,glob,numpy as np,pandas as pd,statsmodels.formula.api as smf,warnings; warnings.filterwarnings('ignore')
R=pd.read_parquet(sys.argv[1]); O=sys.argv[3]; R['ex']=R.co2-R.base.clip(300,420); W=R[R.co2.notna()&(R.t0-R.out).between(4,12)&(R.t0>=24)].copy(); W['v']=(W.ex<200)*1.; W['g8']=W.t0-W.out-8; W['t26']=W.t0-26; W['d']=W.t0-W.t4
L=pd.read_csv('data/cnl1_dep.csv',dtype=str).set_index('CODELIEU'); wx=pd.concat([pd.read_parquet(f) for f in glob.glob(sys.argv[2]+'/*.parquet')]).reset_index(); wx['h']=pd.to_datetime(wx.AAAAMMJJHH.astype(str),format='%Y%m%d%H'); print('wx',list(wx.columns)); wx=wx.set_index(['dep','h']); td=lambda h:pd.Timedelta(hours=h)
def ow(r):
    w=wx.loc[L.dep[r.home]]; x=w['T'].reindex(pd.date_range(r.night+td(21),r.night+td(29),freq='h')); o=dict(o23=x.iloc[:2].mean(),o7=x.iloc[-2:].mean())
    for c in ('FF','GLO'):
        if c in w: o[c]=(w[c].reindex(pd.date_range(r.night+td(21),r.night+td(29),freq='h')).mean() if c=='FF' else w[c].reindex(pd.date_range(r.night+td(3),r.night+td(21),freq='h')).sum(min_count=8))
    return pd.Series(o)
W=pd.concat([W,W.apply(ow,axis=1)],axis=1); W['od']=W.o23-W.o7
def fit(x,fm,k,fe=False):
    if fe: x=x[x.groupby('home')[k if k in x else 'v'].transform('size')>1]
    m=smf.ols(fm+('+C(home)' if fe else ''),x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); return m
sw=lambda x:x[x.groupby('home').v.transform('nunique')>1]; o=[]
def row(l,x):
    s=sw(x)
    for nm,y,fe in (('pooled, all',x,False),('pooled, switching homes',s,False),('home fixed effects',s,True)):
        n=y.home.nunique(); m=fit(y,'d~v+g8+t26','v',fe); b,se=m.params.v,m.bse.v; bs=[]
        G={h:g for h,g in y.groupby('home')}; hs=list(G); rg=np.random.default_rng(1)
        for _ in range(400):
            z=pd.concat([G[h].assign(home=str(i)) for i,h in enumerate(rg.choice(hs,len(hs)))])
            try:
                c=z[['v','g8','t26']]; yy=z.d
                if fe: c=c-c.groupby(z.home).transform('mean'); yy=yy-yy.groupby(z.home).transform('mean')
                else: c=c.assign(one=1.)
                bs.append(np.linalg.lstsq(c.values,yy.values,rcond=None)[0][0])
            except Exception: pass
        o.append(dict(sample=l,model=nm,nights=len(y),homes=n,well_ventilated=int(y.v.sum()),b=b,lo=b-1.96*se,hi=b+1.96*se,boot_lo=np.percentile(bs,2.5),boot_hi=np.percentile(bs,97.5)))
F=W.apt==1; A=W.ex>=50
for l,x in (('all',W),('flats',W[F]),('occupied',W[A]),('flats, occupied',W[F&A])): row(l,x)
T=pd.DataFrame(o).round(2); T.to_csv(O+'/within_home.csv',index=False); print(T.to_string(index=False))
print('--- within-between')
for l,x in (('all',W),('flats',W[F])):
    x=x.copy()
    for c in ('v','g8','t26'): x[c+'b']=x.groupby('home')[c].transform('mean'); x[c+'w']=x[c]-x[c+'b']
    m=smf.ols('d~vw+vb+g8w+g8b+t26w+t26b',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); t=m.t_test('vb-vw=0'); print(l,'within',round(m.params.vw,2),m.conf_int().loc['vw'].round(2).tolist(),'between',round(m.params.vb,2),m.conf_int().loc['vb'].round(2).tolist(),'diff',round(float(t.effect[0]),2),np.round(t.conf_int()[0],2),'p',round(float(t.pvalue),3))
    r=smf.mixedlm('d~vw+vb+g8w+g8b+t26w+t26b',x,groups=x.home).fit(); print('  mixed',r.params[['vw','vb']].round(2).to_dict(),r.bse[['vw','vb']].round(2).to_dict())
    r=smf.mixedlm('d~v+g8+t26',x,groups=x.home).fit(); print('  random intercept',round(r.params.v,2),r.conf_int().loc['v'].round(2).tolist())
print('--- interaction, weather'); s=sw(W)
for l,x,fe in (('all pooled',W,False),('switching FE',s,True)):
    for fm in ('d~v*g8+t26','d~v+g8+t26+od','d~v+g8+t26+od+FF','d~v+g8+t26+GLO'):
        if any(c in fm and c not in x for c in ('FF','GLO')): continue
        y=x.dropna(subset=[c for c in ('od','FF','GLO') if c in fm]); y=sw(y) if fe else y; m=fit(y,fm,'v',fe); print(l,fm,len(y),{k:(round(m.params[k],2),round(1.96*m.bse[k],2)) for k in m.params.index if k in('v','v:g8','g8','od','FF')})
print('--- within sensitivity')
for th in (100,150,200,250,300,400):
    x=W.copy(); x['v']=(x.ex<th)*1.; z=sw(x); m=fit(z,'d~v+g8+t26','v',True); p=fit(z,'d~v+g8+t26','v'); print('threshold',th,'nights',len(z),'homes',z.home.nunique(),'FE',round(m.params.v,2),round(1.96*m.bse.v,2),'pooled',round(p.params.v,2),round(1.96*p.bse.v,2))
x=W.copy(); x['gapw']=0; z=sw(W); g=z.groupby(['home','v']).ex.median().unstack(); print('switchers median excess low/high night',g.median().round(0).tolist(),'| all: ',W.groupby('v').ex.median().round(0).tolist(),'| always low homes ex',W[~W.home.isin(z.home)&(W.v==1)].ex.median(),'always high',W[~W.home.isin(z.home)&(W.v==0)].ex.median())
W['c']=np.where(W.ex<120,1.,np.where(W.ex>400,0.,np.nan)); y=W.dropna(subset=['c']); y=y.assign(v=y.c); z=sw(y); print('clear contrast <120 vs >400: pooled',round(fit(y,'d~v+g8+t26','v').params.v,2),'n',len(y)); 
if len(z): m=fit(z,'d~v+g8+t26','v',True); print('  FE',round(m.params.v,2),round(1.96*m.bse.v,2),len(z),z.home.nunique())
W['h']=pd.cut(W.ex,[-1e9,120,200,400,1e9],labels=False)
W.to_parquet('work/w81.parquet')
