"""Wider selection of nights: the criterion for the bedroom temperature at 23:00 is lowered from 24 to 20-24 °C or more. Compares the difference between nights within the same dwelling (fixed effects; CO2 rise below 200 ppm against other nights) with the difference calculated under the same conditions.
Also gives the opening that fits the measured difference and the fall on heatwave nights with a 5 dB reduction for that opening. usage: widen_cnl1.py cnl1dir wxdir outdir co2n.parquet"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); CO=sys.argv.pop(4); import v2_tm as v,numpy as np,pandas as pd,statsmodels.formula.api as smf; from multiprocessing import Pool
FS=(.02,.05,.1,.13)
def fe(x):
    x=x[x.groupby('home').open.transform('nunique')>1]; m=smf.ols('d~open+g8+t26+C(home)',x).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(x.home)[0]}); b,s=m.params.open,m.bse.open
    G=[(g[['open','g8','t26','d']]-g[['open','g8','t26','d']].mean()).values.astype(float) for _,g in x.groupby('home')]; rg=np.random.default_rng(1); B=[np.linalg.lstsq(z[:,:3],z[:,3],rcond=None)[0][0] for z in (np.vstack([G[i] for i in rg.integers(0,len(G),len(G))]) for _ in range(1000))]
    return dict(nights=len(x),homes=x.home.nunique(),b=-b,lo=-b-1.96*s,hi=-b+1.96*s,se=s,boot_lo=-np.percentile(B,97.5),boot_hi=-np.percentile(B,2.5),t0=x.t0.mean(),gap=(x.t0-x.out).mean())
def cut(x,tm): x=x[(x.t0>=tm)&(x.t0-x.out).between(4,12)].copy(); x['g8']=x.t0-x.out-8; x['t26']=x.t0-26; x['d']=x.t4-x.t0; return x
if __name__=='__main__':
    O=sys.argv[3]; M=pd.read_parquet(CO); M=M[M.co2.notna()].copy(); M['open']=((M.co2-M.base.clip(300,420))<200)*1
    with Pool(4) as p: E=p.map(v.one,[(c,f'main@f{f}') for f in FS for c in v.CT],chunksize=1)
    S=pd.concat([e[0] for e in E]); Q=[]
    for tm in (24,23,22,21,20):
        me=[]
        for f in FS:
            x=cut(S[S.v==f'main@f{f}'],tm); m=smf.ols('d~open+g8+t26',x).fit(); me.append(-m.params.open)
        for lab,q in (('all',M),('flats',M[M.apt==1])):
            r=fe(cut(q,tm)); g=lambda t:float(np.interp(t,[0]+me,[0]+list(FS))); Q.append(dict(t_min=tm,sample=lab,**r,model_f05=me[1],open_fit=g(r['b']),open_lo=g(max(r['lo'],0)),open_hi=g(r['hi'])))
        print(tm,'model extra by opening',dict(zip(FS,np.round(me,3))),flush=True)
    Q=pd.DataFrame(Q).round(4)
    # from the opening to the fall with a 5 dB reduction (points from opening_uncertainty.py: dwellings without a window on a quiet side, only quiet windows opened)
    F=[0,.05,.1,.13,.2]; G5=[0,.432,.709,.836,1.068]; LO=[0,.827,1.346,1.583,2.008]
    for c in ('fit','lo','hi'): Q['gain5_'+c]=np.interp(Q['open_'+c],F,G5).round(4)
    Q['lost_fit']=np.interp(Q.open_fit,F,LO).round(4); Q.to_csv(O+'/widen_cnl1.csv',index=False); pd.set_option('display.width',260); print(Q.to_string(index=False))
