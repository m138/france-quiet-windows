"""Lyon: room temperature calculation (rooms.py) with window opening from 23:00 to 07:00 limited by the hourly noise.
Cases: open = open all night, shut = closed, hourly = only sides below 50 dB in that hour, late = open only 02:00-06:00, early = open only 23:00-02:00. usage: rooms_hourly.py outdir f0.05,base"""
import os,sys,numpy as np,pandas as pd
RT=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path.insert(0,RT); src=open(RT+'rooms.py').read().split("if __name__=='__main__'")[0]
def rp(a,b):
    global src; assert src.count(a)==1,(src.count(a),a[:50]); src=src.replace(a,b)
rp("AL=openings(has); QU=openings(has&(N<50));","AL=openings(has); NL=pd.read_parquet('data/lyon_side_ln.parquet').reindex(D.bg).values; D['ln_min']=np.where(has,NL,999).min(1); HQ={h:openings(has&(NL+SHIFT[h]<50)) for h in SHIFT}; HTA.append((hr,ta,cl['loc'])); QU=openings(has&(N<50));")
rp("'ac':(NO,(hr>=18)|(hr<8))}","'ac':(NO,(hr>=18)|(hr<8)),'hourly':(None,None),'late':(None,None),'early':(None,None)}")
rp("Aop=[o[0] if x else AL[0] for x in night]; cr=[o[1] if x else AL[1] for x in night];","pk=(lambda h:HQ[h]) if k=='hourly' else (lambda h:AL if 2<=h<6 else NO) if k=='late' else (lambda h:AL if (h==23 or h<2) else NO) if k=='early' else (lambda h:o); Aop=[pk(h)[0] if x else AL[0] for x,h in zip(night,hr)]; cr=[pk(h)[1] if x else AL[1] for x,h in zip(night,hr)];")
rp("D.noshut.values.astype(bool)","D.noshut.values.astype(bool)"); rp("r=D[['bg','qmin',","HT[k]=(T,Aop); r=D[['bg','ln_min','qmin',")
HT={}; HTA=[]; O=sys.argv[1]; P=pd.read_csv(O+'/hour_profile_paris.csv',index_col=0)['median']; SHIFT={h:P[h] for h in (23,0,1,2,3,4,5,6)}; exec(src); out=[]
for v in sys.argv[2].split(','):
    R,i=run('lyon',2000,1,v,('open','shut','hourly','late','early')); a=R.ln_min>=50; print(v,i,'affected',int(a.sum()/5)); hr,ta,loc=HTA[-1]; hw=(loc>='2026-06-17 12:00')&(loc<'2026-07-03 12:00'); aff=(R[R.sc=='open'].ln_min>=50).values
    g=R[a].groupby('sc')[['hw_mean','hw_h26','hw_h28','su_mean']].mean(); print(g.round(2)); W=R[a].pivot_table(index=[R[a].groupby('sc').cumcount(),'bg'],columns='sc',values='hw_mean'); L=W['shut']-W['open']; B=W.reset_index(); cs=pd.factorize(B.bg)[0]; rng=np.random.default_rng(0)
    for s in ('hourly','late','early'):
        gs=(W['shut']-W[s]).values; x=np.stack([np.bincount(cs,gs),np.bincount(cs,L.values)]); f=[(lambda j:x[0,j].sum()/x[1,j].sum())(rng.integers(0,x.shape[1],x.shape[1])) for _ in range(300)]; out.append(dict(var=v,sc=s,n=len(W),shut=W['shut'].mean(),open=W['open'].mean(),this=W[s].mean(),recovered=100*gs.sum()/L.sum(),lo=100*np.percentile(f,2.5),hi=100*np.percentile(f,97.5)))
    if v==sys.argv[2].split(',')[0]: print(pd.DataFrame({'out':[ta[hw&(hr==h)].mean() for h in range(24)],**{s:[HT[s][0][hw&(hr==h)][:,aff].mean() for h in range(24)] for s in ('open','shut','hourly')}}).loc[[21,22,23,0,1,2,3,4,5,6,7]].round(1).to_string())
T=pd.DataFrame(out).round(2); print(T.to_string(index=False)); T.to_csv(O+'/rooms_hourly_lyon.csv',index=False)
