"""Opening fitted to the bedroom measurements of the national housing survey (CNL1) separately in EnergyPlus and in our calculation, and the cooling lost with closed windows on heatwave nights. Writes recalibration_curve.csv, which eplus_within.py reads for the target of 0.48 °C used in the paper.
The targets in this script are the earlier ones based on the answers on window opening: 0.50 °C (0.13-0.87) and, for apartments, 0.63 °C (0.20-1.06). Conditions of the nights and regression as in validate2_cnl1.py.
30 dwellings in Lyon, no shadows. Linear interpolation between openings, and through the origin below the smallest opening. boot = 300 resamplings of the 30 dwellings (fixed target).
usage: recalibrate.py run2dir model_nights.csv outdir"""
import sys,numpy as np,pandas as pd
D,MN,O=sys.argv[1:4]; F={'0005':.005,'001':.01,'002':.02,'005':.05,'1':1.}; TG=dict(all=.50,all_lo=.13,all_hi=.87,flats=.63); E=pd.read_csv(D+'/nights.csv',dtype={'run':str}); M=pd.read_csv(MN,dtype={'run':str}); C=pd.read_csv(D+'/comparison.csv')
def prep(N,suf=''):
    N=N.copy(); N['open']=N.run.str.startswith('open')*1.; N['f']=N.run.str[4:]; N['d']=N.t7-N.t23; N=N[(N.t23>=24)&(N.t23-N.out).between(4,12)]; N['g8']=N.t23-N.out-8; N['t26']=N.t23-26; return {f:x for f,x in N.groupby('f')}
def reg(x,w=None):
    X=np.c_[np.ones(len(x)),x.open,x.g8,x.t26]; y=x.d.values; w=np.ones(len(x)) if w is None else w; A=(X*w[:,None]).T; return np.linalg.solve(A@X,A@y)[:2]
def curve(G,src,cnt=None):
    c=C.set_index('case'); cw=np.ones(len(c)) if cnt is None else cnt.reindex(c.index).fillna(0).values; r=[]
    for f in F: x=G[f]; b=reg(x,None if cnt is None else x.case.map(cnt).fillna(0).values); r.append((F[f],-b[0],-b[1],np.average(c[f'{src}_hw_shut{f}']-c[f'{src}_hw_open{f}'],weights=cw)))
    return np.array(r)
def at(cv,t): return tuple(np.interp(t,np.r_[0,cv[:,2]],np.r_[0,cv[:,k]]) for k in (0,3))
R=[]; K=[]; rg=np.random.default_rng(5); ids=C.case.values
for src,N in (('model',M),('eplus',E)):
    G=prep(N); cv=curve(G,src); [K.append(dict(source=src,opening=a,shut_fall=b,extra_open=c,heatwave_loss=d)) for a,b,c,d in cv]; B={k:[] for k in TG}
    for _ in range(300):
        cnt=pd.Series(rg.choice(ids,len(ids))).value_counts(); q=curve(G,src,cnt); [B[k].append(at(q,t)[1]) for k,t in TG.items()]
    for k,t in TG.items(): f,l=at(cv,t); R.append(dict(source=src,target=k,extra=t,opening=f,loss=l,boot_lo=np.percentile(B[k],2.5),boot_hi=np.percentile(B[k],97.5)))
Q=prep(E); [K.append(dict(source='eplus, model airflow',opening=F[f[:-1]],shut_fall=-reg(Q[f])[0],extra_open=-reg(Q[f])[1],heatwave_loss=(C[f'eplus_hw_shut{f}']-C[f'eplus_hw_open{f}']).mean())) for f in ('005q','1q')]
K=pd.DataFrame(K).round(3); R=pd.DataFrame(R).round(4); K.to_csv(O+'/recalibration_curve.csv',index=False); R.to_csv(O+'/recalibration.csv',index=False); print(K.to_string()); print(R.to_string())
