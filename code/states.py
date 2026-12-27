"""Share of dwellings by window state, including those where occupants tolerate noise and open windows (estimates from the behavior model, not observations).
Each person has a noise tolerance threshold θ and opens all windows on sides quieter than θ; the state at bedtime lasts until morning. θ follows the curve of behaviour_measured.py (including the share c who keep windows closed regardless of noise).
States: A = all open windows below 50 dB; B = at least one open window at 50 dB or more (B1 no window on a quiet side, B2 also has a quiet window); C = closed because of noise; D = closed regardless of noise.
Calculated for all records (continuous values for Lyon). 3 dB only for Lyon (the other maps are in 5 dB bands). Intervals include only the sampling error of the survey (200 refits of the curve). usage: states.py outdir"""
import sys,os,io,contextlib; H=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; S_=open(H+'/behaviour_measured.py').read().split("MOD=dict(")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(S_)
TH=np.arange(15.,100.,.25); ST='ABCD'
def dens(t): F=f(TH,t); p=-np.diff(np.r_[1-t[0],F]); p[-1]+=F[-1]; return p   # probability that θ lies between TH[j-1] and TH[j] (sides quieter than θ are opened)
def state(Ls,d,thq=50.):
    """State (0-3) by dwelling x θ. D is added separately with c"""
    L=np.where(Ls<900,Ls-d,999.); op=L[:,None,:]<TH[None,:,None]; any_=op.any(2); noisy=(op&(L[:,None,:]>=thq)).any(2); return np.where(~any_,2,np.where(noisy,1,0))
rows=[]; tr=[]
for c in C:
    D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); Ls=np.sort(np.where(A>0,N,999.),1)
    if c=='lyon': Ls=np.round(Ls*2)/2
    U,inv,cnt=np.unique(Ls,axis=0,return_inverse=True,return_counts=True); aff=U[:,0]>=50; cuts=(0,1,3,5,10) if c=='lyon' else (0,5,10); S0=state(U,0)
    for d in cuts:
        Sd=state(U,d)
        for lab,m in (('affected',aff),('all',np.ones(len(U),bool))):
            w=cnt[m]/cnt[m].sum()
            Vm=[w@(Sd[m]==i) for i in range(3)]; V1=(w*aff[m])@(Sd[m]==1)
            def shares(t):
                p=dens(t); r={s:Vm[i]@p for i,s in enumerate('ABC')}; r['D']=t[0]; r['B1']=V1@p; return r
            r=shares(t3); B=pd.DataFrame([shares(t) for t in T3[:200]]); q=dict(city=c,group=lab,cut=d,**{k:100*v for k,v in r.items()}); q['B2']=q['B']-q['B1']; q['noisy_open_h']=8*r['B']; q['quiet_open_h']=8*r['A']
            for k in 'ABC': q[k+'_lo'],q[k+'_hi']=100*np.percentile(B[k],[2.5,97.5])
            rows.append(q); p=dens(t3)
            if d>0: M=np.array([[(w@((S0[m]==i)&(Sd[m]==j)))@p for j in range(3)] for i in range(3)]); tr.append(dict(city=c,group=lab,cut=d,**{f'{ST[i]}to{ST[j]}':100*M[i,j] for i in range(3) for j in range(3)}))
R=pd.DataFrame(rows); T=pd.DataFrame(tr); m7=R[R.cut.isin([0,5,10])].groupby(['group','cut']).mean(numeric_only=True).reset_index(); m7.insert(0,'city','mean of 6'); t7=T[T.cut.isin([5,10])].groupby(['group','cut']).mean(numeric_only=True).reset_index(); t7.insert(0,'city','mean of 6')
pd.concat([R,m7]).round(2).to_csv(O+'/window_states.csv',index=False); pd.concat([T,t7]).round(2).to_csv(O+'/window_state_changes.csv',index=False); pd.set_option('display.width',250)
print(m7.round(1).to_string(index=False)); print(R[R.city=='lyon'].round(1).to_string(index=False)); print(t7.round(1).to_string(index=False)); print(T[T.city=='lyon'].round(1).to_string(index=False))
