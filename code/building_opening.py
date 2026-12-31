"""Building-level error in the mean indoor temperature on heatwave nights: interval that includes the error of the bedroom measurements used to fit the opening (method of opening_uncertainty.py), and the same error with survey-based window opening (method of behaviour_measured.py).
Groups: hidden = dwellings without a quiet window in buildings that have a façade below 50 dB; no quiet window = all dwellings without a quiet window (check against the lost cooling in opening_uncertainty.csv).
step: only windows below 50 dB are opened, so the building-level assessment opens all windows of a dwelling that keeps them closed. survey: each person opens the windows quieter than a personal limit; the building-level assessment compares this limit with the noise at the quietest façade of the building instead of the noise at each window.
value = calculation with the opening of the main simulation (5%) and the rooms of behaviour_measured.py, by city and for the mean of the six cities; all_lo, all_hi = opening error, resampling of buildings and, for survey, of the 956 people, 300 times. usage: building_opening.py outdir"""
import sys,os,io,contextlib; H=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; S_=open(H+'/behaviour_measured.py',encoding='utf-8').read().split("MOD=dict(")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(S_)
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; FO=[.05,.1,.13,.2]; xc=np.array([.494,.87,1.052,1.40]); NB=300; rg=np.random.default_rng(12); TG=np.maximum(rg.normal(.48,.155,NB),0); fo=lambda t:np.interp(t,np.r_[0,xc],np.r_[0,FO]); GN=['hidden','no quiet window']; KN=['step','survey']; KS=['k1','k2','k3','k4']
PT=np.zeros((6,4,2,2)); BT=np.zeros((6,NB,4,2,2)); V0=np.zeros((6,2,2))
def error(L,cool,full,b0,t,kind):   # cool: cooling with the 1..4 quietest sides open, full: with all windows open
    ok=L<900; fn=(lambda x:(x<50)*1.) if kind==0 else (lambda x:f(x,t)); g=np.c_[np.where(ok,fn(np.where(ok,L,0.)),0.),np.zeros(len(L))]; return np.where(b0<50,fn(b0),0.)*full+np.where(b0<50,0.,1.)*((g[:,:4]-g[:,1:])*cool).sum(1)-((g[:,:4]-g[:,1:])*cool).sum(1)
for ic,c in enumerate(C):
    D,A,N,_=load(c,'cont' if c=='lyon' else 'band'); q=quietest(A,N); b1=np.nanmin(N,1); bm=pd.Series(b1,index=D.bg).groupby(level=0).first(); K=len(BN[c])-1; cell=lambda q,b:(np.digitize(q,BN[c])-1)*2+b; pp=np.bincount(cell(q,b1<50),minlength=2*K)/len(q)
    def wt(qm,b0): k=cell(qm,b0<50); sf=np.bincount(k,minlength=2*K)/len(k); return (pp/np.where(sf>0,sf,1))[k]
    R=pd.read_parquet(f'data/rank/{c}_hold.parquet'); n=len(R)//6; r=R.iloc[:n]; X={k:R[R.sc==k].hw_mean.values for k in ['shut','open']+KS}; qm=r.qmin.values; b0=bm.reindex(r.bg).values; w=wt(qm,b0)
    for j in (0,1):
        e=error(r[['L1','L2','L3','L4']].values,np.stack([X['shut']-X[k] for k in KS],1),X['shut']-X['open'],b0,t3,j)
        for g,m in enumerate(((qm>=50)&(b0<50),qm>=50)): V0[ic,g,j]=np.average(e[m],weights=w[m])
    for iv,v in enumerate(FO):
        z=np.load(f'data/night/{c}_f{v}.npz',allow_pickle=True); qm=z['qmin']; b0=bm.reindex(z['bg']).values; w=wt(qm,b0); NT=z['N']; full=(NT[1]-NT[0]).mean(0); cool=(NT[1][None]-NT[2:]).mean(1).T; b=pd.factorize(z['bg'])[0]; nb=b.max()+1; ix=np.random.default_rng(1000*ic).multinomial(nb,np.ones(nb)/nb,NB)
        E=[error(z['L'],cool,full,b0,t3,0),error(z['L'],cool,full,b0,t3,1)]; ES=[error(z['L'],cool,full,b0,t,1) for t in T3]
        for g,m in enumerate(((qm>=50)&(b0<50),qm>=50)):
            d=ix@np.bincount(b,w*m,nb)
            for j in (0,1): PT[ic,iv,g,j]=np.average(E[j][m],weights=w[m])
            BT[ic,:,iv,g,0]=ix@np.bincount(b,w*m*E[0],nb)/d; BT[ic,:,iv,g,1]=[ix[i]@np.bincount(b,w*m*ES[i],nb)/d[i] for i in range(NB)]
m0,mb,v0=PT.mean(0),BT.mean(0),V0.mean(0); ip=lambda t,y:np.interp(fo(t),np.r_[0,FO],np.r_[0,y]); R=[]
for g,nm in enumerate(GN):
    for j,kd in enumerate(KN):
        al=[ip(TG[r],mb[r,:,g,j]) for r in range(NB)]; R.append(dict(group=nm,model=kd,value=v0[g,j],sampling_lo=np.percentile(mb[:,0,g,j],2.5),sampling_hi=np.percentile(mb[:,0,g,j],97.5),all_lo=np.percentile(al,2.5),all_hi=np.percentile(al,97.5),value_night_f005=m0[0,g,j]))
R=pd.DataFrame(R); R.insert(0,'city','mean of 6'); R=pd.concat([pd.DataFrame([dict(city=c,group=nm,model=kd,value=V0[ic,g,j]) for ic,c in enumerate(C) for g,nm in enumerate(GN) for j,kd in enumerate(KN)]),R]).round(4); R.to_csv(O+'/building_level_opening.csv',index=False); print(R[R.group=='hidden'].to_string(index=False))
