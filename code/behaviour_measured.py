"""Use of measured shares of window opening.
Main survey (default): Öhrström et al. (2006) J. Sound Vib. 295, 40-59 (956 people). Other survey (SURVEY=160): Öhrström et al. (2006) J. Environ. Psychol. 26, 116-126, Table 4 (160 parents in Sweden): share who answered that they "seldom or never" sleep with the window open, 18, 23, 28 and 54% at Lnight of 23-36.9, 37-46.9, 47-54.9 and 55-67.6 dB outside the bedroom window (39, 44, 40 and 37 people).
Curve: P(open)=(1-c)/(1+exp((L-L50)/s)), where c is the share who keep windows closed regardless of noise. Maximum likelihood with a uniform distribution within each class. line = linear interpolation between the class centers.
Room temperatures are from rooms_rank.py, mode hold (the state at bedtime lasts until morning). Intervals combine the sampling error of the survey (binomial resampling) and resampling of buildings, 300 times. usage: behaviour_measured.py outdir"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from base import *; from scipy.optimize import minimize
O=sys.argv[1]; LO=np.array([23,37,47,55.]); HI=np.array([37,47,55,67.6]); NN=np.array([39,44,40,37]); K0=np.rint(NN*np.array([.18,.23,.28,.54])).astype(int); GR=np.stack([np.linspace(a,b,41) for a,b in zip(LO,HI)]); MID=(LO+HI)/2
# Main curve: Öhrström et al. (2006) J. Sound Vib. 295, 40-59 (956 people, spring or autumn 2000-2002, Fig. 8). Share who seldom or never open the bedroom window at night at Lnight of 37-41, 42-46, 47-51, 52-56 and 57-61 dB: 19.7, 21.5, 33.4, 42.9 and 52.8% (values read from the figure; the text states "20% to 53%"). The paper does not give the number of people in each class, so 956 people were divided equally (assumption). The environment variable SURVEY=160 selects the survey of 160 people.
SV=os.environ.get('SURVEY','956')
if SV=='956': LO=np.array([36.5,41.5,46.5,51.5,56.5]); HI=LO+5; NN=np.array([191,191,191,191,192]); K0=np.rint(NN*np.array([.197,.215,.334,.429,.528])).astype(int); GR=np.stack([np.linspace(a,b,41) for a,b in zip(LO,HI)]); MID=(LO+HI)/2
f=lambda L,t:(1-t[0])/(1+np.exp(np.clip((L-t[1])/t[2],-50,50)))
def fit(k,free=True):
    def nll(u): c=1/(1+np.exp(-u[0])) if free else 0.; q=1-f(GR,(c,u[1],np.exp(u[2]))).mean(1); q=q.clip(1e-6,1-1e-6); return -(k*np.log(q)+(NN-k)*np.log(1-q)).sum()+.5*((u[2]-np.log(5))/1.)**2*free
    b=min((minimize(nll,[-1.5,m,np.log(s)],method='Nelder-Mead',options=dict(maxiter=2000)) for m in (55,62) for s in (3,8)),key=lambda r:r.fun); return (1/(1+np.exp(-b.x[0])) if free else 0.,b.x[1],np.exp(b.x[2]))
t3,t2=fit(K0),fit(K0,False); print('closed counts',K0,'fit with c (c,L50,s)',np.round(t3,2),'without c',np.round(t2,2)); 
for n,t in (('c',t3),('no c',t2)): print(n,'fitted closed %',(100*(1-f(GR,t).mean(1))).round(1),'| check 39 dB, 59 dB:',(100*(1-f(np.array([39,59.]),t))).round(1),'observed 20, 53 | open at 45,50,55,60,65:',(100*f(np.array([45,50,55,60,65.]),t)).round(0))
rg=np.random.default_rng(11); KB=rg.binomial(NN,K0/NN,(300,len(NN))); T3=[fit(k) for k in KB]; T2=[fit(k,False) for k in KB]; ln=lambda k:np.maximum.accumulate(k/NN)
MOD=dict(measured_c=(lambda L,t:f(L,t),t3,T3,lambda t:1-t[0]),measured_no_c=(lambda L,t:f(L,t),t2,T2,lambda t:1.),line=(lambda L,p:1-np.interp(L,MID,p),ln(K0),[ln(k) for k in KB],lambda p:1-p[0]),step=(lambda L,t:(L<50)*1.,0,[0]*300,lambda t:1.))
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; KS=['k1','k2','k3','k4']; rows=[]; bt={}
for c in C:
    D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0); R=pd.read_parquet(f'data/rank/{c}_hold.parquet'); n=len(R)//6; R['i']=np.tile(np.arange(n),6); q=R.iloc[:n]; X={k:R[R.sc==k].hw_mean.values for k in ['shut','open']+KS}; HX={k:R[R.sc==k].hw_dh28.values for k in ['shut','open']+KS}
    L=q[['L1','L2','L3','L4']].values; k=np.digitize(q.qmin.values,BN[c])-1; sf=np.bincount(k,minlength=len(pp))/n; w=(pp/np.where(sf>0,sf,1))[k]; a=(q.qmin>=50).values; cool=np.stack([X['shut']-X[j] for j in KS],1); full=X['shut']-X['open']; dh=np.stack([HX['shut']-HX[j] for j in KS],1)
    for lab,m in (('affected',a),('all',np.ones(n,bool))):
        b=pd.factorize(q.bg[m])[0]; nb=b.max()+1; W=w[m]; agg=lambda v:np.bincount(b,v,nb); y=agg(W*full[m]); N0=agg(W); ix=[np.random.default_rng(j).integers(0,nb,nb) for j in range(300)]; LL=L[m]; ok=LL<900
        for nm,(fn,t,TB,top) in MOD.items():
            def z(d,t,cc): g=np.c_[np.where(ok,fn(np.where(ok,LL-d,0.),t),0.),np.zeros(len(LL))]; return agg(W*((g[:,:4]-g[:,1:])*cc[m]).sum(1)),np.average(g[:,0],weights=W)
            Z={d:z(d,t,cool) for d in (0,3,5,10)}; h=[z(d,t,dh)[0].sum()/N0.sum() for d in (0,5)]; r=dict(city=c,group=lab,model=nm,full=y.sum()/N0.sum(),lost_noise=(top(t)*y-Z[0][0]).sum()/N0.sum(),gain5_dh28=h[1]-h[0]); 
            for d in Z: r[f'open{d}'],r[f'cool{d}'],r[f'gain{d}']=100*Z[d][1],100*Z[d][0].sum()/y.sum(),(Z[d][0]-Z[0][0]).sum()/N0.sum()
            r['regain5']=100*r['gain5']/r['lost_noise']; rows.append(r); B=[]
            for i,tt in zip(ix,TB): z0,o0=z(0,tt,cool); z5,o5=z(5,tt,cool); Y=y[i].sum(); M=N0[i].sum(); B.append([z0[i].sum()/Y*100,z5[i].sum()/Y*100,(z5-z0)[i].sum()/M,(top(tt)*y-z0)[i].sum()/M,100*o0,100*o5])
            bt[c,lab,nm]=np.array(B)
R=pd.DataFrame(rows); M7=R.groupby(['group','model'],sort=False).mean(numeric_only=True).reset_index(); M7.insert(0,'city','mean of 6'); M7['regain5']=100*M7.gain5/M7.lost_noise
for i,r in M7.iterrows():
    v=np.mean([bt[c,r.group,r.model] for c in C],0); pc=np.percentile(v,[2.5,97.5],0); rr=np.percentile(100*v[:,2]/v[:,3],[2.5,97.5])
    for j,nm in enumerate(('cool0','cool5','gain5','lost_noise','open0','open5')): M7.loc[i,[nm+'_lo',nm+'_hi']]=pc[:,j]
    M7.loc[i,['regain5_lo','regain5_hi']]=rr
pd.concat([R,M7]).round(3).to_csv(O+'/behaviour_measured.csv',index=False); pd.set_option('display.width',250); print(M7.round(2).T.to_string()); print(R[(R.group=='affected')&(R.model=='measured_c')][['city','full','lost_noise','open0','open5','cool0','cool5','gain5','gain10','regain5']].round(2).to_string(index=False))
P=np.array([[ff(np.array([45,50,55,60,65.]),t) for t in TB] for ff,_,TB,_ in (MOD['measured_c'],MOD['measured_no_c'])]); print('open at 45..65, 95% range\n',(100*np.percentile(P,[2.5,97.5],1)).round(0)); print('params 95%',np.percentile(np.array(T3),[2.5,97.5],0).round(1),np.percentile(np.array(T2),[2.5,97.5],0).round(1))
