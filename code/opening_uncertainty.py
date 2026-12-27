"""Intervals of the room temperature results that include the error of the bedroom measurements used to fit the opening (dwellings without a window on a quiet side, 16 heatwave nights, mean of the cities).
The measured difference (additional fall on well-ventilated nights, dwelling fixed effects) is drawn from a normal distribution with mean 0.48 and standard error 0.155 °C; negative values are set to 0. Difference -> opening: interpolation between the calculated differences xc for the openings FO (0 at opening 0). Opening -> effect: linear interpolation between the calculations with the openings FO.
Buildings (by city) and the survey of 956 people (curves T3) are resampled at the same time, 300 times.
step = only windows below 50 dB are opened (main calculation), sweden = survey-based window opening, both45 = with the effect of outdoor temperature.
NOTE: the column "value" of the output is the point estimate for an opening of 13%, not for the main calculation (5%). For the main calculation use room_cut_summary.csv, behaviour_measured.csv and three_openings.csv, with the interval all_lo-all_hi of this file. usage: opening_uncertainty.py outdir"""
import sys,os,io,contextlib; H=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; S_=open(H+'/behaviour_measured.py').read().split("MOD=dict(")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(S_)
BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; lg=lambda p:np.log(p/(1-p)); ex=lambda x:1/(1+np.exp(-x)); FR=lambda T:-2.05+.15*T-.001*T*T
FO=[.05,.1,.13,.2]; K=pd.read_csv(H+'/../results/calibration_cnl1.csv'); xc=np.array([.494,.87,1.052,1.40]); NB=300; rg=np.random.default_rng(12); TG=np.maximum(rg.normal(.48,.155,NB),0); fo=lambda t:np.interp(t,np.r_[0,xc],np.r_[0,FO]); print('curve',dict(zip(FO,xc)),'opening at',{t:round(float(fo(t)),3) for t in (.17,.48,.78)})
KD=('step','sweden','both45'); QN=('gain5','lost','gain10'); PT=np.zeros((len(C),4,3,3)); BT=np.zeros((len(C),NB,4,3,3)); BC=np.zeros((len(C),NB,4,3,3))
for ic,c in enumerate(C):
    D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0)
    for iv,v in enumerate(FO):
        z=np.load(f'data/night/{c}_f{v}.npz',allow_pickle=True); qm=z['qmin']; k=np.digitize(qm,BN[c])-1; sf=np.bincount(k,minlength=len(pp))/len(k); w=(pp/np.where(sf>0,sf,1))[k]; a=qm>=50; W=w[a]; LL=z['L'][a]; ok=LL<900; NT=z['N'][:,:,a]; cn=NT[1][None]-NT[2:]; T23=z['out23']; b=pd.factorize(z['bg'][a])[0]; nb=b.max()+1; cm=cn.mean(1)
        def eff(kind,t):
            def g(d):
                Ld=np.where(ok,LL-d,0.); P=np.where(Ld<50,1.,0.) if kind=='step' else f(Ld,t); P=np.where(ok,P,0.)
                if kind!='both45': q=np.c_[P,np.zeros(len(LL))]; return ((q[:,:4]-q[:,1:]).T*cm).sum(0)
                s=0.; L=lg(np.clip(f(Ld,t),1e-12,1-1e-12))-lg(f(np.array([45.]),t))[0]
                for i in range(16): p=np.where(ok,ex(FR(T23[i])+L),0.); q=np.c_[p,np.zeros(len(LL))]; s=s+((q[:,:4]-q[:,1:]).T*cn[:,i]).sum(0)/16
                return s
            x0=g(0); return np.stack([g(5)-x0,g(60)-x0,g(10)-x0],1)
        E0={kd:eff(kd,t3) for kd in KD}
        for j,kd in enumerate(KD): PT[ic,iv,j]=np.average(E0[kd],axis=0,weights=W)
        for r in range(NB):
            m=np.bincount(np.random.default_rng(1000*ic+r).integers(0,nb,nb),minlength=nb)[b]*W
            for j,kd in enumerate(KD): e=E0[kd] if kd=='step' else eff(kd,T3[r]); BT[ic,r,iv,j]=np.average(e,axis=0,weights=m)
m0=PT.mean(0); mb=BT.mean(0); ip=lambda t,Y:np.array([[np.interp(fo(t),np.r_[0,FO],np.r_[0,Y[:,j,q]]) for q in range(3)] for j in range(3)])
OLD=mb[:,2]; NEW=np.stack([ip(TG[r],mb[r]) for r in range(NB)]); ONLY=np.stack([ip(TG[r],m0) for r in range(NB)]); R=[]
for j,kd in enumerate(KD):
    for q,qn in enumerate(QN):
        d=dict(model=kd,quantity=qn,value=m0[2,j,q]); 
        for nm,X in (('sampling',OLD),('opening_only',ONLY),('all',NEW)): d[nm+'_lo'],d[nm+'_hi']=np.percentile(X[:,j,q],[2.5,97.5])
        R.append(d)
    x=lambda X:100*X[:,j,0]/np.where(X[:,j,1]>1e-6,X[:,j,1],np.nan); d=dict(model=kd,quantity='regain5_pct',value=100*m0[2,j,0]/m0[2,j,1])
    for nm,X in (('sampling',OLD),('opening_only',ONLY),('all',NEW)): d[nm+'_lo'],d[nm+'_hi']=np.nanpercentile(x(X),[2.5,97.5])
    R.append(d)
R=pd.DataFrame(R).round(3); R.to_csv(O+'/opening_uncertainty.csv',index=False); pd.set_option('display.width',250); print(R.to_string()); print('point by opening, gain5 & lost'); print(np.round(np.c_[FO,m0[:,0,:2],m0[:,1,:2]],3))
