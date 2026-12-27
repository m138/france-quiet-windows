"""Effect on room temperature and intervals when the opening is fitted to three measured values (nights within the same dwelling 0.48, apartments 0.84, all 81 dwellings 1.06 °C). 300 draws of the measurement error (normal), buildings and the survey, as in opening_uncertainty.py.
Also the effect, and its distribution, for only the dwellings that gain access to a quiet window with a 5 dB reduction (mean night room temperature). usage: three_openings.py outdir"""
import sys,os; __file__=os.path.join(os.path.dirname(os.path.abspath(__file__)),'opening_uncertainty.py'); src=open(__file__).read().split("OLD=mb[:,2]")[0]; O=sys.argv[1]; exec(src)
R=[]
for lab,mu,se in (('within home',.48,.155),('within home, dose',.51,.117),('flats',.84,.181),('all 81 homes',1.061,.173)):
    tg=np.maximum(np.random.default_rng(12).normal(mu,se,NB),0); X=np.stack([ip(tg[r],mb[r]) for r in range(NB)]); P0=ip(mu,m0)
    for j,kd in enumerate(KD[:2]):
        for q,qn in enumerate(QN): R.append(dict(target=lab,opening=float(fo(mu)),model=kd,quantity=qn,value=P0[j,q],lo=np.percentile(X[:,j,q],2.5),hi=np.percentile(X[:,j,q],97.5)))
        x=100*X[:,j,0]/np.where(X[:,j,1]>1e-6,X[:,j,1],np.nan); R.append(dict(target=lab,opening=float(fo(mu)),model=kd,quantity='regain5_pct',value=100*P0[j,0]/P0[j,1],lo=np.nanpercentile(x,2.5),hi=np.nanpercentile(x,97.5)))
R=pd.DataFrame(R).round(3); R.to_csv(O+'/three_openings.csv',index=False); print(R.pivot_table(index=['target','model'],columns='quantity',values=['value','lo','hi'],sort=False).round(2).to_string())
# only the dwellings that gain access to a quiet window
Q=[]
for v in (.05,.1,.13):
    for c in C:
        D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0); z=np.load(f'data/night/{c}_f{v}.npz',allow_pickle=True); k=np.digitize(z['qmin'],BN[c])-1; sf=np.bincount(k,minlength=len(pp))/len(k); w=(pp/np.where(sf>0,sf,1))[k]; T=z['N'].mean(1); L=z['L']; a=z['qmin']>=50; i=np.arange(len(L)); s=lambda d:((L-d<50)&(L<900)).sum(1); g=T[1+s(0),i]-T[1+s(5),i]; r=a&(s(5)>0); av=lambda m,x=g:np.average(x[m],weights=w[m]); d=dict(f=v,city=c,all_=av(a|~a),affected=av(a),regainers=av(r),share_regain=np.average(r[a],weights=w[a]))
        for th in (.5,1,1.5,2): d[f'reg_ge{th}']=100*av(r,g>=th); d[f'all_ge{th}']=100*av(a|~a,g>=th)
        Q.append(d)
Q=pd.DataFrame(Q); Q.round(3).to_csv(O+'/regainers.csv',index=False); print(Q.groupby('f').mean(numeric_only=True).round(2).T.to_string()); print(Q[Q.f==.13].round(2).to_string()); 
# degree-hours and hours above 28 °C for the three openings: interpolation between data/cut (0.05) and data/cut13 (0.13)
