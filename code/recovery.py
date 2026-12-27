"""Checks of the fraction of lost cooling recovered. (1) Other thresholds for a quiet window in Lyon. (2) The fraction when the dwellings considered and the assumptions are changed (before rounding). (3) Decomposition of the difference between the share of dwellings that gain access to a quiet window and the fraction of cooling recovered.
Fraction recovered = (present - after reduction) / (present - no noise limit), in room temperature. Present = only windows on sides below the threshold are opened; the state at bedtime lasts until morning (rooms_rank.py, hold). usage: recovery.py outdir"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from base import *
O=sys.argv[1]; BN={c:np.array([-99,50,51,52,53,55,60,999.] if c=='lyon' else [-99,50,55,60,999.]) for c in C}; KS=['shut','k1','k2','k3','k4']; pd.set_option('display.width',250)
def sample(c,path=None,met='hw_mean'):
    D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0); R=pd.read_parquet(path or f'data/rank/{c}_hold.parquet'); n=len(R)//6; q=R.iloc[:n].reset_index(drop=True); X=np.stack([R[R.sc==k][met].values for k in KS],1); op=R[R.sc=='open'][met].values; k=np.digitize(q.qmin.values,BN[c])-1; sf=np.bincount(k,minlength=len(pp))/n; w=(pp/np.where(sf>0,sf,1))[k]; return q,X,op,w
def temp(L,X,thr,d): k=((L<900)&(L-d<thr)).sum(1); return X[np.arange(len(X)),k]
# (1)
q,X,op,w=sample('lyon'); L=q[['L1','L2','L3','L4']].values; r=[]
for thr in (45,47.5,50,52.5,55,60):
    for lab,a in (('redefined',q.qmin.values>=thr),('fixed at 50',q.qmin.values>=50),('all',np.ones(len(q),bool))):
        t0=temp(L,X,thr,0); z=dict(threshold=thr,group=lab,share=100*np.average(a,weights=w),lost=np.average((t0-op)[a],weights=w[a]))
        for d in (1,3,5,10): z[f'rec{d}']=100*np.sum(w[a]*(t0-temp(L,X,thr,d))[a])/np.sum(w[a]*(t0-op)[a])
        b=pd.factorize(q.bg[a])[0]; nb=b.max()+1; g=np.bincount(b,(w*(t0-temp(L,X,thr,5)))[a],nb); h=np.bincount(b,(w*(t0-op))[a],nb); bs=[(lambda i:g[i].sum()/h[i].sum())(np.random.default_rng(j).integers(0,nb,nb)) for j in range(300)]; z['rec5_lo'],z['rec5_hi']=100*np.percentile(bs,[2.5,97.5]); r.append(z)
T=pd.DataFrame(r).round(2); T.to_csv(O+'/recovery_threshold_lyon.csv',index=False); print(T.to_string(index=False))
# (2)(3)
r=[]; dec=[]
for c in C:
    for met in ('hw_mean','hw_dh28'):
        q,X,op,w=sample(c,met=met); L=q[['L1','L2','L3','L4']].values; a=q.qmin.values>=50; t0=temp(L,X,50,0); t5=temp(L,X,50,5); t10=temp(L,X,50,10)
        for lab,m in (('affected',a),('all',np.ones(len(q),bool))): r.append(dict(city=c,metric=met,case='main',group=lab,lost=np.average((t0-op)[m],weights=w[m]),gain5=np.average((t0-t5)[m],weights=w[m]),gain10=np.average((t0-t10)[m],weights=w[m])))
        if met=='hw_mean':
            rg=a&((L-5<50)&(L<900)).any(1); pot=X[:,0]-op; got=X[:,0]-t5; W=w[a]; dec.append(dict(city=c,regain_share=100*np.average(rg[a],weights=W),potential_ratio=np.average(pot[rg],weights=w[rg])/np.average(pot[a],weights=W),achieved_of_potential=100*np.sum(w[rg]*got[rg])/np.sum(w[rg]*pot[rg]),recovery=100*np.sum(W*got[a])/np.sum(W*pot[a]),sides_regainers=np.average((L[rg]<900).sum(1),weights=w[rg]),sides_others=np.average((L[a&~rg]<900).sum(1),weights=w[a&~rg])))
    for v in ('f0.2','f1'):
        z=np.load(f'data/night/{c}_{v}.npz',allow_pickle=True); D,A,N,W0=load(c,'cont' if c=='lyon' else 'band'); q0=quietest(A,N); pp=np.histogram(q0,BN[c])[0]/len(q0); k=np.digitize(z['qmin'],BN[c])-1; sf=np.bincount(k,minlength=len(pp))/len(k); w=(pp/np.where(sf>0,sf,1))[k]; NT=z['N'].mean(1); X=np.stack([NT[1],NT[2],NT[3],NT[4],NT[5]],1); op=NT[0]; L=z['L']; a=z['qmin']>=50; t0=temp(L,X,50,0); t5=temp(L,X,50,5); t10=temp(L,X,50,10)
        for lab,m in (('affected',a),('all',np.ones(len(a),bool))): r.append(dict(city=c,metric='hw_mean',case='opening '+v,group=lab,lost=np.average((t0-op)[m],weights=w[m]),gain5=np.average((t0-t5)[m],weights=w[m]),gain10=np.average((t0-t10)[m],weights=w[m])))
R=pd.DataFrame(r); M=R.groupby(['metric','case','group'],sort=False)[['lost','gain5','gain10']].mean(); M['rec5']=100*M.gain5/M.lost; M['rec10']=100*M.gain10/M.lost; M['rec5_city_min']=R.assign(x=100*R.gain5/R.lost).groupby(['metric','case','group'],sort=False).x.min(); M['rec5_city_max']=R.assign(x=100*R.gain5/R.lost).groupby(['metric','case','group'],sort=False).x.max()
B=pd.read_csv(O+'/behaviour_measured.csv'); B=B[B.city=='mean of 6'][['group','model','lost_noise','gain5','regain5','regain5_lo','regain5_hi']]; print(M.round(3).to_string()); print(B.round(3).to_string(index=False)); M.reset_index().round(3).to_csv(O+'/recovery_consistency.csv',index=False)
Dc=pd.DataFrame(dec); Dc.loc[len(Dc)]=['mean of 6']+list(Dc.iloc[:,1:].mean()); Dc.round(3).to_csv(O+'/recovery_decomposition.csv',index=False); print(Dc.round(2).to_string(index=False))
