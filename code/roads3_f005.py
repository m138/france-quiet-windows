"""Further checks of the road rankings in Lyon: (1) ranking with half of the buildings and reduction in degree-hours measured on the other half (50 times). (2) Effect on room temperature and on open-window noise exposure with survey-based window opening (P(open)=0.89/(1+exp((L-59.7)/8.8))).
Rankings: regain = dwellings that gain access to a quiet window, heat = weighted by expected cooling, beh = expected cooling with the behavior curve, along = roadside dwellings, loudest = noise level, noisyopen = reduction in open-window noise exposure. 5 dB on 10% of the public road length.
Room temperatures: data/rank/lyon_hold.parquet (degree-hours when the k quietest sides are opened). All public roads = 100%. usage: roads3_f005.py outdir facedir"""
import sys,os; H0=os.path.dirname(os.path.abspath(__file__)); O,FD=sys.argv[1],sys.argv[2]; _a=sys.argv; sys.argv=[_a[0],O]; exec(open(H0+'/roads.py').read().split('# (1)')[0]); import time
pub=~pr&(Ls>0); lm=np.maximum(Ls,.005); tot=Ls[pub].sum(); best=np.where(g,np.nan_to_num(N,nan=999),999).argmin(1); fd=fi[np.arange(len(D)),best].astype(int); Ef=np.bincount(f,e0,minlength=nf); E0=prop(base[:,None])[:,0]; fl=D.surface_habitable_logement.values; aq=A[np.arange(len(D)),best]
def restore(wd,thr=50.,d=5.):
    """Expected number of dwellings that gain access to a quiet window, by road segment (adjoint calculation). wd = dwelling weight"""
    need=(q0>=thr)&(q0<thr+d); return restore_nd(np.bincount(fd[need],wd[need],minlength=nf))
def restore_nd(nd): Gw=np.zeros(len(x)); Gw[ok]=nd[f]*e0/Ef[f]/np.maximum(E0[ok],1e-30); return np.bincount(seg,prop(base[:,None],Gw),len(R))
def pick(score,unit=None,sh=.1):
    """Select segments in descending order of score up to the share sh of the length of public roads. If unit is given, whole units are selected"""
    if unit is None: o=np.argsort(-np.where(pub,score,-1)); cu=np.cumsum(Ls[o]); m=np.zeros(len(R),bool); m[o[cu<=sh*tot]]=True; return m&pub
    u=pd.factorize(pd.Series(unit).astype(object).where(pd.notna(unit),'none').astype(str))[0]; nu=u.max()+1; s=np.bincount(u[pub],score[pub]*lm[pub],nu); l=np.bincount(u[pub],Ls[pub],nu); o=np.argsort(-s/np.maximum(l,1e-9)); cu=np.cumsum(l[o]); ks=np.zeros(len(s),bool); ks[o[cu<=sh*tot]]=True; return ks[u]&pub
def faces(E,E0_):
    r=np.where(E0_>0,E/np.maximum(E0_,1e-30),1.)[ok]; Lf=10*np.log10(np.bincount(f,e0*r,minlength=nf)/wf); NN=np.where(g,Lf[np.nan_to_num(fi).astype(int)],999.); return Lf,NN
def run(sel):
    out=[]
    for i in range(0,len(sel),12):
        W=np.column_stack([base]+[base*10**(-s[seg]/10) for s in sel[i:i+12]]); E=prop(W); out+=[faces(E[:,j+1],E[:,0]) for j in range(W.shape[1]-1)]
    return out
opp=lambda NN,thr=50.:((NN[:,0]<thr)&(NN[:,2]<thr))|((NN[:,1]<thr)&(NN[:,3]<thr)); has_opp=(g[:,0]&g[:,2])|(g[:,1]&g[:,3])
# roadside dwellings and other scores (the same as roads.py)
bgw=pd.Series(wt).groupby(D.bg.values).sum(); from scipy.spatial import cKDTree
Pb=X.assign(i=np.flatnonzero(ok)); T_=cKDTree(np.c_[sx,sy]); dd,ii=T_.query(np.c_[x[Pb.i],yy[Pb.i]],distance_upper_bound=30); u=pd.DataFrame(dict(bg=Pb.bg.values,seg=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('seg>=0').drop_duplicates(); near=np.bincount(u.seg,u.bg.map(bgw).values,len(R))
exb=pd.Series(np.where(g,np.nan_to_num(N,nan=-9),-9).max(1)).groupby(D.bg.values).max(); loud=np.bincount(u.seg,u.bg.map(bgw).values*(u.bg.map(exb).values>=60),len(R)); em=np.bincount(seg,base,len(R))/lm
rs={}; t0=time.time()
rs[50,5]=restore(wt); rs['heat']=restore(wt*aq/fl); rs[50,1]=restore(wt,50,1); rs[50,3]=restore(wt,50,3); rs[45,5]=restore(wt,45); rs[55,5]=restore(wt,55); # ranking without window records: number of dwellings in buildings whose quietest façade is at 50-55 dB (needs only buildings and the noise map)
fb=fk.reset_index(); fb.columns=['bg','q','fid']; fb['L']=10*np.log10(Ef/wf)[fb.fid.values]; qb=fb.loc[fb.groupby('bg').L.idxmin()]; qb=qb[(qb.L>=50)&(qb.L<55)]; ndb=np.zeros(nf); ndb[qb.fid.values]=qb.bg.map(bgw).values; rs['bldg']=restore_nd(ndb); print('buildings with quietest wall 50-55 dB',len(qb),'of',fb.bg.nunique(),'| buildings in facade table',F.bg.nunique(),'with records',D.bg.nunique())
print('adjoint 6 runs',round(time.time()-t0),'s',flush=True)

P=lambda L:.89/(1+np.exp((L-59.7)/8.8)); rs['beh']=restore_nd(np.bincount(fd,wt*(P(q0-5)-P(q0))*aq/fl,minlength=nf)); q_=np.where(q0>=50,1.,0.); near50=(q0>=50)&(q0<55); rs['noisyopen']=restore_nd(np.bincount(fd,wt*np.where(near50,P(q0),0.),minlength=nf))
SEL=dict(loudest=pick(em),along=pick(near/lm),wall60=pick(loud/lm),regain=pick(rs[50,5]/lm),heat=pick(rs['heat']/lm),beh=pick(rs['beh']/lm),noisyopen=pick(rs['noisyopen']/lm),all=pub); rng=np.random.default_rng(7); bc,bu=pd.factorize(D.bg.values); HB=[]
for j in range(50):
    hb=rng.random(len(bu))<.5; h=hb[bc]; HB.append(hb); SEL[f'tr_{j}']=pick(restore(np.where(h,wt,0.))/lm); SEL[f'al_{j}']=pick(np.bincount(u.seg,u.bg.map(pd.Series(wt*h).groupby(D.bg.values).sum()).values,len(R))/lm)
nm=list(SEL); res=run([5.*SEL[k] for k in nm]); LF=dict(zip(nm,[r[0] for r in res]))
Z=pd.read_parquet('data/rank/lyon_hold.parquet'); n=len(Z)//6; X0=Z.iloc[:n].reset_index(drop=True); K=['shut','k1','k2','k3','k4']; HD={m:np.stack([Z[Z.sc==k][m].values for k in K]) for m in ('hw_dh28','hw_mean')}
G2=X0[V].values>0; FI=fk.unstack().reindex(columns=range(4)).reindex(X0.bg).values; lev=lambda Lf:np.where(G2&~np.isnan(FI),Lf[np.nan_to_num(FI).astype(int)],999.); L0=lev(faces(E0,E0)[0]); print('check levels',np.nanmax(np.abs(np.sort(L0,1)-X0[['L1','L2','L3','L4']].values)[L0.min(1)<900][:,0]))
BNL=np.array([-99,50,51,52,53,55,60,999.]); pp=np.histogram(q0,BNL)[0]/len(q0); k=np.digitize(X0.qmin.values,BNL)-1; sf=np.bincount(k,minlength=len(pp))/n; w=(pp/np.where(sf>0,sf,1))[k]; ii=np.arange(n)
def eff(Lv):
    o={}; c=(Lv<50).sum(1); L=np.sort(Lv,1); p=np.where(L<900,P(np.where(L<900,L,0)),0); q=np.c_[np.ones(n),p,np.zeros(n)]; pk=q[:,:5]-q[:,1:]   # pk[:,k] = probability that the k quietest sides are opened
    for m in HD: o['step_'+m]=HD[m][c,ii]; o['beh_'+m]=(pk.T*HD[m]).sum(0)
    o['noisy_open']=np.where(L[:,0]>=50,p[:,0],np.where(L<50,0,p).max(1)); return o
B0=eff(L0); BB={k_:eff(lev(v_)) for k_,v_ in LF.items()}; r=[]; hx=pd.Series(np.arange(len(bu)),bu).reindex(X0.bg).values
bb=pd.factorize(X0.bg)[0]; nb=bb.max()+1; ix=[np.random.default_rng(j).integers(0,nb,nb) for j in range(300)]
for m in B0:
    full=np.bincount(bb,w*(B0[m]-BB['all'][m]),nb)
    for k_ in nm[:7]: g_=np.bincount(bb,w*(B0[m]-BB[k_][m]),nb); bs=[g_[i].sum()/full[i].sum() for i in ix]; r.append(dict(metric=m,rank=k_,share=100*g_.sum()/full.sum(),lo=100*np.percentile(bs,2.5),hi=100*np.percentile(bs,97.5),full_change=np.average(B0[m]-BB['all'][m],weights=w)))
T=pd.DataFrame(r).round(3); T.to_csv(O+'/lyon_road_rank_metrics.csv',index=False); print(T.pivot(index='rank',columns='metric',values='share').round(0).to_string()); print(T[T.metric.isin(['beh_hw_dh28','noisy_open','step_hw_dh28'])].to_string())
r=[]
for j in range(50):
    for m in B0:
        te=~HB[j][hx]; f_=lambda k_,s:100*(w*(B0[m]-BB[k_][m])*s).sum()/(w*(B0[m]-BB['all'][m])*s).sum(); r.append(dict(rep=j,metric=m,train=f_(f'tr_{j}',~te),test=f_(f'tr_{j}',te),test_along=f_(f'al_{j}',te),test_loudest=f_('loudest',te)))
T=pd.DataFrame(r); T.round(2).to_csv(O+'/lyon_road_split_heat.csv',index=False); print(T.groupby('metric')[['train','test','test_along','test_loudest']].agg(['mean','min','max']).round(0).to_string())
ov=lambda a,b:100*Ls[SEL[a]&SEL[b]].sum()/Ls[SEL[a]].sum(); print('overlap with regain',{k_:round(ov(k_,'regain')) for k_ in nm[:7]})
