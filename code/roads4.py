"""Road rankings in Lyon: analyses A and B. 5 dB on 10% of the public road length; all public roads = 100%.
A Differences between rankings in the same resampled buildings (1,000 times).
B Ranking with half of the buildings, effect measured on the other half (100 times).
   regain = window records of the half, beh = expected cooling with survey-based window opening from the same records, along_half = roadside dwellings of the same half, along_all = roadside dwellings of all buildings (the number of registered dwellings is known without window records),
   bldg = dwellings of all buildings whose quietest façade is at 50-55 dB (no window records), hybrid = window records where available, otherwise expected dwellings from the mean layout of windows by rank of quietness of the façade (estimated from the half with records).
C Comparison with a ranking updated after each 1% of the length (seq).
noisy_open = open-window noise exposure, calculated for the sample (1,571 dwellings with room temperature) and for all records (weighted by registered dwellings).
usage: roads4.py outdir (needs work/lyon and data/rank/lyon_hold.parquet)"""
import sys,os; H0=os.path.dirname(os.path.abspath(__file__)); O=sys.argv[1]; src=open(H0+'/roads3_f005.py').read(); sys.argv=[sys.argv[0],O,O]; __file__=H0+'/roads4.py'   # uses roads.py, base.py and adj.c of this folder
a_,b_=src.split("SEL=dict(loudest="); exec(a_)
rng=np.random.default_rng(23); bc,bu=pd.factorize(D.bg.values); lt=lambda s:pick(s/lm)
SEL=dict(loudest=pick(em),along=lt(near),wall60=lt(loud),bldg=lt(rs['bldg']),regain=lt(rs[50,5]),heat=lt(rs['heat']),beh=lt(rs['beh']),noisyopen=lt(rs['noisyopen']),all=pub)
# share of sides with the quietest window by rank of quietness of the façade (1 = quietest)
FM=fk.unstack().reindex(columns=range(4)).reindex(bu).values; FL=np.where(np.isnan(FM),np.nan,(10*np.log10(Ef/wf))[np.nan_to_num(FM).astype(int)]); FR=np.where(np.isnan(FL),-1,np.argsort(np.argsort(np.where(np.isnan(FL),1e9,FL),1),1)); FN=(FR>=0).sum(1); bw=np.bincount(bc,wt); dr=FR[bc,best]
def imputed(train):
    nd=np.zeros(nf)
    for n_ in range(1,5):
        t=train[bc]&(FN[bc]==n_); 
        if not t.any(): continue
        p=np.bincount(dr[t],wt[t],minlength=n_)/wt[t].sum()
        for r_ in range(n_):
            b=np.flatnonzero(~train&(FN==n_)); j=np.argmax(FR[b]==r_,1); L=FL[b,j]; k=(L>=50)&(L<55); np.add.at(nd,FM[b[k],j[k]].astype(int),bw[b[k]]*p[r_])
    return nd
need=(q0>=50)&(q0<55); wb=wt*(P(q0-5)-P(q0))*aq/fl; HB=[]; NR=100
for j in range(NR):
    hb=rng.random(len(bu))<.5; h=hb[bc]; HB.append(hb); nd=np.bincount(fd[need&h],wt[need&h],minlength=nf); SEL[f'regain_{j}']=lt(restore_nd(nd)); SEL[f'beh_{j}']=lt(restore_nd(np.bincount(fd,np.where(h,wb,0.),minlength=nf)))
    SEL[f'along_half_{j}']=lt(np.bincount(u.seg,u.bg.map(pd.Series(wt*h).groupby(D.bg.values).sum()).values,len(R))); SEL[f'hybrid_{j}']=lt(restore_nd(nd+imputed(hb)))
# C: select 1% at a time and update the noise
left=pub.copy(); m=np.zeros(len(R),bool); st=[]
for s_ in range(10):
    W=base*10**(-5.*m[seg]/10); E=prop(np.column_stack([base,W])); Lf,NN=faces(E[:,1],E[:,0]); qn=NN.min(1); bn=NN.argmin(1); fdn=fi[np.arange(len(D)),bn].astype(int); nd=np.bincount(fdn[(qn>=50)&(qn<55)],wt[(qn>=50)&(qn<55)],minlength=nf)
    e1=e0*np.where(E[:,0]>0,E[:,1]/np.maximum(E[:,0],1e-30),1.)[ok]; Ef1=np.bincount(f,e1,minlength=nf); Gw=np.zeros(len(x)); Gw[ok]=nd[f]*e1/Ef1[f]/np.maximum(E[ok,1],1e-30); sc=np.bincount(seg,prop(W[:,None],Gw),len(R)); sc[m]=-1
    o=np.argsort(-np.where(pub&~m,sc/lm,-1)); cu=np.cumsum(Ls[o])+Ls[m].sum(); m[o[cu<=(s_+1)*.01*tot]]=True; m&=pub
SEL['seq']=m; nm=list(SEL); print('scenarios',len(nm),flush=True)
c_=b_[b_.index("Z=pd.read_parquet("):b_.index("B0=eff(L0)")]; Lall={}
def ropen(NN): L=np.sort(np.where(g,NN,999.),1); p=np.where(L<900,P(np.where(L<900,L,0)),0); return np.where(L[:,0]>=50,p[:,0],np.where(L<50,0,p).max(1))
exec(c_); B0=eff(L0); BB={}; Q0=ropen(np.where(g,np.nan_to_num(N,nan=999),999.)); QB={}; RG={}
for i in range(0,len(nm),12):
    for k_,(Lf,NN) in zip(nm[i:i+12],run([5.*SEL[k] for k in nm[i:i+12]])): BB[k_]=eff(lev(Lf)); QB[k_]=(Q0-ropen(NN)).astype('f4'); RG[k_]=(q0>=50)&(NN.min(1)<50)
M=['step_hw_dh28','beh_hw_dh28','beh_hw_mean','noisy_open']; bb=pd.factorize(X0.bg)[0]; nb=bb.max()+1; NB=1000
XS={k_:{**{m_:np.bincount(bb,w*(B0[m_]-BB[k_][m_]),nb) for m_ in M}} for k_ in nm}; XA={k_:{'noisy_open_all_records':np.bincount(bc,wt*QB[k_]),'regain_all_records':np.bincount(bc,wt*RG[k_])} for k_ in nm}
r=[]; pc=lambda v:np.percentile(v,[2.5,97.5])
for X_,ms,nn in ((XS,M,nb),(XA,['noisy_open_all_records','regain_all_records'],len(bu))):
    ix=[np.random.default_rng(j).integers(0,nn,nn) for j in range(NB)]
    for m_ in ms:
        fu=X_['all'][m_]; sh={k_:100*X_[k_][m_].sum()/fu.sum() for k_ in nm if '_' not in k_ or k_=='seq'}; bs={k_:np.array([100*X_[k_][m_][i].sum()/fu[i].sum() for i in ix]) for k_ in sh}
        for k_ in sh: lo,hi=pc(bs[k_]); dl,dh=pc(bs[k_]-bs['along']); r.append(dict(metric=m_,rank=k_,share=sh[k_],lo=lo,hi=hi,minus_along=sh[k_]-sh['along'],d_lo=dl,d_hi=dh))
T=pd.DataFrame(r).round(1); T.to_csv(O+'/roads_A_difference.csv',index=False); print(T.to_string(index=False))
hx=pd.Series(np.arange(len(bu)),bu).reindex(X0.drop_duplicates('bg').bg).values; r=[]; rg=np.random.default_rng(99)
K_=lambda j:dict(regain=f'regain_{j}',beh=f'beh_{j}',along_half=f'along_half_{j}',hybrid=f'hybrid_{j}',along_all='along',bldg='bldg',loudest='loudest',regain_full='regain')
for j in range(NR):
    for X_,ms,te in ((XS,M,~HB[j][hx]),(XA,['noisy_open_all_records','regain_all_records'],~HB[j])):
        ids=np.flatnonzero(te); dw=[ids]+[rg.choice(ids,len(ids)) for _ in range(20)]
        for m_ in ms:
            for t_,i in enumerate(dw): r.append(dict(rep=j,draw=t_,metric=m_,**{a:100*X_[b][m_][i].sum()/X_['all'][m_][i].sum() for a,b in K_(j).items()}))
T=pd.DataFrame(r); T.round(2).to_parquet('work/roads_B_draws.parquet'); r=[]
for m_,G in T.groupby('metric',sort=False):
    p0=G[G.draw==0]; b0=G[G.draw>0]
    for k_ in K_(0):
        d=dict(metric=m_,rank=k_,share=p0[k_].mean(),split_min=p0[k_].min(),split_max=p0[k_].max(),lo=pc(b0[k_])[0],hi=pc(b0[k_])[1])
        for ref in ('along_half','along_all','bldg'): dd_=b0[k_]-b0[ref]; d.update({f'minus_{ref}':(p0[k_]-p0[ref]).mean(),f'{ref}_lo':pc(dd_)[0],f'{ref}_hi':pc(dd_)[1]})
        r.append(d)
T=pd.DataFrame(r).round(1); T.to_csv(O+'/roads_B_out_of_sample.csv',index=False); print(T.to_string(index=False))
print('seq overlap with regain',100*Ls[SEL['seq']&SEL['regain']].sum()/Ls[SEL['regain']].sum())
# share of buildings with records (dwellings in buildings with three or more registered dwellings in the municipalities considered)
b9=pd.read_parquet('data/extraM/bg_69.parquet'); b9['nb_log']=pd.to_numeric(b9.nb_log,errors='coerce'); b9['com']=b9.code_iris.astype(str).str[:5]; co=b9[b9.index.isin(bu)] if b9.index.name=='batiment_groupe_id' else b9[b9.batiment_groupe_id.isin(bu)]; cs=co.com.value_counts(); keep=cs[cs>=20].index; y=b9[b9.com.isin(keep)&(b9.nb_log>=3)]; inn=y.index.isin(bu) if b9.index.name=='batiment_groupe_id' else y.batiment_groupe_id.isin(bu); print('communes',cs.to_dict()); print('dwellings in buildings of 3+ dwellings',y.nb_log.sum(),'in recorded buildings',y.nb_log[inn].sum(),'share %',100*y.nb_log[inn].sum()/y.nb_log.sum(),'buildings',len(y),inn.sum())
