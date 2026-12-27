"""Road rankings in Lyon: how much of the window records is needed (uses the first part of roads4.py). usage: roads5.py outdir"""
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
# rankings from the share p by rank of quietness only, without records of the building. layout = p from the records of a random half of the buildings (20 times), uniform = no window information, dwellings divided equally among the façades of the building
def spread(pf):
    nd=np.zeros(nf)
    for n_ in range(1,5):
        p=pf(n_)
        for r_ in range(n_): b=np.flatnonzero(FN==n_); j=np.argmax(FR[b]==r_,1); L=FL[b,j]; k=(L>=50)&(L<55); np.add.at(nd,FM[b[k],j[k]].astype(int),bw[b[k]]*p[r_])
    return nd
def pl(h):
    def g_(n_): t=h[bc]&(FN[bc]==n_); return np.bincount(dr[t],wt[t],minlength=n_)/wt[t].sum()
    return g_
print('share of dwellings whose quietest window is on the r-th quietest wall, 4-wall buildings',pl(np.ones(len(bu),bool))(4).round(3),'3-wall',pl(np.ones(len(bu),bool))(3).round(3)); print('buildings by number of walls',np.bincount(FN))
SEL['uniform']=lt(restore_nd(spread(lambda n_:np.ones(n_)/n_))); SEL['layout']=lt(restore_nd(spread(pl(np.ones(len(bu),bool)))))
for j in range(20): SEL[f'layout_{j}']=lt(restore_nd(spread(pl(rng.random(len(bu))<.5))))
nm=list(SEL); print('scenarios',len(nm),flush=True)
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
        fu=X_['all'][m_]; sh={k_:100*X_[k_][m_].sum()/fu.sum() for k_ in nm if '_' not in k_}; bs={k_:np.array([100*X_[k_][m_][i].sum()/fu[i].sum() for i in ix]) for k_ in sh}
        for k_ in sh: lo,hi=pc(bs[k_]); dl,dh=pc(bs[k_]-bs['along']); r.append(dict(metric=m_,rank=k_,share=sh[k_],lo=lo,hi=hi,minus_along=sh[k_]-sh['along'],d_lo=dl,d_hi=dh,minus_regain=sh[k_]-sh['regain'],r_lo=pc(bs[k_]-bs['regain'])[0],r_hi=pc(bs[k_]-bs['regain'])[1]))
T=pd.DataFrame(r).round(1); T.to_csv(O+'/roads_C_layout.csv',index=False); print(T.to_string(index=False))
for m_,X_ in (('beh_hw_dh28',XS),('noisy_open',XS),('step_hw_dh28',XS),('noisy_open_all_records',XA),('regain_all_records',XA)): v=[100*X_[f'layout_{j}'][m_].sum()/X_['all'][m_].sum() for j in range(20)]; print(m_,'layout from random halves: mean',round(np.mean(v),1),'range',round(min(v),1),round(max(v),1))
print('overlap layout/regain',100*Ls[SEL['layout']&SEL['regain']].sum()/Ls[SEL['regain']].sum(),'uniform/regain',100*Ls[SEL['uniform']&SEL['regain']].sum()/Ls[SEL['regain']].sum())
# share of buildings with records (dwellings in buildings with three or more registered dwellings in the municipalities considered)
b9=pd.read_parquet('data/extraM/bg_69.parquet'); b9['nb_log']=pd.to_numeric(b9.nb_log,errors='coerce'); b9['com']=b9.code_iris.astype(str).str[:5]; co=b9[b9.index.isin(bu)] if b9.index.name=='batiment_groupe_id' else b9[b9.batiment_groupe_id.isin(bu)]; cs=co.com.value_counts(); keep=cs[cs>=20].index; y=b9[b9.com.isin(keep)&(b9.nb_log>=3)]; inn=y.index.isin(bu) if b9.index.name=='batiment_groupe_id' else y.batiment_groupe_id.isin(bu); print('communes',cs.to_dict()); print('dwellings in buildings of 3+ dwellings',y.nb_log.sum(),'in recorded buildings',y.nb_log[inn].sum(),'share %',100*y.nb_log[inn].sum()/y.nb_log.sum(),'buildings',len(y),inn.sum())
