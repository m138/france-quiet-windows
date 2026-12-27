"""Road selection in Lyon at 5, 10 and 20% of the public road length, weighted by registered dwellings. wall = no window records; dwellings divided equally among the façades, descending order of dwellings on sides at 50-55 dB. Uses the first part of roads4.py. usage: roads6.py outdir"""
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
# 5, 10 and 20% of the public road length; all counts weighted by registered dwellings
uni=restore_nd(spread(lambda n_:np.ones(n_)/n_)); rk=dict(regain=rs[50,5]/lm,wall=uni/lm,along=near/lm,loudest=em,wall60=loud/lm,bldg=rs['bldg']/lm,heat=rs['heat']/lm,random=np.random.default_rng(0).random(len(R)))
SEL={f'{k}|{sh}':pick(v,sh=sh) for k,v in rk.items() for sh in (.05,.1,.2)}; SEL['all|1']=pub; nm=list(SEL); out=[]; bb=bc; pc=lambda v:np.percentile(v,[2.5,97.5])
def ropen(NN): L=np.sort(np.where(g,NN,999.),1); p=np.where(L<900,P(np.where(L<900,L,0)),0); return np.where(L[:,0]>=50,p[:,0],np.where(L<50,0,p).max(1))
NOW=np.where(g,np.nan_to_num(N,nan=999),999.); Q0=ropen(NOW); C0=has_opp&opp(NOW); V={}
for k_,(Lf,NN) in zip(nm,run([5.*SEL[k] for k in nm])): V[k_]=dict(regain=np.bincount(bc,wt*((q0>=50)&(NN.min(1)<50))),cross=np.bincount(bc,wt*((has_opp&opp(NN)).astype(float)-C0)),noisy=np.bincount(bc,wt*(Q0-ropen(NN))))
ix=[np.random.default_rng(j).integers(0,len(bu),len(bu)) for j in range(1000)]; r=[]
for m_ in ('regain','cross','noisy'):
    F_=V['all|1'][m_]; bf=np.array([F_[i].sum() for i in ix])
    for k_ in nm: x_=V[k_][m_]; lo,hi=pc(100*np.array([x_[i].sum() for i in ix])/bf); a,b=k_.split('|'); r.append(dict(metric=m_,rank=a,length_share=float(b),km=Ls[SEL[k_]].sum(),share=100*x_.sum()/F_.sum(),lo=lo,hi=hi))
T=pd.DataFrame(r).round(dict(km=1,share=1,lo=1,hi=1)); T.to_csv(O+'/roads_table8_fig4.csv',index=False); print(T.to_string(index=False)); print('noisy-open share now, after all',100*(wt*Q0).sum()/wt.sum(),100*((wt*Q0).sum()-V['all|1']['noisy'].sum())/wt.sum())
