"""Further checks of road selection in Lyon (continues roads.py). 10% of the length of public roads is selected and its noise is reduced.
(a) Façade noise for the selection methods is stored, and rooms_road.py calculates the room temperature.
(b) Split sample: ranking with half of the buildings (or dwellings), effect measured on the other half.
(c) Reduction assumed for the ranking different from the actual reduction (1, 3, 5 dB).
(d) Unit of treatment: road segment, street (codefuv), 250 m and 500 m blocks.
(e) Threshold for a quiet window of 45 and 55 dB.
Effect = number of dwellings that gain access to a quiet window (expanded with the registered dwellings of the building); treating all public roads = 100%.
All selected roads are reduced at the same time and the façade noise is summed again, so dwellings exposed to several roads are not counted twice. usage: roads2.py outdir facedir"""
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
S_=[]; add=lambda name,m,d=5.,**k:S_.append(dict(name=name,m=m,d=d,**k))
add('loudest',pick(em)); add('along',pick(near/lm)); add('wall60',pick(loud/lm)); add('regain',pick(rs[50,5]/lm)); add('heat',pick(rs['heat']/lm)); add('bldg',pick(rs['bldg']/lm)); add('all',pub)
for da in (1,3,5):
    for dr in (1,3,5): add(f'assume{da}_real{dr}',pick(rs[50,da]/lm),float(dr))
add('all_real1',pub,1.); add('all_real3',pub,3.)
sc=np.bincount(seg,S.x.values,len(R))/np.maximum(np.bincount(seg,minlength=len(R)),1),np.bincount(seg,S.y.values,len(R))/np.maximum(np.bincount(seg,minlength=len(R)),1)
U={'street':R.codefuv.astype(str).values,'zone250':(sc[0]//250).astype(int).astype(str)+'_'+pd.Series((sc[1]//250).astype(int).astype(str)).values,'zone500':(sc[0]//500).astype(int).astype(str)+'_'+pd.Series((sc[1]//500).astype(int).astype(str)).values}
for k,un in U.items(): add('unit_'+k,pick(rs[50,5]/lm,un)); add('unit_'+k+'_loudest',pick(em,un))
for thr in (45,55): add(f'thr{thr}_regain',pick(rs[thr,5]/lm),thr=thr); add(f'thr{thr}_loudest',pick(em),thr=thr); add(f'thr{thr}_regain50',pick(rs[50,5]/lm),thr=thr)
# split sample
rng=np.random.default_rng(7); bgi=pd.factorize(D.bg.values)[0]; SP=[]
for kind,nrep in (('building',100),('dwelling',30)):
    for j in range(nrep):
        h=(rng.random(bgi.max()+1)<.5)[bgi] if kind=='building' else rng.random(len(D))<.5; t0=time.time(); r_=restore(np.where(h,wt,0.)); m=pick(r_/lm); SP.append((kind,j,h,m)); add(f'split_{kind}_{j}',m)
        if kind=='building' and j<30: bh=pd.Series(wt*h).groupby(D.bg.values).sum(); add(f'splitalong_{j}',pick(np.bincount(u.seg,u.bg.map(bh).values,len(R))/lm))
print('scenarios',len(S_),flush=True); res=run([s['d']*s['m'] for s in S_]); a_thr=lambda t:q0>=t; out=[]; FT={}
for s,(Lf,NN) in zip(S_,res):
    thr=s.get('thr',50.); qq=NN.min(1); a=a_thr(thr); imp=a&(qq<thr); s.update(km=Ls[s['m']].sum(),improved=(wt*imp).sum(),pct=100*(wt*(qq>=thr)).sum()/wt.sum(),cross_now=100*(wt*(has_opp&opp(np.where(g,np.nan_to_num(N,nan=999),999.),thr))).sum()/(wt*has_opp).sum(),cross=100*(wt*(has_opp&opp(NN,thr))).sum()/(wt*has_opp).sum(),le30=100*Ls[s['m']&(v<=30)].sum()/Ls[s['m']].sum(),qq=qq,NN=NN)
    if s['name'] in ('loudest','along','wall60','regain','heat','bldg','all'): FT[s['name']]=Lf
by={s['name']:s for s in S_}; full={(50.,5.):by['all'],(50.,1.):by['all_real1'],(50.,3.):by['all_real3']}; r=[]
for s in S_:
    n=s['name']; thr=s.get('thr',50.)
    if n.startswith('split') or n.startswith('thr'): continue
    fu=full[(50.,s['d'])]; r.append(dict(case=n,cut_db=s['d'],km=s['km'],affected_pct=s['pct'],improved_dwellings=s['improved'],share_of_full=100*s['improved']/fu['improved'],quiet_cross_pct=s['cross'],cross_share_of_full=100*(s['cross']-s['cross_now'])/(fu['cross']-fu['cross_now']),share_le30=s['le30'],overlap_with_loudest=100*Ls[s['m']&by['loudest']['m']].sum()/Ls[s['m']].sum(),overlap_with_regain=100*Ls[s['m']&by['regain']['m']].sum()/Ls[s['m']].sum()))
T=pd.DataFrame(r).round(2); T.to_csv(O+'/lyon_road_select.csv',index=False); print(T.to_string(index=False))
# other thresholds: the effect of all public roads is calculated separately
resA=run([5.*pub]); r=[]
for thr in (45.,50.,55.):
    NNa=resA[0][1]; a=q0>=thr; fa=(wt*(a&(NNa.min(1)<thr))).sum()
    for n in ([f'thr{int(thr)}_regain',f'thr{int(thr)}_loudest',f'thr{int(thr)}_regain50'] if thr!=50 else ['regain','loudest']): s=by[n]; imp=(wt*(a&(s['NN'].min(1)<thr))).sum(); r.append(dict(threshold=thr,rank=n,affected_pct=100*(wt*a).sum()/wt.sum(),improved=imp,full=fa,share_of_full=100*imp/fa))
T=pd.DataFrame(r).round(2); T.to_csv(O+'/lyon_road_threshold.csv',index=False); print(T.to_string(index=False))
# split sample: measured on the half not used for the ranking
fa_imp=a0&(by['all']['qq']<50); r=[]
for kind,j,h,m in SP:
    s=by[f'split_{kind}_{j}']; imp=a0&(s['qq']<50); z=dict(kind=kind,rep=j,train=100*(wt*imp*h).sum()/(wt*fa_imp*h).sum(),test=100*(wt*imp*~h).sum()/(wt*fa_imp*~h).sum(),overlap_with_full_ranking=100*Ls[m&by['regain']['m']].sum()/Ls[m].sum())
    for nm in ('along','bldg','loudest'): i2=a0&(by[nm]['qq']<50); z['test_'+nm+'_all_buildings']=100*(wt*i2*~h).sum()/(wt*fa_imp*~h).sum()
    if f'splitalong_{j}' in by and kind=='building': i3=a0&(by[f'splitalong_{j}']['qq']<50); z['test_along_train_half']=100*(wt*i3*~h).sum()/(wt*fa_imp*~h).sum()
    r.append(z)
T=pd.DataFrame(r); T.round(2).to_csv(O+'/lyon_road_split.csv',index=False); print(T.groupby('kind').agg(['mean','min','max']).round(1).to_string())
print('segment length m: median',np.median(Ls[pub])*1000,'p10',np.percentile(Ls[pub],10)*1000,'p90',np.percentile(Ls[pub],90)*1000,'streets',pd.Series(U['street'][pub]).nunique())
Lf0,_=faces(E0,E0); FT['now']=Lf0; pd.DataFrame({k:v_[fk.values] for k,v_ in FT.items()},index=fk.index).to_parquet(FD+'/lyon_road_faces.parquet'); print('heat weight check: corr of regain and heat scores',np.corrcoef(rs[50,5][pub]/lm[pub],rs['heat'][pub]/lm[pub])[0,1])
