"""Rankings that consider several noise thresholds (the definitions and input of roads_extra.py). usage: roads_multi.py CITY MODE outprefix [number of traffic resamplings=30]
A multiA = ranking by mean standardized score (scores for each threshold divided by the total of all public roads, equal weights). B surveyB = ranking by window-opening behavior (P(L-5)-P(L) for each façade). sum_raw = sum without standardization. balanced = Balanced multi-threshold ranking.
  Evaluated with the reduction in open-window noise exposure at each threshold T (all public roads = 100) and with open_gain (increase in the share of dwellings where the quietest window is open), which uses no threshold. -> {outprefix}_multi.csv
C Toulouse: 30 traffic resamplings and 30 draws of errors as large as the variation within the street type. -> {outprefix}_traffic30.csv"""
import os,sys,ctypes,subprocess,json,time,numpy as np,pandas as pd,shapely; PM=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,PM); from base import *; from scipy.spatial import cKDTree
CITY,MODE,OUT=sys.argv[1:4]; WD={'lyon':'work/lyon/','toulouse':'work/toulouse/'}[CITY]; DEP={'lyon':'69','toulouse':'31'}[CITY]
S=pd.read_parquet(WD+'src_cal.parquet'); seg=S.seg.astype(int).values; P0=pd.read_parquet(f'data/out/{CITY}_pts.parquet'); M=json.load(open(WD+'dsm.json')); DS=np.load(WD+'dsm.npy')
if CITY=='lyon':
    J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; G=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); bx=shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350); k=~shapely.is_missing(G); k&=shapely.intersects(G,bx); pr=pd.DataFrame([f['properties'] for f in J])[k].domanialite.values=='Privé'
else: pr=~pd.read_parquet(WD+'seg.parquet')['pub'].values
nR=len(pr); Ls=np.bincount(seg,minlength=nR)*.01; pub=~pr&(Ls>0); lm=np.maximum(Ls,.005); tot=Ls[pub].sum()
subprocess.run(['gcc','-O3','-march=native','-ffast-math','-fopenmp','-shared','-fPIC',PM+'/adj.c','-o','work/adj_mul_'+CITY+'.so','-lm'],check=True); LB=ctypes.CDLL('work/adj_mul_'+CITY+'.so'); d=ctypes.c_double; p=lambda a:None if a is None else a.ctypes.data_as(ctypes.c_void_p)
gs=50.; gx0,gy0=S.x.min(),S.y.min(); cx=((S.x-gx0)/gs).astype(int).values; cy=((S.y-gy0)/gs).astype(int).values; gx,gy=cx.max()+1,cy.max()+1; c=cy*gx+cx; od=np.argsort(c,kind='stable').astype('int32'); c0=np.r_[0,np.cumsum(np.bincount(c,minlength=gx*gy))].astype('int32'); sx,sy=S.x.values.copy(),S.y.values.copy(); base=S.w.values
D,A,N,Wl=load(CITY,MODE); g=A>0; q0=quietest(A,N); nl=pd.to_numeric(pd.read_parquet(f'data/extraM/bg_{DEP}.parquet').nb_log.reindex(D.bg),errors='coerce').values; kk=D.groupby('bg').bg.transform('size').values; wt=np.where(nl>=kk,nl/kk,1.)
F=P0[['bg','w','naz']].copy(); F['n']=lev(CITY,MODE); F['q']=np.round(F.naz/90).astype(int)%4; use=(F.n.notna()&F.bg.isin(D.bg)).values; x=(P0.x+2*P0.nx).values[use].copy(); yy=(P0.y+2*P0.ny).values[use].copy(); X=F[use].reset_index(drop=True); gb=X.groupby(['bg','q'],sort=False); f=gb.ngroup().values; nf=f.max()+1; wf=np.bincount(f,X.w); fk=pd.Series(f).groupby([X.bg,X.q]).first(); e0=10**(X.n.values/10)*X.w.values
def prop(W,Gw=None):
    W=np.ascontiguousarray(W,float); nc=W.shape[1]; E=np.zeros((len(x),nc)) if Gw is None else None; B=np.zeros(len(S)) if Gw is not None else None
    LB.adj(p(DS),M['nx'],M['ny'],d(M['x0']),d(M['ytop']),len(x),p(x),p(yy),d(4.),p(sx),p(sy),p(W),nc,d(.5),p(c0),p(od),int(gx),int(gy),d(gx0),d(gy0),d(gs),d(250.),d(25.),p(E),p(Gw),p(B)); return E if Gw is None else B
fi=fk.unstack().reindex(columns=range(4)).reindex(D.bg).values; Ef=np.bincount(f,e0,minlength=nf); E0=prop(base[:,None])[:,0]; print(CITY,MODE,'records',len(D),'dwellings',round(wt.sum()),'affected % records',round(100*(q0>=50).mean(),2),'weighted',round(100*(wt*(q0>=50)).sum()/wt.sum(),2),'public km',round(tot),'segments',pub.sum(),flush=True)
Lc=10*np.log10(np.maximum(E0,1e-3)); kf=(X.n.values>=50); print('facade check: band/level r all',round(np.corrcoef(X.n,Lc)[0,1],3),'model >=50 when map >=50',round((Lc[kf]>=50).mean(),3),'model <50 when map <50',round((Lc[~kf]<50).mean(),3),'r (map>=50)',round(np.corrcoef(X.n[kf],Lc[kf])[0,1],3),'MAE demeaned (map>=50)',round(np.abs((X.n-Lc)[kf]-(X.n-Lc)[kf].mean()).mean(),2),flush=True)
def restore_nd(nd,b=None,E=None): b=base if b is None else b; E=E0 if E is None else E; Gw=nd[f]*e0/Ef[f]/np.maximum(E,1e-30); return np.bincount(seg,prop(b[:,None],Gw),nR)
def pick(score,sh): o=np.argsort(-np.where(pub,score,-1),kind='stable'); cu=np.cumsum(Ls[o]); m=np.zeros(nR,bool); m[o[cu<=sh*tot]]=True; return m&pub
LAST=[None]
def faces(E): Lf=10*np.log10(np.bincount(f,e0*np.where(E0>0,E/np.maximum(E0,1e-30),1.),minlength=nf)/wf); LAST[0]=Lf; return np.where(g,Lf[np.nan_to_num(fi).astype(int)],999.)
bc,bu=pd.factorize(D.bg.values); bw=np.bincount(bc,wt); bgw=pd.Series(bw,bu); FM=fk.unstack().reindex(columns=range(4)).reindex(bu).values; FL=np.where(np.isnan(FM),np.nan,(10*np.log10(Ef/wf))[np.nan_to_num(FM).astype(int)]); FN=(~np.isnan(FM)).sum(1); NOW=np.where(g,np.nan_to_num(N,nan=999),999.); best=NOW.argmin(1); in5=lambda L:(L>=50)&(L<55)
nd={}; m=in5(q0); nd['regain']=np.bincount(fi[np.arange(len(D)),best][m].astype(int),wt[m],minlength=nf); ma=in5(FL); nd['uniform']=np.bincount(FM[ma].astype(int),np.repeat(bw/FN,4).reshape(-1,4)[ma],minlength=nf); am=np.where(np.isnan(FL),1e9,FL).argmin(1); r_=np.arange(len(bu)); mb=in5(FL[r_,am]); nd['bldg']=np.bincount(FM[r_,am][mb].astype(int),bw[mb],minlength=nf)
ash=np.where(g,A,0.); ash=ash/ash.sum(1,keepdims=True); mk=g&~np.isnan(fi)&in5(NOW); nd['allwin']=np.bincount(fi[mk].astype(int),(wt[:,None]*ash)[mk],minlength=nf); print('share %: quietest 50-55',round(100*(wt*m).sum()/wt.sum(),1),'any window 50-55',round(100*wt[mk.any(1)].sum()/wt.sum(),1),'faces per building',np.bincount(FN).tolist())
T_=cKDTree(np.c_[sx,sy]); dd,ii=T_.query(np.c_[x,yy],distance_upper_bound=30); u=pd.DataFrame(dict(bg=X.bg.values,seg=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('seg>=0').drop_duplicates(); near=np.bincount(u.seg,u.bg.map(bgw).values,nR)
PO=lambda L:.89/(1+np.exp((L-59.7)/8.8))
def ropen(NN,T=50.): L=np.sort(NN,1); q=np.where(L<900,PO(np.where(L<900,L,0)),0); return np.where(L[:,0]>=T,q[:,0],np.where(L<T,0,q).max(1))
ash=np.where(g,A,0.); ash=ash/ash.sum(1,keepdims=True)
def nd_for(T):
    inT=lambda L:(L>=T)&(L<T+5); ma=inT(FL); mk=g&~np.isnan(fi)&inT(NOW)
    return np.bincount(FM[ma].astype(int),np.repeat(bw/FN,4).reshape(-1,4)[ma],minlength=nf),np.bincount(fi[mk].astype(int),(wt[:,None]*ash)[mk],minlength=nf)
def faces_of(E,E0b): Lf=10*np.log10(np.bincount(f,e0*np.where(E0b>0,E/np.maximum(E0b,1e-30),1.),minlength=nf)/wf); return np.where(g,Lf[np.nan_to_num(fi).astype(int)],999.)
fL0=10*np.log10(Ef/wf); near_u=pd.DataFrame(dict(bg=X.bg.values,L=fL0[f],s=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('s>=0')
def noisy_road(lo,hi=999.):
    """registered dwellings in buildings with a façade orientation at lo dB or more (and below hi) whose nearest road within 30 m is the segment, per length; segments with no such dwellings follow in the order of roadside dwellings"""
    v=near_u[(near_u.L>=lo)&(near_u.L<hi)][['bg','s']].drop_duplicates(); a=np.bincount(v.s,v.bg.map(bgw).values,nR)/lm; b=near/lm; return a+1e-9*b/b.max()
TS=[45.,50.,55.,60.] if CITY=='lyon' else [50.,55.,60.]; SEL={('along',0.):pick(near/lm,.1),('all',0.):pub}
for T in TS: u,a=nd_for(T); SEL['uniform',T]=pick(restore_nd(u)/lm,.1); SEL['allwin',T]=pick(restore_nd(a)/lm,.1); SEL['noisy',T]=pick(noisy_road(T),.1)
ks=list(SEL); E=prop(np.column_stack([base*10**(-.5*SEL[k][seg]) for k in ks])); NNs={k:faces_of(E[:,j],E0) for j,k in enumerate(ks)}; print('selections done',flush=True)
ix=[np.random.default_rng(j).integers(0,len(bu),len(bu)) for j in range(1000)]; pc=lambda v:np.percentile(v,[2.5,97.5]); r=[]; ab=[]
NJ=int(sys.argv[4]) if len(sys.argv)>4 else 30
# ---- rankings that consider several noise thresholds ----
raw={T:restore_nd(nd_for(T)[0]) for T in TS}; norm=lambda v:v/v[pub].sum()
def multi(Ts,w=None): w=np.ones(len(Ts)) if w is None else np.array(w,float); return sum(wi*norm(raw[T]) for wi,T in zip(w,Ts))/w.sum()
dP=PO(FL-5)-PO(FL); mB=~np.isnan(FL); ndB=np.bincount(FM[mB].astype(int),(np.repeat(bw/FN,4).reshape(-1,4)*dP)[mB],minlength=nf)
SEL['multiA',0.]=pick(multi(TS)/lm,.1); SEL['surveyB',0.]=pick(restore_nd(ndB)/lm,.1)
if CITY=='lyon': SEL['multiA_50_60',0.]=pick(multi([50.,55.,60.])/lm,.1)
# check that thresholds with many dwellings do not dominate: weights in proportion to the effect of all public roads (sum without standardization)
SEL['sum_raw',0.]=pick(sum(raw[T] for T in TS)/lm,.1)
# balanced: for the threshold with the smallest cumulative standardized contribution, add the unselected segment with the highest score for that threshold, and repeat up to 10% of the length
def balanced(Ts,sh=.1):
    nm={T:norm(raw[T]) for T in Ts}; od={T:[j for j in np.argsort(-np.where(pub,nm[T]/lm,-1),kind='stable') if pub[j]] for T in Ts}; ptr={T:0 for T in Ts}; c={T:0. for T in Ts}; m=np.zeros(nR,bool); L=0.
    while True:
        T=min(Ts,key=lambda t:c[t]); o=od[T]
        while ptr[T]<len(o) and m[o[ptr[T]]]: ptr[T]+=1
        if ptr[T]>=len(o): break
        j=o[ptr[T]]
        if L+Ls[j]>sh*tot: break
        m[j]=True; L+=Ls[j]
        for t in Ts: c[t]+=nm[t][j]
    print('balanced',Ts,'km',round(L,1),'share of contribution',{t:round(100*c[t],1) for t in Ts},flush=True); return m
SEL['balanced',0.]=balanced(TS)
if CITY=='lyon': SEL['balanced_50_60',0.]=balanced([50.,55.,60.])
new=[k for k in SEL if k not in NNs]; E=prop(np.column_stack([base*10**(-.5*SEL[k][seg]) for k in new]))
for j,k in enumerate(new): NNs[k]=faces_of(E[:,j],E0)
ks=list(SEL); r=[]; gain=lambda NN:PO(np.where(NN.min(1)<900,NN.min(1),200.))-PO(np.where(NOW.min(1)<900,NOW.min(1),200.))
def row(T,metric,XB,before):
    fu=XB['all',0.]; fb=np.array([fu[i].sum() for i in ix]); va=XB['along',0.]; bsa=100*np.array([va[i].sum() for i in ix])/fb; vn=XB['noisy',T if T else 50.]; bsn=100*np.array([vn[i].sum() for i in ix])/fb
    for k in ks:
        if k[0]=='all' or (k[0] in('uniform','allwin','noisy') and k[1] not in (T,50.)) or k[0]=='allwin': continue
        v=XB[k]; b=100*np.array([v[i].sum() for i in ix])/fb; lo,hi=pc(b); dlo,dhi=pc(b-bsa)
        r.append(dict(city=CITY,T=T,metric=metric,rank=k[0],rankT=k[1],share=100*v.sum()/fu.sum(),lo=lo,hi=hi,minus_along=100*(v.sum()-va.sum())/fu.sum(),d_lo=dlo,d_hi=dhi,minus_noisy=100*(v.sum()-vn.sum())/fu.sum(),noisy_lo=pc(b-bsn)[0],noisy_hi=pc(b-bsn)[1],dwellings=v.sum(),all_roads=fu.sum(),before=before,pct_of_before=100*v.sum()/before,all_pct_of_before=100*fu.sum()/before,km=Ls[SEL[k]].sum(),**{f'overlap_T{int(t)}':100*Ls[SEL[k]&SEL['uniform',t]].sum()/Ls[SEL[k]].sum() for t in TS}))
for T in TS: Q0=ropen(NOW,T); row(T,'noisy_open',{k:np.bincount(bc,wt*(Q0-ropen(NNs[k],T))) for k in ks},(wt*Q0).sum())
row(0.,'open_gain',{k:np.bincount(bc,wt*gain(NNs[k])) for k in ks},(wt*PO(np.where(NOW.min(1)<900,NOW.min(1),200.))).sum())
A_=pd.DataFrame(r).round(3); A_.to_csv(OUT+'_multi.csv',index=False); pd.set_option('display.width',300); pd.set_option('display.max_columns',40); print(A_.round(1).to_string(index=False),flush=True)
# 60 dB: share of the contribution to the façades concerned that comes from the selected 10% of roads
for T in TS: s=SEL['uniform',T]; print('T',T,'share of target-face contribution in selected 10%:',round(100*raw[T][s].sum()/raw[T][pub].sum(),2),'public segments with any contribution: km',round(Ls[pub&(raw[T]>raw[T][pub].sum()*1e-6)].sum()),'of',round(tot))
print('recorded-building dwellings',wt.sum(),'records',len(D),'buildings',len(bu),'buildings>=3 dw',(bw>=3).sum(),'dwellings in those',bw[bw>=3].sum())
nb=pd.to_numeric(pd.read_parquet(f'data/extraM/bg_{DEP}.parquet').nb_log,errors='coerce'); ab=nb.reindex(P0.bg.unique()); print('all buildings with facade pts: dwellings',ab.sum(),'>=3:',ab[ab>=3].sum(),'recorded bldg nb_log sum',nb.reindex(bu).sum(),'>=3',nb.reindex(bu)[nb.reindex(bu)>=3].sum())
if CITY=='toulouse' and NJ>0:
    R=pd.read_parquet(WD+'seg.parquet'); unm=R.cnt.isna().values; pubR=R['pub'].values
    print('LENGTH CHECK km: geometry all',R.len.sum()/1000,'public',R.len[pubR].sum()/1000,'unmeasured all',R.len[unm].sum()/1000,'unmeasured public',R.len[unm&pubR].sum()/1000,'measured all',R.len[~unm].sum()/1000,'measured public',R.len[~unm&pubR].sum()/1000,'| source-point km: public',Ls[pub].sum(),'unmeasured public',Ls[pub&unm].sum(),'measured public',Ls[pub&~unm].sum(),'all',Ls.sum(),'unmeasured all',Ls[unm].sum(),'| segments',len(R),pubR.sum(),unm.sum(),(unm&pubR).sum(),flush=True)
    grp=(R.cl+np.where(R.v==30,'_z30','')).values; lc=np.log(R.cnt.where(R.cnt>0)); sdc=lc.groupby(R.cl.values).std()
    def scen(name,j):
        rg=np.random.default_rng(100+j); fac=np.ones(nR)
        if name=='lognormal': fac[unm]=np.exp(rg.normal(0,1,unm.sum())*R.cl.map(sdc).fillna(1.).values[unm])
        else:
            for gk in np.unique(grp[unm]):
                mm=unm&(grp==gk); pool=R.cnt[(grp==gk)&~unm].values; pool=pool if len(pool)>=5 else R.cnt[(R.cl.values==gk.split('_z30')[0])&~unm].values
                fac[mm]=rg.choice(pool,mm.sum())/R.tmj.values[mm] if len(pool)>=5 else np.exp(rg.normal(0,1,mm.sum()))
        return fac
    Q0=ropen(NOW); sel0=SEL['uniform',50.]; al=SEL['along',0.]; nr=SEL['noisy',50.]; u50=nd_for(50.)[0]
    def ev(Wb,E0b,sels):
        E=prop(np.column_stack([Wb*10**(-.5*s[seg]) for s in sels])); return np.array([(wt*(Q0-ropen(faces_of(E[:,j],E0b)))).sum() for j in range(len(sels))])
    b0=ev(base,E0,[sel0,al,pub,nr]); c=[]
    for name in ('resample','lognormal'):
        for j in range(NJ):
            fac=scen(name,j); Wb=base*fac[seg]; Es=prop(Wb[:,None])[:,0]; sel=pick(restore_nd(u50,Wb,Es)/lm,.1); t=ev(Wb,Es,[sel0,sel,al,pub,nr]); t0=ev(base,E0,[sel])
            c.append(dict(scenario=name,draw=j,overlap=100*Ls[sel&sel0].sum()/Ls[sel0].sum(),base_sel_noisy=100*t[0]/t[3],own_sel_noisy=100*t[1]/t[3],along_noisy=100*t[2]/t[3],margin=100*(t[0]-t[2])/t[3],noisy_road=100*t[4]/t[3],margin_noisy=100*(t[0]-t[4])/t[3],own_sel_in_base_noisy=100*t0[0]/b0[2],level_change_sd_db=np.std(10*np.log10(np.maximum(Es,1e-9)/np.maximum(E0,1e-9))[E0>0]))); print(name,j,{k:round(v,1) for k,v in c[-1].items() if k not in('scenario','draw')},flush=True)
    C_=pd.DataFrame(c).round(2); C_.to_csv(OUT+'_traffic%d.csv'%NJ,index=False); print(C_.drop(columns='draw').groupby('scenario').agg(['mean','std','min','max',lambda v:np.percentile(v,2.5),lambda v:np.percentile(v,97.5)]).round(1).T.to_string())
