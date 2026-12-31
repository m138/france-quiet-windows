"""Comparison of road rankings in Lyon and Toulouse (the definitions of roads5.py and roads7.py). usage: roads_city.py CITY MODE outcsv   CITY=lyon|toulouse, MODE=band (5 dB bands)|cont (continuous values for Lyon)|cband (continuous values for Lyon put into 5 dB bands)
uniform_uncal = ranking with equal allocation from the calculation before the adjustment to the noise map, effect from the calculation after it (checks the use of one calculation for both). heat_step, heat_beh = reduction in degree-hours (only quiet windows opened; survey-based window opening; sampled dwellings in data/rank).
Effects: regain = dwellings without a window on a quiet side that gain a window below 50 dB, cross = increase in dwellings with two opposite quiet sides, noisy_open = reduction in dwellings with open-window noise exposure (survey curve). A 5 dB reduction on all public roads = 100%. Intervals from 1,000 resamplings of buildings."""
import os,sys,ctypes,subprocess,json,time,numpy as np,pandas as pd,shapely; PM=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,PM); from base import *; from scipy.spatial import cKDTree
CITY,MODE,OUT=sys.argv[1:4]; WD={'lyon':'work/lyon/','toulouse':'work/toulouse/'}[CITY]; DEP={'lyon':'69','toulouse':'31'}[CITY]
S=pd.read_parquet(WD+'src_cal.parquet'); seg=S.seg.astype(int).values; P0=pd.read_parquet(f'data/out/{CITY}_pts.parquet'); M=json.load(open(WD+'dsm.json')); DS=np.load(WD+'dsm.npy')
if CITY=='lyon':
    J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; G=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); bx=shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350); k=~shapely.is_missing(G); k&=shapely.intersects(G,bx); pr=pd.DataFrame([f['properties'] for f in J])[k].domanialite.values=='Privé'
else: pr=~pd.read_parquet(WD+'seg.parquet')['pub'].values
nR=len(pr); Ls=np.bincount(seg,minlength=nR)*.01; pub=~pr&(Ls>0); lm=np.maximum(Ls,.005); tot=Ls[pub].sum()
subprocess.run(['gcc','-O3','-march=native','-ffast-math','-fopenmp','-shared','-fPIC',PM+'/adj.c','-o','work/adj_city_'+CITY+'.so','-lm'],check=True); LB=ctypes.CDLL('work/adj_city_'+CITY+'.so'); d=ctypes.c_double; p=lambda a:None if a is None else a.ctypes.data_as(ctypes.c_void_p)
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
fL0=10*np.log10(Ef/wf); near_u=pd.DataFrame(dict(bg=X.bg.values,L=fL0[f],s=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('s>=0')
def noisy_road(lo,hi=999.):
    """registered dwellings in buildings with a façade orientation at lo dB or more (and below hi) whose nearest road within 30 m is the segment, per length; segments with no such dwellings follow in the order of roadside dwellings"""
    v=near_u[(near_u.L>=lo)&(near_u.L<hi)][['bg','s']].drop_duplicates(); a=np.bincount(v.s,v.bg.map(bgw).values,nR)/lm; b=near/lm; return a+1e-9*b/b.max()
bun=pd.read_parquet(WD+'src.parquet').w.values; Eun=prop(bun[:,None])[:,0]; Eun[Eun<=0]=1e-9
sc=dict(uniform_uncal=restore_nd(nd['uniform'],bun,Eun)/lm,loudest=np.bincount(seg,base,nR)/lm,along=near/lm,noisy=noisy_road(50.),band=noisy_road(50.,55.),**{k:restore_nd(v)/lm for k,v in nd.items()},random=np.random.default_rng(0).random(nR)); SEL={(k,s):pick(v,s) for k,v in sc.items() for s in (.05,.1,.2)}; SEL['all',1.]=pub; ks=list(SEL)
PO=lambda L:.89/(1+np.exp((L-59.7)/8.8)); opp=lambda NN:((NN[:,0]<50)&(NN[:,2]<50))|((NN[:,1]<50)&(NN[:,3]<50)); has=(g[:,0]&g[:,2])|(g[:,1]&g[:,3])
def ropen(NN): L=np.sort(NN,1); q=np.where(L<900,PO(np.where(L<900,L,0)),0); return np.where(L[:,0]>=50,q[:,0],np.where(L<50,0,q).max(1))
Z=pd.read_parquet(f'data/rank/{CITY}_hold.parquet'); nz=len(Z)//6; X0=Z.iloc[:nz].reset_index(drop=True); HD=np.stack([Z[Z.sc==k]['hw_dh28'].values for k in ('shut','k1','k2','k3','k4')]); G2=X0[V].values>0; FI=fk.unstack().reindex(columns=range(4)).reindex(X0.bg).values
BNL=np.array([-99,50,51,52,53,55,60,999.]) if MODE=='cont' else np.array([-99,50,53,58,999.]); pp=np.histogram(q0,BNL)[0]/len(q0); kb=np.digitize(X0.qmin.values,BNL)-1; sf=np.bincount(kb,minlength=len(pp))/nz; wz=(pp/np.where(sf>0,sf,1))[kb]; bz,ub=pd.factorize(X0.bg); nbz=len(ub)
def heat():
    L=np.sort(np.where(G2&~np.isnan(FI),LAST[0][np.nan_to_num(FI).astype(int)],999.),1); q=np.c_[np.ones(nz),np.where(L<900,PO(np.where(L<900,L,0)),0),np.zeros(nz)]; return HD[(L<50).sum(1),np.arange(nz)],((q[:,:5]-q[:,1:]).T*HD).sum(0)
faces(E0); H0_=heat(); Lz=np.where(G2&~np.isnan(FI),LAST[0][np.nan_to_num(FI).astype(int)],999.).min(1); print('room sample',nz,'buildings',nbz,'affected % in sample weighted',round(100*np.average(Lz>=50,weights=wz),1),'(records',round(100*(q0>=50).mean(),1),') no facade match',(Lz>900).mean())
Q0,C0=ropen(NOW),has&opp(NOW); XB={}; left={}
for i in range(0,len(ks),12):
    E=prop(np.column_stack([base*10**(-.5*SEL[k][seg]) for k in ks[i:i+12]]))
    for j,k in enumerate(ks[i:i+12]): NN=faces(E[:,j]); XB[k]=dict(regain=np.bincount(bc,wt*((q0>=50)&(NN.min(1)<50))),cross=np.bincount(bc,wt*((has&opp(NN)).astype(float)-C0)),noisy_open=np.bincount(bc,wt*(Q0-ropen(NN)))); hh=heat(); XB[k].update(heat_step=np.bincount(bz,wz*(H0_[0]-hh[0]),nbz),heat_beh=np.bincount(bz,wz*(H0_[1]-hh[1]),nbz)); left[k]=100*(NN.min(1)>=50).mean()
r=[]; ix=[np.random.default_rng(j).integers(0,len(bu),len(bu)) for j in range(1000)]; pc=lambda v:np.percentile(v,[2.5,97.5])
ixz=[np.random.default_rng(j).integers(0,nbz,nbz) for j in range(1000)]
for m_ in ('regain','cross','noisy_open','heat_step','heat_beh'):
    ix_=ix if m_[:4]!='heat' else ixz
    fu=XB['all',1.][m_]; fb=np.array([fu[i].sum() for i in ix_]); bs={k:100*np.array([XB[k][m_][i].sum() for i in ix_])/fb for k in ks if k[1]==.1}
    for k in ks:
        z=dict(city=CITY,mode=MODE,metric=m_,rank=k[0],length_share=k[1],share=100*XB[k][m_].sum()/fu.sum(),dwellings=XB[k][m_].sum(),affected_after=left[k],overlap_uniform=100*Ls[SEL[k]&SEL.get(('uniform',k[1]),pub)].sum()/Ls[SEL[k]].sum())
        if k[1]==.1:
            z['lo'],z['hi']=pc(bs[k])
            for ref in ('along','noisy','band','bldg','regain','uniform','allwin'): dl=bs[k]-bs[ref,.1]; z['minus_'+ref]=z['share']-100*XB[ref,.1][m_].sum()/fu.sum(); z[ref+'_lo'],z[ref+'_hi']=pc(dl)
        r.append(z)
Q=pd.DataFrame(r).round(2); Q.to_csv(OUT,index=False); pd.set_option('display.width',250); print(Q[Q.length_share==.1][['metric','rank','share','lo','hi','minus_along','along_lo','along_hi','minus_regain','minus_uniform','uniform_lo','uniform_hi','overlap_uniform']].to_string(index=False)); print(Q.pivot_table(index=['metric','rank'],columns='length_share',values='share').round(1).to_string()); print('affected after all roads',left['all',1.])
np.savez_compressed(f'work/sel_{CITY}_{MODE}.npz',**{k[0]:SEL[k] for k in ks if k[1]==.1})
