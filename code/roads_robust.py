"""Sensitivity of the comparison between equal allocation and the noisy-roadside rankings (50 dB, reduction in open-window noise exposure, all public roads = 100%).
A distance that counts as roadside: 30, 50, 100 m. B rankings from the calculation before the adjustment to the noise map with the effect from the calculation after it, and the reverse. usage: roads_robust.py CITY MODE outcsv"""
import os,sys,ctypes,subprocess,json,time,numpy as np,pandas as pd,shapely; PM=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,PM); from base import *; from scipy.spatial import cKDTree
CITY,MODE,OUT=sys.argv[1:4]; WD={'lyon':'work/lyon/','toulouse':'work/toulouse/','marseille':'work/marseille/','rennes':'work/rennes/'}[CITY]; DEP={'lyon':'69','toulouse':'31','marseille':'13','rennes':'35'}[CITY]
S=pd.read_parquet(WD+'src_cal.parquet'); seg=S.seg.astype(int).values; P0=pd.read_parquet(f'data/out/{CITY}_pts.parquet'); M=json.load(open(WD+'dsm.json')); DS=np.load(WD+'dsm.npy')
if CITY=='lyon':
    J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; G=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); bx=shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350); k=~shapely.is_missing(G); k&=shapely.intersects(G,bx); pr=pd.DataFrame([f['properties'] for f in J])[k].domanialite.values=='Privé'
else: pr=~pd.read_parquet(WD+'seg.parquet')['pub'].values
nR=len(pr); Ls=np.bincount(seg,minlength=nR)*.01; pub=~pr&(Ls>0); lm=np.maximum(Ls,.005); tot=Ls[pub].sum()
subprocess.run(['gcc','-O3','-march=native','-ffast-math','-fopenmp','-shared','-fPIC',PM+'/adj.c','-o',f'work/adj_{CITY}_rob.so','-lm'],check=True); LB=ctypes.CDLL(f'work/adj_{CITY}_rob.so'); d=ctypes.c_double; p=lambda a:None if a is None else a.ctypes.data_as(ctypes.c_void_p)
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
T=50.; Q0=ropen(NOW,T); u50=nd_for(T)[0]; bun=pd.read_parquet(WD+'src.parquet').w.values; Eun=prop(bun[:,None])[:,0]; Eun[Eun<=0]=1e-9
ix=[np.random.default_rng(j).integers(0,len(bu),len(bu)) for j in range(1000)]; pc=lambda v:np.percentile(v,[2.5,97.5]); r=[]
def evaluate(case,W,Eb,SEL):
    ks=list(SEL); E=prop(np.column_stack([W*10**(-.5*SEL[k][seg]) for k in ks])); XB={k:np.bincount(bc,wt*(Q0-ropen(faces_of(E[:,j],Eb),T))) for j,k in enumerate(ks)}; fu=XB['all',1.]; fb=np.array([fu[i].sum() for i in ix]); bs={k:100*np.array([XB[k][i].sum() for i in ix])/fb for k in ks}
    for k in ks:
        if k[0]=='all': continue
        z=dict(city=CITY,case=case,rank=k[0],length=k[1],share=100*XB[k].sum()/fu.sum()); z['lo'],z['hi']=pc(bs[k])
        if k[0]=='uniform':
            for ref in ('along','noisy','band'):
                if (ref,k[1]) in XB: z['minus_'+ref]=z['share']-100*XB[ref,k[1]].sum()/fu.sum(); z[ref+'_lo'],z[ref+'_hi']=pc(bs[k]-bs[ref,k[1]])
            if ('noisy',2*k[1]) in XB: z['minus_noisy_double']=z['share']-100*XB['noisy',2*k[1]].sum()/fu.sum(); z['noisy_double_lo'],z['noisy_double_hi']=pc(bs[k]-bs['noisy',2*k[1]])
        r.append(z)
fit=restore_nd(u50)/lm; pre=restore_nd(u50,bun,Eun)/lm; SH=(.05,.1)
for dist in (30.,50.,100.):
    dd,ii=T_.query(np.c_[x,yy],distance_upper_bound=dist); u=pd.DataFrame(dict(bg=X.bg.values,seg=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('seg>=0').drop_duplicates(); near=np.bincount(u.seg,u.bg.map(bgw).values,nR)
    near_u=pd.DataFrame(dict(bg=X.bg.values,L=fL0[f],s=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('s>=0'); sc={'along':near/lm,'noisy':noisy_road(T),'band':noisy_road(T,T+5)}
    S_={(k,h):pick(v,h) for k,v in sc.items() for h in SH}; S_.update({('uniform',h):pick(fit,h) for h in SH}); S_['all',1.]=pub; evaluate(f'roadside {dist:.0f} m',base,E0,S_)
    if dist==30.:
        print('public length with a noisy façade within 30 m, %',round(100*Ls[pub&(np.bincount(near_u[near_u.L>=T].s,minlength=nR)>0)].sum()/tot,1)); S1=dict(S_); S1.update({('uniform',h):pick(pre,h) for h in SH}); evaluate('ranking before, effect after the adjustment',base,E0,S1); evaluate('ranking after, effect before the adjustment',bun,Eun,S_); evaluate('ranking and effect before the adjustment',bun,Eun,S1)
A_=pd.DataFrame(r).round(3); A_.to_csv(OUT,index=False); pd.set_option('display.width',300); pd.set_option('display.max_columns',40); print(A_[A_['rank']=='uniform'].round(1).to_string(index=False),flush=True); print(A_.pivot_table(index=['case','length'],columns='rank',values='share').round(1))
