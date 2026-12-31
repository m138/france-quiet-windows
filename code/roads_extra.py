"""Other noise thresholds, absolute numbers and traffic volumes (the definitions and input of roads_city.py). usage: roads_extra.py CITY MODE outprefix   (lyon cont / toulouse band)
A Reduction in open-window noise exposure defined at a threshold T (45 only for Lyon, 50, 55, 60 dB). Rankings: along = roadside dwellings, uniform = equal allocation across façade orientations, allwin = actual window area.
  rankT=own: ranking made for each threshold; rankT=50: the roads selected for 50 dB. 5 dB on all public roads = 100%. Intervals from 1,000 resamplings of buildings. -> {outprefix}_threshold.csv
B Absolute numbers (weighted by registered dwellings; buildings with records). -> {outprefix}_absolute.csv
C Toulouse only: sound power of segments without traffic counts changed (x0.5, x2, 5 resamplings from the counts of the same street type, 5 draws of errors as large as the variation within the type).
  The power after the adjustment to the noise map is changed directly, so the adjustment does not absorb the error. -> {outprefix}_traffic.csv"""
import os,sys,ctypes,subprocess,json,time,numpy as np,pandas as pd,shapely; PM=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,PM); from base import *; from scipy.spatial import cKDTree
CITY,MODE,OUT=sys.argv[1:4]; WD={'lyon':'work/lyon/','toulouse':'work/toulouse/'}[CITY]; DEP={'lyon':'69','toulouse':'31'}[CITY]
S=pd.read_parquet(WD+'src_cal.parquet'); seg=S.seg.astype(int).values; P0=pd.read_parquet(f'data/out/{CITY}_pts.parquet'); M=json.load(open(WD+'dsm.json')); DS=np.load(WD+'dsm.npy')
if CITY=='lyon':
    J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; G=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); bx=shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350); k=~shapely.is_missing(G); k&=shapely.intersects(G,bx); pr=pd.DataFrame([f['properties'] for f in J])[k].domanialite.values=='Privé'
else: pr=~pd.read_parquet(WD+'seg.parquet')['pub'].values
nR=len(pr); Ls=np.bincount(seg,minlength=nR)*.01; pub=~pr&(Ls>0); lm=np.maximum(Ls,.005); tot=Ls[pub].sum()
subprocess.run(['gcc','-O3','-march=native','-ffast-math','-fopenmp','-shared','-fPIC',PM+'/adj.c','-o','work/adj_ext_'+CITY+'.so','-lm'],check=True); LB=ctypes.CDLL('work/adj_ext_'+CITY+'.so'); d=ctypes.c_double; p=lambda a:None if a is None else a.ctypes.data_as(ctypes.c_void_p)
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
for T in TS: u,a=nd_for(T); SEL['uniform',T]=pick(restore_nd(u)/lm,.1); SEL['allwin',T]=pick(restore_nd(a)/lm,.1); SEL['noisy',T]=pick(noisy_road(T),.1); SEL['band',T]=pick(noisy_road(T,T+5),.1)
ks=list(SEL); E=prop(np.column_stack([base*10**(-.5*SEL[k][seg]) for k in ks])); NNs={k:faces_of(E[:,j],E0) for j,k in enumerate(ks)}; print('selections done',flush=True)
ix=[np.random.default_rng(j).integers(0,len(bu),len(bu)) for j in range(1000)]; pc=lambda v:np.percentile(v,[2.5,97.5]); r=[]; ab=[]
for T in TS:
    Q0=ropen(NOW,T); XB={k:dict(noisy_open=np.bincount(bc,wt*(Q0-ropen(NNs[k],T))),regain=np.bincount(bc,wt*((q0>=T)&(NNs[k].min(1)<T)))) for k in ks}
    for m_ in ('noisy_open','regain'):
        fu=XB['all',0.][m_]; fb=np.array([fu[i].sum() for i in ix]); bsa=100*np.array([XB['along',0.][m_][i].sum() for i in ix])/fb; bsn=100*np.array([XB['noisy',T][m_][i].sum() for i in ix])/fb; before=(wt*Q0).sum() if m_=='noisy_open' else (wt*(q0>=T)).sum()
        for name,k,rt in [('along',('along',0.),'-')]+[(n,(n,t),lab) for n in ('uniform','allwin','noisy','band') for t,lab in ((T,'own'),(50.,'50'))]:
            v=XB[k][m_]; b=100*np.array([v[i].sum() for i in ix])/fb; lo,hi=pc(b); dlo,dhi=pc(b-bsa)
            r.append(dict(city=CITY,T=T,metric=m_,rank=name,rankT=rt,share=100*v.sum()/fu.sum(),lo=lo,hi=hi,minus_along=100*(v.sum()-XB['along',0.][m_].sum())/fu.sum(),d_lo=dlo,d_hi=dhi,minus_noisy=100*(v.sum()-XB['noisy',T][m_].sum())/fu.sum(),noisy_lo=pc(b-bsn)[0],noisy_hi=pc(b-bsn)[1],dwellings=v.sum(),all_roads=fu.sum(),before=before,km=Ls[SEL[k]].sum(),overlap_50=100*Ls[SEL[k]&SEL[name,50.]].sum()/Ls[SEL[k]].sum() if name!='along' else np.nan))
A_=pd.DataFrame(r).round(2); A_.to_csv(OUT+'_threshold.csv',index=False); pd.set_option('display.width',250); print(A_.to_string(index=False))
allb=pd.to_numeric(pd.read_parquet(f'data/extraM/bg_{DEP}.parquet').nb_log.reindex(P0.bg.unique()),errors='coerce'); B_=A_[(A_['T']==50)&((A_.rankT!='50'))].copy(); B_['public_km']=tot; B_['dw_per_km']=B_.dwellings/B_.km; B_['all_per_km']=B_.all_roads/tot; B_['dwellings_recorded_bldg']=wt.sum(); B_['dwellings_all_bldg_with_facade']=allb.sum(); B_['records']=len(D)
B_.round(2).to_csv(OUT+'_absolute.csv',index=False); print(B_.round(1).to_string(index=False),flush=True)
if CITY=='toulouse':
    R=pd.read_parquet(WD+'seg.parquet'); unm=R.cnt.isna().values; grp=(R.cl+np.where(R.v==30,'_z30','')).values; lc=np.log(R.cnt.where(R.cnt>0)); sdc=lc.groupby(R.cl.values).std(); print('unmeasured segments',unm.sum(),'km',round(R.len[unm].sum()/1000),'share of source energy from unmeasured (calibrated) %',round(100*base[unm[seg]].sum()/base.sum(),1),'log sd by class',sdc.round(2).to_dict())
    def scen(name,j):
        rg=np.random.default_rng(100+j); fac=np.ones(nR)
        if name=='x0.5': fac[unm]=.5
        elif name=='x2': fac[unm]=2.
        elif name=='lognormal': fac[unm]=np.exp(rg.normal(0,1,unm.sum())*R.cl.map(sdc).fillna(1.).values[unm])
        else:
            for gk in np.unique(grp[unm]):
                mm=unm&(grp==gk); pool=R.cnt[(grp==gk)&~unm].values; pool=pool if len(pool)>=5 else R.cnt[(R.cl.values==gk.split('_z30')[0])&~unm].values
                fac[mm]=rg.choice(pool,mm.sum())/R.tmj.values[mm] if len(pool)>=5 else np.exp(rg.normal(0,1,mm.sum()))
        return fac
    Q0=ropen(NOW); sel0=SEL['uniform',50.]; al=SEL['along',0.]; u50=nd_for(50.)[0]
    def ev(Wb,E0b,sels):
        E=prop(np.column_stack([Wb*10**(-.5*s[seg]) for s in sels])); o=[]
        for j in range(len(sels)): NN=faces_of(E[:,j],E0b); o.append([(wt*(Q0-ropen(NN))).sum(),(wt*((q0>=50)&(NN.min(1)<50))).sum()])
        return np.array(o)
    b0=ev(base,E0,[sel0,al,pub]); c=[dict(scenario='base',draw=0,overlap=100.,base_sel_noisy=100*b0[0,0]/b0[2,0],own_sel_noisy=100*b0[0,0]/b0[2,0],along_noisy=100*b0[1,0]/b0[2,0],own_sel_in_base_noisy=100*b0[0,0]/b0[2,0],base_sel_regain=100*b0[0,1]/b0[2,1],own_sel_regain=100*b0[0,1]/b0[2,1],along_regain=100*b0[1,1]/b0[2,1],base_sel_dw=b0[0,0],along_dw=b0[1,0],all_dw=b0[2,0])]
    for name,nj in (('x0.5',1),('x2',1),('resample',5),('lognormal',5)):
        for j in range(nj):
            fac=scen(name,j); Wb=base*fac[seg]; Es=prop(Wb[:,None])[:,0]; sel=pick(restore_nd(u50,Wb,Es)/lm,.1); t=ev(Wb,Es,[sel0,sel,al,pub]); t0=ev(base,E0,[sel])
            c.append(dict(scenario=name,draw=j,overlap=100*Ls[sel&sel0].sum()/Ls[sel0].sum(),base_sel_noisy=100*t[0,0]/t[3,0],own_sel_noisy=100*t[1,0]/t[3,0],along_noisy=100*t[2,0]/t[3,0],own_sel_in_base_noisy=100*t0[0,0]/b0[2,0],base_sel_regain=100*t[0,1]/t[3,1],own_sel_regain=100*t[1,1]/t[3,1],along_regain=100*t[2,1]/t[3,1],base_sel_dw=t[0,0],along_dw=t[2,0],all_dw=t[3,0],median_factor=np.median(fac[unm]),level_change_sd_db=np.std(10*np.log10(np.maximum(Es,1e-9)/np.maximum(E0,1e-9))[E0>0]))); print(c[-1],flush=True)
    C_=pd.DataFrame(c).round(2); C_.to_csv(OUT+'_traffic.csv',index=False); print(C_.to_string(index=False)); print(C_.groupby('scenario').mean(numeric_only=True).round(1).to_string())
