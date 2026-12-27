"""Treatment of roads in Lyon. (1) 3 dB reduction by the date when the 30 km/h limit was introduced. (2) Methods of selecting roads and effect per length (5 dB reduction).
Façade value = public map + (calculated value after treatment - calculated value at present). Improvement = a dwelling without a window on a quiet side gains a window below 50 dB. Counts are expanded with the number of registered dwellings of the building. usage: roads.py outdir"""
import sys,os,re,json,ctypes,subprocess,time,numpy as np,pandas as pd,shapely; H0=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H0); from base import *
O=sys.argv[1]; subprocess.run(['gcc','-O3','-march=native','-ffast-math','-fopenmp','-shared','-fPIC',H0+'/adj.c','-o','work/lyon/adj.so','-lm'],check=True); pd.set_option('display.width',220)
S=pd.read_parquet('work/lyon/src_cal.parquet'); S['seg']=S.seg.astype(int); J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; P0=pd.read_parquet('data/out/lyon_pts.parquet'); M=json.load(open('work/lyon/dsm.json')); DS=np.load('work/lyon/dsm.npy')
G=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); bx=shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350); k=~shapely.is_missing(G); k&=shapely.intersects(G,bx); R=pd.DataFrame([f['properties'] for f in J])[k].reset_index(drop=True)
v=pd.to_numeric(R.limitationvitesse,errors='coerce').values; pr=R.domanialite.values=='Privé'; key=lambda X:X.codetroncon.astype(str)+'_'+X.codefuv.astype(str); z=pd.DataFrame([f['properties'] for f in json.load(open('data/extraM/zoneapaisee.json'))]); yr=z.precisionreglementation.fillna('').astype(object).map(lambda s:min([int(a) for a in re.findall(r'ZCA\s*:?\s*(\d{4})',s)] or [0])); Y=pd.Series(yr.values,key(z)).groupby(level=0).min(); y=key(R).map(Y).fillna(0).values
grp=np.select([pr,v>50,v==50,(y>0)&(y<=2021),y>=2022],['private','>50','still 50','calmed by 2021','calmed since 2022'],'<=30, date unknown'); seg=S.seg.values; Ls=np.bincount(seg,minlength=len(R))*.01; print('km by group',pd.Series(Ls).groupby(grp).sum().round(1).to_dict())
gs=50.; gx0,gy0=S.x.min(),S.y.min(); cx=((S.x-gx0)/gs).astype(int).values; cy=((S.y-gy0)/gs).astype(int).values; gx,gy=cx.max()+1,cy.max()+1; c=cy*gx+cx; od=np.argsort(c,kind='stable').astype('int32'); c0=np.r_[0,np.cumsum(np.bincount(c,minlength=gx*gy))].astype('int32'); LB=ctypes.CDLL('work/lyon/adj.so'); d=ctypes.c_double; p=lambda a:None if a is None else a.ctypes.data_as(ctypes.c_void_p); x=(P0.x+2*P0.nx).values.copy(); yy=(P0.y+2*P0.ny).values.copy(); sx,sy=S.x.values.copy(),S.y.values.copy()
def prop(W,Gw=None):
    W=np.ascontiguousarray(W,float); nc=W.shape[1]; E=np.zeros((len(x),nc)) if Gw is None else None; B=np.zeros(len(S)) if Gw is not None else None; t=time.time()
    LB.adj(p(DS),M['nx'],M['ny'],d(M['x0']),d(M['ytop']),len(x),p(x),p(yy),d(4.),p(sx),p(sy),p(W),nc,d(.5),p(c0),p(od),int(gx),int(gy),d(gx0),d(gy0),d(gs),d(250.),d(25.),p(E),p(Gw),p(B)); print('run',nc,round(time.time()-t,1),'s',flush=True); return E if Gw is None else B
D,A,N,Wl=load('lyon','cont'); q0=quietest(A,N); a0=q0>=50; nl=pd.to_numeric(pd.read_parquet('data/extraM/bg_69.parquet').nb_log.reindex(D.bg),errors='coerce').values; kk=D.groupby('bg').bg.transform('size').values; wt=np.where(nl>=kk,nl/kk,1.)   # number of dwellings represented by one record
print('records',len(D),'dwellings represented',round(wt.sum()),'affected %',100*a0.mean(),'weighted',100*(wt*a0).sum()/wt.sum())
F=P0[['bg','w','naz']].copy(); F['n']=pd.read_parquet('data/noise/lyon.parquet').ln.values; F['q']=np.round(F.naz/90).astype(int)%4; ok=(F.n.notna()&F.bg.isin(D.bg)).values; X=F[ok]; f=X.groupby(['bg','q'],sort=False).ngroup().values; nf=f.max()+1; wf=np.bincount(f,X.w); fk=X.groupby(['bg','q'],sort=False).ngroup().groupby([X.bg,X.q]).first(); fi=fk.unstack().reindex(columns=range(4)).reindex(D.bg).values; e0=10**(X.n.values/10)*X.w.values; g=A>0
base=S.w.values
def pct(E,E0):
    r=np.where(E0>0,E/np.maximum(E0,1e-30),1.)[ok]; Lf=10*np.log10(np.bincount(f,e0*r,minlength=nf)/wf); q=np.where(g,Lf[np.nan_to_num(fi).astype(int)],999).min(1); return q
def evalu(sel_db):
    W=np.column_stack([base]+[base*10**(-s[seg]/10) for s in sel_db]); E=prop(W); return [pct(E[:,j+1],E[:,0]) for j in range(len(sel_db))]
# (1) date of the speed limit
C1={'still 50 (3 dB)':grp=='still 50','calmed since 2022 (3 dB)':grp=='calmed since 2022','calmed by 2021 (3 dB)':grp=='calmed by 2021','all <=50 (3 dB)':np.isin(grp,['still 50','calmed since 2022','calmed by 2021','<=30, date unknown'])}; q=evalu([3.*m for m in C1.values()]); r=[dict(case='now',pct=100*a0.mean())]
for (n,m),qq in zip(C1.items(),q): b=boot(D.bg,qq>=50); imp=a0&(qq<50); r.append(dict(case=n,km=Ls[m].sum(),pct=100*(qq>=50).mean(),lo=100*np.percentile(b,2.5),hi=100*np.percentile(b,97.5),improved_dwellings=(wt*imp).sum(),per_km=(wt*imp).sum()/Ls[m].sum()))
T=pd.DataFrame(r).round(2); T.to_csv(O+'/lyon_speed_history.csv',index=False); print(T.to_string(index=False))
# (2) selection: 5, 10 and 20% of the length of all public roads, reduced by 5 dB
pub=~pr&(Ls>0); em=np.bincount(seg,base,len(R))/np.maximum(Ls,.005); need=a0&(q0<55); best=np.where(g,np.nan_to_num(N,nan=999),999).argmin(1); fd=fi[np.arange(len(D)),best].astype(int); nd=np.bincount(fd[need],wt[need],minlength=nf); Ef=np.bincount(f,e0,minlength=nf); E0=prop(base[:,None])[:,0]; Gw=np.zeros(len(x)); Gw[ok]=nd[f]*e0/Ef[f]/np.maximum(E0[ok],1e-30); B=prop(base[:,None],Gw); restore=np.bincount(seg,B,len(R))
bgw=pd.Series(wt).groupby(D.bg.values).sum(); from scipy.spatial import cKDTree
Pb=X.assign(i=np.flatnonzero(ok)); T_=cKDTree(np.c_[sx,sy]); dd,ii=T_.query(np.c_[x[Pb.i],yy[Pb.i]],distance_upper_bound=30); u=pd.DataFrame(dict(bg=Pb.bg.values,seg=np.where(np.isfinite(dd),seg[np.minimum(ii,len(seg)-1)],-1))).query('seg>=0').drop_duplicates(); near=np.bincount(u.seg,u.bg.map(bgw).values,len(R)); lm=np.maximum(Ls,.005)
exb=pd.Series(np.where(g,np.nan_to_num(N,nan=-9),-9).max(1)).groupby(D.bg.values).max(); loud=np.bincount(u.seg,u.bg.map(bgw).values*(u.bg.map(exb).values>=60),len(R))
rk={'loudest road (emission per m)':em,'dwellings along road per km':near/lm,'dwellings with a wall >=60 dB per km':loud/lm,'dwellings that can regain a quiet window per km':restore/lm,'random':np.random.default_rng(0).random(len(R))}; tot=Ls[pub].sum(); sel,names=[],[]
for n,s in rk.items():
    o=np.argsort(-np.where(pub,s,-1)); cu=np.cumsum(Ls[o])
    for sh in (.05,.1,.2): m=np.zeros(len(R),bool); m[o[cu<=sh*tot]]=True; m&=pub; sel.append(5.*m); names.append((n,sh,m))
sel.append(5.*pub); names.append(('all public roads',1.,pub)); q=evalu(sel); r=[]
for (n,sh,m),qq in zip(names,q): imp=a0&(qq<50); r.append(dict(rank=n,share=sh,km=Ls[m].sum(),pct=100*(qq>=50).mean(),drop_pt=100*(a0.mean()-(qq>=50).mean()),improved_dwellings=(wt*imp).sum(),per_km=(wt*imp).sum()/Ls[m].sum(),share_le30_of_length=100*Ls[m&(v<=30)].sum()/Ls[m].sum(),overlap_with_loudest=np.nan))
A5={s:next(m for a,b,m in names if a.startswith('loudest') and b==s) for s in (.05,.1,.2)}
for i,(n,sh,m) in enumerate(names):
    if sh in A5: r[i]['overlap_with_loudest']=100*Ls[m&A5[sh]].sum()/Ls[m].sum()
T=pd.DataFrame(r).round(2); T['share_of_full_effect']=(100*T.drop_pt/T.drop_pt.iloc[-1]).round(1); T.to_csv(O+'/lyon_road_priority.csv',index=False); print(T.to_string(index=False)); print('public km',tot)
