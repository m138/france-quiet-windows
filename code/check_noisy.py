"""Independent check of the noisy-roadside ranking: point estimates only, written without the other road scripts (only the propagation program adj.c is shared).
usage: check_noisy.py CITY MODE T LENGTH_SHARE"""
import sys,json,ctypes,subprocess,os,numpy as np,pandas as pd,shapely
city,mode,T,share=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]); wd=f'work/{city}/'; dep=dict(lyon='69',toulouse='31',marseille='13',rennes='35')[city]; here=os.path.dirname(os.path.abspath(__file__))
pts=pd.read_parquet(f'data/out/{city}_pts.parquet').reset_index(drop=True); nz=pd.read_parquet(f'data/noise/{city}.parquet').reset_index(drop=True); src=pd.read_parquet(wd+'src_cal.parquet').reset_index(drop=True); src['seg']=src.seg.astype(int)
pts['L']=nz.ln if mode=='cont' else nz.band.map(lambda b:np.nan if pd.isna(b) else (42.5 if b<50 else b+2.5)); pts['side']=np.array(['N','E','S','W'])[np.round(pts.naz/90).astype(int)%4]
# dwellings: certificates of apartments, buildings with five or more, all windows on a façade with a noise value (4 m of façade or more)
win=dict(N='surface_vitree_nord',E='surface_vitree_est',S='surface_vitree_sud',W='surface_vitree_ouest'); d=pd.read_parquet(f'data/out/{city}_dpe.parquet').rename(columns={'batiment_groupe_id':'bg'}); d=d[d.surface_habitable_logement>8].reset_index(drop=True)
d=d[d.bg.map(d.bg.value_counts())>=5].reset_index(drop=True)
p=pts[pts.L.notna()&pts.bg.isin(set(d.bg))].copy(); p['e']=10**(p.L/10)*p.w; fc=p.groupby(['bg','side']).agg(e=('e','sum'),w=('w','sum')); fc['L']=10*np.log10(fc.e/fc.w); wide=fc.L.where(fc.w>=4).unstack('side')
for s,c in win.items(): d['has'+s]=d[c].fillna(0)>0; d['L'+s]=d.bg.map(wide[s])
ok=d[['hasN','hasE','hasS','hasW']].any(axis=1)
for s in 'NESW': ok&=~(d['has'+s]&d['L'+s].isna())
d=d[ok].reset_index(drop=True); p=p[p.bg.isin(set(d.bg))].reset_index(drop=True)
reg=pd.to_numeric(pd.read_parquet(f'data/extraM/bg_{dep}.parquet').nb_log,errors='coerce'); n=d.bg.value_counts(); home=pd.concat([reg.reindex(n.index),n],axis=1).max(axis=1); d['wt']=d.bg.map(home/n)
# public roads and their length (source points every 10 m)
if city=='lyon':
    P0=pts; J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; box=shapely.box(np.floor(P0.x.min())-350,P0.y.min()-350,P0.x.max()+350,np.ceil(P0.y.max())+350); priv=[f['properties']['domanialite']=='Privé' for f in J if f['geometry'] and shapely.geometry.shape(f['geometry']).intersects(box)]; public=~np.array(priv)
else: public=pd.read_parquet(wd+'seg.parquet')['pub'].values.astype(bool)
km=src.seg.value_counts().reindex(range(len(public)),fill_value=0)*.01; elig=public&(km.values>0); total=km.values[elig].sum()
# noisy roadside: nearest source within 30 m of each façade point, by a tree of geometries
rx,ry=(p.x+2*p.nx).values.copy(),(p.y+2*p.ny).values.copy(); tr=shapely.STRtree(shapely.points(src.x.values,src.y.values)); hit,ns=tr.query_nearest(shapely.points(rx,ry),max_distance=30.,all_matches=False)
q=pd.DataFrame(dict(bg=p.bg.values[hit],side=p.side.values[hit],seg=src.seg.values[ns])); q=q.join(fc[['e','w']].assign(L=10*np.log10(fc.e/fc.w)).L,on=['bg','side']); q['h']=q.bg.map(home)
road=q.drop_duplicates(['bg','seg']).groupby('seg').h.sum(); noisy=q[q.L>=T].drop_duplicates(['bg','seg']).groupby('seg').h.sum()
o=pd.DataFrame(dict(km=km.values,noisy=noisy.reindex(range(len(public)),fill_value=0).values,road=road.reindex(range(len(public)),fill_value=0).values))[elig]; o['a'],o['b']=o.noisy/o.km,o.road/o.km
o=o.sort_values(['a','b'],ascending=False,kind='stable'); sel=np.zeros(len(public),bool); sel[o.index[(o.km.cumsum()<=share*total).values]]=True; zero=o.km[(o.noisy==0)&(o.km.cumsum()<=share*total)].sum()
# noise after the treatment, from the shared propagation program
subprocess.run(['gcc','-O3','-march=native','-ffast-math','-fopenmp','-shared','-fPIC',here+'/adj.c','-o',f'work/adj_chk_{city}.so','-lm'],check=True); lib=ctypes.CDLL(f'./work/adj_chk_{city}.so'); m=json.load(open(wd+'dsm.json')); dsm=np.load(wd+'dsm.npy'); D=ctypes.c_double; A=lambda a:a.ctypes.data_as(ctypes.c_void_p)
x0,y0=src.x.min(),src.y.min(); ix,iy=((src.x-x0)//50).astype(int),((src.y-y0)//50).astype(int); gx,gy=ix.max()+1,iy.max()+1; cell=(iy*gx+ix).values; order=np.argsort(cell,kind='stable').astype('int32'); start=np.concatenate([[0],np.cumsum(np.bincount(cell,minlength=gx*gy))]).astype('int32')
w3=np.ascontiguousarray(np.stack([src.w,src.w*np.where(sel[src.seg],10**-.5,1),src.w*np.where(elig[src.seg],10**-.5,1)],1)); E=np.zeros((len(rx),3)); sx,sy=src.x.values.copy(),src.y.values.copy()
lib.adj(A(dsm),m['nx'],m['ny'],D(m['x0']),D(m['ytop']),len(rx),A(rx),A(ry),D(4.),A(sx),A(sy),A(w3),3,D(.5),A(start),A(order),int(gx),int(gy),D(x0),D(y0),D(50.),D(250.),D(25.),A(E),None,None)
def after(j):
    r=np.where(E[:,0]>0,E[:,j]/np.maximum(E[:,0],1e-30),1.); t=p.assign(e=p.e*r).groupby(['bg','side']).e.sum()/fc.w.reindex(p.groupby(['bg','side']).e.sum().index); return (10*np.log10(t)).unstack('side')
prob=lambda L:.89/(1+np.exp((L-59.7)/8.8))
def exposed(W):
    """probability that at least one window is open on a façade at T dB or more: people open only windows quieter than their own limit, and a quiet window is used first when there is one"""
    L=np.stack([np.where(d['has'+s],d.bg.map(W[s]) if W is not None else d['L'+s],np.inf) for s in 'NESW'],1); q=np.where(np.isfinite(L),prob(np.where(np.isfinite(L),L,0)),0); return np.where(L.min(1)>=T,np.take_along_axis(q,L.argmin(1)[:,None],1)[:,0],np.where(np.isfinite(L)&(L>=T),q,0).max(1)),L.min(1)
b,q0=exposed(None); s,q1=exposed(after(1)); a,q2=exposed(after(2)); w=d.wt
print(f"{city} T={T:.0f} length={100*share:.0f}% records={len(d)} public km={total:.0f} selected km={km.values[sel].sum():.1f} of which without noisy façades={zero:.1f} | exposure: selected/all roads = {100*(w*(b-s)).sum()/(w*(b-a)).sum():.3f}% , dwellings {(w*(b-s)).sum():.0f} of {(w*b).sum():.0f} | gain access: {100*(w*((q0>=T)&(q1<T))).sum()/(w*((q0>=T)&(q2<T))).sum():.3f}%")
