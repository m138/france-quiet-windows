"""Adjust the sound power of each road so that it matches the 10 m grid of the public noise map on the carriageway (façade points are not used, so the comparison at façades is independent).
usage: calib_src.py ln_metro.tif -> work/lyon/src_cal.parquet"""
import sys,json,ctypes,time,numpy as np,pandas as pd,rasterio
S=pd.read_parquet('work/lyon/src.parquet'); D=np.load('work/lyon/dsm.npy'); M=json.load(open('work/lyon/dsm.json')); r=rasterio.open(sys.argv[1]); a=r.read(1); t0=time.time()
c,w=(~r.transform)*(S.x.values,S.y.values); c,w=np.floor(c).astype(int),np.floor(w).astype(int); X,Y=r.transform*(c+.5,w+.5); K=pd.DataFrame(dict(seg=S.seg.values,x=X,y=Y,d=np.hypot(X-S.x,Y-S.y),c=c,w=w)); K=K[(K.c>=0)&(K.w>=0)&(K.c<a.shape[1])&(K.w<a.shape[0])]; K['n']=a[K.w,K.c]
K=K[K.n>20].sort_values('d').drop_duplicates(['c','w']); K=K[(K.d<6)&(K.x>M['x0']+1)&(K.x<M['x0']+M['nx']-2)&(K.y<M['ytop']-1)&(K.y>M['ytop']-M['ny']+2)]; K=K[D[(M['ytop']-K.y).astype(int),(K.x-M['x0']).astype(int)]==0]; print('road cells',len(K),'segments',K.seg.nunique(),'of',S.seg.nunique())
K=K.groupby('seg').head(12); x,y=K.x.values.copy(),K.y.values.copy(); gs=50.; gx0,gy0=S.x.min(),S.y.min(); cx=((S.x-gx0)/gs).astype(int).values; cy=((S.y-gy0)/gs).astype(int).values; gx,gy=cx.max()+1,cy.max()+1; q=cy*gx+cx; od=np.argsort(q,kind='stable').astype('int32'); c0=np.r_[0,np.cumsum(np.bincount(q,minlength=gx*gy))].astype('int32')
L=ctypes.CDLL('work/lyon/rays.so'); d=ctypes.c_double; p=lambda v:v.ctypes.data_as(ctypes.c_void_p); H=np.array([4.]); sx,sy=S.x.values.copy(),S.y.values.copy(); f=pd.Series(1.,index=np.sort(S.seg.unique())); w0=S.w.values
for it in range(6):
    sw=(w0*f.reindex(S.seg).values).copy(); E=np.zeros((len(x),1)); L.rays(p(D),M['nx'],M['ny'],d(M['x0']),d(M['ytop']),len(x),p(x),p(y),1,p(H),p(sx),p(sy),p(sw),d(.5),p(c0),p(od),int(gx),int(gy),d(gx0),d(gy0),d(gs),d(200.),d(25.),p(E))
    e=K.n.values-10*np.log10(np.maximum(E[:,0],1e-9)); print(it,'median',round(np.median(e),2),'IQR',np.percentile(e-np.median(e),[25,75]).round(1),'r',round(np.corrcoef(K.n,K.n-e)[0,1],3),round(time.time()-t0),flush=True)
    if it==5: break
    m=pd.Series(e).groupby(K.seg.values).median(); g=m.reindex(f.index).fillna(m.median() if it==0 else 0); f=f*10**(g.clip(-12,12)/10)
S['w']=w0*f.reindex(S.seg).values; S.to_parquet('work/lyon/src_cal.parquet')
