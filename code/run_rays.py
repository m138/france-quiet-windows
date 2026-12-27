"""Noise at each receptor and height. usage: run_rays.py out.parquet R cap [sample] (rays.so is in work/lyon)"""
import os,sys,json,time,ctypes,numpy as np,pandas as pd
SRC=os.environ.get('SRC','work/lyon/src.parquet'); o,R,cap=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); H=np.array([4.]+[1.5+3*k for k in range(11)]); P=pd.read_parquet('data/out/lyon_pts.parquet',columns=['x','y','nx','ny']); x=(P.x+2*P.nx).values.copy(); y=(P.y+2*P.ny).values.copy(); sel=np.arange(len(P))
if len(sys.argv)>4: sel=np.random.default_rng(0).choice(len(P),int(sys.argv[4]),False); x,y=x[sel],y[sel]
D=np.load('work/lyon/dsm.npy'); M=json.load(open('work/lyon/dsm.json')); S=pd.read_parquet(SRC); gs=50.; gx0,gy0=S.x.min(),S.y.min(); cx=((S.x-gx0)/gs).astype(int).values; cy=((S.y-gy0)/gs).astype(int).values; gx,gy=cx.max()+1,cy.max()+1; c=cy*gx+cx; od=np.argsort(c,kind='stable').astype('int32'); c0=np.r_[0,np.cumsum(np.bincount(c,minlength=gx*gy))].astype('int32')
L=ctypes.CDLL('work/lyon/rays.so'); d=ctypes.c_double; p=lambda a:a.ctypes.data_as(ctypes.c_void_p); E=np.zeros((len(x),len(H))); sx,sy,sw=[S[k].values.copy() for k in 'xyw']; t=time.time()
L.rays(p(D),M['nx'],M['ny'],d(M['x0']),d(M['ytop']),len(x),p(x),p(y),len(H),p(H),p(sx),p(sy),p(sw),d(0.5),p(c0),p(od),int(gx),int(gy),d(gx0),d(gy0),d(gs),d(R),d(cap),p(E))
pd.DataFrame(10*np.log10(np.maximum(E,1e-9)),columns=['m4']+[f'f{k}' for k in range(11)],index=sel).astype('float32').to_parquet(o); print(len(x),'receptors',round(time.time()-t,1),'s')
