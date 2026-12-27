"""One block in Lyon: direct solar radiation on July 26 (clear sky; every 3 m of height) and nighttime noise Ln (public map, height 4 m) by façade.
Shadows as in city_sun.py and receptors as in facade_sun.py (1 m height grid, all buildings within 1.15 km, no trees, overhangs or terrain).
usage: block_data.py d69.zip ln_metro.tif cx cy half out.pkl"""
import os,sys,zipfile,pickle,numpy as np,pandas as pd,shapely,rasterio
from rasterio.features import rasterize; from rasterio.transform import from_origin
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import facade_sun as fs
ZP,TIF,cx,cy,half,OUT=sys.argv[1],sys.argv[2],*map(float,sys.argv[3:6]),sys.argv[6]; LA=np.radians(45.76); RAD=1150
Z=zipfile.ZipFile(ZP); B=pd.read_csv(Z.open('csv/batiment_construction.csv'),sep=';',usecols=['WKT','hauteur','batiment_construction_id'],low_memory=False); B=B[B.WKT.notna()]
G=shapely.make_valid(shapely.force_2d(shapely.from_wkt(B.WKT.values))); H=B.hauteur.fillna(7).clip(lower=2.5).values.astype(float); c=shapely.centroid(G); X,Y=shapely.get_x(c),shapely.get_y(c)
m=(abs(X-cx)<half+RAD)&(abs(Y-cy)<half+RAD); G,H,X,Y=G[m],H[m],X[m],Y[m]; core=(abs(X-cx)<half)&(abs(Y-cy)<half); print('buildings',m.sum(),'in block',core.sum())
R=fs.receptors(G,core); R=R[~R.party].reset_index(drop=True); hb=H[R.b.values]
x0,y0,x1,y1=shapely.total_bounds(G); nx,ny=int(x1-x0)+2,int(y1-y0)+2; Y0=y1+1; o=np.argsort(H); dsm=rasterize(((G[k],float(H[k])) for k in o),out_shape=(ny,nx),transform=from_origin(x0,Y0,1,1),fill=0,dtype='float32'); hm=dsm.max()
nl=np.maximum(1,np.round(hb/3).astype(int)); ii=np.repeat(np.arange(len(R)),nl); lv=np.concatenate([np.arange(n) for n in nl]); dz=hb[ii]/nl[ii]; ZZ=((lv+.5)*dz).astype('float32')
PX,PY,NZ=(R.x+.6*R.nx).values[ii],(R.y+.6*R.ny).values[ii],np.arctan2(R.nx,R.ny).values[ii]
doy=207; dec,_=fs._decl_eqt(doy); t=np.arange(3,21,1/6)+1/12; ha=np.radians(15*(t-12)); s=np.sin(LA)*np.sin(dec)+np.cos(LA)*np.cos(dec)*np.cos(ha); k=s>np.sin(np.radians(1)); ha,s=ha[k],s[k]
al=np.arcsin(s); az=np.arctan2(np.sin(ha),np.cos(ha)*np.sin(LA)-np.tan(dec)*np.cos(LA))+np.pi; am=1/(s+.50572*(np.degrees(al)+6.07995)**-1.6364); I=1.353*(1+.033*np.cos(2*np.pi*doy/365))*.7**(am**.678)
E=np.zeros(len(PX)); dd=fs.DD
for a,z,i0 in zip(al,az,I):
    ct=np.cos(a)*np.cos(z-NZ); q=np.where(ct>.015)[0]; tn=np.tan(a); ux,uy=np.sin(z),np.cos(z); D=dd[dd<=hm/tn+3]; ok=np.ones(len(q),bool)
    for d0 in range(0,len(D),40):
        r=np.where(ok)[0]
        if not len(r): break
        p=q[r]; dk=D[d0:d0+40]; ci=(PX[p,None]+ux*dk-x0).astype(int); cj=(Y0-PY[p,None]-uy*dk).astype(int); inb=(ci>=0)&(ci<nx)&(cj>=0)&(cj<ny); ok[r[((dsm[cj.clip(0,ny-1),ci.clip(0,nx-1)]>ZZ[p,None]+tn*dk)&inb).any(1)]]=False
    E[q[ok]]+=i0*ct[q[ok]]/6
with rasterio.open(TIF) as r: a=r.read(1); cc,rr=(~r.transform)*((R.x+2*R.nx).values,(R.y+2*R.ny).values)
ln=a[np.floor(rr).astype(int),np.floor(cc).astype(int)].astype(float); ln[ln<0]=np.nan
W=pd.DataFrame(dict(b=R.b.values[ii],x=R.x.values[ii],y=R.y.values[ii],nx=R.nx.values[ii],ny=R.ny.values[ii],w=R.w.values[ii],z0=lv*dz,z1=(lv+1)*dz,sun=E,ln=ln[ii]))
near=(abs(X-cx)<half+30)&(abs(Y-cy)<half+30); pickle.dump(dict(W=W,G=[shapely.to_wkb(g) for g in G[core]],H=H[core],c=(cx,cy,half)),open(OUT,'wb'))
print(W[['sun','ln']].describe().round(2)); u=W[W.z0==0]; print('ln<50',np.average(u.ln<50,weights=u.w).round(3))
