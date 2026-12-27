"""Sunlit fraction of each façade (building x 4 orientations) for summer solar positions (June 21, July 21, August 21, every 30 minutes of true solar time) and the visible sky fraction, at 4 m and at the top floor.
usage: shade.py CITY zipdir codedir outdir nproc  (codedir = folder of city_sun.py, whose buildings and receptors are used; no trees, overhangs, balconies or terrain)"""
import sys,os,time,numpy as np,pandas as pd,shapely
A0=sys.argv[:]; CITY,ZD,CS,OD,NP=A0[1:6]; sys.path.insert(0,CS); sys.argv=['x',CITY,ZD,'work/shade_tmp_'+CITY,NP]; os.makedirs(sys.argv[3],exist_ok=True)
import city_sun as cs; from city_sun import fs,rasterize,from_origin; from multiprocessing import Pool
T=np.arange(4,20,.5)+.25; POS=[]
for i,d in enumerate((172,202,233)):
    dec,_=fs._decl_eqt(d); ha=np.radians(15*(T-12)); al=np.arcsin(np.sin(cs.LA)*np.sin(dec)+np.cos(cs.LA)*np.cos(dec)*np.cos(ha)); az=np.arctan2(np.sin(ha),np.cos(ha)*np.sin(cs.LA)-np.tan(dec)*np.cos(cs.LA))+np.pi
    POS+=[(f'L{i}_{j}',a,z) for j,(a,z) in enumerate(zip(al,az)) if a>np.radians(1)]
SKY=[(np.radians(a),np.radians(z)) for a in (7.5,22.5,37.5,52.5,67.5,82.5) for z in range(15,360,30)]
def run(tile):
    i,j=tile; m=np.where((X>i*1000-1150)&(X<i*1000+2150)&(Y>j*1000-1150)&(Y<j*1000+2150))[0]; co=(ix[m]==i)&(iy[m]==j)&core[m]; g,h=G[m],H[m]
    R=fs.receptors(g,co); R=R[~R.party&R.d.isin([1,3,5,7])].reset_index(drop=True)
    if not len(R): return None
    x0,y0,x1,y1=shapely.total_bounds(g); nx,ny=int(x1-x0)+2,int(y1-y0)+2; Y0=y1+1; o=np.argsort(h); dsm=rasterize(((g[k],float(h[k])) for k in o),out_shape=(ny,nx),transform=from_origin(x0,Y0,1,1),fill=0,dtype='float32'); hm=dsm.max()
    naz=np.arctan2(R.nx.values,R.ny.values); hb=h[R.b.values]; n=len(R); PX=np.tile(R.x.values+.6*R.nx.values,2); PY=np.tile(R.y.values+.6*R.ny.values,2); NZ=np.tile(naz,2); Z=np.r_[np.full(n,4.),hb-1.5].astype('float32'); use=np.r_[hb-1>=4,hb>=4]
    def lit(al,az):
        c=np.cos(al)*np.cos(az-NZ); idx=np.where(use&(c>.005))[0]; v=np.zeros(2*n,'float32')
        if not len(idx): return v,c
        tn=np.tan(al); ux,uy=np.sin(az),np.cos(az); ok_=np.ones(len(idx),bool); far=(hm-Z[idx])/tn; o2=np.argsort(-far); idx=idx[o2]; far=far[o2]; dd=fs.DD[fs.DD<=far[0]].astype('float32')
        for d0 in range(0,len(dd),40):
            n_=np.searchsorted(-far,-dd[d0],side='right'); k=np.where(ok_[:n_])[0]
            if not len(k): break
            q=idx[k]; dk=dd[d0:d0+40]; ci=(PX[q,None]+ux*dk-x0).astype('int32'); cj=(Y0-PY[q,None]-uy*dk).astype('int32'); inb=(ci>=0)&(ci<nx)&(cj>=0)&(cj<ny)
            ok_[k[((dsm[cj.clip(0,ny-1),ci.clip(0,nx-1)]>Z[q,None]+tn*dk)&inb).any(1)]]=False
        v[idx[ok_]]=1; return v,c
    out={k:lit(a,z)[0] for k,a,z in POS}; s=np.zeros(2*n); t=np.zeros(2*n)
    for a,z in SKY: v,c=lit(a,z); w=np.cos(a)*c.clip(0); s+=v*w; t+=w
    out['svf']=s/t; w=np.tile(R.w.values,2)*use; K=[np.tile(BG[m][R.b],2),np.tile((R.d.values-1)//2,2),np.repeat([0,1],n)]
    D=pd.DataFrame({k:np.asarray(v,'float64')*w for k,v in out.items()}); D['w']=w; return D.groupby(K).sum()
if __name__=='__main__':
    t0=time.time(); G,H,X,Y,core,ID,BG=cs.prep(); ix,iy=np.floor(X/1000).astype(int),np.floor(Y/1000).astype(int); TT=sorted(set(zip(ix[core],iy[core])))
    with Pool(int(NP)) as p: A=pd.concat([a for a in p.imap_unordered(run,TT) if a is not None])
    A=A.groupby(level=[0,1,2]).sum(); A=A[A.w>=4]; w=A.pop('w'); A=A.div(w,axis=0); A['w']=w; A.index.names=['bg','q','top']; A.reset_index().to_parquet(f'{OD}/{CITY}_shade.parquet'); print(CITY,len(A),'svf',A.svf.groupby(level=[1,2]).mean().round(2).tolist(),round(time.time()-t0),'s',flush=True)
