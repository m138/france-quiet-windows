"""Lyon: raster of building heights (1 m, in steps of 0.5 m) and point sources on the roads (every 10 m). usage: prep.py d69.zip
Traffic: Criter counts (weekday means, general traffic) are assigned to nearby road segments; the other segments get the median by functional class and speed limit. Output: work/lyon/{dsm.npy,dsm.json,src.parquet}"""
import sys,json,zipfile,time,numpy as np,pandas as pd,shapely
from rasterio.features import rasterize
from rasterio.transform import from_origin
t0=time.time(); P=pd.read_parquet('data/out/lyon_pts.parquet'); x0,x1,y0,y1=np.floor(P.x.min())-350,P.x.max()+350,P.y.min()-350,np.ceil(P.y.max())+350
B=pd.read_csv(zipfile.ZipFile(sys.argv[1]).open('csv/batiment_construction.csv'),sep=';',low_memory=False,usecols=['WKT','hauteur']); B=B[B.WKT.notna()]; g=shapely.force_2d(shapely.from_wkt(B.WKT.values)); b=shapely.bounds(g); m=(b[:,2]>x0)&(b[:,0]<x1)&(b[:,3]>y0)&(b[:,1]<y1); g=g[m]; h=B.hauteur.fillna(7).clip(2.5,125).values[m]; o=np.argsort(h)
nx,ny=int(x1-x0)+1,int(y1-y0)+1; a=rasterize(((g[k],int(round(h[k]*2))) for k in o),out_shape=(ny,nx),transform=from_origin(x0,y1,1,1),fill=0,dtype='uint8'); np.save('work/lyon/dsm.npy',a); json.dump(dict(x0=float(x0),ytop=float(y1),nx=nx,ny=ny),open('work/lyon/dsm.json','w')); print('buildings',len(g),a.shape,'built share',round((a>0).mean(),3),round(time.time()-t0),flush=True)
J=json.load(open('data/floor/pvochausseetrottoir.json'))['features']; R=pd.DataFrame([f['properties'] for f in J]); G=np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J],object); G=shapely.force_2d(G)
bx=shapely.box(x0,y0,x1,y1); k=~shapely.is_missing(G); k&=shapely.intersects(G,bx); R,G=R[k].reset_index(drop=True),G[k]
nm=(R.nomvoie1.fillna('')+' '+R.denominationroutiere.fillna('').astype(str)).str.lower(); tun=nm.str.contains('tunnel')|nm.str.contains('trémie|tremie'); print('tunnel segments',tun.sum(),nm[tun].unique()[:12])
v=pd.to_numeric(R.limitationvitesse,errors='coerce').fillna(50); R['v']=v; hi=R.hierarchiefonctionnelle.fillna('none').str[:7].where(R.domanialite!='Privé','private'); R['hi']=hi; two=R.senscirculation.eq('Double')
C=json.load(open('data/floor/pvocomptagecriter.json'))['features']; CP=pd.DataFrame([f['properties'] for f in C]); CP['pt']=[shapely.geometry.shape(f['geometry']) for f in C]; CP=CP[(CP.typepostemesure=='Comptage tous véhicules')&(CP.moyennejoursouvrable>50)].drop_duplicates('identifiantptm')
T=shapely.STRtree(G); idx,d=T.query_nearest(np.array(CP.pt.values,object),max_distance=25,return_distance=True,all_matches=False); q=pd.DataFrame(dict(seg=idx[1],n=CP.moyennejoursouvrable.values[idx[0]])).groupby('seg').n.agg(['sum','size']); n=q['sum'].where(~(two.reindex(q.index)&(q['size']==1)),q['sum']*2)
R['cnt']=n.reindex(R.index); key=[R.hi,(R.v>=50),two]; med=R.groupby(key).cnt.transform('median').where(R.groupby(key).cnt.transform('count')>=5); med2=R.groupby('hi').cnt.transform('median').where(R.hi.str.startswith('Niv')); print(R.dropna(subset=['cnt']).groupby('hi').cnt.describe().round(0).to_string())
R['tmj']=np.where(R.hi=='private',50,np.where(R.hi=='none',400,R.cnt.fillna(med).fillna(med2)))
R['tmj']=pd.to_numeric(R.tmj); R['tmj']=R.tmj.fillna(5000); vv=R.v.clip(30,110); pl=np.where(R.reseaupl=='Fort',.08,.03); qh=R.tmj*.07/8   # 7% of the daily traffic at night (22:00-06:00), per hour
LW=10*np.log10((1-pl)*10**((46.7+30*np.log10(vv))/10)+pl*10**((53.2+30*np.log10(vv))/10)); R['w']=10**(LW/10)*qh/(vv*1000)/(2*np.pi)*10**-0.0   # power per metre / 2 pi
R.loc[tun,'w']=0; R['len']=shapely.length(G); print('km',round(R.len.sum()/1000),'counted segs',R.cnt.notna().sum()); S=[]
for i,(ge,w) in enumerate(zip(G,R.w.values)):
    if w<=0: continue
    for l in getattr(ge,'geoms',[ge]):
        L=l.length
        if L<=0: continue
        n_=max(1,int(round(L/10))); p=shapely.line_interpolate_point(l,(np.arange(n_)+.5)*L/n_); S.append(np.c_[shapely.get_x(p),shapely.get_y(p),np.full(n_,w*L/n_),np.full(n_,i)])
S=pd.DataFrame(np.concatenate(S),columns=['x','y','w','seg']); S=S[(S.x>x0)&(S.x<x1)&(S.y>y0)&(S.y<y1)]; S.to_parquet('work/lyon/src.parquet'); print('sources',len(S),round(time.time()-t0))
