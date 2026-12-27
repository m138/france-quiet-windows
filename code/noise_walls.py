"""Read nighttime road noise (Ln/Lnight) at points 2 m outside the façades. Lyon: values on a 10 m grid. Other cities: 5 dB bands (converted to a 2 m grid). 70 dB or more is one class.
usage: noise_walls.py CITY ... (the maps are in data/noise_maps, see DATA_SOURCES.md). For Lyon, lyon_facade_noise.py then replaces the values."""
import json,re,sys,time,glob,numpy as np,pandas as pd,shapely,pyproj,rasterio,pyogrio
from rasterio.features import rasterize
from rasterio.transform import from_origin
NS='data/noise_maps/'
def poly(city):
    if city=='lille':
        f=json.load(open(NS+'mel_ln.json'))['features']; return np.array([shapely.geometry.shape(x['geometry']) for x in f],object),np.array([float(x['properties']['bruit_min']) for x in f])
    if city=='paris':
        m,_,g,fd=pyogrio.raw.read((glob.glob(NS+'paris/*/*.shp')+glob.glob(NS+'paris/*.shp'))[0],columns=['legende']); return shapely.from_wkb(g),fd[0].astype(float)
    if city=='marseille':   # Impédance ingénierie 2021 (Métropole Aix-Marseille-Provence)
        m,_,g,fd=pyogrio.raw.read(glob.glob(NS+'marseille/*.shp')[0],columns=['isophone']); return shapely.from_wkb(g),fd[0].astype(float)
    g,lo=[],[]
    for x in json.load(open(NS+{'toulouse':'tls.geojson','strasbourg':'sxb.geojson','rennes':'rns.geojson'}[city]))['features']:
        p=x['properties']
        if not x['geometry']: continue
        if city=='toulouse': v=float(re.search(r'(\d\d)(\d\d)?$',p['category']).group(1))
        elif city=='strasbourg': v=0. if p['valeur'].startswith('<') else float(re.search(r'\d\d',p['valeur']).group())
        else:
            if p['period']!='Ln' or p['type']!='Routier': continue
            v=float(p['from'])
        g.append(shapely.geometry.shape(x['geometry'])); lo.append(v)
    T=pyproj.Transformer.from_crs(4326,2154,always_xy=True); return shapely.transform(shapely.force_2d(np.array(g,object)),lambda c:np.c_[T.transform(c[:,0],c[:,1])]),np.array(lo)
for city in sys.argv[1:]:
    t=time.time(); P=pd.read_parquet(f'data/out/{city}_pts.parquet'); x=P.x.values+2*P.nx.values; y=P.y.values+2*P.ny.values
    if city=='lyon':
        with rasterio.open(NS+'ln_metro.tif') as r:
            a=r.read(1); cc,rr=(~r.transform)*(x,y); print(r.crs)
        rr,cc=np.floor(rr).astype(int),np.floor(cc).astype(int); ok=(rr>=0)&(cc>=0)&(rr<a.shape[0])&(cc<a.shape[1]); v=np.full(len(P),np.nan); v[ok]=a[rr[ok],cc[ok]]; v[v<0]=np.nan
        P['ln']=v; P['band']=np.where(np.isnan(v),np.nan,np.where(v<50,0,np.minimum(np.floor(v/5)*5,70)))
    else:
        g,lo=poly(city); print(city,pd.Series(lo).value_counts().sort_index().to_dict()); lo=np.minimum(lo,70); x0,y1=x.min()-10,y.max()+10; nx,ny=int((x.max()-x0)/2)+6,int((y1-y.min())/2)+6; o=np.argsort(lo,kind='stable'); o=o[lo[o]>0]
        a=rasterize(((g[k],int(lo[k])) for k in o),out_shape=(ny,nx),transform=from_origin(x0,y1,2,2),fill=0,dtype='uint8'); b=shapely.total_bounds(g)
        P['band']=a[((y1-y)/2).astype(int),((x-x0)/2).astype(int)].astype(float); P.loc[(x<b[0])|(x>b[2])|(y<b[1])|(y>b[3]),'band']=np.nan
    P[['band']+(['ln'] if 'ln' in P else [])].to_parquet(f'data/noise/{city}.parquet'); print(city,len(P),P.w.groupby(P.band.fillna(-5)).sum().div(P.w.sum()).round(3).to_dict(),round(time.time()-t),flush=True)
