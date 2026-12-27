"""Coverage of the public noise maps on streets with moderate traffic (Table S22): share of road segments whose value on the carriageway is 50 dB or more, by daily traffic. Only segments with their own traffic volume (counts; in Marseille also the operator's traffic model). The map is read on a 2 m grid at the middle point of each segment.
usage: map_coverage.py out.csv   (needs work/{toulouse,marseille,rennes}/{src,seg}.parquet from tls_prep.py and val_prep.py)"""
import sys, json, re, glob, numpy as np, pandas as pd, shapely, pyproj, pyogrio
from rasterio.features import rasterize
from rasterio.transform import from_origin

T = pyproj.Transformer.from_crs(4326, 2154, always_xy=True)

def noise_map(city):
    """polygons (EPSG:2154) and lower limit of the 5 dB band"""
    if city == 'marseille':
        _, _, g, f = pyogrio.raw.read(glob.glob('data/noise_maps/marseille/*.shp')[0], columns=['isophone'])
        return shapely.from_wkb(g), f[0].astype(float)
    J = [f for f in json.load(open('data/noise_maps/' + {'rennes': 'rns', 'toulouse': 'tls'}[city] + '.geojson'))['features'] if f['geometry']]
    if city == 'rennes':
        J = [f for f in J if f['properties']['period'] == 'Ln' and f['properties']['type'] == 'Routier']
        lo = [float(f['properties']['from']) for f in J]
    else:
        lo = [float(re.search(r'(\d\d)(\d\d)?$', f['properties']['category']).group(1)) for f in J]
    g = shapely.force_2d(np.array([shapely.geometry.shape(f['geometry']) for f in J], object))
    return shapely.transform(g, lambda c: np.c_[T.transform(c[:, 0], c[:, 1])]), np.array(lo)

out = []
for city in ('toulouse', 'marseille', 'rennes'):
    S = pd.read_parquet(f'work/{city}/src.parquet'); R = pd.read_parquet(f'work/{city}/seg.parquet')
    g = S.groupby('seg'); m = S[g.cumcount().values == g.x.transform('size').values // 2]      # middle point source of each segment
    G, lo = noise_map(city); k = lo > 0; G, lo = G[k], np.minimum(lo[k], 70); o = np.argsort(lo, kind='stable')
    x0, y1 = m.x.min() - 10, m.y.max() + 10
    a = rasterize(((G[i], int(lo[i])) for i in o), out_shape=(int((y1 - m.y.min()) / 2) + 6, int((m.x.max() - x0) / 2) + 6), transform=from_origin(x0, y1, 2, 2), fill=0, dtype='uint8')
    r = R.loc[m.seg.values].reset_index(drop=True); r['b'] = a[((y1 - m.y) / 2).astype(int), ((m.x - x0) / 2).astype(int)].astype(float)
    r = r[(m.w.values > 0) & r.cnt.notna().values]; r['traffic'] = pd.cut(r.cnt, [0, 1000, 2000, 3500, 5000], labels=['1,000 or less', '1,000-2,000', '2,000-3,500', '3,500-5,000'])
    for t, q in r.groupby('traffic', observed=True): out.append(dict(city=city, daily_traffic=t, segments=len(q), share_50dB_or_more=round(100 * (q.b >= 50).mean(), 1)))
out = pd.DataFrame(out); out.to_csv(sys.argv[1], index=False); print(out.to_string(index=False))
