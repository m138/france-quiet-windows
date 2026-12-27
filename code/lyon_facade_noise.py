"""Lyon: nighttime noise at the façades from the public 10 m grid.
The grid cell that contains the point 2 m in front of a façade often has its center inside a building, where the value is too low. The nearest cell outside the buildings that is in front of the façade and in line of sight is read instead, and the calculated difference between the cell center and the façade point (road-by-road calculation, height 4 m, limited to +/-10 dB) is added.
usage: lyon_facade_noise.py ln_metro.tif d69.zip              all façades: replaces data/noise/lyon.parquet written by noise_walls.py
       lyon_facade_noise.py ln_metro.tif d69.zip block.pkl out.pkl   the façades of the block made by block_data.py
Needs work/lyon/{src_cal.parquet,dsm.npy,dsm.json} (prep.py, calib_src.py) and gcc."""
import os, sys, json, ctypes, pickle, zipfile, subprocess, numpy as np, pandas as pd, shapely, rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin

TIF, ZIP = sys.argv[1:3]
BLOCK = sys.argv[3:5]
if BLOCK:
    D = pickle.load(open(BLOCK[0], 'rb')); W = D['W']
    P = W[['x', 'y', 'nx', 'ny', 'w']].drop_duplicates(['x', 'y']).reset_index(drop=True)
else:
    P = pd.read_parquet('data/out/lyon_pts.parquet')
r = rasterio.open(TIF); a = r.read(1).astype(float); T = r.transform
B = pd.read_csv(zipfile.ZipFile(ZIP).open('csv/batiment_construction.csv'), sep=';', usecols=['WKT'], low_memory=False).dropna()
G = shapely.force_2d(shapely.from_wkt(B.WKT.values)); c = shapely.centroid(G); X, Y = shapely.get_x(c), shapely.get_y(c)
G = G[(X > P.x.min() - 300) & (X < P.x.max() + 300) & (Y > P.y.min() - 300) & (Y < P.y.max() + 300)]
inside = rasterize(((g, 1) for g in G), out_shape=a.shape, transform=T, fill=0, dtype='uint8').astype(bool)      # cell centers inside a building
x0, y1 = P.x.min() - 30, P.y.max() + 30; nx, ny = int(P.x.max() - x0) + 60, int(y1 - P.y.min()) + 60
fine = rasterize(((g, 1) for g in G), out_shape=(ny, nx), transform=from_origin(x0, y1, 1, 1), fill=0, dtype='uint8')
px, py = P.x.values + 2 * P.nx.values, P.y.values + 2 * P.ny.values      # points 2 m in front of the façades
cc, rr = (~T) * (px, py); R, C = np.floor(rr).astype(int), np.floor(cc).astype(int)
base = a[R, C].copy(); base[base < 0] = np.nan
best, bd, bx, by = np.full(len(P), np.nan), np.full(len(P), 14.5), px.copy(), py.copy()
for dr in (-1, 0, 1):
    for dc in (-1, 0, 1):
        rr, cc = (R + dr).clip(0, a.shape[0] - 1), (C + dc).clip(0, a.shape[1] - 1); ux, uy = T * (cc + .5, rr + .5)
        front = (ux - P.x.values) * P.nx.values + (uy - P.y.values) * P.ny.values; d = np.hypot(ux - px, uy - py)
        ok = ~inside[rr, cc] & (front > 0) & (d < bd) & (a[rr, cc] >= 0)
        for s in np.linspace(.1, 1, 12):      # line of sight
            sx, sy = px + s * (ux - px), py + s * (uy - py)
            ok &= fine[(y1 - sy).astype(int).clip(0, ny - 1), (sx - x0).astype(int).clip(0, nx - 1)] == 0
        best[ok] = a[rr, cc][ok]; bd[ok] = d[ok]; bx[ok] = ux[ok]; by[ok] = uy[ok]
# calculated noise at the façade point and at the cell center
S = pd.read_parquet('work/lyon/src_cal.parquet'); M = json.load(open('work/lyon/dsm.json')); DS = np.load('work/lyon/dsm.npy')
subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-fopenmp', '-shared', '-fPIC', os.path.dirname(os.path.abspath(__file__)) + '/adj.c', '-o', 'work/lyon/adj_facade.so', '-lm'], check=True); LB = ctypes.CDLL('work/lyon/adj_facade.so')
cd = ctypes.c_double; p = lambda v: None if v is None else v.ctypes.data_as(ctypes.c_void_p)
gs = 50.; gx0, gy0 = S.x.min(), S.y.min(); ix, iy = ((S.x - gx0) / gs).astype(int).values, ((S.y - gy0) / gs).astype(int).values
gx, gy = ix.max() + 1, iy.max() + 1; cell = iy * gx + ix; od = np.argsort(cell, kind='stable').astype('int32')
c0 = np.r_[0, np.cumsum(np.bincount(cell, minlength=gx * gy))].astype('int32'); sx, sy = S.x.values.copy(), S.y.values.copy(); SW = np.ascontiguousarray(S.w.values[:, None], float)
def prop(x, y):
    x = np.ascontiguousarray(x, float); y = np.ascontiguousarray(y, float); E = np.zeros((len(x), 1))
    LB.adj(p(DS), M['nx'], M['ny'], cd(M['x0']), cd(M['ytop']), len(x), p(x), p(y), cd(4.), p(sx), p(sy), p(SW), 1, cd(.5), p(c0), p(od), int(gx), int(gy), cd(gx0), cd(gy0), cd(gs), cd(250.), cd(25.), p(E), None, None)
    return 10 * np.log10(np.maximum(E[:, 0], 1e-3))
mf, mc = prop(px, py), prop(bx, by); has = ~np.isnan(best)
diff = np.where((mf > 20) & (mc > 20), mf - mc, 0.).clip(-10, 10); print('façade minus cell center, dB (5, 25, 50, 75, 95%)', np.percentile(diff[has], [5, 25, 50, 75, 95]).round(1))
ln = np.where(has, best + diff, base)
if BLOCK:
    P['ln'] = ln; D['W'] = W.drop(columns='ln').merge(P[['x', 'y', 'ln']], on=['x', 'y'], how='left')[list(W.columns)]
    pickle.dump(D, open(BLOCK[1], 'wb'))
else:
    band = np.where(np.isnan(ln), np.nan, np.where(ln < 50, 0, np.minimum(np.floor(ln / 5) * 5, 70)))
    pd.DataFrame(dict(band=band, ln=ln)).to_parquet('data/noise/lyon.parquet')
