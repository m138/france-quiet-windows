"""One French city: direct solar radiation on a clear day (winter solstice and July 26; at 4 m and at the top floor) by façade (building x 8 orientations) of the multi-dwelling buildings with certificates, and the points at which noise is read.
usage: city_sun.py CITY zipdir outdir nproc
Diffuse and reflected radiation, trees, overhangs, balconies and terrain are not included. Only the buildings with certificates are calculated, but all buildings within 1.15 km can cast shadows."""
import sys, os, zipfile, time, numpy as np, pandas as pd, shapely
from multiprocessing import Pool
from rasterio.features import rasterize; from rasterio.transform import from_origin
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import facade_sun as fs
# department, latitude, municipality codes (central city and the main adjacent municipalities)
CFG = {'lyon': ('69', 45.76, r'^(6938\d|69123|69266|69034|69029|69259|69149|69081|69040|69142|69089|69202)$'), 'paris': ('75', 48.86, r'^75'),
       'lille': ('59', 50.63, r'^(59350|59512|59599|59009|59378|59328|59368|59410|59507|59360)$'), 'strasbourg': ('67', 48.58, r'^(67482|67447|67043|67218|67267|67365)$'),
       'rennes': ('35', 48.11, r'^(35238|35051|35047|35281|35278)$'), 'toulouse': ('31', 43.60, r'^(31555|31149|31069|31044|31506|31557|31488)$'),
       'clermont': ('63', 45.78, r'^(63113|63014|63075|63124|63070|63164)$'), 'marseille': ('13', 43.30, r'^132\d\d$'), 'bordeaux': ('33', 44.84, r'^(33063|33281|33522|33318|33039|33119|33069|33249)$')}
V = ['surface_vitree_nord', 'surface_vitree_est', 'surface_vitree_sud', 'surface_vitree_ouest']
CITY, ZD, OD, NP = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); DEP, LAT, PAT = CFG[CITY]; LA = np.radians(LAT); t0 = time.time()
def prep():
    Z = zipfile.ZipFile(f'{ZD}/d{DEP}.zip'); rd = lambda f, **k: pd.read_csv(Z.open('csv/' + f + '.csv'), sep=';', low_memory=False, **k)
    B = rd('batiment_construction', usecols=['WKT', 'batiment_construction_id', 'batiment_groupe_id', 'code_commune_insee', 'hauteur'], dtype={'code_commune_insee': str}); B = B[B.WKT.notna()].reset_index(drop=True)
    G = shapely.make_valid(shapely.force_2d(shapely.from_wkt(B.WKT.values))); inc = B.code_commune_insee.str.match(PAT).values
    K = ['identifiant_dpe', 'type_dpe', 'type_batiment_dpe', 'annee_construction_dpe', 'surface_habitable_logement', 'type_fermeture', 'type_generateur_climatisation', 'classe_inertie'] + V
    D = pd.concat([c[(c.type_dpe == 'dpe arrêté 2021 3cl logement') & (c.type_batiment_dpe == 'appartement')] for c in rd('dpe_logement', usecols=K, chunksize=200000)])
    R = rd('rel_batiment_groupe_dpe_logement', usecols=['batiment_groupe_id', 'identifiant_dpe']).drop_duplicates('identifiant_dpe'); D = D.merge(R, on='identifiant_dpe')
    D = D[D.batiment_groupe_id.isin(set(B.batiment_groupe_id[inc]))]; D[V] = D[V].fillna(0); s = D[V].sum(axis=1); D = D[(s > 0) & (s < 60)]
    n0 = len(D); D = D.drop_duplicates(['batiment_groupe_id', 'surface_habitable_logement'] + V); n = D.groupby('batiment_groupe_id').size(); D = D[D.batiment_groupe_id.isin(n.index[n >= 5])]
    D.drop(columns=['type_dpe', 'type_batiment_dpe']).to_parquet(f'{OD}/{CITY}_dpe.parquet'); core = B.batiment_groupe_id.isin(set(D.batiment_groupe_id)).values & inc
    c = shapely.centroid(G); X, Y = shapely.get_x(c), shapely.get_y(c); H = B.hauteur.fillna(7).clip(lower=2.5).values.astype(float)
    x0, x1, y0, y1 = X[core].min() - 1200, X[core].max() + 1200, Y[core].min() - 1200, Y[core].max() + 1200; m = (X > x0) & (X < x1) & (Y > y0) & (Y < y1)
    print(CITY, 'records', n0, 'kept', len(D), 'groups', D.batiment_groupe_id.nunique(), 'footprints', core.sum(), 'all buildings', m.sum(), 'no height', round(B.hauteur[m].isna().mean(), 3), round(time.time() - t0), flush=True)
    return G[m], H[m], X[m], Y[m], core[m], B.batiment_construction_id.values[m], B.batiment_groupe_id.values[m]
def sky(doy):
    dec, _ = fs._decl_eqt(doy); t = np.arange(3, 21, 1 / 6) + 1 / 12; ha = np.radians(15 * (t - 12)); s = np.sin(LA) * np.sin(dec) + np.cos(LA) * np.cos(dec) * np.cos(ha); k = s > np.sin(np.radians(1)); t, ha, s = t[k], ha[k], s[k]
    al = np.arcsin(s); az = np.arctan2(np.sin(ha), np.cos(ha) * np.sin(LA) - np.tan(dec) * np.cos(LA)) + np.pi; am = 1 / (s + .50572 * (np.degrees(al) + 6.07995) ** -1.6364)
    return list(zip(t, al, az, 1.353 * (1 + .033 * np.cos(2 * np.pi * doy / 365)) * .7 ** (am ** .678)))
WIN, SUM = sky(355), sky(207)
def run(tile):
    i, j = tile; m = np.where((X > i * 1000 - 1150) & (X < i * 1000 + 2150) & (Y > j * 1000 - 1150) & (Y < j * 1000 + 2150))[0]; co = (ix[m] == i) & (iy[m] == j) & core[m]; g, h = G[m], H[m]
    R = fs.receptors(g, co); R = R[~R.party].reset_index(drop=True)
    if not len(R): return None
    xmin, ymin, xmax, ymax = shapely.total_bounds(g); nx, ny = int(xmax - xmin) + 2, int(ymax - ymin) + 2; Y0 = ymax + 1; o = np.argsort(h)
    dsm = rasterize(((g[k], float(h[k])) for k in o), out_shape=(ny, nx), transform=from_origin(xmin, Y0, 1, 1), fill=0, dtype='float32'); hm = dsm.max()
    naz = np.arctan2(R.nx.values, R.ny.values); x, y = R.x.values + .6 * R.nx.values, R.y.values + .6 * R.ny.values; hb = h[R.b.values]
    PX, PY, NZ = np.r_[x, x], np.r_[y, y], np.r_[naz, naz]; Z = np.r_[np.full(len(R), 4.), hb - 1.5].astype('float32'); use = np.r_[hb - 1 >= 4, hb >= 4]
    def lit(al, az):
        c = np.cos(al) * np.cos(az - NZ); idx = np.where(use & (c > .015))[0]
        if not len(idx): return idx, c
        tn = np.tan(al); ux, uy = np.sin(az), np.cos(az); al_ = np.ones(len(idx), bool); far = (hm - Z[idx]) / tn; o2 = np.argsort(-far); idx = idx[o2]; far = far[o2]; dd = fs.DD[fs.DD <= far[0]].astype('float32')
        for d0 in range(0, len(dd), 40):
            n_ = np.searchsorted(-far, -dd[d0], side='right'); k = np.where(al_[:n_])[0]
            if not len(k): break
            q = idx[k]; dk = dd[d0:d0 + 40]; ci = (PX[q, None] + ux * dk - xmin).astype('int32'); cj = (Y0 - PY[q, None] - uy * dk).astype('int32'); ok = (ci >= 0) & (ci < nx) & (cj >= 0) & (cj < ny)
            al_[k[((dsm[cj.clip(0, ny - 1), ci.clip(0, nx - 1)] > Z[q, None] + tn * dk) & ok).any(1)]] = False
        return idx[al_], c
    v = {k: np.zeros(len(PX)) for k in ('ew', 'hw', 'es', 'ep')}
    for t, al, az, I in WIN: k, c = lit(al, az); v['ew'][k] += I * c[k] / 6; v['hw'][k] += 1 / 6
    for t, al, az, I in SUM:
        k, c = lit(al, az); e = I * c[k] / 6; v['es'][k] += e
        if t >= 14: v['ep'][k] += e
    for k in v: u = np.where(use, v[k], np.nan); R[k] = u[:len(R)]; R[k + 't'] = u[len(R):]
    R['gid'] = ID[m][R.b]; R['bg'] = BG[m][R.b]; R['h'] = hb; return R.drop(columns=['b', 'party'])
if __name__ == '__main__':
    os.makedirs(OD, exist_ok=True); G, H, X, Y, core, ID, BG = prep(); ix, iy = np.floor(X / 1000).astype(int), np.floor(Y / 1000).astype(int); T = sorted(set(zip(ix[core], iy[core])))
    with Pool(NP) as p: A = [a for a in p.imap_unordered(run, T) if a is not None]
    A = pd.concat(A, ignore_index=True); A.to_parquet(f'{OD}/{CITY}_pts.parquet'); print(CITY, 'tiles', len(T), 'points', len(A), A[['hw', 'ew', 'es', 'ep', 'est']].mean().round(2).to_dict(), round(time.time() - t0), flush=True)
