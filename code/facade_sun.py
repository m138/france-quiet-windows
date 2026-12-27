"""Hours of direct sunlight on each façade at the winter solstice for the buildings of any city: receptors on the outer walls, a 1-m height grid of the buildings, and solar positions.
Walls that adjoin another building (a point 1.5 m outside lies inside another building) are marked, times are true solar time, ground height can be given, and courtyard walls are included.
Used here for the receptors, the height grid and the solar positions (city_sun.py, shade.py, block_data.py)."""
import numpy as np, pandas as pd, shapely
from rasterio.features import rasterize
from rasterio.transform import from_origin
HS = [1.5, 4.0, 7.5, 10.5, 13.5, 18.0, 25.5, 36.0, 50.0]
DD = np.r_[np.arange(1, 200, 1.0), np.arange(200, 1200, 3.0)]
DOY = 355

def _decl_eqt(doy):
    g = 2 * np.pi / 365 * (doy - 1)
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g) - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    dec = 0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g) - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g)
    return dec, eqt

def sun_positions(lat, doy=DOY):
    """Solar altitude and azimuth at the 48 ten-minute steps from about 8.3 to 16.3 h true solar time."""
    dec, eqt = _decl_eqt(doy)
    jst = np.arange(8, 16, 1 / 6) + 1 / 12
    solar = jst + (4 * (139.70 - 135) + eqt) / 60
    ha = np.radians(15 * (solar - 12)); la = np.radians(lat)
    alt = np.arcsin(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha))
    az = np.degrees(np.arctan2(np.sin(ha), np.cos(ha) * np.sin(la) - np.tan(dec) * np.cos(la))) + 180
    return np.degrees(alt), az % 360

def receptors(geom, core):
    """Midpoints of the façade edges (2 m or longer) split into pieces of about 10 m. Columns: building number, position, outward direction, length, whether the wall adjoins another building."""
    rows = []
    for b in np.where(core)[0]:
        s = shapely.simplify(geom[b], 0.5)
        for poly in getattr(s, 'geoms', [s]):
            if poly.geom_type != 'Polygon' or poly.is_empty:
                continue
            poly = shapely.geometry.polygon.orient(poly, 1.0)
            for ring in [poly.exterior] + [r for r in poly.interiors if shapely.Polygon(r).area > 20]:
                c = np.asarray(ring.coords)[:, :2]; a = c[:-1]; e = c[1:] - a; ln = np.hypot(e[:, 0], e[:, 1])
                for (ax, ay), (ex, ey), l in zip(a, e, ln):
                    if l < 2:
                        continue
                    k = max(1, int(round(l / 10))); nx, ny = ey / l, -ex / l
                    for f in (np.arange(k) + .5) / k:
                        rows.append((b, ax + ex * f, ay + ey * f, nx, ny, l / k))
    R = pd.DataFrame(rows, columns=['b', 'x', 'y', 'nx', 'ny', 'w'])
    R['naz'] = np.degrees(np.arctan2(R.nx, R.ny)) % 360
    R['d'] = (np.round(R.naz / 45).astype(int)) % 8 + 1
    q = shapely.points(R.x + 1.5 * R.nx, R.y + 1.5 * R.ny)
    hit = np.unique(shapely.STRtree(geom).query(q, predicate='intersects')[0])
    R['party'] = False; R.loc[hit, 'party'] = True
    return R

def sun_hours(geom, h, R, lat, heights=(1,), ground=None, exact=False, terrain=None):
    """Hours of direct sunlight at the winter solstice for each point of R and each height. If ground is given, the ground height of each building is added.
    If terrain(x, y) is given, the terrain (lowered by 1 m, without the point's own surroundings) also blocks the sun."""
    g0 = np.zeros(len(h)) if ground is None else np.asarray(ground, float)
    top = h + g0; xmin, ymin, xmax, ymax = shapely.total_bounds(geom)
    nx, ny = int(xmax - xmin) + 2, int(ymax - ymin) + 2; Y0 = ymax + 1; o = np.argsort(top)
    dsm = rasterize(((geom[k], float(top[k])) for k in o), out_shape=(ny, nx), transform=from_origin(xmin, Y0, 1, 1), fill=-999, dtype='float32')
    if terrain is not None:
        gx, gy = np.meshgrid(xmin + np.arange(nx) + .5, Y0 - np.arange(ny) - .5); dsm = np.maximum(dsm, terrain(gx, gy).astype('float32') - 1)
    hmax = dsm.max(); alt, saz = sun_positions(lat); out = []
    naz = R.naz.values if exact else (R.d.values - 1) * 45.0
    x, y, b = R.x.values + .6 * R.nx.values, R.y.values + .6 * R.ny.values, R.b.values
    for j in heights:
        use = (h[b] - 1.0 >= HS[j]) | (j == 0); z = g0[b] + HS[j]; lit = np.zeros(len(R), np.float32)
        for al, az in zip(alt, saz):
            if al <= .5:
                continue
            tn = np.tan(np.radians(al)); ux, uy = np.sin(np.radians(az)), np.cos(np.radians(az))
            idx = np.where(use & (np.cos(np.radians(az - naz)) > .05))[0]
            if not len(idx):
                continue
            dd = DD[DD <= (hmax - z[idx].min()) / tn].astype(np.float32); alive = np.ones(len(idx), bool)
            for d0 in range(0, len(dd), 40):          # drop points as soon as they are shaded
                k = np.where(alive)[0]
                if not len(k):
                    break
                q = idx[k]; dk = dd[d0:d0 + 40]
                ci = (x[q, None] + ux * dk - xmin).astype(np.int32); cj = (Y0 - y[q, None] - uy * dk).astype(np.int32)
                ok = (ci >= 0) & (ci < nx) & (cj >= 0) & (cj < ny)
                hh = dsm[cj.clip(0, ny - 1), ci.clip(0, nx - 1)]
                alive[k[((hh > z[q, None] + tn * dk) & ok).any(1)]] = False
            lit[idx[alive]] += 1 / 6
        out.append(np.where(use, lit, np.nan))
    return np.stack(out, 1)
