"""Supplementary Fig. S5: roads selected for treatment along 10% of the public road network (Lyon), for three rankings (roads_selected_segments.csv from roads8_map.py).
usage: figS5_roads_en.py roads_selected_segments.csv lyon_sel.npz out.png"""
import sys, json, numpy as np, pandas as pd, shapely, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib.collections import LineCollection; from matplotlib import font_manager as fm
C, Z, OUT = sys.argv[1:4]; s = pd.read_csv(C); z = np.load(Z); P = pd.read_parquet('data/out/lyon_pts.parquet')
for a, b in (('uniform', 'uniform_50'), ('along', 'along_0'), ('loudest', 'loudest_0')): print(a, 'km', round(s.km[s[a]].sum(), 1), 'share of segments equal to the other calculation', (s[a].values == z[b]).mean())
R = np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in json.load(open('data/floor/pvochausseetrottoir.json'))['features']], object)
k = ~shapely.is_missing(R); k &= shapely.intersects(R, shapely.box(np.floor(P.x.min()) - 350, P.y.min() - 350, P.x.max() + 350, np.ceil(P.y.max()) + 350)); R = shapely.force_2d(R[k]); assert len(R) == len(s)
lines = lambda g: [np.asarray(p.coords) for p in shapely.get_parts(g)]
import os; FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'
plt.rcParams.update({'font.family': FONT, 'font.size': 8.5, 'savefig.dpi': 400})
cx, cy, h = np.average(P.x), np.average(P.y), 4500; fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.62), gridspec_kw=dict(left=.005, right=.995, top=.91, bottom=.01, wspace=.03))
for a, (n, t) in zip(ax, (('loudest', 'Loudest-road ranking'), ('along', 'Roadside-dwelling ranking'), ('uniform', 'Equal-allocation ranking'))):
    a.add_collection(LineCollection(lines(R[(s.public & ~s[n]).values]), colors='#cfcfcf', linewidths=.25)); a.add_collection(LineCollection(lines(R[s[n].values]), colors='#1f5fbf', linewidths=.9, zorder=3))
    a.set_xlim(cx - h, cx + h); a.set_ylim(cy - h, cy + h); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); a.set_title(t, fontsize=8.5, loc='left', pad=3)
    for q in a.spines.values(): q.set_color('#999999'); q.set_linewidth(.5)
a = ax[0]; a.plot([cx - h + 400, cx - h + 2400], [cy - h + 400] * 2, color='k', lw=1.5, zorder=6); a.text(cx - h + 1400, cy - h + 560, '2 km', ha='center', fontsize=7.5, zorder=6, bbox=dict(fc='white', ec='none', pad=.8))
fig.savefig(OUT)
