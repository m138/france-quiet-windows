"""Map of the study cities for the README. usage: cities.py results outline.csv out.png
Numbers of certificates are read from results/decomposition.csv; the outline is from Natural Earth (1:50 million, public domain)."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; from matplotlib.lines import Line2D
R, G, OUT = sys.argv[1:4]
FONT = next(f for f in ('Arial', 'Liberation Sans', 'DejaVu Sans') if f in {t.name for t in fm.fontManager.ttflist}); plt.rcParams.update({'font.family': FONT, 'font.size': 11, 'text.color': '#222222'})
BLUE, ORANGE, GRAY = '#1f5fbf', '#d9771f', '#6f6f6f'
C = {'lille': (3.06, 50.63, GRAY, 'below'), 'strasbourg': (7.75, 48.58, GRAY, 'left'), 'rennes': (-1.68, 48.11, ORANGE, 'right'),      # lon, lat, use, side of the label
     'lyon': (4.84, 45.76, BLUE, 'left'), 'toulouse': (1.44, 43.60, BLUE, 'right'), 'marseille': (5.37, 43.30, ORANGE, 'above')}
P = lambda lon, lat: (np.asarray(lon) * np.cos(np.radians(46.5)), np.asarray(lat))      # equirectangular, true at 46.5° N
n = pd.read_csv(R + '/decomposition.csv').set_index('city').n
f = plt.figure(figsize=(6.4, 6.6), facecolor='white'); a = f.add_axes([.01, .13, .98, .86]); a.set_facecolor('#eaf1f7')
for (_, c), g in pd.read_csv(G).groupby(['part', 'country']): a.fill(*P(g.lon, g.lat), fc='white' if c == 'France' else '#f1f0ec', ec='#a3a39b' if c == 'France' else '#d2d1ca', lw=.9, zorder=2 if c == 'France' else 1)
for c, (lon, lat, col, side) in C.items():
    x, y = P(lon, lat); r = 7.5 * np.sqrt(n[c] / 40000); a.plot(x, y, 'o', ms=2 * r, color=col, alpha=.88, mec='white', mew=1, zorder=4)
    dx, dy, ha = {'right': (r + 5, 0, 'left'), 'left': (-r - 5, 0, 'right'), 'above': (0, r + 18, 'center'), 'below': (0, -r - 15, 'center')}[side]
    for t, k, kw in ((c.title(), 6, dict(fontweight='bold')), (f'{n[c]:,.0f}', -7, dict(fontsize=10, color='#444444'))): a.annotate(t, (x, y), xytext=(dx, dy + k), textcoords='offset points', ha=ha, va='center', zorder=5, **kw)
x, y = P(2.35, 48.86); a.plot(x, y, 'o', ms=8, mfc='white', mec='#8a8a8a', mew=1.4, zorder=4); a.annotate('Paris (reference)', (x, y), xytext=(0, 13), textcoords='offset points', ha='center', va='center', fontsize=10, color='#666666', zorder=5)
(x0, x1), (y0, y1) = P([-5.6, 10.0], 0)[0], (41.2, 51.5); a.set_xlim(x0, x1); a.set_ylim(y0, y1); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); [s.set_color('#c9c9c2') for s in a.spines.values()]
f.legend(handles=[Line2D([], [], marker='o', ls='', ms=9, color=c, label=t) for c, t in ((BLUE, 'Development city for the road ranking'), (ORANGE, 'Evaluation city for the road ranking'), (GRAY, 'Window, noise and temperature analyses only'))],
         loc='lower left', bbox_to_anchor=(.01, 0), frameon=False, fontsize=10, handletextpad=.3, labelspacing=.3, borderpad=.2)
f.savefig(OUT, dpi=170, facecolor='white', metadata={'Software': None})
