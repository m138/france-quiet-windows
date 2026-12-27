"""Fig. 1: Façade noise, window orientation of dwellings, and roads selected for treatment in a real city block (Lyon).
a 3D view of nighttime noise on façades, b window orientation of the dwellings in one building (counts of dwellings), c share of dwellings without a window on a quiet side in each building, d roads selected.
usage: fig1_block_en.py block_corr.pkl lyon_sel.npz out.png BUILDING_ID   (block_corr.pkl from block_data.py and lyon_facade_noise.py; lyon_sel.npz from roads_val.py)
No addresses, building identifiers or dwelling-level records are drawn or distributed. No share is shown for buildings with fewer than 5 records."""
import sys, os, json, pickle, numpy as np, pandas as pd, shapely
PM = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, PM)
from base import *                                             # lev, load, quietest
BLK, SEL, OUT, EX = sys.argv[1:5]   # the building shown in panel b (12 records) is given as the fourth argument
# --- a: drawing part of render_block.py (colors change at 45 and 50 dB)
src = open(PM + '/figS2_sun_noise_en.py').read().split("rat=(HT/WD); fig,ax=")[0]
sys.argv = ['render_block.py', BLK, OUT, '215', '45']; exec(src); I3 = img(C2)
from matplotlib.collections import PolyCollection, LineCollection; from matplotlib.patches import Patch; from matplotlib.lines import Line2D
FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'; plt.rcParams['font.family'] = FONT; plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': FONT, 'mathtext.it': FONT + ':italic', 'mathtext.bf': FONT + ':bold'})
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'legend.fontsize': 7.5, 'legend.frameon': False, 'savefig.dpi': 400})
# --- dwelling records (only totals by building are used)
P = pd.read_parquet('data/out/lyon_pts.parquet'); P['ln'] = lev('lyon', 'cont'); d, A, N, W0 = load('lyon', 'cont'); d['q'] = quietest(A, N)
B = d.groupby('bg').agg(n=('q', 'size'), bad=('q', lambda s: (s >= 50).mean()))
bb = shapely.box(cx - half, cy - half, cx + half, cy + half); Pb = P[(abs(P.x - cx) < half + 40) & (abs(P.y - cy) < half + 40)]
Gs = np.array(G, object); tree = shapely.STRtree(Gs); pc = Pb.groupby('bg')[['x', 'y']].apply(lambda t: shapely.multipoints(t.values))
own = {}
for bg, mp in pc.items():                                       # match each receptor to the nearest building outline
    pts = shapely.get_parts(mp); i = tree.nearest(pts); v, c = np.unique(i, return_counts=True); j = v[c.argmax()]
    if shapely.distance(Gs[i], pts).mean() < 4: own[bg] = np.unique(i) if len(v) < 2 else v[c >= .2 * c.sum()]
share = np.full(len(Gs), np.nan); nrec = np.zeros(len(Gs), int)
for bg, js in own.items():
    if bg in B.index:
        for j in js:
            if B.n[bg] > nrec[j]: nrec[j] = B.n[bg]; share[j] = B.bad[bg] if B.n[bg] >= 5 else np.nan
print('buildings', len(Gs), 'with records', (nrec > 0).sum(), 'shown', np.isfinite(share).sum())
S0 = set(b for b, js in own.items() if b in B.index); tot = B.loc[list(S0)]; print('records in shown buildings', int(tot.n.sum()), 'share without quiet side', round((tot.n * tot.bad).sum() / tot.n.sum(), 3))
def polys(gs): p = shapely.get_parts(shapely.force_2d(np.atleast_1d(gs))); p = p[shapely.get_type_id(p) == 3]; return [np.asarray(q.exterior.coords) for q in p if not q.is_empty]
# --- roads (public road data and the result of the selection)
J = json.load(open('data/floor/pvochausseetrottoir.json'))['features']; R = np.array([shapely.geometry.shape(f['geometry']) if f['geometry'] else None for f in J], object)
bx = shapely.box(np.floor(P.x.min()) - 350, P.y.min() - 350, P.x.max() + 350, np.ceil(P.y.max()) + 350); k = ~shapely.is_missing(R); k &= shapely.intersects(R, bx); R = R[k]
z = np.load(SEL); assert len(R) == len(z['uniform_50']); U, L_ = z['uniform_50'], z['along_0']; g1 = half + 12; view = shapely.box(cx - g1, cy - g1, cx + g1, cy + g1); m = shapely.intersects(R, view)
R = shapely.buffer(shapely.force_2d(R), 4, cap_style='flat')   # the roads are lines, so they are drawn with a width of 8 m
print('roads in view', m.sum(), 'both', (m & U & L_).sum(), 'dwelling only', (m & U & ~L_).sum(), 'population only', (m & ~U & L_).sum())
Ln = W[W.z0 == W.groupby(['b', 'x', 'y']).z0.transform('min')].copy()
def walls(q, lw, ax, zo=4):
    t = np.c_[-q.ny, q.nx] * q.w.values[:, None] / 2; c = q[['x', 'y']].values
    ax.add_collection(LineCollection(np.stack([c - t, c + t], 1), colors=['#cccccc' if np.isnan(l) else ncm(nn(l)) for l in q.ln], linewidths=lw, zorder=zo, capstyle='butt'))
H_ = 6.35; fig = plt.figure(figsize=(7.2, H_)); PUR = '#5b3a8c'; LIG = '#d5cde3'   # purple = no window on a quiet side (in b and c)
def lab(ax, s, t, x0): fig.text(x0, ax, s, fontsize=10, fontweight='bold', fontfamily=FONT, va='bottom'); fig.text(x0 + .024, ax, t, fontsize=8.5, va='bottom')
def cbar(rect, cm, n, text, ticks, tl=None):
    c = fig.add_axes(rect); q = fig.colorbar(plt.cm.ScalarMappable(n, cm), cax=c, orientation='horizontal', ticks=ticks); q.outline.set_linewidth(.4); q.ax.tick_params(labelsize=7.5, length=2, width=.5, pad=1.5); q.set_label(text, fontsize=7.5, labelpad=1.5)
    if tl: q.ax.set_xticklabels(tl)
# a
wa = .565; ha = wa * 7.2 * I3.shape[0] / I3.shape[1] / H_; ya = .965 - ha
a_ = fig.add_axes([.0, ya, wa, ha]); a_.imshow(I3); a_.set_axis_off(); lab(.965, 'a', 'Nighttime noise on façades', .01)
uu, vv, _ = proj(T.reshape(-1, 3)); hh, ww = HT / 2, WD / 2; n_ = np.array([0, 1, 0]) @ r_ * S / 2, -(np.array([0, 1, 0]) @ up) * S / 2; Lr = 24
a_.annotate('', xy=(ww * .08 + n_[0] * Lr, hh * .13 + n_[1] * Lr), xytext=(ww * .08, hh * .13), arrowprops=dict(arrowstyle='-|>', lw=.8, color='#333', mutation_scale=7)); a_.text(ww * .08 + n_[0] * Lr * 1.4, hh * .13 + n_[1] * Lr * 1.4, 'N', fontsize=7.5, ha='center', va='center')
cbar([.015, ya + .045, .165, .012], ncm, nn, '$\\mathit{L}_{\\mathrm{night}}$ at 4 m (dB)', [40, 45, 50, 55, 60])
fig.patches.append(plt.Rectangle((.27, .9705), .016, .015, transform=fig.transFigure, fc=(.80, .80, .80), ec='none')); fig.text(.291, .978, 'Noise not estimated', fontsize=7.5, va='center')
U0_, V1_ = uu.min() - 8, vv.max() + 8
def px(Pt): a1, a2, _ = proj(np.atleast_2d(Pt)); return (a1 - U0_) / 2, (V1_ - a2) / 2
js0 = own[EX]; tips = []                                         # each outline is drawn at the roof height of its own block
for j in js0:
    print('outline', j, 'H', round(float(H[j]), 1), 'area', round(shapely.area(Gs[j])))
    for pg in shapely.get_parts(shapely.simplify(Gs[j], .5)):
        rc = np.asarray(pg.exterior.coords); rx, ry = px(np.c_[rc[:, :2], np.full(len(rc), H[j])]); a_.plot(rx, ry, color='k', lw=1.1, zorder=5, solid_joinstyle='round'); tips.append((rx, ry))
ge0 = shapely.union_all(Gs[js0]); (bx_,), (by_,) = px([[ge0.centroid.x, ge0.centroid.y, max(H[j] for j in js0)]]); sc = I3.shape[1] / (wa * 7.2 * 72); bx_ += 55 * sc; by_ += 29 * sc   # position of the letter b (1 pt = sc pixels)
a_.text(bx_, by_ + 2 * sc, 'b', fontsize=8.5, fontweight='bold', fontfamily=FONT, ha='center', va='top', zorder=6)
for rx, ry in tips: i = np.argmin(np.hypot(rx - bx_, ry - by_)); a_.plot([bx_, rx[i]], [by_, ry[i]], color='k', lw=.7, zorder=6)     # to the corner of each outline nearest to the letter
# b
e = d[d.bg == EX]; Ae = A[e.index] > 0; quiet = np.where(np.isnan(N[e.index]), 999, N[e.index]) < 50; loud = (Ae & ~quiet).any(1); qt = (Ae & quiet).any(1); cnt = [(loud & ~qt).sum(), (loud & qt).sum(), (~loud & qt).sum()]; print('example', len(e), cnt, 'q>=50', (e.q >= 50).sum()); assert cnt[0] == (e.q >= 50).sum()
js = own[EX]; ge = shapely.union_all(Gs[js]); ex, ey = ge.centroid.x, ge.centroid.y; b0, b1, b2, b3 = ge.bounds; r = max(b2 - b0, b3 - b1) / 2 + 9
b = fig.add_axes([.655, .685, .32, .27]); asp = .32 * 7.2 / (.27 * H_); b.set_xlim(ex - r * asp, ex + r * asp); b.set_ylim(ey - r, ey + r); b.set_aspect('equal'); b.set_xticks([]); b.set_yticks([])
b.add_collection(PolyCollection(polys(R[m]), facecolors='#dddddd', edgecolors='none', zorder=1)); b.add_collection(PolyCollection(polys(Gs), facecolors='#f3f3f1', edgecolors='#bbbbbb', linewidths=.4, zorder=2)); b.add_collection(PolyCollection(polys(ge), facecolors='white', edgecolors='#333333', linewidths=.8, zorder=3))
near = Ln[[shapely.distance(ge, shapely.Point(x, y)) < .6 for x, y in zip(Ln.x, Ln.y)]]; walls(near, 4, b, 5); print('walls of b', near.ln.round(1).tolist())
st = near[near.ln >= 50]; ct = near[near.ln < 50]; assert len(st) and len(ct); print('street', st.ln.min(), st.ln.max(), 'court max', ct.ln.max())
Ns = N[e.index][Ae & ~quiet]; print('street side in records', np.unique(Ns.round(1))); assert Ns.max() - Ns.min() < 1
b.annotate(f'Street side, {Ns.mean():.0f} dB', (st.x.mean(), st.y.max()), xytext=(-15, 9), textcoords='offset points', ha='center', va='bottom', fontsize=7.5, color='#a2441c')
b.text(.985, .30, 'Courtyard side,\nbelow 50 dB', transform=b.transAxes, ha='right', va='center', fontsize=7.5, color='#1b4f8a', bbox=dict(fc='white', ec='none', pad=1, alpha=.85), zorder=9)
b.plot([], [], color='#333333', lw=.8, label='Wall adjoining another building'); b.legend(loc='lower left', fontsize=7.5, handlelength=1.2, borderpad=.3, frameon=True, facecolor='white', edgecolor='none', framealpha=.85)
for s in b.spines.values(): s.set_color('#999999'); s.set_linewidth(.5)
lab(.965, 'b', 'Windows of 12 dwellings in one building', .645)
y = .655
for c_, t1, col in zip(cnt, ('Windows on the noisy side only', 'Windows on both sides', 'Windows on the quiet side only'), (PUR, LIG, LIG)):
    fig.text(.655, y, t1, fontsize=7.5, va='center')
    for i in range(c_): fig.patches.append(plt.Rectangle((.872 + i * .0165, y - .0085), .0135, .016, transform=fig.transFigure, fc=col, ec='none'))
    fig.text(.963, y, f'{c_}', fontsize=7.5, va='center'); y -= .027
fig.legend(handles=[Patch(fc=PUR, label='No window on a quiet side'), Patch(fc=LIG, label='Window on a quiet side')], loc='upper left', bbox_to_anchor=(.645, y + .012), ncol=1, labelspacing=.35, handlelength=.9, handleheight=.8, columnspacing=1., handletextpad=.4, borderpad=.2)
# c, d
size = .355 * 7.2 / H_
def plan(x0): q = fig.add_axes([x0, .068, .355, size]); q.set_xlim(cx - g1, cx + g1); q.set_ylim(cy - g1, cy + g1); q.set_aspect('equal'); q.set_xticks([]); q.set_yticks([]); [(s.set_color('#999999'), s.set_linewidth(.5)) for s in q.spines.values()]; return q
yt = .068 + size + .008; c = plan(.02); PU = LinearSegmentedColormap.from_list('p', ['#e3daf0', '#9379b8', '#3b1d66']); pn = Normalize(0, 1)
c.add_collection(PolyCollection(polys(R[m]), facecolors='#efefef', edgecolors='none', zorder=1)); matplotlib.rcParams['hatch.linewidth'] = .35
for j, g in enumerate(Gs): c.add_collection(PolyCollection(polys(g), facecolors=PU(pn(share[j])) if np.isfinite(share[j]) else 'white', edgecolors='#777777' if np.isfinite(share[j]) else '#c2c2c2', linewidths=.4, zorder=2, hatch=None if np.isfinite(share[j]) else '/////'))
c.add_collection(PolyCollection(polys(Gs), facecolors='none', edgecolors='#777777', linewidths=.4, zorder=3))
c.add_collection(PolyCollection(polys(ge), facecolors='none', edgecolors='k', linewidths=1.3, zorder=6)); print('share of b', [round(float(share[j]), 3) for j in js], cnt[0] / len(e)); assert all(abs(share[j] - cnt[0] / len(e)) < 1e-9 for j in js)
parts = sorted(shapely.get_parts(ge), key=lambda g: -g.centroid.y); lx, ly = ge.bounds[2] - 2, ge.bounds[3] + 13; print('parts of b', len(parts))
c.text(lx, ly, f'$\\mathbf{{b}}$: {cnt[0]} of {len(e)} dwellings ({100 * cnt[0] / len(e):.0f}%)', fontsize=7.5, va='center', ha='center', zorder=8, bbox=dict(fc='white', ec='none', pad=1, alpha=.9))
for g in parts: v = np.asarray(g.exterior.coords); w = v[np.argmax(v[:, 0] + .5 * v[:, 1])]; c.plot([lx + 5, w[0]], [ly - 5.8, w[1]], color='k', lw=.6, zorder=7)     # from the upper right corner of each outline
lab(yt, 'c', 'Dwellings without a window on a quiet side', .02); cbar([.03, .052, .17, .012], PU, pn, 'Share of dwellings (%)', [0, .5, 1], ['0', '50', '100'])
fig.patches.append(plt.Rectangle((.225, .0505), .018, .015, transform=fig.transFigure, fc='white', ec='#c2c2c2', lw=.4, hatch='/////')); fig.text(.248, .058, 'Fewer than 5 records', fontsize=7.5, va='center')
q = plan(.40); STY = [(U & L_, '#5b5b5b', None, 'Selected by both rankings'), (U & ~L_, '#1f5fbf', None, 'Equal-allocation\nranking only'), (~U & L_, '#f2a541', '////', 'Roadside-dwelling\nranking only'), (~U & ~L_, '#e6e6e6', None, 'Not selected')]
q.add_collection(PolyCollection(polys(Gs), facecolors='white', edgecolors='#aaaaaa', linewidths=.4, zorder=2)); hs = []
for w, col, hat, t in STY:
    w = w & m; q.add_collection(PolyCollection(polys(R[w]), facecolors=col, edgecolors='white' if hat else col, hatch=hat, linewidths=0 if hat else .2, zorder=1)); hs.append(Patch(fc=col, ec='white' if hat else col, hatch=hat, lw=0, label=t))
for lo, hi, col, t in ((50, 55, '#0e9384', 'Façades with\n50 ≤ $\\mathit{L}_{\\mathrm{night}}$ < 55 dB\n(can fall below 50 dB\nafter treatment)'), (55, 99, '#333333', 'Façades with $\\mathit{L}_{\\mathrm{night}}$ ≥ 55 dB\n(stay at 50 dB or more\nwith a 5 dB reduction)')):   # the equal-allocation ranking counts façades at 50-55 dB
    w = Ln[(Ln.ln >= lo) & (Ln.ln < hi)]; tt = np.c_[-w.ny, w.nx] * w.w.values[:, None] / 2; cc = w[['x', 'y']].values; ls = '-' if lo == 50 else (0, (1.2, .8))
    seg_ = shapely.line_merge(shapely.multilinestrings(shapely.linestrings(np.stack([(cc - tt).round(1), (cc + tt).round(1)], 1)))) ; [q.plot(*np.asarray(l.coords).T, color=col, lw=2, ls=ls, zorder=4, solid_capstyle='butt') for l in shapely.get_parts(seg_)]
    hs.append(Line2D([], [], color=col, lw=2, ls=ls, label=t))
st_ = near[near.ln >= 50]; q.add_collection(PolyCollection(polys(ge), facecolors='none', edgecolors='k', linewidths=1.1, zorder=6))
q.annotate('The street in front of\nbuilding $\\mathbf{b}$ (about 56 dB)\nis not selected by the\nequal-allocation ranking', (st_.x.mean(), st_.y.max() + 8), xytext=(.772, .158), textcoords='figure fraction', fontsize=7.5, ha='left', va='top', zorder=9, arrowprops=dict(arrowstyle='-|>', lw=.7, color='k', mutation_scale=6, shrinkA=1, shrinkB=1), bbox=dict(fc='white', ec='none', pad=1.2, alpha=.92))
lab(yt, 'd', 'Roads selected (10% of the public road network in Lyon)', .40); q.plot([cx + g1 - 60, cx + g1 - 10], [cy - g1 + 9] * 2, color='k', lw=1.5, zorder=8); q.text(cx + g1 - 35, cy - g1 + 13, '50 m', fontsize=7.5, ha='center', zorder=8, bbox=dict(fc='white', ec='none', pad=.6, alpha=.8))
fig.legend(handles=hs, loc='upper left', bbox_to_anchor=(.765, .068 + size), handlelength=1.3, labelspacing=.7, borderpad=0)
fig.savefig(OUT); print('saved', fig.get_size_inches())
for w, _, _, t in STY[:3]: print(t.replace('\n', ''), 'm2', round(shapely.area(shapely.intersection(R[w & m], view)).sum()))
