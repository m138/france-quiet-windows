"""Fig. 5: Noise threshold and roads to treat (Lyon). a roads selected for each threshold, b overlap between thresholds, c effect by ranking.
Uses the first part of roads_multi.py (up to the ranking for each threshold) and results/roads_multi_lyon.csv. usage: fig5_thresholds_en.py outdir"""
import sys, os
H = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]; os.makedirs(O, exist_ok=True)
src = open(H + '/roads_multi.py').read().split('"""', 2)[2].split("ks=list(SEL); E=prop(")[0]
sys.argv = [H + '/roads_multi.py', 'lyon', 'cont', O + 'work']
exec(src)
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib import font_manager as fm

TS = [45., 50., 55., 60.]
sel = {T: SEL['uniform', T] for T in TS}
pd.DataFrame({f'uniform_{int(T)}': sel[T] for T in TS}).assign(along=SEL['along', 0.], public=pub, km=Ls).to_csv(O + '/lyon_selected_by_threshold.csv', index=False)
ov = np.array([[100 * Ls[sel[a] & sel[b]].sum() / Ls[sel[a]].sum() for b in TS] for a in TS])
print('overlap %\n', ov.round(1), flush=True)

FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'
plt.rcParams.update({'font.family': FONT, 'font.size': 8.5, 'axes.titlesize': 8.5, 'axes.labelsize': 8.5, 'legend.fontsize': 7.5,
                     'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.direction': 'out', 'ytick.direction': 'out', 'savefig.dpi': 400, 'legend.frameon': False})

def polys(g):
    p = shapely.get_parts(g); p = p[shapely.get_type_id(p) == 3]
    return [np.asarray(q.exterior.coords) for q in p]

GG = shapely.force_2d(G[k]); assert len(GG) == nR
cx, cy = np.average(P0.x), np.average(P0.y); half = 4500
BLUE = '#1f5fbf'; GREY = '#e2e2e2'
fig = plt.figure(figsize=(7.2, 6.3))
gs = fig.add_gridspec(1, 4, wspace=0.06, left=0.03, right=0.985, top=0.945, bottom=0.60)
gs2 = fig.add_gridspec(1, 2, width_ratios=[0.5, 1.3], wspace=0.36, left=0.085, right=0.985, top=0.535, bottom=0.085)
bg = polys(shapely.buffer(GG[pub], 4))   # the roads are lines, so they are drawn with a width (other public roads in the background)
for i, T in enumerate(TS):
    a = fig.add_subplot(gs[0, i])
    a.add_collection(PolyCollection(bg, facecolors=GREY, edgecolors=GREY, linewidths=0.25, zorder=1))
    a.add_collection(PolyCollection(polys(shapely.buffer(GG[sel[T]], 5)), facecolors=BLUE, edgecolors=BLUE, linewidths=0.3, zorder=3))
    a.set_xlim(cx - half, cx + half); a.set_ylim(cy - half, cy + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_visible(True); s.set_color('#999999'); s.set_linewidth(0.5)
    a.set_title(f'{int(T)} dB', loc='left', pad=3)
    if i == 0:
        a.plot([cx - half + 400, cx - half + 2400], [cy - half + 450] * 2, color='k', lw=1.5)
        a.text(cx - half + 1400, cy - half + 650, '2 km', ha='center', fontsize=7.5)
        a.text(-0.02, 1.13, 'a', transform=a.transAxes, fontsize=10, fontweight='bold', fontfamily=FONT, va='bottom')
        a.text(0.09, 1.13, 'Lyon: 10% of the public road network selected for each threshold (blue; other public roads in gray; central 9 × 9 km area)', transform=a.transAxes, va='bottom')

b = fig.add_subplot(gs2[0, 0])
im = b.imshow(ov, cmap='Blues', vmin=0, vmax=100)
for i in range(4):
    for j in range(4):
        b.text(j, i, f'{ov[i, j]:.0f}', ha='center', va='center', fontsize=8.5, color='white' if ov[i, j] > 55 else '#222222')
lab = [f'{int(T)}' for T in TS]
b.set_xticks(range(4)); b.set_xticklabels(lab); b.set_yticks(range(4)); b.set_yticklabels(lab)
b.set_xlabel('Selection threshold (dB)'); b.set_ylabel('Selection threshold (dB)'); assert abs(ov - ov.T).max() < .6
for s in b.spines.values(): s.set_visible(False)
b.tick_params(length=0)
b.text(-0.22, 1.06, 'b', transform=b.transAxes, fontsize=10, fontweight='bold', fontfamily=FONT, va='bottom')
b.text(-0.09, 1.06, 'Overlap of selected roads (%)', transform=b.transAxes, va='bottom')

R = pd.read_csv(H + '/../results/roads_multi_lyon.csv'); R = R[R.metric == 'noisy_open']
def series(rank, rankT=None):
    r = R[(R['rank'] == rank)]
    r = r[r.rankT == r['T']] if rankT == 'own' else (r[r.rankT == rankT] if rankT is not None else r)
    r = r.set_index('T').reindex(TS); return r.share.values, r.lo.values, r.hi.values
c = fig.add_subplot(gs2[0, 1])
spec = [('Equal-allocation, ranked for each threshold', series('uniform', 'own'), '#8a8a8a', 'o', ':', 1.0, 'none'),
        ('Roadside-dwelling', series('along'), '#e08a2e', 'D', '-', 1.0, '#e08a2e'),
        ('Equal-allocation, ranked for 50 dB only', series('uniform', 50.), '#4a4a4a', '^', '-', 1.0, '#4a4a4a'),
        ('Balanced multi-threshold (45–60 dB)', series('balanced'), BLUE, 'o', '--', 1.4, 'white'),
        ('Balanced multi-threshold (50–60 dB)', series('balanced_50_60'), BLUE, 'o', '-', 2.2, BLUE)]
xs = np.arange(4)
for name, (v, lo, hi), col, mk, ls, lw, mfc in spec:
    c.errorbar(xs, v, yerr=[v - lo, hi - v], color=col, marker=mk, ls=ls, lw=lw, ms=5.5 if lw > 2 else 4.5, mfc=mfc, mec=col, elinewidth=0.7, capsize=0, zorder=4 if lw > 2 else 3, label=name)
    print(name, v.round(1))
c.set_xticks(xs); c.set_xticklabels(lab); c.set_xlim(-0.3, 3.3); c.set_ylim(0, 105); c.set_yticks([0, 25, 50, 75, 100])
c.set_xlabel('Threshold used to measure the effect (dB)'); c.set_ylabel('Effect relative to treating\nall public roads (%)')
c.grid(axis='y', color='#e6e6e6', lw=0.5); c.set_axisbelow(True)
h, l = c.get_legend_handles_labels(); c.legend(h[::-1], l[::-1], loc='lower right', bbox_to_anchor=(1.0, 0.02), handlelength=2.2, borderaxespad=0, labelspacing=0.45, fontsize=7.5)
c.text(-0.14, 1.06, 'c', transform=c.transAxes, fontsize=10, fontweight='bold', fontfamily=FONT, va='bottom')
c.text(-0.095, 1.06, 'Reduction in open-window noise exposure defined at each threshold', transform=c.transAxes, va='bottom')
fig.savefig(O + '/fig5_thresholds_en.png')
print('saved', fig.get_size_inches())
