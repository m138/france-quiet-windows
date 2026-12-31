"""Fig. 4: Road ranking and effect (four cities). a reduction in open-window noise exposure (four cities),
b reduction in overheating degree-hours (survey-based window opening; the two development cities),
c the effect in a by treated road length (5%, 10% and 20% of the public road network; the two development cities; roadside-dwelling, noisy-roadside and equal-allocation rankings).
Treating all public roads = 100; this is a reference and not an upper bound, so intervals can extend above 100. a and b: 5 dB noise reduction along 10% of the public road network. Lines are 95% confidence intervals (resampling of buildings).
usage: fig4_cities_en.py RESULTS_DIR out.png   (roads_length_{city}.csv, roads_city_lyon_cont.csv and roads_city_toulouse_band.csv)"""
import sys, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; from matplotlib.lines import Line2D
RES, OUT = sys.argv[1:3]
import os; FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'
plt.rcParams.update({'font.family': FONT, 'font.size': 8.5, 'axes.labelsize': 8.5, 'legend.fontsize': 7.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 8.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'out', 'savefig.dpi': 400, 'legend.frameon': False, 'axes.linewidth': .6, 'xtick.major.width': .6})
NM = {'lyon': 'Lyon', 'toulouse': 'Toulouse', 'marseille': 'Marseille', 'rennes': 'Rennes*'}
RK = [('loudest', 'Loudest-road', '#4a4a4a', 's', '#4a4a4a'), ('along', 'Roadside-dwelling', '#e08a2e', 'D', '#e08a2e'), ('noisy', 'Noisy-roadside', '#8c3b0c', '^', '#8c3b0c'), ('uniform', 'Equal-allocation (no window records)', '#1f5fbf', 'o', '#1f5fbf'), ('allwin', 'Actual-window-area (window records)', '#1f5fbf', 'o', 'white')]
A = {}
for c in NM:
    t = pd.read_csv(f'{RES}/roads_length_{c}.csv'); t = t[(t['T'] == 50) & (t.metric == 'noisy_open') & (t.length == .1)].set_index('rank'); A[c] = {r: (t.share[r], t.lo[r], t.hi[r]) for r, *_ in RK}
B = {}
for c, f in (('lyon', 'roads_city_lyon_cont.csv'), ('toulouse', 'roads_city_toulouse_band.csv')):
    t = pd.read_csv(f'{RES}/{f}'); t = t[(t.metric == 'heat_beh') & (t.length_share == .1)].set_index('rank'); B[c] = {r: (t.share[r], t.lo[r], t.hi[r]) for r, *_ in RK}
CL = {}
for c in ('lyon', 'toulouse'):
    t = pd.read_csv(f'{RES}/roads_length_{c}.csv'); t = t[(t['T'] == 50) & (t.metric == 'noisy_open')]; CL[c] = {r: t[t['rank'] == r].sort_values('length')[['length', 'share', 'lo', 'hi']].values for r in ('along', 'noisy', 'uniform')}
TOP, BOT = 'Development cities', 'Evaluation cities'
XLAB = 'Effect relative to treating all public roads (%)'; XLAB_B = 'Effect relative to treating\nall public roads (%)'; YLAB_C = 'Effect relative\nto treating all\npublic roads (%)'; XLAB_C = 'Treated road length (% of the network)'
HEAD_A, HEAD_B, HEAD_C = 'Reduction in open-window\nnoise exposure', 'Reduction in overheating degree-hours\n(survey-based window opening)', 'Reduction in open-window noise\nexposure by treated road length'
HY, LY = .925, .908
fig = plt.figure(figsize=(7.2, 4.6))
def head(x, y, s, t): fig.text(x, y + (t.count('\n') * 8.5 * 1.2 / 72) / fig.get_figheight(), s, fontsize=10, fontweight='bold', fontfamily=FONT, va='bottom'); fig.text(x + .024, y, t, fontsize=8.5, va='bottom', linespacing=1.2)
def panel(ax, D, gap=None):
    ys = []; y = 0
    for i, c in enumerate(D):
        if gap is not None and i == gap: y -= .75; ax.axhline(y + .92, color='#999999', lw=.6, ls=(0, (3, 3)))
        for j, (r, _, col, mk, mfc) in enumerate(RK):
            v, lo, hi = D[c][r]; yy = y - (j - 2) * .17; ax.plot([lo, hi], [yy, yy], color=col, lw=1.1, zorder=2); ax.plot(v, yy, marker=mk, color=col, mfc=mfc, mec=col, mew=1.1, ms=4.8, ls='', zorder=3 + j)   # the interval is drawn as computed, also above 100
            print(c, r, round(v, 1), lo, hi)
        ys.append(y); y -= 1
    ax.set_yticks(ys); ax.set_yticklabels([NM[c] for c in D]); ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False); ax.set_xlim(0, 104); ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis='x', color='#e6e6e6', lw=.6); ax.set_axisbelow(True)
    return ys
AX, AY, AW, AH = .115, .105, .41, .73
a = fig.add_axes([AX, AY, AW, AH]); ya = panel(a, A, gap=2); a.set_ylim(ya[-1] - .55, .85)
a.text(0, .5, TOP, ha='left', va='bottom', fontsize=7.5, color='#555555'); a.text(0, ya[2] + .89, BOT, ha='left', va='top', fontsize=7.5, color='#555555')
a.set_xlabel(XLAB); head(.01, HY, 'a', HEAD_A)
hb = AH * 2.1 / (.85 + .55 - ya[-1]); b = fig.add_axes([.695, AY + AH - hb, .29, hb]); yb = panel(b, B); b.set_ylim(yb[-1] - .55, .55); b.set_xlabel(XLAB_B, linespacing=1.2)
head(.585, HY, 'b', HEAD_B)
for i, c in enumerate(CL):   # c: treated length (5%, 10%, 20% of the public road network)
    q = fig.add_axes([.695 + i * .152, AY, .138, .215])
    for r, _, col, mk, mfc in RK[1:4]:
        L, v, lo, hi = CL[c][r].T; L = 100 * L; q.plot(L, v, color=col, lw=1.1, zorder=2); q.vlines(L, lo, hi, color=col, lw=1.1, zorder=2); q.plot(L, v, marker=mk, color=col, mfc=mfc, mec=col, mew=1.1, ms=4.5, ls='', zorder=3); print('c', c, r, v.round(1))
    q.set_xlim(2.5, 22.5); q.set_xticks([5, 10, 20]); q.set_ylim(0, 104); q.set_yticks([0, 25, 50, 75, 100]); q.grid(axis='y', color='#e6e6e6', lw=.6); q.set_axisbelow(True); q.tick_params(axis='y', labelsize=7.5)
    q.text(.05, .97, NM[c], transform=q.transAxes, ha='left', va='top', fontsize=7.5)
    if i == 0: q.set_ylabel(YLAB_C, fontsize=7.5, linespacing=1.2)
    else: q.set_yticklabels([])
fig.text(.695 + .152 + .138 / 2 - .076, .028, XLAB_C, ha='center', va='bottom', fontsize=8.5); head(.585, .338, 'c', HEAD_C)
fig.legend(handles=[Line2D([], [], color=col, marker=mk, mfc=mfc, mec=col, mew=1.1, ms=5, lw=1.1, label=t) for _, t, col, mk, mfc in RK], loc='upper left', bbox_to_anchor=(.012, LY), ncol=5, handlelength=1.4, handletextpad=.35, columnspacing=.75, borderpad=0)
fig.savefig(OUT)
