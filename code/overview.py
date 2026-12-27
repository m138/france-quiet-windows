"""Overview figure of the README: source data, the three groups of scripts, and one main result of each group.
usage: overview.py results out.png   (all plotted values are read from the CSV files in results/)"""
import sys, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
R, OUT = sys.argv[1:3]
INK, SUB, BLUE, PALE, ORANGE, PURPLE = '#222222', '#555555', '#1f5fbf', '#a9c6ec', '#e08a2e', '#7b4fa6'
FONT = next(f for f in ('Arial', 'Liberation Sans', 'DejaVu Sans') if f in {t.name for t in fm.fontManager.ttflist})
plt.rcParams.update({'font.family': FONT, 'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'text.color': INK, 'axes.labelcolor': INK, 'axes.linewidth': .8})
W, H = 12, 7.4; fig = plt.figure(figsize=(W, H), facecolor='white')
def box(x, y, w, h, fc, ec, ls='-'): fig.add_artist(FancyBboxPatch((x * W, y * H), w * W, h * H, boxstyle='round,pad=0,rounding_size=.09', fc=fc, ec=ec, lw=1.1, ls=ls, transform=fig.dpi_scale_trans, zorder=0))
def arrow(x, y0, y1): fig.add_artist(plt.Annotation('', (x, y1), (x, y0), xycoords='figure fraction', textcoords='figure fraction', arrowprops=dict(arrowstyle='-|>', color='#8a8a8a', lw=1.6, shrinkA=0, shrinkB=0)))
T = lambda x, y, s, **k: fig.text(x, y, s, **{'va': 'center', 'ha': 'left', **k})
X, CW = (.012, .3455, .679), .309      # left edges and width of the three columns

# source data
T(.012, .966, 'Source data', fontweight='bold', fontsize=12.5); T(.117, .966, 'public, not included; listed in DATA_SOURCES.md', color=SUB)
D = ('Energy performance\ncertificates\n(window area by orientation)', 'Nighttime road\nnoise maps', 'Buildings, roads and\ntraffic counts', 'Weather and\nbedroom measurements')
for i, t in enumerate(D): box(.012 + i * .2465, .832, .2365, .104, '#f4f4f1', '#9a9a92', (0, (4, 2.5))); T(.012 + i * .2465 + .11825, .884, t, ha='center', linespacing=1.15)

# scripts
S = (('1  Windows and noise', 'noise at each façade and the\nwindows of each dwelling', 'run_all.sh, steps 1–3'),
     ('2  Indoor temperature', 'night simulation with windows\nopen or closed', 'run_all.sh, steps 4–5'),
     ('3  Road selection', 'contribution of each road to façade\nnoise, and ranking of roads', 'run_all.sh, steps 6–7'))
for x, (a, b, c) in zip(X, S):
    arrow(x + CW / 2, .826, .794); box(x, .634, CW, .154, '#e8f0fb', BLUE); T(x + .014, .761, a, fontweight='bold', fontsize=12.5); T(x + .014, .711, b, linespacing=1.15); T(x + .014, .657, 'code/  ' + c, color=SUB, fontsize=10)
    arrow(x + CW / 2, .628, .596); box(x, .012, CW, .578, 'white', '#9a9a92')
def head(i, t, f): T(X[i] + .014, .548, t, fontweight='bold', linespacing=1.15); T(X[i] + .014, .056, 'results/' + f, color=SUB, fontsize=10, va='top', linespacing=1.15)

# 1: share of dwellings
CITY = ['lille', 'strasbourg', 'rennes', 'lyon', 'toulouse', 'marseille']
d = pd.read_csv(R + '/decomposition.csv').set_index('city'); rows = CITY + ['mean of 6']; y = [6.5 - i for i in range(6)] + [0]
head(0, 'Dwellings without a window\non a side below 50 dB at night (%)', 'decomposition.csv')
a = fig.add_axes([.112, .118, .182, .315]); q, n = d.noquiet_bldg_quiet[rows], d.noquiet_bldg_none[rows]
a.barh(y, q, .68, color=BLUE); a.barh(y, n, .68, left=q, color=PALE)
for yy, v in zip(y, d.noquiet[rows]): a.text(v + .7, yy, f'{v:.0f}', va='center')
a.set_yticks(y); a.set_yticklabels([c.title() for c in CITY] + ['Mean']); a.set_xlim(0, 38); a.set_xticks([0, 10, 20, 30]); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c, label=t) for c, t in ((BLUE, 'Building has a side below 50 dB'), (PALE, 'Building has no such side'))], loc='upper left', bbox_to_anchor=(X[0] + .010, .520), fontsize=10, handlelength=1, handleheight=.8, labelspacing=.25, borderpad=0)

# 2: indoor temperature
head(1, 'Reduction in mean indoor temperature\non heatwave nights (°C)', 'behaviour_heat.csv, behaviour_measured.csv,\nopening_uncertainty.csv')
u = pd.read_csv(R + '/opening_uncertainty.csv').set_index(['model', 'quantity'])
m = pd.read_csv(R + '/behaviour_measured.csv'); m = m[(m.city == 'mean of 6') & (m.group == 'affected')].set_index('model'); h = pd.read_csv(R + '/behaviour_heat.csv'); h = h[h['var'] == 'f0.05'].set_index('model')
V = {'step': (h.gain5['step'], m.gain10['step']), 'sweden': (h.gain5['sweden'], m.gain10['measured_c'])}
b = fig.add_axes([.402, .158, .238, .275])
for k, dx, c, mk in (('step', -.12, BLUE, 'o'), ('sweden', .12, PURPLE, 'D')):
    for i, g in enumerate(('gain5', 'gain10')):
        lo, hi = u.loc[(k, g), ['all_lo', 'all_hi']]; b.plot([i + dx] * 2, [lo, hi], color=c, lw=1.6); b.plot(i + dx, V[k][i], marker=mk, color=c, ms=7)
        b.annotate(f'{V[k][i]:.2f}', (i + dx, V[k][i]), xytext=(-8 if dx < 0 else 8, 0), textcoords='offset points', ha='right' if dx < 0 else 'left', va='center'); print(k, g, V[k][i], lo, hi)
b.set_xlim(-.55, 1.55); b.set_ylim(0, 1.25); b.set_yticks([0, .5, 1]); b.set_xticks([0, 1]); b.set_xticklabels(['5 dB less noise', '10 dB less noise']); b.grid(axis='y', color='#e6e6e6'); b.set_axisbelow(True); b.tick_params(axis='x', length=0)
fig.legend(handles=[Line2D([], [], color=c, marker=mk, ms=6, lw=1.6, label=t) for c, mk, t in ((BLUE, 'o', 'Only windows on quiet sides are opened'), (PURPLE, 'D', 'Windows opened as in a survey'))], loc='upper left', bbox_to_anchor=(X[1] + .010, .520), fontsize=10, handlelength=1.6, labelspacing=.25, borderpad=0)

# 3: roads
head(2, 'Effect of 5 dB less noise on 10% of roads\n(% of the effect of treating all roads)', 'roads_length_*.csv')
c_ = fig.add_axes([.784, .118, .190, .315]); RC = ['lyon', 'toulouse', 'marseille', 'rennes']
for i, c in enumerate(RC):
    t = pd.read_csv(f'{R}/roads_length_{c}.csv'); t = t[(t['T'] == 50) & (t.metric == 'noisy_open') & (t.length == .1)].set_index('rank'); yy = 3 - i
    c_.plot([t.share['along'], t.share['uniform']], [yy, yy], color='#c4c4c4', lw=2.5, zorder=1)
    for r, col, mk, dx, ha in (('along', ORANGE, 'D', -8, 'right'), ('uniform', BLUE, 'o', 8, 'left')):
        c_.plot(t.share[r], yy, marker=mk, color=col, ms=8, zorder=2); c_.annotate(f'{t.share[r]:.0f}', (t.share[r], yy), xytext=(dx, 0), textcoords='offset points', ha=ha, va='center'); print(c, r, t.share[r])
c_.set_yticks([3, 2, 1, 0]); c_.set_yticklabels([c.title() for c in RC]); c_.set_ylim(-.6, 3.6); c_.set_xlim(0, 112); c_.set_xticks([0, 50, 100]); c_.grid(axis='x', color='#e6e6e6'); c_.set_axisbelow(True); c_.tick_params(axis='y', length=0); c_.spines['left'].set_visible(False)
fig.legend(handles=[Line2D([], [], color=c, marker=mk, ms=6, ls='', label=t) for c, mk, t in ((BLUE, 'o', 'Ranking of this study (no window records)'), (ORANGE, 'D', 'Ranking by number of roadside dwellings'))], loc='upper left', bbox_to_anchor=(X[2] + .006, .520), fontsize=10, handletextpad=.2, labelspacing=.25, borderpad=0)
fig.savefig(OUT, dpi=170, facecolor='white', metadata={'Software': None})
