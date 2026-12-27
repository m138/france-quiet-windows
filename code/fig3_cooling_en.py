"""Fig. 3: Changes in passive cooling and window opening with nighttime noise reduction (mean of six cities).
a share of dwellings without a window on a quiet side (by city), b fall in room temperature in those dwellings (two ways of opening windows), c share of dwellings by window state.
usage: fig3_cooling_en.py RESULTS_DIR out.png"""
import sys, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; from matplotlib.lines import Line2D
R, OUT = sys.argv[1:3]
import os; FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'
plt.rcParams.update({'font.family': FONT, 'font.size': 8.5, 'axes.titlesize': 8.5, 'axes.labelsize': 8.5, 'legend.fontsize': 7.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 8.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'out', 'savefig.dpi': 400, 'legend.frameon': False, 'axes.linewidth': .6, 'xtick.major.width': .6})
fig = plt.figure(figsize=(7.2, 5.3)); INK = '#222222'
def head(x, y, s, t): fig.text(x, y, s, fontsize=10, fontweight='bold', fontfamily=FONT, va='bottom'); fig.text(x + .024, y, t, fontsize=8.5, va='bottom')
# a
c = pd.read_csv(R + '/noise_cut.csv'); c = c[c['map'] == '5 dB bands'].set_index('city')
nm = {'toulouse': 'Toulouse', 'marseille': 'Marseille', 'strasbourg': 'Strasbourg', 'lille': 'Lille', 'lyon': 'Lyon', 'rennes': 'Rennes*', 'mean of 6': 'Mean of six cities'}
a = fig.add_axes([.168, .565, .307, .335]); head(.01, .945, 'a', 'Dwellings without a window on a quiet side')
ST = [('cut0', '#8a8a86', 'o', 'Baseline'), ('cut5', '#1f5fbf', 's', '5 dB reduction'), ('cut10', '#7fb0e6', '^', '10 dB reduction')]
for i, k in enumerate(nm):
    y = -i - (.45 if k == 'mean of 6' else 0); a.plot([c.cut10[k], c.cut0[k]], [y, y], color='#cfcfcb', lw=1.6, zorder=1)
    for col, cc, mk, _ in ST: a.scatter(c.loc[k, col], y, c=cc, marker=mk, s=26, zorder=3, linewidths=0)
    if k == 'mean of 6':
        for col, cc, *_ in ST: a.annotate(f'{c.loc[k, col]:.1f}', (c.loc[k, col], y), xytext=(0, 5), textcoords='offset points', ha='center', fontsize=7.5, color=INK)
a.axhline(-5.62, color='#bbbbbb', lw=.6, ls=(0, (3, 3))); a.set_yticks([-i - (.45 if i == 6 else 0) for i in range(7)]); a.set_yticklabels(nm.values()); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)
a.set_xlim(-1, 36); a.set_ylim(-7, .6); a.set_xticks([0, 10, 20, 30]); a.set_xlabel('Share of all dwellings (%)'); a.grid(axis='x', color='#ececec', lw=.6); a.set_axisbelow(True)
a.legend(handles=[Line2D([], [], color=cc, marker=mk, ls='', ms=5, label=t) for _, cc, mk, t in ST], loc='lower left', bbox_to_anchor=(.03, .897), bbox_transform=fig.transFigure, ncol=3, handletextpad=.1, columnspacing=1.1, borderpad=0)
# b
u = pd.read_csv(R + '/opening_uncertainty.csv').set_index(['model', 'quantity']); bm = pd.read_csv(R + '/behaviour_measured.csv'); bm = bm[(bm.city == 'mean of 6') & (bm.group == 'affected')].set_index('model')
h = pd.read_csv(R + '/behaviour_heat.csv'); h = h[h['var'] == 'f0.05'].set_index('model')
V = {'step': [h.gain5['step'], bm.gain10['step'], h.lost['step']], 'sweden': [h.gain5['sweden'], bm.gain10['measured_c'], h.lost['sweden']]}; print(V)
b = fig.add_axes([.60, .59, .385, .262]); head(.525, .945, 'b', 'Reduction in mean indoor temperature on heatwave nights'); fig.text(.549, .921, '(dwellings initially without a window on a quiet side)', fontsize=7.5, va='bottom')
for m, dx, cc, mk, t in (('step', -.13, '#1f5fbf', 'o', 'Only quiet windows opened'), ('sweden', .13, '#7b4fa6', 'D', 'Survey-based window opening')):
    for i, (v, q) in enumerate(zip(V[m], ('gain5', 'gain10', 'lost'))):
        lo, hi = u.loc[(m, q), ['all_lo', 'all_hi']]; b.plot([i + dx] * 2, [lo, hi], color=cc, lw=1.2, zorder=2); b.scatter(i + dx, v, c=cc, marker=mk, s=26, zorder=3, linewidths=0)
        b.annotate(f'{v:.2f}', (i + dx, v), xytext=(-5 if m == 'step' else 5, 0), textcoords='offset points', ha='right' if m == 'step' else 'left', va='center', fontsize=7.5, color=INK); print(m, q, round(v, 3), lo, hi)
b.set_xlim(-.5, 2.5); b.set_ylim(0, 1.35); b.set_xticks(range(3)); b.set_xticklabels(['5 dB\nreduction', '10 dB\nreduction', 'No noise\nconstraint'], fontsize=8.5); b.set_ylabel('Temperature reduction\nfrom baseline (°C)'); b.set_yticks([0, .25, .5, .75, 1, 1.25]); b.tick_params(axis='y', labelsize=7.5); b.grid(axis='y', color='#ececec', lw=.6); b.set_axisbelow(True)
b.legend(handles=[Line2D([], [], color=cc, marker=mk, ls='', ms=5, label=t) for cc, mk, t in (('#1f5fbf', 'o', 'Only quiet windows opened'), ('#7b4fa6', 'D', 'Survey-based window opening'))], loc='lower left', bbox_to_anchor=(-.02, 1.0), ncol=1, handletextpad=.4, labelspacing=.3, borderpad=0)
# c
w = pd.read_csv(R + '/window_states.csv'); w = w[w.city == 'mean of 6'].set_index(['group', 'cut'])
matplotlib.rcParams['hatch.linewidth'] = .35
q = fig.add_axes([.14, .075, .845, .30]); head(.01, .447, 'c', 'Nighttime window-opening status (estimated with the survey-based behavior model)')
SC = [('A', '#1f5fbf', 'white', '', 'Only quiet windows open'), ('B', '#e58a4e', INK, '', 'Window open at 50 dB or more'), ('C', '#8a8a86', INK, '////', 'Closed because of noise'), ('D', '#e2e2de', INK, '', 'Closed regardless of noise')]
yy = {('all', 0): 0, ('all', 5): -1, ('all', 10): -2, ('affected', 0): -4.1, ('affected', 5): -5.1, ('affected', 10): -6.1}
for k, y in yy.items():
    x = 0
    for s, cc, tc, hat, _ in SC:
        v = w.loc[k, s]; q.barh(y, v, left=x, height=.74, color='#d4d4cf' if s == 'C' else cc, hatch=hat, edgecolor='white', linewidth=.8)
        if 2 < v < 4: q.annotate(f'{v - 1e-3:.1f}', (x + v / 2, y - .37), xytext=(x + v / 2 + 3, y - .78), fontsize=7.5, color=INK, ha='left', va='center', arrowprops=dict(arrowstyle='-', lw=.5, color=INK, shrinkA=0, shrinkB=0))
        elif v >= 4: q.text(x + v / 2, y, f'{v - 1e-3:.1f}', ha='center', va='center', fontsize=7.5, color=tc, bbox=dict(fc='#d4d4cf', ec='none', pad=.8) if s == 'C' else None)
        x += v
    assert abs(x - 100) < .1
q.set_yticks(list(yy.values())); q.set_yticklabels(['Baseline', '5 dB reduction', '10 dB reduction'] * 2); q.tick_params(axis='y', length=0); q.spines['left'].set_visible(False); q.set_xlim(0, 100); q.set_ylim(-6.55, 1.0); q.set_xlabel('Share of dwellings (%)')
for y, t in ((.52, 'All dwellings'), (-3.58, 'Dwellings initially without a window on a quiet side')): q.text(0, y, t, ha='left', va='bottom', fontsize=8.5)
q.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc='#d4d4cf' if s == 'C' else cc, hatch=hat, ec='white', lw=0, label=t) for s, cc, _, hat, t in SC], loc='lower left', bbox_to_anchor=(.03, .378), bbox_transform=fig.transFigure, ncol=4, handlelength=1.1, handleheight=.9, handletextpad=.4, columnspacing=1.2, borderpad=0)
fig.savefig(OUT); print(c[['cut0', 'cut5', 'cut10']].to_string())
