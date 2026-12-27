"""Fig. 2 and supplementary Figs. S1, S3 and S4.
usage: figs_misc_en.py RESULTS_DIR WHICH out.png    WHICH = fig2 | figS3 | figS4 | figS1
fig2: decomposition.csv (Paris is the reference value of Table 1). figS3: uk_model_nights.csv.
figS4: values in the paper, checked against recovery_threshold_lyon.csv and room_cut_summary.csv. figS1: diagram."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; from matplotlib.lines import Line2D; from matplotlib.patches import FancyBboxPatch, Patch
PM, WHICH, OUT = sys.argv[1:4]
import os; FONT = 'Arial' if any(os.path.basename(f).lower() == 'arial.ttf' for f in fm.findSystemFonts()) else 'Liberation Sans'
plt.rcParams.update({'font.family': FONT, 'font.size': 8.5, 'axes.labelsize': 8.5, 'legend.fontsize': 7.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'out', 'ytick.direction': 'out', 'savefig.dpi': 400, 'legend.frameon': False, 'axes.linewidth': .6, 'xtick.major.width': .6, 'ytick.major.width': .6})
INK = '#222222'; BLUE = '#1f5fbf'; ORA = '#e08a2e'
if WHICH == 'fig2':
    d = pd.read_csv(PM + '/decomposition.csv').set_index('city')
    nm = {'toulouse': 'Toulouse', 'marseille': 'Marseille', 'strasbourg': 'Strasbourg', 'lille': 'Lille', 'lyon': 'Lyon', 'rennes': 'Rennes*', 'mean of 6': 'Mean of six cities'}
    rows = [(nm[k], d.noquiet_bldg_quiet[k], d.noquiet_bldg_none[k], d.noquiet[k]) for k in nm] + [('Paris (reference)', 8.5, 3.1, 11.6)]   # Paris is the reference value of Table 1
    ys = [0, -1, -2, -3, -4, -5, -6.45, -7.9]
    fig = plt.figure(figsize=(7.2, 3.3)); a = fig.add_axes([.17, .15, .80, .68])
    for (n, q, b, t), y in zip(rows, ys):
        a.barh(y, q, height=.7, color='#b9b9b5', edgecolor='white', lw=.8); a.barh(y, b, left=q, height=.7, color=BLUE, edgecolor='white', lw=.8)
        a.text(q / 2, y, f'{q:.1f}', ha='center', va='center', fontsize=7.5, color=INK); a.text(q + b / 2, y, f'{b:.1f}', ha='center', va='center', fontsize=7.5, color='white') if b > 2.5 else None
        a.text(q + b + .5, y, f'{t:.1f}', ha='left', va='center', fontsize=7.5, color=INK); print(n, round(q, 2), round(b, 2), round(t, 2), round(q + b - t, 2))
    for y in (-5.72, -7.17): a.axhline(y, color='#bbbbbb', lw=.6, ls=(0, (3, 3)))
    a.set_yticks(ys); a.set_yticklabels([r[0] for r in rows], fontsize=8.5); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False); a.set_xlim(0, 37); a.set_ylim(-8.5, .6)
    a.set_xlabel('Share of all dwellings (%)'); a.grid(axis='x', color='#ececec', lw=.6); a.set_axisbelow(True)
    fig.legend(handles=[Patch(fc='#b9b9b5', label='Building has a façade below 50 dB (the dwelling has no window on it)'), Patch(fc=BLUE, label='Every façade of the building is at 50 dB or more')], loc='upper left', bbox_to_anchor=(.008, .93), ncol=2, handlelength=1.1, handleheight=.9, columnspacing=1.6, borderpad=0)
    fig.text(.01, .945, 'Dwellings without a window on a quiet side', fontsize=8.5, va='bottom')
elif WHICH == 'figS3':
    t = pd.read_csv(PM + '/uk_model_nights.csv'); t = t[t.case == 'base']; g = t.groupby('night')[['closed_meas', 'closed_model', 'open_meas', 'open_model']].mean()
    m = g.closed_meas - g.open_meas; c = g.closed_model - g.open_model; e = c - m; hot = g.closed_meas >= 28
    st = dict(n=len(g), bias=e.mean(), mae=e.abs().mean(), rmse=np.sqrt((e ** 2).mean()), r=np.corrcoef(m, c)[0, 1], meas=m.mean(), model=c.mean(), hot_meas=m[hot].mean(), hot_model=c[hot].mean(), nhot=int(hot.sum())); print({k: round(float(v), 3) for k, v in st.items()})
    fig = plt.figure(figsize=(3.5, 3.55)); a = fig.add_axes([.17, .135, .78, .76]); lim = (0, 5.2)
    a.plot(lim, lim, color='#999999', lw=.8, ls=(0, (4, 3)), zorder=1); a.scatter(m[~hot], c[~hot], s=22, c=BLUE, linewidths=0, zorder=3, label='Other nights'); a.scatter(m[hot], c[hot], s=26, c=ORA, marker='D', linewidths=0, zorder=3, label='Nights with indoor temperature\n≥28 °C in the closed-window house')
    a.set_xlim(lim); a.set_ylim(lim); a.set_aspect('equal'); a.set_xticks(range(6)); a.set_yticks(range(6)); a.set_xlabel('Measured temperature reduction (°C)'); a.set_ylabel('Simulated temperature reduction (°C)'); a.grid(color='#ececec', lw=.6); a.set_axisbelow(True)
    a.text(4.95, 4.72, 'Simulated = measured', fontsize=7.5, color='#666666', ha='right', va='top', rotation=45, rotation_mode='anchor')
    a.text(.04, .97, f"{st['n']} nights\nMean difference {st['bias']:+.1f} °C\nMean absolute error {st['mae']:.1f} °C\nRoot mean squared error {st['rmse']:.1f} °C\nCorrelation {st['r']:.2f}", transform=a.transAxes, va='top', fontsize=7.5, linespacing=1.35)
    a.legend(loc='lower right', handletextpad=.2, borderpad=.2, borderaxespad=.3)
elif WHICH == 'figS4':
    R = pd.DataFrame([dict(cut=0, night=0, hourly=18.7, bed=0), dict(cut=1, night=16.5, hourly=28.2, bed=0), dict(cut=2, night=29.8, hourly=38.5, bed=1.8), dict(cut=3, night=40.8, hourly=48.8, bed=17.7), dict(cut=5, night=58.7, hourly=65.5, bed=41.8), dict(cut=10, night=92.0, hourly=93.9, bed=81.1)])
    s = pd.read_csv(PM + '/room_cut_summary.csv'); s = s[(s.city == 'lyon') & (s['var'] == 'f0.05') & (s.group == 'affected')].set_index('sc').rec_temp
    th = pd.read_csv(PM + '/recovery_threshold_lyon.csv'); th = th[(th.threshold == 50) & (th.group == 'redefined')].iloc[0]
    for k, v in (('b3', R.bed[3]), ('b5', R.bed[4]), ('h0', R.hourly[0]), ('h3', R.hourly[3]), ('h5', R.hourly[4])): assert abs(s[k] - v) < .06, (k, s[k], v)   # check of the values in the text against the tables
    for k, i in (('rec1', 1), ('rec3', 3), ('rec5', 4), ('rec10', 5)): assert abs(th[k] - R.night[i]) < .06
    fig = plt.figure(figsize=(3.5, 2.9)); a = fig.add_axes([.15, .155, .52, .78])
    for k, col, ls, lw, mk, t in (('hourly', '#4a4a4a', (0, (4, 2.5)), 1.3, 's', 'Hourly window\ncontrol'), ('night', BLUE, '-', 1.8, 'o', 'Control based on\nmean nighttime noise'), ('bed', ORA, '-', 1.8, 'D', 'Fixed window\nposition from\nbedtime')):
        a.plot(R.cut, R[k], color=col, ls=ls, lw=lw, marker=mk, ms=4.5, mec=col, mfc=col, zorder=3); a.text(10.4, R[k].iloc[-1] + {'hourly': 7.5, 'night': -4.5, 'bed': -13}[k], t, color=col, fontsize=7.5, va='center', ha='left', linespacing=1.15)
    a.set_xlim(-.3, 10.3); a.set_ylim(0, 100); a.set_xticks([0, 1, 2, 3, 5, 10]); a.set_yticks([0, 25, 50, 75, 100]); a.set_xlabel('Reduction of nighttime noise (dB)'); a.set_ylabel('Fraction of lost cooling recovered (%)'); a.grid(axis='y', color='#ececec', lw=.6); a.set_axisbelow(True)
else:
    fig = plt.figure(figsize=(7.2, 4.5)); a = fig.add_axes([0, 0, 1, 1]); a.set_xlim(0, 100); a.set_ylim(0, 62); a.set_axis_off()
    SEL = ('#e6eefb', BLUE); VER = ('#f1f1ee', '#8a8a86'); B = {}
    def box(k, x, y, w, t, st, h=6.2): a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.1', fc=st[0], ec=st[1], lw=.9, zorder=2)); a.text(x + w / 2, y + h / 2, t, ha='center', va='center', fontsize=7.5, color=INK, linespacing=1.2, zorder=3); B[k] = (x, y, w, h)
    def arr(p, q, sx=.5, ex=.5, col='#666666'):
        (x0, y0, w0, h0), (x1, y1, w1, h1) = B[p], B[q]; a.annotate('', xy=(x1 + w1 * ex, y1 + h1), xytext=(x0 + w0 * sx, y0), arrowprops=dict(arrowstyle='-|>', lw=.8, color=col, mutation_scale=7, shrinkA=0, shrinkB=1), zorder=1)
    a.text(2, 59.2, 'Information used to select roads (no dwelling-level window records)', fontsize=8.5, color=BLUE, va='center'); a.text(60, 59.2, 'Information used to evaluate intervention effects', fontsize=8.5, color='#555555', va='center')
    box('bld', 2, 50, 24, 'Building geometry and\nregistered dwelling counts', SEL); box('road', 29, 50, 25, 'Road network, traffic volumes,\npublic noise maps', SEL); box('win', 60, 50, 38, 'Window area by orientation for each dwelling\n(energy performance certificates)', VER)
    box('eq', 2, 38, 24, 'Equal allocation of dwellings\nacross façade orientations', SEL); box('con', 29, 38, 25, 'Contribution of each road\nsegment to façade noise', SEL); box('dw', 60, 38, 26, 'Noise at the windows\nof each dwelling', VER)
    box('sel', 7, 26, 39, 'Selection of roads to treat\n(contribution to façades from 50 dB to below 55 dB)', SEL); box('nq', 68, 26, 26, 'Dwellings without a window\non a quiet side', VER)
    box('aft', 33, 14, 32, 'Noise at the windows of each dwelling\nbefore and after treatment', VER)
    box('rq', 2, 2, 23, 'Dwellings that gain access\nto a quiet window', VER); box('beh', 28, 2, 30, 'Survey-based window opening\n(open-window noise exposure)', VER); box('th', 67, 2, 31, 'Indoor temperature simulation\n(passive cooling, degree-hours)', VER)
    for p, q, sx, ex in (('bld', 'eq', .5, .5), ('road', 'con', .5, .5), ('win', 'dw', .5, .5), ('road', 'dw', .9, .12), ('eq', 'sel', .5, .25), ('con', 'sel', .45, .75), ('dw', 'nq', .7, .5), ('sel', 'aft', .7, .3), ('dw', 'aft', .25, .8), ('aft', 'rq', .15, .6), ('aft', 'beh', .5, .55), ('aft', 'th', .85, .35), ('bld', 'con', .85, .12), ('con', 'aft', .85, .45)): arr(p, q, sx, ex, BLUE if p in ('bld', 'road', 'eq', 'con') and q in ('eq', 'con', 'sel') else '#777777')
    a.annotate('', xy=(67, 5.1), xytext=(58, 5.1), arrowprops=dict(arrowstyle='-|>', lw=.8, color='#777777', mutation_scale=7, shrinkA=0, shrinkB=0), zorder=1)
fig.savefig(OUT)
