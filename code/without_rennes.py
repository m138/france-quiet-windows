"""Main results with and without Rennes (Table S23), from the result files. usage: without_rennes.py RESULTS_DIR out.csv"""
import sys, pandas as pd
R, OUT = sys.argv[1:3]; rd = lambda f: pd.read_csv(f'{R}/{f}.csv'); C = ['lille', 'strasbourg', 'rennes', 'lyon', 'toulouse', 'marseille']; o = []
def add(name, s, dec=1): o.append(dict(measure=name, mean_of_six=round(s[C].mean() + 1e-9, dec), mean_of_five_without_rennes=round(s[[c for c in C if c != 'rennes']].mean() + 1e-9, dec)))
d = rd('decomposition').set_index('city'); add('dwellings without a window on a quiet side, %', d.noquiet); add('  building has a quiet façade, %', d.noquiet_bldg_quiet); add('  every façade of the building is noisy, %', d.noquiet_bldg_none)
n = rd('noise_cut'); n = n[(n['map'] == '5 dB bands')].set_index('city'); add('dwellings without a window on a quiet side after 5 dB, %', n.cut5); add('same after 10 dB, %', n.cut10)
c = rd('comfort_noise'); add('without a window on a quiet side among dwellings rated good, %', c[c.group == 'bon'].set_index('city').all50)
b = rd('behaviour_measured'); b = b[b.group == 'affected']
s = b[b.model == 'step'].set_index('city'); w = b[b.model == 'measured_c'].set_index('city')
add('fraction of lost cooling recovered with 5 dB (mean of cities), %', s.regain5, 0)
add('reduction in indoor temperature with 5 dB, only quiet windows opened, °C', s.gain5, 2); add('same, survey-based window opening, °C', w.gain5, 2)
q = rd('window_states'); q = q[q.group == 'all']
for k, lab in (('B', 'dwellings with open-window noise exposure'), ('A', 'dwellings where occupants sleep with only quiet windows open')):
    for cut in (0, 5): add(f'{lab}, ' + ('baseline' if cut == 0 else 'after 5 dB') + ', %', q[q.cut == cut].set_index('city')[k])
pd.DataFrame(o).to_csv(OUT, index=False); print(pd.DataFrame(o).to_string(index=False))
