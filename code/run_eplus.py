"""Run the EnergyPlus input files in idf/ (made by make_cases.py) and compare them with the room temperature calculation (model_results.csv). Python standard library only.
usage (in the folder that contains idf/):  python run_eplus.py            finds EnergyPlus automatically
                                           python run_eplus.py "C:\\EnergyPlusV25-1-0\\energyplus.exe"   gives its location
                                           python run_eplus.py --test     runs two files only, to check the input files
Output: comparison.csv (by dwelling), nights.csv (by night), summary.txt, errors.txt (warnings and errors of EnergyPlus).
Nights are 23:00-07:00 local time (21:00-05:00 UTC); the heatwave is from 12:00 on June 17 to 12:00 on July 3, local time. All times are kept in UTC."""
import sys, os, re, csv, glob, shutil, subprocess, statistics as st
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

HERE = os.path.dirname(os.path.abspath(__file__))
args = [a for a in sys.argv[1:] if not a.startswith('--')]
TEST = '--test' in sys.argv


def find_exe():
    if args:
        return os.path.abspath(args[0])
    exe = shutil.which('energyplus')
    if exe:
        return exe
    c = sorted(glob.glob(r'C:\EnergyPlusV*\energyplus.exe') + glob.glob('/usr/local/EnergyPlus*/energyplus') + glob.glob('/Applications/EnergyPlus*/energyplus'))
    if c:
        return c[-1]
    sys.exit('EnergyPlus was not found. Give the location of energyplus.exe as an argument.')


EXE = find_exe()
v = subprocess.run([EXE, '--version'], capture_output=True, text=True).stdout
m = re.search(r'Version (\d+)\.(\d+)', v)
VER = f'{m.group(1)}.{m.group(2)}' if m else None
print('EnergyPlus:', EXE, '| version', VER)
OUT = os.path.join(HERE, 'out2')
os.makedirs(OUT, exist_ok=True)
EPW = os.path.join(HERE, 'lyon_2026.epw')


def run(idf):
    name = os.path.splitext(os.path.basename(idf))[0]
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    res = os.path.join(d, 'eplusout.csv')
    if os.path.exists(res) and os.path.getsize(res) > 1000:
        return name
    txt = open(idf, encoding='utf-8').read()
    if VER:
        txt = re.sub(r'^Version,[^;]*;', f'Version,{VER};', txt, count=1)
    f = os.path.join(d, 'in.idf')
    open(f, 'w', encoding='utf-8').write(txt)
    subprocess.run([EXE, '-w', EPW, '-d', d, '-r', f], capture_output=True, text=True, cwd=d)   # one folder per run, so that temporary files do not collide
    return name


NIGHTS = []


def night_means(name, vol=1.0):
    """Returns (mean room temperature on heatwave nights, mean on June-August nights, air changes through the window on heatwave nights), or None if the run failed"""
    p = os.path.join(OUT, name, 'eplusout.csv')
    if not os.path.exists(p):
        return None
    with open(p, newline='') as fh:
        r = csv.reader(fh)
        head = next(r)
        it = [i for i, h in enumerate(head) if 'Zone Mean Air Temperature' in h]
        iv = [i for i, h in enumerate(head) if 'Ventilation Mass Flow Rate' in h][:1]
        io = [i for i, h in enumerate(head) if 'Outdoor Air Drybulb' in h][:1]
        W = {}
        if not it:
            return None
        hw, su, ach = [], [], []
        for row in r:
            mo, da, hh, mi = map(int, re.match(r'\s*(\d+)/(\d+)\s+(\d+):(\d+)', row[0]).groups())
            u = datetime(2026, mo, da) + timedelta(hours=hh, minutes=mi) - timedelta(minutes=5)   # middle of the interval, UTC
            t = u + timedelta(hours=2)   # local time
            q = u - timedelta(hours=12)   # grouped by night (divided at noon UTC)
            m = (q.hour + 12) * 60 + q.minute   # minutes from 00:00 of the day on which the night begins
            for lab, a, b, k in (('t23', 1230, 1290, it), ('t7', 1710, 1770, it), ('out', 1260, 1740, io)):
                if k and a <= m <= b:
                    W.setdefault((q.date().isoformat(), lab), []).append(float(row[k[0]]))
            if not (t.hour >= 23 or t.hour < 7):
                continue
            x = float(row[it[0]])
            if datetime(2026, 6, 1) <= t < datetime(2026, 9, 1):
                su.append(x)
            if datetime(2026, 6, 17, 12) <= t < datetime(2026, 7, 3, 12):
                hw.append(x)
                if iv:
                    ach.append(float(row[iv[0]]) / 1.15 * 3600 / vol)
    for d in sorted({d for d, _ in W}):
        if d >= '2026-06-01' and all((d, l) in W for l in ('t23', 't7', 'out')):
            NIGHTS.append([name[4:], name[:3], d] + [round(st.mean(W[d, l]), 3) for l in ('t23', 't7', 'out')])
    return (st.mean(hw), st.mean(su), st.mean(ach) if ach else float('nan')) if hw else None


idfs = sorted(glob.glob(os.path.join(HERE, 'idf', '*.idf')))
if TEST:
    idfs = [p for p in idfs if os.path.basename(p) in ('d00_open005.idf', 'd00_open005q.idf')]
with ThreadPoolExecutor(max_workers=max(1, (os.cpu_count() or 2) - 1)) as ex:
    names = list(ex.map(run, idfs))
err = []
for n in names:
    p = os.path.join(OUT, n, 'eplusout.err')
    if os.path.exists(p):
        L = open(p, encoding='utf-8', errors='replace').read().splitlines()
        bad = [x for x in L if ('** Severe' in x and 'readvars.audit' not in x) or '**  Fatal' in x or '** Fatal' in x]
        if bad or n == names[0]:
            err += [f'=== {n}'] + (L[:200] if n == names[0] else bad[:30])
    else:
        err += [f'=== {n}', 'no eplusout.err (EnergyPlus did not start)']
p = os.path.join(OUT, names[0], 'eplusout.rdd')
if os.path.exists(p):
    err += ['=== rdd'] + [x.strip() for x in open(p, encoding='utf-8', errors='replace') if 'Zone Ventilation' in x]
open(os.path.join(HERE, 'errors.txt'), 'w', encoding='utf-8').write('\n'.join(err))
if TEST:
    for n in names:
        r = night_means(n)
        print('test:', n, '->', r if r else 'failed; see errors.txt')
    sys.exit()

M = list(csv.DictReader(open(os.path.join(HERE, 'model_results.csv'), encoding='utf-8')))
CASES = ('shut005', 'open005', 'shut1', 'open1', 'shut005q', 'open005q', 'shut1q', 'open1q', 'shut0005', 'open0005', 'shut001', 'open001', 'shut002', 'open002')
rows = []
for d in M:
    r = {'case': d['case'], 'floor': d['floor'], 'windows': round(sum(float(d['win_' + q]) for q in 'NESW'), 2), 'sides': sum(float(d['win_' + q]) > 0 for q in 'NESW')}
    ok = True
    for c in CASES:
        e = night_means(f"{d['case']}_{c}", float(d['floor']) * 2.5)
        if e is None:
            ok = False
            break
        r[f'eplus_hw_{c}'], r[f'eplus_su_{c}'], r[f'eplus_ach_{c}'] = (round(x, 3) for x in e)
        r[f'model_hw_{c}'], r[f'model_su_{c}'] = round(float(d[f'model_hw_{c}']), 3), round(float(d[f'model_su_{c}']), 3)
    if ok:
        for k in ('005', '1', '005q', '1q', '0005', '001', '002'):
            for s in ('model', 'eplus'):
                r[f'{s}_loss{k}'] = round(r[f'{s}_hw_shut{k}'] - r[f'{s}_hw_open{k}'], 3)
        rows.append(r)
if not rows:
    sys.exit('No results could be read; see errors.txt.')
with open(os.path.join(HERE, 'comparison.csv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)


with open(os.path.join(HERE, 'nights.csv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh)
    w.writerow(['run', 'case', 'night', 't23', 't7', 'out'])
    w.writerows(NIGHTS)


def corr(a, b):
    ma, mb = st.mean(a), st.mean(b)
    sa = sum((x - ma) ** 2 for x in a) ** .5
    sb = sum((y - mb) ** 2 for y in b) ** .5
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb) if sa and sb else float('nan')


S = [f'EnergyPlus {VER}: {len(rows)} of {len(M)} dwellings. Mean room temperature at night (23:00-07:00), °C.', '', 'item | room temperature calculation | EnergyPlus | mean difference | correlation between dwellings']
col = lambda k: [r[k] for r in rows]
for lab, a, b in [('heatwave nights, closed (opening 5%)', 'model_hw_shut005', 'eplus_hw_shut005'), ('heatwave nights, open (opening 5%)', 'model_hw_open005', 'eplus_hw_open005'), ('heatwave nights, closed (opening 100%)', 'model_hw_shut1', 'eplus_hw_shut1'), ('heatwave nights, open (opening 100%)', 'model_hw_open1', 'eplus_hw_open1'),
                  ('cooling lost with the window closed (opening 5%)', 'model_loss005', 'eplus_loss005'), ('cooling lost with the window closed (opening 100%)', 'model_loss1', 'eplus_loss1'), ('cooling lost with the window closed (opening 5%, same air flow)', 'model_loss005q', 'eplus_loss005q'), ('cooling lost with the window closed (opening 100%, same air flow)', 'model_loss1q', 'eplus_loss1q'), ('heatwave nights, open (opening 5%, same air flow)', 'model_hw_open005q', 'eplus_hw_open005q'), ('heatwave nights, open (opening 100%, same air flow)', 'model_hw_open1q', 'eplus_hw_open1q'), ('cooling lost with the window closed (opening 0.5%)', 'model_loss0005', 'eplus_loss0005'), ('cooling lost with the window closed (opening 1%)', 'model_loss001', 'eplus_loss001'), ('cooling lost with the window closed (opening 2%)', 'model_loss002', 'eplus_loss002'), ('June-August nights, closed (opening 5%)', 'model_su_shut005', 'eplus_su_shut005'), ('June-August nights, open (opening 5%)', 'model_su_open005', 'eplus_su_open005')]:
    x, y = col(a), col(b)
    S.append(f'{lab} | {st.mean(x):.2f} | {st.mean(y):.2f} | {st.mean(y) - st.mean(x):+.2f} | {corr(x, y):.2f}')
S += ['', 'Air changes through the window in EnergyPlus (heatwave nights, per hour): ' + ', '.join(f"{c} {st.mean(col('eplus_ach_' + c)):.2f}" for c in CASES)]
open(os.path.join(HERE, 'summary.txt'), 'w', encoding='utf-8').write('\n'.join(S) + '\n')
print('\n'.join(S))
