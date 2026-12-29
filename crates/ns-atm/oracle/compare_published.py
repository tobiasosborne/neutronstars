"""Residuals of ns-atm spectra and temperature profiles against digitised published curves.

usage: python3 -I crates/ns-atm/oracle/compare_published.py [substring ...] [-- extra atm-model args]
Needs target/release/atm-model; NS_ATM_CACHE makes repeats fast. The curves are verification targets
(tests/data/published, made by oracle/digitise/extract.py); nothing here feeds a model.
"""
import math, os, statistics, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'tests', 'data', 'published')
HL, VA, SU, HE = ('ho_lai_2003_atmospheres_vacuum', 'van_adelsberg_lai_2006_magnetic_atm',
                  'suleimanov_potekhin_werner_2009_mag_atm', 'heinke_2006_nsatmos')
NV, NC, PC, MC = 'vac=0 conv=none', 'vac=1 conv=none', 'vac=1 conv=partial', 'vac=1 conv=complete'
g24, g143 = 'g=2.4e14', f'g={10**14.3:.6e}'
# file -> model, factor to F_E
CASES = {}
for k, m in (('nv', NV), ('nc', NC), ('mc', MC)):
    CASES[f'{HL}_fig11_B1e14_{k}'] = (f'b=1e14 teff=5e6 {g24} {m}', 1)
    CASES[f'{HL}_fig9_B1e14_T_{k}'] = (f'b=1e14 teff=5e6 {g24} {m}', 'rho')
for k, m in (('nv', NV), ('noconv', NC), ('partial', PC), ('complete', MC)):
    CASES[f'{VA}_fig6_B1e14_T1e6_{k}'] = (f'b=1e14 teff=1e6 {g24} {m}', 1)
    CASES[f'{VA}_fig8_B1e14_T5e6_{k}'] = (f'b=1e14 teff=5e6 {g24} {m}', 1)
    CASES[f'{VA}_fig4_B1e14_T1e6_Tprof_{k}'] = (f'b=1e14 teff=1e6 {g24} {m}', 'tau')
    CASES[f'{VA}_fig5_B1e14_T5e6_Tprof_{k}'] = (f'b=1e14 teff=5e6 {g24} {m}', 'tau')
for k, m in (('nv', NV), ('partial', PC)):
    CASES[f'{VA}_fig9_B4e13_T1e6_{k}'] = (f'b=4e13 teff=1e6 {g24} {m}', 1)
CASES[f'{SU}_fig7_B1e14_semiinf_nv'] = (f'b=1e14 teff=1e6 {g143} {NV}', 4 * math.pi)
CASES[f'{SU}_fig5_B0'] = (f'b=0 teff=5e6 {g143} {NV}', 4 * math.pi)
CASES[f'{SU}_fig5_B0_Tprof'] = (f'b=0 teff=5e6 {g143} {NV}', 'm')
for t in ('5.9', '6.2', '6.4'):
    CASES[f'{HE}_figB2a_logT{t}'] = (f'b=0 teff={10**float(t):.6e} g={10**14.4:.6e} {NV}', 'heinke')

def read(f):
    rows = [l.split(',') for l in open(os.path.join(DATA, f + '.csv')) if l[0] != '#']
    return [(float(a), float(b)) for a, b in rows[1:]]

KEV_H = 1.602176634e-9 / 6.62607015e-27
def run(args):
    f, extra = args
    model, kind = CASES[f]
    d = read(f)
    teff = float([w for w in model.split() if w.startswith('teff')][0][5:])
    cmd = ['target/release/atm-model'] + model.split() + extra
    with tempfile.NamedTemporaryFile('w', suffix='.txt') as t:
        if kind in ('rho', 'tau', 'm'):
            cmd.append('prof=1')
        else:
            e = [x * teff / KEV_H if kind == 'heinke' else x for x, _ in d]
            t.write('\n'.join(map(repr, e))); t.flush()
            cmd.append('flux=' + t.name)
        r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        return f, None, r.stderr[-300:].replace('\n', ' | ')
    if kind in ('rho', 'tau', 'm'):
        p = [tuple(map(float, l.split())) for l in r.stdout.splitlines() if l and l[0].isdigit()]
        x = [{'rho': c[2], 'tau': 0.4 * c[0], 'm': c[0]}[kind] for c in p]
        mine = []
        for q, _ in d:
            j = next((i for i in range(1, len(x)) if x[i] >= q), None)
            if j is None or q < x[0]:
                mine.append(None); continue
            s = math.log(q / x[j-1]) / math.log(x[j] / x[j-1])
            mine.append(math.exp((1 - s) * math.log(p[j-1][1]) + s * math.log(p[j][1])))
        # profiles come in K or in 10^6 K
        u = 1e6 if statistics.median(y for _, y in d) < 1e4 else 1
        res = [(q, math.log10(m / (y * u))) for (q, y), m in zip(d, mine) if m]
    else:
        fl = [float(l.split()[2]) for l in r.stdout.splitlines() if l.startswith('F ')]
        res = []
        for (q, y), m in zip(d, fl):
            if kind == 'heinke':  # F_nu/(nu T^2)
                res.append((q, math.log10(m / KEV_H / (q * teff) / teff**2 / y)))
            else:
                res.append((q, math.log10(m / (kind * y))))
    return f, res, r.stdout.splitlines()[0]

def main():
    a = sys.argv[1:]
    extra = a[a.index('--') + 1:] if '--' in a else []
    pat = a[:a.index('--')] if '--' in a else a
    todo = [f for f in CASES if not pat or any(p in f for p in pat)]
    with ThreadPoolExecutor(int(os.environ.get('JOBS', '2'))) as ex:
        for f, res, label in ex.map(run, [(f, extra) for f in todo]):
            if res is None:
                print(f'{f}: FAILED {label}', flush=True); continue
            v = [r for _, r in res]
            med = statistics.median(v)
            rms = math.sqrt(sum(r * r for r in v) / len(v))
            print(f'{f}\n   {label[2:]}\n   log10(ours/theirs), {len(v)} points: median {med:+.4f} rms {rms:.4f} max {max(v, key=abs):+.4f} dex')
            k = max(1, len(res) // 12)
            print('   ' + ' '.join(f'{x:.3g}:{r:+.3f}' for x, r in res[::k]), flush=True)
main()
