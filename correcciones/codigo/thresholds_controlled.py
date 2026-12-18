"""P2 -- re-computation of the stability thresholds of Section 5 with the controlled root
count of count_controlled.py (Referee 2, Major 2), and comparison with the values of the
submitted version (thresholds.json, thr_vs_mus.json in the repository root).

  * Figure 1: R0^c(rho) for alpha in {1,3,5} at the rho values of thresholds.json, and rho_min.
  * Figure 3: R0^c(mu_s) for rho in {10,20,40} at the mu_s values of thr_vs_mus.json.
  * Thresholds quoted in the text (Sections 5.2 and 6).
For each threshold we also scan the count on 40 log-spaced values of R0 in (1,60] (zero below
R0^c and positive above it?).  Every count is certified by count_controlled.py (it raises an error
otherwise); for each threshold the ranges of Omega, L, eta and of the lower bound of |Delta| over
all the counts made (bisection and grid) are stored in out_thresholds_controlled.json ('stats').
Bisection on the count, relative tolerance 2e-4, as in the submitted version.  Deterministic.
Run:  python3 thresholds_controlled.py   (4 processes, ~5 min)
"""
import sys, json, os
os.environ.setdefault('OMP_NUM_THREADS', '1')
from pathlib import Path
HERE = Path(__file__).resolve().parent          # correcciones/codigo
ROOT = HERE.parents[1]                          # repository root (original modules and data)
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import numpy as np
from multiprocessing import Pool
from model import Model
from count_controlled import count_rhp_controlled

GRID = np.geomspace(1.0001, 60, 40)


class Stats:
    """ranges of Omega (W), L, eta and of the lower bound m_low of |Delta| over all counts made"""
    def __init__(self):
        self.d = dict(W=[np.inf, -np.inf], L=[np.inf, -np.inf], eta_max=0.0, m_low_min=np.inf, n=0)

    def add(self, r):
        d = self.d
        d['W'] = [min(d['W'][0], r['W']), max(d['W'][1], r['W'])]
        d['L'] = [min(d['L'][0], r['L']), max(d['L'][1], r['L'])]
        d['eta_max'] = max(d['eta_max'], r['delta_eval'])
        d['m_low_min'] = min(d['m_low_min'], r['m_low'])
        d['n'] += 1


def cc(R0, al, be, rho, st=None, **kw):
    """controlled count (raises RuntimeError if it cannot be certified)"""
    r = count_rhp_controlled(Model(R0, al, be, rho, nGL=200, **kw))
    if st is not None:
        st.add(r)
    return r


def thr(al, be, rho, st, hi=60.0, tol=2e-4, **kw):
    if cc(hi, al, be, rho, st, **kw)['count'] == 0:
        return None
    lo = 1.0001
    if cc(lo, al, be, rho, st, **kw)['count'] > 0:
        return lo
    while hi - lo > tol * hi:
        mid = np.sqrt(lo * hi)
        if cc(mid, al, be, rho, st, **kw)['count'] > 0:
            hi = mid
        else:
            lo = mid
    return hi


def job(task):
    kind, al, be, rho, kw, old = task
    st = Stats()
    Rc = thr(al, be, rho, st, **kw)
    counts = [cc(R, al, be, rho, st, **kw)['count'] for R in GRID]
    if Rc is None:
        mono = all(c == 0 for c in counts)
    else:
        # grid points inside the final bisection interval [Rc(1-tol), Rc] are not informative
        mono = all((c == 0) == (R < Rc) for c, R in zip(counts, GRID) if not (Rc * (1 - 2e-4) <= R <= Rc))
    im = None
    if Rc is not None:
        M = Model(min(Rc * 1.0005, 60), al, be, rho, **kw)
        r = [z for z in M.leading_root() if z.real > -0.05]
        im = float(abs(r[0].imag)) if r else None
    return dict(kind=kind, al=al, be=be, rho=rho, kw=kw, Rc=Rc, Rc_old=old, Im=im, monotone=mono,
                counts=counts, stats=st.d)


def rho_min(al, R0=60.0):
    lo, hi = 1.0, 200.0
    while hi - lo > 1e-3:
        mid = 0.5 * (lo + hi)
        if cc(R0, al, 1, mid)['count'] > 0:
            hi = mid
        else:
            lo = mid
    return hi


if __name__ == '__main__':
    tasks = []
    tj = json.load(open(ROOT / 'thresholds.json'))
    for a in ['1', '3', '5']:
        for rho, Rc, im in tj[a]['rows']:
            tasks.append(('fig1', int(a), 1, rho, {}, Rc))
        # just below rho_min: no instability for R0<=60 expected
        tasks.append(('fig1_below', int(a), 1, 0.99 * tj[a]['rho_min'], {}, None))
    mj = json.load(open(ROOT / 'thr_vs_mus.json'))
    for rho in ['10', '20', '40']:
        for ms, Rc in mj[rho]:
            tasks.append(('fig3', 1, 1, float(rho), dict(ms=ms), Rc))
    tasks += [('text', 1, 1, 20, {}, 4.996737808504761), ('text', 1, 1, 20, dict(ad=1.5), 6.72),
              ('text', 0, 0, 1, {}, 2.43), ('text', 0, 1, 0, {}, 11.37),
              ('text', 0.0, 1, 1, {}, 13.45), ('text', 0.05, 1, 1, {}, 18.61)]
    with Pool(4) as pool:
        res = pool.map(job, tasks, chunksize=1)
        rmins = pool.map(rho_min, [1, 3, 5])
    out = dict(rows=res, rho_min=dict(zip(['1', '3', '5'], rmins)),
               rho_min_old={a: tj[a]['rho_min'] for a in tj})
    json.dump(out, open(HERE / 'out_thresholds_controlled.json', 'w'), indent=1)
    d = [abs(r['Rc'] / r['Rc_old'] - 1) for r in res if r['Rc'] and r['Rc_old']]
    nn = [(r['kind'], r['al'], r['rho'], r['kw'], r['Rc'], r['Rc_old']) for r in res if (r['Rc'] is None) != (r['Rc_old'] is None)]
    print('thresholds compared:', len(d), ' max rel. difference:', max(d))
    print('existence mismatches:', nn)
    print('non-monotone count in R0:', [(r['kind'], r['al'], r['rho'], r['kw']) for r in res if not r['monotone']])
    print('all counts certified (sampling criterion eq:sampling, integer raw count): yes, %d counts'
          % sum(r['stats']['n'] for r in res))
    print('Omega in [%.1f, %.1f], L in [%.3f, %.3f], eta max %.1e, min lower bound of |Delta| %.1e' % (
        min(r['stats']['W'][0] for r in res), max(r['stats']['W'][1] for r in res),
        min(r['stats']['L'][0] for r in res), max(r['stats']['L'][1] for r in res),
        max(r['stats']['eta_max'] for r in res), min(r['stats']['m_low_min'] for r in res)))
    ims = [r['Im'] for r in res if r['kind'] == 'fig1' and r['Im']]
    print('Im range at Figure 1 thresholds: [%.2f, %.2f]' % (min(ims), max(ims)))
    print('rho_min new', out['rho_min'], 'old', out['rho_min_old'])
    for r in res:
        if r['kind'] == 'text':
            print('text', r['al'], r['be'], r['rho'], r['kw'], 'Rc=', r['Rc'], 'old', r['Rc_old'], 'Im', r['Im'])
