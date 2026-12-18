"""P2 -- re-check, with the controlled root count (count_controlled.py), the stability statements
that rely on root counts outside Section 5.2 (Figures 5, 6, 8 and the Monte Carlo samples of
Section 6.2), and collect the ranges of the truncation frequency W, the Lipschitz constant L and
the evaluation-error estimate eta over all these parameter sets.
Monte Carlo: numpy default_rng with seeds 0, 1, 2 (same sampling as verif_char.py; these seeds reproduce the ranges of Section 6.2).
Run:  python3 verif_counts_sec6.py   (4 processes, ~2 min)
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
from scipy.optimize import brentq
from model import Model
from sens import R0_of, prop7
from count_controlled import count_rhp_controlled

KEYS = ('count', 'W', 'L', 'delta_eval', 'sampling_ok', 'm_low', 'min_absD')


def cc(args):
    R0, al, be, rho, kw = args
    r = count_rhp_controlled(Model(R0, al, be, rho, nGL=200, **kw))
    return {k: r[k] for k in KEYS}


def mc_sets(seed):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(1500):
        R0 = np.exp(rng.uniform(np.log(1.02), np.log(40)))
        al, be, rho = rng.uniform(0, 6), rng.uniform(0, 6), rng.uniform(0, 60)
        out.append((R0, al, be, rho, {}))
    return out


def curve_sets(al, be, rho, R0):
    b = R0 * Model(R0, al, be, rho).bA
    sets = [(R0, al, be, rho, dict(ms=x)) for x in np.linspace(0.5, 12, 200)]
    for x in np.linspace(0, 0.3 + np.log(R0) / 0.3, 200):
        r = R0_of(x, 0.7, b)
        if r > 1.0001:
            sets.append((r, al, be, rho, dict(mj=x)))
    mamax = brentq(lambda x: R0_of(0.3, x, b) - 1, 0.71, 60)
    for x in np.linspace(0.005, mamax, 200):
        r = R0_of(0.3, x, b)
        if r > 1.0001:
            sets.append((r, al, be, rho, dict(ma=x)))
    return sets


if __name__ == '__main__':
    groups = {}
    groups['fig5'] = [(1.3, al, be, rho, dict(ms=x)) for (al, be, rho) in [(1, 2, 3), (2, 3, 1), (1, 5, 2), (1, 5, 4)]
                      for x in np.linspace(0.5, 12, 200)]
    groups['fig6'] = curve_sets(1, 2, 3, 1.3)
    groups['fig8'] = curve_sets(1, 1, 20, 4.0)
    for s in [0, 1, 2]:
        groups[f'mc{s}'] = mc_sets(s)
    out = {}
    with Pool(4) as pool:
        for g, sets in groups.items():
            res = pool.map(cc, sets, chunksize=20)
            out[g] = res
            cnts = [r['count'] for r in res]
            print(g, 'n=%d' % len(res), 'unstable=%d' % sum(c > 0 for c in cnts),
                  'all certified=%s' % all(r['sampling_ok'] for r in res),
                  'W in [%.0f, %.0f], L in [%.2f, %.2f], eta max %.1e, min lower bound |Delta| %.1e' % (
                      min(r['W'] for r in res), max(r['W'] for r in res), min(r['L'] for r in res),
                      max(r['L'] for r in res), max(r['delta_eval'] for r in res),
                      min(r['m_low'] for r in res)), flush=True)
            if g.startswith('mc'):
                st = [(st_, r) for st_, r in zip(groups[g], res) if r['count'] == 0]
                d = [prop7(a, b, c, R0) for (R0, a, b, c, _), r in st]
                print('   stable %d, Hydra mu_s %d, mu_a %d, mu_j %d, min R0 with Hydra mu_a %.2f' % (
                    len(st), sum(x[0] > 0 for x in d), sum(x[2] > 0 for x in d), sum(x[1] > 0 for x in d),
                    min(s_[0] for (s_, r), x in zip(st, d) if x[2] > 0)), flush=True)
    json.dump({g: [{k: v for k, v in r.items()} for r in res] for g, res in out.items()},
              open(HERE / 'out_verif_counts_sec6.json', 'w'))
