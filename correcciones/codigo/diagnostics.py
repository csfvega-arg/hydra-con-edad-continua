"""Diagnostics that back statements of Sections 5.1 and 6 of the revised manuscript
(internal review, items B3/A2):

 (a) Section 6.2, juvenile Hydra effect for R0 > 60: controlled root counts (count_controlled.py)
     for alpha in {0, 0.05} (beta = rho = 1; unstable expected) and alpha = 0.3 (stable expected),
     on log-spaced values of R0 up to 5000.
 (b) Ranges of the truncation frequency Omega, of the Lipschitz constant L, of the a posteriori
     evaluation-error estimate eta and of the lower bound of |Delta| on the samples, over ALL the
     controlled counts of the paper: out_thresholds_controlled.json (Figures 1, 3, thresholds in
     the text), out_verif_counts_sec6.json (Figures 5, 6, 8, Monte Carlo), out_timing_vs_weight.json
     (Table 2) and the counts of (a).  Run those three scripts first.
 (c) Quadrature of I_S used in the counts (Gauss-Legendre after s = u^3, nGL = max(300, 3*Omega*T+150))
     versus the hypergeometric expression (eq:IS) evaluated with mpmath (30 digits), for every
     mu_s of Figure 3 (a_dag = 0.9) and for a_dag in {0.75, 1.2, 1.5} (mu_s = 4.1), at lambda = i omega,
     0 < omega <= Omega, for 12 truncation frequencies Omega from 5 to 400 (> largest Omega used).
 (d) Proposition 6.4 (formulas of sens.prop7) versus centred finite differences (sens.fd_all) on 30
     random parameter sets (numpy default_rng, seed 0).
Output: out_diagnostics.json (and the printed summary, saved as out_diagnostics.txt).
Run:  python3 diagnostics.py > out_diagnostics.txt   (4 processes, under a minute after the three scripts above)
"""
import sys, json, os
os.environ.setdefault('OMP_NUM_THREADS', '1')
from pathlib import Path
HERE = Path(__file__).resolve().parent          # correcciones/codigo
ROOT = HERE.parents[1]                          # repository root (original modules and data)
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import numpy as np
import mpmath
from multiprocessing import Pool
from model import Model
from sens import prop7, fd_all
from count_controlled import count_rhp_controlled, phi_tail, _delta

KEYS = ('count', 'W', 'L', 'delta_eval', 'm_low')


def cc(args):
    R0, al = args
    r = count_rhp_controlled(Model(R0, al, 1, 1, nGL=200))
    return dict(R0=R0, al=al, **{k: r[k] for k in KEYS})


def is_check(args):
    """max |I_S(GL) - I_S(1F1)| for one (mu_s, a_dag) and the given truncation frequencies"""
    ms, ad, Omegas = args
    M = Model(2.0, 1, 1, 20, ms=ms, ad=ad)
    T = ad - M.a2
    mpmath.mp.dps = 30
    err = 0.0
    for Om in Omegas:
        nGL = int(max(300, 3 * Om * T + 150))
        from scipy.special import roots_legendre
        x, wq = roots_legendre(nGL)
        u = 0.5 * (x + 1)
        M.gl_s, M.gl_w = u ** 3, 0.5 * wq * 3 * u ** 2
        for w in np.linspace(0.0, Om, 41)[1:]:
            lam = 1j * w
            ex = complex(T / (ms + 1) * mpmath.exp(-lam * ad) * mpmath.hyp1f1(ms + 1, ms + 2, lam * T))
            err = max(err, abs(M.IS(lam)[0] - ex))
    return ms, ad, err


def stats(rows):
    return dict(W=[min(r['W'] for r in rows), max(r['W'] for r in rows)],
                L=[min(r['L'] for r in rows), max(r['L'] for r in rows)],
                eta_max=max(r['delta_eval'] for r in rows), m_low_min=min(r['m_low'] for r in rows), n=len(rows))


if __name__ == '__main__':
    out = {}
    pool = Pool(4)
    # (a) juvenile Hydra, R0 > 60
    grids = {0.0: np.geomspace(42.25, 5000, 14), 0.05: np.geomspace(61.55, 5000, 14), 0.3: np.geomspace(906.5, 5000, 14)}
    res_a = pool.map(cc, [(R, a) for a, g in grids.items() for R in g])
    out['a_juvenile_hydra'] = res_a
    for a in grids:
        c = [r['count'] for r in res_a if r['al'] == a]
        print('(a) alpha=%.2f, beta=rho=1, R0 in [%.2f, 5000] (14 points): counts %s' % (a, grids[a][0], sorted(set(c))))
    # (b) ranges over all controlled counts
    th = json.load(open(HERE / 'out_thresholds_controlled.json'))['rows']
    s6 = json.load(open(HERE / 'out_verif_counts_sec6.json'))
    tw = json.load(open(HERE / 'out_timing_vs_weight.json'))
    parts = {'thresholds (Figs 1, 3, text)': [r['stats'] for r in th],
             'Table 2 (timing_vs_weight)': [r['stats'] for r in tw]}
    rows6 = [r for g in s6.values() for r in g]
    parts['Figs 5, 6, 8 and Monte Carlo'] = [dict(W=[r['W'], r['W']], L=[r['L'], r['L']], eta_max=r['delta_eval'],
                                                  m_low_min=r['m_low'], n=1) for r in rows6]
    parts['Section 6.2, R0 up to 5000'] = [stats(res_a)]
    rng_all = {}
    for name, st in parts.items():
        d = dict(W=[min(s['W'][0] for s in st), max(s['W'][1] for s in st)],
                 L=[min(s['L'][0] for s in st), max(s['L'][1] for s in st)],
                 eta_max=max(s['eta_max'] for s in st), m_low_min=min(s['m_low_min'] for s in st),
                 n=sum(s['n'] for s in st))
        rng_all[name] = d
        print('(b) %-30s n=%6d  Omega in [%.1f, %.1f]  L in [%.3f, %.3f]  eta max %.1e  min lower bound |Delta| %.1e'
              % (name, d['n'], *d['W'], *d['L'], d['eta_max'], d['m_low_min']))
    allr = list(rng_all.values())
    tot = dict(W=[min(d['W'][0] for d in allr), max(d['W'][1] for d in allr)],
               L=[min(d['L'][0] for d in allr), max(d['L'][1] for d in allr)],
               eta_max=max(d['eta_max'] for d in allr), m_low_min=min(d['m_low_min'] for d in allr))
    print('(b) ALL: Omega in [%.1f, %.1f], L in [%.3f, %.3f], eta max %.1e, min lower bound |Delta| %.1e'
          % (*tot['W'], *tot['L'], tot['eta_max'], tot['m_low_min']))
    out['b_ranges'] = dict(parts=rng_all, all=tot)
    # (c) I_S quadrature vs 1F1, for truncation frequencies up to 400 (> the largest used)
    Wmax = max(400.0, tot['W'][1])
    Omegas = list(np.geomspace(5, Wmax, 12))
    mus = sorted(set([x[0] for x in json.load(open(ROOT / 'thr_vs_mus.json'))['10']] + [4.1]))
    tasks = [(ms, 0.9, Omegas) for ms in mus] + [(4.1, ad, Omegas) for ad in (0.75, 1.2, 1.5)]
    res_c = pool.map(is_check, tasks)
    emax = max(r[2] for r in res_c)
    print('(c) I_S: Gauss-Legendre (s=u^3) vs mpmath 1F1, %d (mu_s, a_dag) pairs, Omega up to %.1f: max error %.1e'
          % (len(res_c), Wmax, emax))
    out['c_IS_vs_1F1'] = dict(max_error=emax, rows=res_c)
    # (d) Proposition 6.4 vs finite differences
    rng = np.random.default_rng(0)
    dmax = 0.0
    for _ in range(30):
        R0 = np.exp(rng.uniform(np.log(1.05), np.log(40)))
        al, be, rho = rng.uniform(0, 6), rng.uniform(0, 6), rng.uniform(0, 60)
        d_s, d_j, d_a, d_j2, _ = prop7(al, be, rho, R0)
        f_s, f_j, f_a = fd_all(al, be, rho, R0)
        dmax = max(dmax, abs(d_s - f_s), abs(d_j - f_j), abs(d_a - f_a), abs(d_j - d_j2))
    print('(d) Proposition 6.4 vs centred finite differences, 30 random sets: max |difference| %.1e' % dmax)
    out['d_prop64_fd'] = dmax
    pool.close()
    json.dump(out, open(HERE / 'out_diagnostics.json', 'w'), indent=1, default=float)
