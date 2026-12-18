"""Compute (and cache) every data set used in the figures of the revised manuscript."""
import json, os, sys, time
import numpy as np
from scipy.optimize import brentq
from model import Model
from pde import simulate, envelope_rate
from sens import prop7, Pstar, R0_of

OUT = os.path.dirname(os.path.abspath(__file__))   # the *.json data sets live in the repository root


def cnt(R0, al, be, rho, **kw):
    return Model(R0, al, be, rho, nGL=200, **kw).count_rhp(W=150, dw=0.02)[0]


def thr(al, be, rho, hi=60.0, tol=2e-4, **kw):
    if cnt(hi, al, be, rho, **kw) == 0:
        return None
    lo = 1.0001
    if cnt(lo, al, be, rho, **kw) > 0:
        return lo
    while hi - lo > tol * hi:
        mid = np.sqrt(lo * hi)
        if cnt(mid, al, be, rho, **kw) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def rho_min(al, R0=60.0):
    """smallest rho for which the equilibrium is unstable at R0 (beta=1)"""
    lo, hi = 1.0, 200.0
    while hi - lo > 1e-3:
        mid = 0.5 * (lo + hi)
        if cnt(R0, al, 1, mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def job_thresholds():
    res = {}
    for al in [1, 3, 5]:
        rmin = rho_min(al)
        rhos = sorted(set([rmin] + [r for r in np.geomspace(rmin, 80, 22)[1:]]))
        rows = []
        for rho in rhos:
            Rc = thr(al, 1, rho)
            if Rc is None:
                continue
            M = Model(min(Rc * 1.0005, 60), al, 1, rho)
            r = [z for z in M.leading_root() if z.real > -0.05]
            rows.append([float(rho), float(Rc), float(r[0].imag) if r else None])
        res[str(al)] = dict(rho_min=rmin, rows=rows)
        print('thr alpha', al, 'rho_min', rmin, flush=True)
    json.dump(res, open(f'{OUT}/thresholds.json', 'w'))


def job_mus():
    res = {}
    for rho in [10, 20, 40]:
        rows = []
        for ms in np.round(np.concatenate([np.linspace(0.25, 2, 8), np.linspace(2.5, 12, 20)]), 4):
            Rc = thr(1, 1, rho, ms=ms)
            rows.append([float(ms), None if Rc is None else float(Rc)])
        res[str(rho)] = rows
        print('mus rho', rho, flush=True)
    json.dump(res, open(f'{OUT}/thr_vs_mus.json', 'w'))


def job_leading():
    R0s = np.concatenate([np.linspace(1.02, 1.6, 30), np.linspace(1.62, 9, 50)])
    rows = []
    for R0 in R0s:
        rs = Model(R0, 1, 1, 20).leading_root()
        z = rs[0]
        rows.append([float(R0), float(z.real), float(abs(z.imag))])
    json.dump(rows, open(f'{OUT}/leading.json', 'w'))
    print('leading done', flush=True)


def job_pde_series():
    out = {}
    for R0, T, pert in [(4.5, 40.0, 1e-2), (5.5, 120.0, 1e-2)]:
        M, rec, p = simulate(R0, 1, 1, 20, N=1800, T=T, pert=pert, rec_every=4)
        out[str(R0)] = dict(t=rec[:, 0].tolist(), B=(rec[:, 1] / M.B).tolist(), Bstar=M.B)
    json.dump(out, open(f'{OUT}/pde_series.json', 'w'))
    print('series done', flush=True)


def job_pde_amp():
    Rc = thr(1, 1, 20, tol=1e-5)
    rows = []
    for R0 in [5.1, 5.25, 5.5, 5.75, 6.0, 6.5, 7.0]:
        M, rec, p = simulate(R0, 1, 1, 20, N=1800, T=250.0, pert=0.3, rec_every=1)
        t, B = rec[:, 0], rec[:, 1]
        w1 = (t > 230) & (t <= 250); w0 = (t > 200) & (t <= 220)
        a1 = (B[w1].max() - B[w1].min()) / M.B
        a0 = (B[w0].max() - B[w0].min()) / M.B
        rows.append([R0, float(a1), float(a0)])
        print('amp', R0, a1, a0, flush=True)
    json.dump(dict(Rc=Rc, rows=rows), open(f'{OUT}/pde_amp.json', 'w'))


def job_hydra_map():
    # alpha = beta = 1: onset of Hydra in mu_a
    rows = []
    for rho in np.geomspace(4.6, 80, 40):
        g = lambda lR: prop7(1, 1, rho, np.exp(lR))[2]
        xs = np.linspace(np.log(1.001), np.log(400), 500)
        v = np.array([g(x) for x in xs])
        i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
        if len(i):
            rows.append([float(rho), float(np.exp(brentq(g, xs[i[0]], xs[i[0] + 1])))])
    json.dump(rows, open(f'{OUT}/hydra_onset.json', 'w'))
    print('hydra map done', flush=True)


if __name__ == '__main__':
    t0 = time.time()
    globals()['job_' + sys.argv[1]]()
    print('elapsed', time.time() - t0)
