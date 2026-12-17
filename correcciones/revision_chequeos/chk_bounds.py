import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
"""Chequeo independiente 3: (a) validez empirica de las cotas Phi (eq:tailbound) y L (eq:lipbound);
(b) rango de Omega=W, L y eta sobre los conjuntos de parametros de los umbrales (Fig. 1, 3, texto);
(c) conteo por fuerza bruta (grilla uniforma muy fina, sin usar L) vs count_rhp_controlled;
(d) afirmaciones de estabilidad de la Sec. 6.2 para R0 > 60 (Hydra juvenil)."""
import sys, json, os
os.environ.setdefault('OMP_NUM_THREADS', '1')
REPO = _ROOT
sys.path.insert(0, REPO); sys.path.insert(0, REPO + '/correcciones/codigo')
import numpy as np
from multiprocessing import Pool
from model import Model
from count_controlled import count_rhp_controlled, lipschitz_bound, phi_tail, _delta

SETS = [dict(R0=60, al=5, be=1, rho=80), dict(R0=60, al=1, be=1, rho=80), dict(R0=5, al=1, be=1, rho=20),
        dict(R0=2.43, al=0, be=0, rho=1), dict(R0=11.37, al=0, be=1, rho=0), dict(R0=1.0001, al=1, be=1, rho=20),
        dict(R0=40, al=1, be=1, rho=40, ms=0.25), dict(R0=60, al=1, be=1, rho=10, ms=12), dict(R0=6.7, al=1, be=1, rho=20, ad=1.5),
        dict(R0=3000, al=0.3, be=1, rho=1)]


def mk(s, nGL=200):
    s = dict(s); R0, al, be, rho = s.pop('R0'), s.pop('al'), s.pop('be'), s.pop('rho')
    return Model(R0, al, be, rho, nGL=nGL, **s)


def bounds_check(s):
    M = mk(s)
    L = lipschitz_bound(M)
    rng = np.random.default_rng(0)
    # points in the closed right half-plane
    lam = np.concatenate([1j * np.linspace(0.01, 300, 6000),
                          rng.uniform(0, 3, 4000) + 1j * rng.uniform(-60, 60, 4000),
                          rng.uniform(0, 0.05, 2000) + 1j * rng.uniform(0, 20, 2000)])
    D = _delta(M, lam, 600)
    phi = np.array([phi_tail(M, abs(z)) for z in lam])
    r_tail = np.max(np.abs(D - 1) / phi)
    hst = 1e-6
    Dp = (_delta(M, lam + hst, 600) - _delta(M, lam - hst, 600)) / (2 * hst)
    r_lip = np.max(np.abs(Dp)) / L
    return s, float(r_tail), float(r_lip), float(L)


def WL(args):
    R0, al, be, rho, kw = args
    M = Model(R0, al, be, rho, nGL=200, **kw)
    r = count_rhp_controlled(M)
    return dict(R0=R0, al=al, be=be, rho=rho, kw=kw, W=r['W'], L=r['L'], eta=r['delta_eval'], count=r['count'],
                ok=r['sampling_ok'])


def brute(s):
    M = mk(s)
    W = 5.0
    while phi_tail(M, W) > 0.9:
        W *= 1.1
    w = np.arange(0, 2 * W, 0.0005)
    D = np.concatenate([_delta(M, 1j * w[i:i + 20000], 600) for i in range(0, len(w), 20000)])
    D[0] = np.log(M.R0)
    ph = np.unwrap(np.angle(D))
    N_b = -(2 * (ph[-1] - ph[0])) / (2 * np.pi)
    rc = count_rhp_controlled(M)
    # roots in the right half plane by Newton from a grid (only to list them)
    rts = []
    if rc['count']:
        xs = np.linspace(0.0, 3, 16); ys = np.linspace(0, min(W, 60), 400)
        X, Y = np.meshgrid(xs, ys)
        Z = (X + 1j * Y).ravel()
        A = np.abs(_delta(M, Z, 400)).reshape(X.shape)
        cand = Z[np.argsort(A.ravel())[:200]]
        for z in cand:
            for _ in range(50):
                f = _delta(M, z, 400)[0]
                fp = (_delta(M, z + 1e-7, 400)[0] - _delta(M, z - 1e-7, 400)[0]) / 2e-7
                dz = f / fp; z = z - dz
                if abs(dz) < 1e-12: break
            if abs(_delta(M, z, 400)[0]) < 1e-9 and z.real > 0 and z.imag >= 0 and all(abs(z - r) > 1e-6 for r in rts):
                rts.append(z)
    nr = sum(2 if abs(r.imag) > 1e-8 else 1 for r in rts)
    return s, float(N_b), rc['count'], nr, [complex(np.round(r, 4)) for r in rts]


if __name__ == '__main__':
    with Pool(2) as pool:
        print('--- (a) max |Delta-1|/Phi(|lambda|) y max|Delta\'|/L en Re>=0 (deben ser <=1) ---', flush=True)
        print('--- (c) conteo fuerza bruta (dw=5e-4, hasta 2W) vs controlado vs raices de Newton ---', flush=True)
        for s, nb, nc, nr, rts in pool.map(brute, SETS):
            print(s, ' brute=%.3f controlled=%s newton(RHP, con conj.)=%d %s' % (nb, nc, nr, rts[:4]), flush=True)
        # (b) W, L, eta over the parameter sets of the thresholds (40-point grid used for monotonicity)
        d = json.load(open(REPO + '/correcciones/codigo/out_thresholds_controlled.json'))
        GRID = np.geomspace(1.0001, 60, 40)
        tasks = []
        for r in d['rows']:
            for R0 in GRID[::3].tolist() + [60.0]:
                tasks.append((float(R0), r['al'], r['be'], r['rho'], r['kw']))
        res = pool.map(WL, tasks, chunksize=8)
        print('--- (b) conjuntos de umbrales: %d evaluaciones ---' % len(res))
        print('W in [%.1f, %.1f], L in [%.3f, %.3f], eta max %.2e, all sampling_ok=%s' % (
            min(x['W'] for x in res), max(x['W'] for x in res), min(x['L'] for x in res), max(x['L'] for x in res),
            max(x['eta'] for x in res), all(x['ok'] for x in res)), flush=True)
        mx = max(res, key=lambda x: x['W']); print('max W at', mx)
        mx = max(res, key=lambda x: x['L']); print('max L at', mx)
        # (d) juvenile Hydra statements of Section 6.2
        print('--- (d) conteos para R0 > 60 (Sec. 6.2, Hydra juvenil, beta=rho=1) ---', flush=True)
        for al, Rs in [(0.0, np.geomspace(42.2, 400, 12)), (0.05, np.geomspace(61.5, 400, 12)),
                       (0.3, np.geomspace(906, 5000, 12))]:
            rr = pool.map(WL, [(float(R), al, 1, 1, {}) for R in Rs])
            print('alpha=%.2f' % al, [(round(x['R0'], 1), x['count'], round(x['W'])) for x in rr], flush=True)
