"""P1 -- verification of the numbers of Sections 5.1-5.2 and 6 that come from the
characteristic equation and from the closed-form equilibrium.

Uses the original modules (model.py, sens.py, compute_data.py functions) of the repository
root with the ORIGINAL counting procedure (count_rhp, W=150, step 0.02), so that it checks
what the submitted manuscript reports.  The Monte Carlo check uses fixed seeds 0, 1, 2
(seeds 0, 1, 2 reproduce exactly the ranges quoted in Section 6.2).
Run:  python3 verif_char.py   (about 3-4 minutes)
"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent          # correcciones/codigo
ROOT = HERE.parents[1]                          # repository root (original modules and data)
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
from model import Model
from sens import prop7, R0_of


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
    lo, hi = 1.0, 200.0
    while hi - lo > 1e-3:
        mid = 0.5 * (lo + hi)
        if cnt(R0, al, 1, mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def onset(f, lo=1.001, hi=400.0, n=500):
    """first R0 in (lo,hi) where f(R0) changes sign from - to +"""
    xs = np.linspace(np.log(lo), np.log(hi), n)
    v = np.array([f(np.exp(x)) for x in xs])
    i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
    if not len(i):
        return None
    return float(np.exp(brentq(lambda x: f(np.exp(x)), xs[i[0]], xs[i[0] + 1])))


res = {}
M = Model(1.3, 1, 1, 1)
res['bA'] = M.bA
res['K*(1.3)'] = M.K
res['theta(1.3)'] = M.Jt / (M.Jt + M.At)
th = res['theta(1.3)']
res['rho_c (a,b,c)'] = [th * 1 + (1 - th) * 2, th * 2 + (1 - th) * 3, th * 1 + (1 - th) * 5]
h = 0.3; ma = 0.7
sA = 1 / ma - h * np.exp(-ma * h) / (1 - np.exp(-ma * h))
res['s_A'] = sA; res['a1+s_A'] = 0.3 + sA
res['exp(sA/h)'] = np.exp(sA / h); res['exp(1+mu1 a1)'] = np.exp(1.15)
print(res, flush=True)

# --- Section 5.2
Rc = thr(1, 1, 20, tol=1e-5)
res['Rc(1,1,20)'] = Rc
z = Model(Rc, 1, 1, 20).leading_root()[0]
zp = Model(Rc * 1.01, 1, 1, 20).leading_root()[0]
zm = Model(Rc * 0.99, 1, 1, 20).leading_root()[0]
res['Im at Rc'] = abs(z.imag)
res['dRe/dR0'] = (zp.real - zm.real) / (0.02 * Rc)
res['count R0=30'] = cnt(30, 1, 1, 20)
# switch of dominance real -> complex
sw = []
for R0 in [1.44, 1.45, 1.46, 1.47, 1.48, 1.49, 1.50]:
    z = Model(R0, 1, 1, 20).leading_root()[0]
    sw.append([R0, z.real, abs(z.imag)])
res['dominance switch'] = sw
print('Rc', Rc, res['Im at Rc'], res['dRe/dR0'], res['count R0=30'], flush=True)
res['rho_min'] = {al: rho_min(al) for al in [1, 3, 5]}
print('rho_min', res['rho_min'], flush=True)
# spot check of thresholds.json
tj = json.load(open(ROOT / 'thresholds.json'))
spot = []
for al in ['1', '3', '5']:
    rows = tj[al]['rows']
    for k in [1, 10, 21]:
        rho, Rc_old, im_old = rows[k]
        spot.append([int(al), rho, Rc_old, thr(int(al), 1, rho)])
res['thresholds.json spot check'] = spot
print('spot', spot, flush=True)
# mu_s dependence
res['mus minima'] = [[10, 1.0, thr(1, 1, 10, ms=1.0)], [20, 2.0, thr(1, 1, 20, ms=2.0)], [40, 3.0, thr(1, 1, 40, ms=3.0)]]
res['rho=10 count at R0=60 for ms=6.5,7,12'] = [cnt(60, 1, 1, 10, ms=x) for x in [6.5, 7.0, 12.0]]
# longer senior stage
Rc15 = thr(1, 1, 20, ad=1.5)
z = Model(10, 1, 1, 20, ad=1.5).leading_root()[0]
res['adag=1.5'] = dict(Rc=Rc15, lead_R0_10=[z.real, abs(z.imag), 2 * np.pi / abs(z.imag)])
print('mus', res['mus minima'], res['adag=1.5'], flush=True)

# --- Section 6
res['R0^(a)'] = {rho: onset(lambda R: prop7(1, 1, rho, R)[2]) for rho in [5, 10, 20, 60]}
res['seniors only'] = dict(R0a=onset(lambda R: prop7(0, 0, 1, R)[2]), Rc=thr(0, 0, 1))
res['adults only'] = dict(R0a=onset(lambda R: prop7(0, 1, 0, R)[2]), Rc=thr(0, 1, 0))
res['juvenile Hydra onset (beta=rho=1)'] = {a: onset(lambda R: prop7(a, 1, 1, R)[1], hi=3000, n=900)
                                           for a in [0.0, 0.05, 0.3]}
res['thr for alpha=0,0.05,0.3 (beta=rho=1)'] = {a: thr(a, 1, 1, hi=3000) for a in [0.0, 0.05, 0.3]}
print('sec6', res['R0^(a)'], res['seniors only'], res['adults only'], res['juvenile Hydra onset (beta=rho=1)'],
      res['thr for alpha=0,0.05,0.3 (beta=rho=1)'], flush=True)
# Figure 8 numbers
M0 = Model(4.0, 1, 1, 20); b = 4.0 * M0.bA
mamax = brentq(lambda x: R0_of(0.3, x, b) - 1, 0.71, 60)
xs = np.linspace(0.005, mamax, 2000)
P = np.array([Model(R0_of(0.3, x, b), 1, 1, 20, ma=x, nGL=16).P for x in xs])
res['fig8 P* at mu_a=0.7, max'] = [M0.P, P.max(), xs[P.argmax()]]
res['fig8 P* mu_s=0.5,12'] = [Model(4.0, 1, 1, 20, ms=0.5, nGL=16).P, Model(4.0, 1, 1, 20, ms=12, nGL=16).P]
print('fig8', res['fig8 P* at mu_a=0.7, max'], res['fig8 P* mu_s=0.5,12'], flush=True)

# Monte Carlo (fixed seeds)
mc = []
for seed in [0, 1, 2]:
    rng = np.random.default_rng(seed)
    nst = ns = na = nj = 0; minR = np.inf
    for _ in range(1500):
        R0 = np.exp(rng.uniform(np.log(1.02), np.log(40)))
        al, be, rho = rng.uniform(0, 6), rng.uniform(0, 6), rng.uniform(0, 60)
        if cnt(R0, al, be, rho) > 0:
            continue
        nst += 1
        d_s, d_j, d_a, _, _ = prop7(al, be, rho, R0)
        ns += d_s > 0; nj += d_j > 0
        if d_a > 0:
            na += 1; minR = min(minR, R0)
    mc.append([seed, nst, int(ns), int(na), int(nj), float(minR)])
    print('MC', mc[-1], flush=True)
res['MC [seed, stable, Hs, Ha, Hj, min R0 with Ha]'] = mc
json.dump(res, open(HERE / 'out_verif_char.json', 'w'), indent=1,
          default=float)
