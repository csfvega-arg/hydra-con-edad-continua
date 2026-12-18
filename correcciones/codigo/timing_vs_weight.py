"""P3(c) -- duration of the senior stage versus its weighted equilibrium contribution
(Referee 2, Major 3).  alpha=beta=1, mu_s=4.1, a1=0.3, a2=0.6 (Table 1).

Changing a_dag changes the senior occupancy S~ = c_S (a_dag-a2)/(mu_s+1) and therefore the
senior contribution rho*S~ to v = alpha J~ + beta A~ + rho S~.  We compare
  (A) rho = 20 fixed (contribution changes with a_dag), and
  (B) rho = 20 * 0.3/(a_dag - a2), which keeps rho*S~ -- hence v, B*, J*, A*, K* and the
      senior share rho S*/K* of the equilibrium size -- equal to its value for a_dag = 0.9.
For each a_dag we report the threshold R0^c (smallest R0 <= 60 with a positive root count,
bisection with relative tolerance 1e-4), the crossing pair Im(lambda) and its period
2 pi/Im(lambda) at R0^c, the period of the leading pair at R0 = 10, and whether the count is
zero below and positive above R0^c on a grid of 40 values of R0 in (1,60].
Counts use the controlled procedure of count_controlled.py.  Deterministic.
Run:  python3 timing_vs_weight.py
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

ADS = [0.75, 0.9, 1.2, 1.5]


ACC = []   # (W, L, eta, m_low) of every count made in this process


def cnt(R0, rho, ad):
    r = count_rhp_controlled(Model(R0, 1, 1, rho, nGL=200, ad=ad))
    ACC.append((r['W'], r['L'], r['delta_eval'], r['m_low']))
    return r['count']


def thr(rho, ad, hi=60.0, tol=1e-4):
    if cnt(hi, rho, ad) == 0:
        return None
    lo = 1.0001
    while hi - lo > tol * hi:
        mid = np.sqrt(lo * hi)
        if cnt(mid, rho, ad) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def crossing(R0, rho, ad):
    M = Model(R0, 1, 1, rho, ad=ad)
    rs = M.leading_root()
    return rs[0]


def job(args):
    case, ad = args
    ACC.clear()
    rho = 20.0 if case == 'A' else 20.0 * 0.3 / (ad - 0.6)
    M = Model(2.0, 1, 1, rho, ad=ad)   # senior share reported at R0=2 (same for all a_dag in case B at any R0)
    share = rho * M.St / M.v
    Rc = thr(rho, ad)
    zc = crossing(Rc * 1.0002, rho, ad) if Rc else None
    z10 = crossing(10.0, rho, ad)
    # sign pattern of the count on 40 log-spaced R0 in (1,60] (zero below Rc, positive above)
    grid = np.geomspace(1.0001, 60, 40)
    cnts = [cnt(R, rho, ad) for R in grid]
    mono = all((c == 0) == (R < Rc) for c, R in zip(cnts, grid) if not (Rc * (1 - 1e-4) <= R <= Rc))
    A = np.array(ACC)
    stats = dict(W=[A[:, 0].min(), A[:, 0].max()], L=[A[:, 1].min(), A[:, 1].max()], eta_max=A[:, 2].max(),
                 m_low_min=A[:, 3].min(), n=len(A))
    return dict(stats=stats, monotone=mono, case=case, ad=ad, rho=rho, senior_share=float(share), rhoSt=float(rho * M.St), Rc=Rc,
                Im_c=None if zc is None else float(abs(zc.imag)), Re_c=None if zc is None else float(zc.real),
                period_c=None if zc is None else float(2 * np.pi / abs(zc.imag)),
                lead10=[float(z10.real), float(abs(z10.imag))],
                period10=float(2 * np.pi / abs(z10.imag)) if abs(z10.imag) > 1e-8 else None)


if __name__ == '__main__':
    jobs = [(c, ad) for c in 'AB' for ad in ADS]
    with Pool(4) as pool:
        res = pool.map(job, jobs)
    for r in res:
        print(r)
    json.dump(res, open(HERE / 'out_timing_vs_weight.json', 'w'), indent=1)
