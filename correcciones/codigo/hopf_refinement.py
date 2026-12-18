"""P3(b) -- grid-refinement check of the limit-cycle amplitudes close to the Hopf point
(Referee 2, Major 3).  alpha=beta=1, rho=20, Rc = 4.9967 (characteristic equation).

For N in {900, 1800, 3600} and R0 slightly above Rc, the original PDE solver (pde.py) is run
from p*(1+0.3 cos(2 pi a/a_dag+0.3)) until the cycle has settled; the peak-to-trough
amplitude of B(t)/B* is measured on two consecutive windows of length 20 at the end of the run
(their difference is printed as a convergence check).  We then fit
    amplitude = c * sqrt(R0 - Rc)
(i) with the exact Rc of the characteristic equation through the points R0 <= 5.5 (as in the
dashed curve of Figure 4c), and (ii) amplitude^2 = k (R0 - Rc_N) with Rc_N free, which
estimates the threshold of the discretized problem.  Deterministic.
Run:  python3 hopf_refinement.py   (uses 3 processes, ~2 min)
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
from pde import simulate

RC = 4.996737808504761            # pde_amp.json / verif_char.py
R0S = [5.05, 5.1, 5.25, 5.5]
NS = [900, 1800, 3600]
TTOT = {5.05: 1600.0, 5.1: 900.0, 5.25: 500.0, 5.5: 300.0}


def run(args):
    R0, N = args
    T, chunk, p = TTOT[R0], 50.0, None
    t0, last = 0.0, None
    while t0 < T - 1e-9:
        M, rec, p = simulate(R0, 1, 1, 20, N=N, T=chunk, pert=0.3, p_init=p)
        last = rec
        t0 += chunk
    B = last[:, 1] / M.B
    t = last[:, 0]
    w1, w0 = t > chunk - 20, (t > chunk - 40) & (t <= chunk - 20)
    a1, a0 = B[w1].max() - B[w1].min(), B[w0].max() - B[w0].min()
    return [R0, N, float(a1), float(a0), float(B[w1].min()), float(B[w1].max())]


if __name__ == '__main__':
    jobs = [(R0, N) for N in NS for R0 in R0S]
    with Pool(3) as pool:
        res = pool.map(run, jobs)
    out = dict(Rc=RC, rows=res, fits={})
    for N in NS:
        r = np.array([x for x in res if x[1] == N])
        x, A = r[:, 0] - RC, r[:, 2]
        c = np.sum(A * np.sqrt(x)) / np.sum(x)              # least squares A = c sqrt(x)
        c3 = np.sum(A[1:] * np.sqrt(x[1:])) / np.sum(x[1:])  # same points as Figure 4c (5.1, 5.25, 5.5)
        k, b = np.polyfit(r[:, 0], A ** 2, 1)                 # A^2 = k R0 + b
        out['fits'][N] = dict(c_all=float(c), c_fig4=float(c3), RcN=float(-b / k), c_free=float(np.sqrt(k)))
        for row in r:
            print('N=%4d R0=%.2f amp=%.4f (prev window %.4f)  B/B* in [%.3f, %.3f]' % (row[1], row[0], row[2], row[3], row[4], row[5]))
        print('N=%d: c (exact Rc, 5.1-5.5)=%.3f, c (exact Rc, all)=%.3f; free fit Rc_N=%.4f, c=%.3f' %
              (N, c3, c, -b / k, np.sqrt(k)))
    json.dump(out, open(HERE / 'out_hopf_refinement.json', 'w'), indent=1)
