"""P1 -- verification of the PDE numbers quoted in Section 5.3 (Table 2 of the submitted version = Table 3 of the revised one, Figure 4 text).

Re-runs the original solver (pde.py in the repository root) and prints:
  * Table 2: growth rate of the peak-to-trough amplitude of B(t) on 8<=t<=25
    for N = 900 / 1800 / 3600, and the PDE period, next to Re/Im of the leading root;
  * convergence of long runs to the closed-form equilibrium (N=3600, R0 in {1.3, 4});
  * the limit cycle at R0=5.5 (range of B/B*, period) and the decay at R0=4.8 from a
    50% perturbation.
Deterministic (no random numbers).  Run:  python3 verif_pde.py
"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent          # correcciones/codigo
ROOT = HERE.parents[1]                          # repository root (original modules and data)
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import numpy as np
from model import Model
from pde import simulate, envelope_rate

out = {}

print('--- Table 2 ---')
rows = []
for R0 in [3.0, 4.0, 4.5, 5.5, 6.0, 7.0]:
    z = Model(R0, 1, 1, 20).leading_root()[0]
    rates, per = [], None
    for N in [900, 1800, 3600]:
        M, rec, p = simulate(R0, 1, 1, 20, N=N, T=25.0, pert=1e-3)
        r, P, _ = envelope_rate(rec[:, 0], rec[:, 1], 8, 25)
        rates.append(r)
        if N == 3600:
            per = P
    rows.append([R0, z.real, *rates, 2 * np.pi / abs(z.imag), per])
    print('R0=%.1f  Re=%.4f  PDE %.4f / %.4f / %.4f  per(root)=%.4f per(PDE)=%.4f' % tuple(rows[-1]))
out['table2'] = rows

print('--- equilibrium convergence, N=3600 ---')
eq = []
for R0 in [1.3, 4.0]:
    M, rec, p = simulate(R0, 1, 1, 20, N=3600, T=150.0, pert=1e-3)
    da = M.ad / 3600
    ctr = (np.arange(3600) + 0.5) * da
    Kn = np.dot(M.gamma(ctr), p) * da
    Pn = p.sum() * da
    eq.append([R0, abs(Pn / M.P - 1), abs(Kn / M.K - 1)])
    print('R0=%.1f  rel.err P*=%.2e  K*=%.2e' % tuple(eq[-1]))
out['equilibrium'] = eq

print('--- limit cycle R0=5.5 (N=1800) and decay at R0=4.8 ---')
M, rec, p = simulate(5.5, 1, 1, 20, N=1800, T=120.0, pert=1e-2)
t, B = rec[:, 0], rec[:, 1] / M.B
w = t > 100
r, per, _ = envelope_rate(t, rec[:, 1], 100, 120)
print('B/B* in [%.3f, %.3f], period %.4f' % (B[w].min(), B[w].max(), per))
out['cycle55'] = [float(B[w].min()), float(B[w].max()), float(per)]
M, rec, p = simulate(4.8, 1, 1, 20, N=1800, T=200.0, pert=0.5)
t, B = rec[:, 0], rec[:, 1] / M.B
dev = [float(np.max(np.abs(B[(t > a) & (t < a + 10)] - 1))) for a in [0, 50, 100, 190]]
print('R0=4.8, 50% perturbation: max|B/B*-1| on [0,10],[50,60],[100,110],[190,200] =', dev)
out['decay48'] = dev
json.dump(out, open(HERE / 'out_verif_pde.json', 'w'), indent=1)
