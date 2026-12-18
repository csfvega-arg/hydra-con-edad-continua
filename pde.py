"""Direct simulation of the nonlinear PDE (2) by the method of characteristics
(da = dt, exact transport; vital rates frozen at K(t_n) over each step)."""
import numpy as np
from model import Model


def simulate(R0, al, be, rho, N=1800, T=30.0, pert=1e-3, rec_every=1, p_init=None, **kw):
    M = Model(R0, al, be, rho, **kw)
    ad, a1, a2 = M.ad, M.a1, M.a2
    da = ad / N
    edges = np.arange(N + 1) * da
    lo, hi = edges[:-1] + da / 2, edges[:-1] + da / 2 + da     # a cell centre moves from lo to hi
    def seg(x0, x1, A, Bb):
        return np.clip(np.minimum(x1, Bb) - np.maximum(x0, A), 0, None)
    lj = seg(lo, hi, 0, a1)
    la = seg(lo, hi, a1, a2)
    s0 = np.maximum(lo, a2)
    with np.errstate(divide='ignore', invalid='ignore'):
        sen = np.where(hi > a2,
                       np.where(hi < ad, M.ms * np.log((ad - s0) / (ad - hi)), np.inf), 0.0)
    S0 = np.exp(-(M.mj * lj + M.ma * la + sen))
    ctr = edges[:-1] + da / 2
    gam = M.gamma(ctr)
    adult = ((ctr >= a1) & (ctr < a2)).astype(float)
    if p_init is None:
        p = M.B * M.Pi(ctr) * (1 + pert * np.cos(2 * np.pi * ctr / ad + 0.3))
    else:
        p = p_init.copy()
    nsteps = int(round(T / da))
    rec = []
    for n in range(nsteps):
        K = np.dot(gam, p) * da
        fac = S0 * np.exp(-M.mu1 * K * lj)
        newp = np.empty_like(p)
        newp[1:] = p[:-1] * fac[:-1]
        Bn = M.R0 * M.bA * np.exp(-K) * np.dot(adult, newp) * da
        newp[0] = Bn
        p = newp
        if n % rec_every == 0:
            # Bn and p are the values at t_{n+1} = (n+1) da; K is the size used during the step (at t_n)
            rec.append(((n + 1) * da, Bn, K, p.sum() * da))
    return M, np.array(rec), p


def envelope_rate(t, y, tmin, tmax):
    """growth rate of oscillation amplitude: peak-to-trough amplitude per cycle"""
    sel = (t >= tmin) & (t <= tmax)
    t, y = t[sel], y[sel]
    i = np.arange(1, len(y) - 1)
    pk = i[(y[i] > y[i - 1]) & (y[i] >= y[i + 1])]
    tr = i[(y[i] < y[i - 1]) & (y[i] <= y[i + 1])]
    amps, ts = [], []
    for k in pk:
        j = tr[tr > k]
        if len(j) == 0:
            break
        amps.append(y[k] - y[j[0]]); ts.append(0.5 * (t[k] + t[j[0]]))
    amps, ts = np.array(amps), np.array(ts)
    if len(amps) < 4:
        return np.nan, np.nan, np.nan
    cf = np.polyfit(ts, np.log(amps), 1)
    period = np.mean(np.diff(t[pk]))
    return cf[0], period, amps[-1]
