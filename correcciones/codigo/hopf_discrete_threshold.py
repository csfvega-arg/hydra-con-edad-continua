"""Hopf threshold of the DISCRETIZED problem (Referee 2, Major 3; internal review R2.3).
alpha=beta=1, rho=20.  For the characteristics scheme of pde.py with N age cells (da = dt = a_dag/N)
we compute, without simulating:
  * the exact fixed point of one step of the scheme (discrete equilibrium);
  * the linearization of the step p^n -> p^{n+1} at that fixed point.  Its eigenvalues mu satisfy
    D_N(mu) = 0, where D_N is a 2x2 determinant obtained from the recursion of the eigenvector
    (O(N) per evaluation; the discrete analogue of Delta);
  * the dominant pair mu (Newton from exp(lambda_1 da), lambda_1 the leading root of Delta), its
    rate lambda_N = log(mu)/da, and the threshold R0c_N where Re lambda_N = 0 (brentq).
Checks: for N=900 the dominant root of D_N is compared with the leading eigenvalue of the dense
Jacobian (numpy.linalg.eigvals), and the sign of Re lambda_N is compared with the growth of a small
perturbation of the discrete equilibrium simulated with pde.simulate at R0c_N -/+ 0.02.
These are the thresholds of the discretized problem quoted in Section 5.3 (to be compared with the
values 4.964/4.976/4.983 obtained by extrapolating amplitude^2 in hopf_refinement.py, and with
R0c = 4.9967 of the characteristic equation).  Deterministic.
Run:  python3 hopf_discrete_threshold.py > out_hopf_discrete_threshold.txt   (a few seconds)
"""
import sys, json, os
os.environ.setdefault('OMP_NUM_THREADS', '1')
from pathlib import Path
HERE = Path(__file__).resolve().parent          # correcciones/codigo
ROOT = HERE.parents[1]                          # repository root (original modules and data)
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
from model import Model
import pde

AL, BE, RHO = 1.0, 1.0, 20.0
RC = 4.996737808504761            # characteristic equation (verif_char.py)
NS = [900, 1800, 3600]


def scheme(R0, N):
    """the arrays of pde.simulate (same formulas)"""
    M = Model(R0, AL, BE, RHO)
    ad, a1, a2 = M.ad, M.a1, M.a2
    da = ad / N
    edges = np.arange(N + 1) * da
    lo, hi = edges[:-1] + da / 2, edges[:-1] + da / 2 + da
    seg = lambda x0, x1, A, Bb: np.clip(np.minimum(x1, Bb) - np.maximum(x0, A), 0, None)
    lj = seg(lo, hi, 0, a1)
    la = seg(lo, hi, a1, a2)
    s0 = np.maximum(lo, a2)
    with np.errstate(divide='ignore', invalid='ignore'):
        sen = np.where(hi > a2, np.where(hi < ad, M.ms * np.log((ad - s0) / (ad - hi)), np.inf), 0.0)
    S0 = np.exp(-(M.mj * lj + M.ma * la + sen))
    ctr = edges[:-1] + da / 2
    gam = M.gamma(ctr)
    adult = ((ctr >= a1) & (ctr < a2)).astype(float)
    return M, da, lj, S0, gam, adult


def fixed_point(M, da, lj, S0, gam, adult):
    """p = step(p): p[i+1] = p[i] fac_i(K), p[0] = R0 bA e^{-K} da adult.p, K = da gam.p"""
    N = len(S0)

    def prof(K):
        fac = S0 * np.exp(-M.mu1 * K * lj)
        q = np.ones(N)
        q[1:] = np.cumprod(fac[:-1])
        return q, fac
    K = brentq(lambda K: M.R0 * M.bA * np.exp(-K) * da * np.dot(adult, prof(K)[0]) - 1, 1e-12, 50, xtol=1e-15)
    q, fac = prof(K)
    B = K / (da * np.dot(gam, q))
    return K, B * q, fac


def make_D(R0, N):
    """D_N(mu): eigenvector v of the linearized step, J v = mu v.  With g = da gam.v,
    rows i>=1: mu v[i] = fac[i-1] v[i-1] + w[i-1] g,  w = -mu1 lj p fac;
    row 0:     mu v[0] = c mu adult.v - c S g,  c = R0 bA e^{-K*} da,  S = adult.p*.
    Writing v = v0 X + g Y gives two linear conditions on (v0, g); D_N is their determinant."""
    M, da, lj, S0, gam, adult = scheme(R0, N)
    K, p, fac = fixed_point(M, da, lj, S0, gam, adult)
    w = -M.mu1 * lj * p * fac
    c = M.R0 * M.bA * np.exp(-K) * da
    S = np.dot(adult, p)
    f, ww = fac[:-1], w[:-1]

    def D(mu):
        r = 1.0 / mu
        X = np.empty(N, complex); Y = np.empty(N, complex)
        X[0], Y[0] = 1.0, 0.0
        for i in range(1, N):                      # O(N) recursion
            X[i] = f[i - 1] * X[i - 1] * r
            Y[i] = (f[i - 1] * Y[i - 1] + ww[i - 1]) * r
        gX, gY = da * np.dot(gam, X), da * np.dot(gam, Y)
        aX, aY = np.dot(adult, X), np.dot(adult, Y)
        return gX * (c * S - c * mu * aY) - (gY - 1.0) * (mu - c * mu * aX)
    return D, (M, da, lj, S0, gam, adult, K, p, fac, w, c, S)


def newton(D, mu, tol=1e-14, it=50):
    for _ in range(it):
        h = 1e-7 * abs(mu)
        d = D(mu)
        dd = (D(mu + h) - D(mu - h)) / (2 * h)
        step = d / dd
        mu -= step
        if abs(step) < tol * abs(mu):
            return mu
    raise RuntimeError('Newton did not converge')


_GUESS = {}


def lam_N(R0, N):
    """dominant rate of the discretized problem, continued from the leading root of Delta"""
    D, aux = make_D(R0, N)
    da = aux[1]
    z = _GUESS.get(N)
    if z is None:
        z = Model(R0, AL, BE, RHO).leading_root()[0]
        z = complex(z.real, abs(z.imag))
    mu = newton(D, np.exp(z * da))
    lam = np.log(mu) / da
    _GUESS[N] = lam
    return lam


def dense_leading(R0, N):
    D, (M, da, lj, S0, gam, adult, K, p, fac, w, c, S) = make_D(R0, N)
    J = np.zeros((N, N))
    i = np.arange(N - 1)
    J[i + 1, i] = fac[:-1]
    J[1:, :] += np.outer(w[:-1], da * gam)
    J[0, :] = c * (adult @ J) - c * S * da * gam
    mu = np.linalg.eigvals(J)
    mu = mu[np.abs(mu) > 0]
    lam = np.log(mu.astype(complex)) / da
    lam = lam[np.argsort(-lam.real)]
    return lam[:4]


def sim_growth(R0, N, T=120.0):
    """growth rate of a small perturbation of the discrete equilibrium in pde.simulate"""
    M, da, lj, S0, gam, adult = scheme(R0, N)
    K, p, fac = fixed_point(M, da, lj, S0, gam, adult)
    ctr = (np.arange(N) + 0.5) * da
    p0 = p * (1 + 1e-6 * np.cos(2 * np.pi * ctr / M.ad + 0.3))
    _, rec, _ = pde.simulate(R0, AL, BE, RHO, N=N, T=T, p_init=p0)
    r, per, _ = pde.envelope_rate(rec[:, 0], rec[:, 1], 40.0, T)
    return r, per


if __name__ == '__main__':
    out = dict(N={}, checks={})
    print('alpha=beta=1, rho=20;  R0c (characteristic equation) = %.4f' % RC)
    print('--- check 1 (N=900): dominant root of D_N vs dense Jacobian ---')
    for R0 in [4.0, 5.5]:
        _GUESS.clear()
        l1 = lam_N(R0, 900)
        lead = dense_leading(R0, 900)[0]
        print('R0=%.1f  D_N root: %.6f%+.6fi   dense leading: %.6f%+.6fi' % (R0, l1.real, l1.imag, lead.real, abs(lead.imag)))
        out['checks']['dense_R0=%.1f' % R0] = dict(DN=[l1.real, l1.imag], dense=[lead.real, abs(lead.imag)])
    print('--- discrete thresholds R0c_N (Re lambda_N = 0) ---')
    for N in NS:
        _GUESS.clear()
        lam_N(4.9, N)
        Rc = brentq(lambda R: lam_N(R, N).real, 4.9, 5.05, xtol=1e-7)
        l = lam_N(Rc, N)
        out['N'][N] = dict(R0c_N=Rc, freq=l.imag, period=2 * np.pi / l.imag)
        print('N=%4d  R0c_N=%.4f   (Rc - R0c_N = %.4f)   period at threshold %.4f' % (N, Rc, RC - Rc, 2 * np.pi / l.imag), flush=True)
    r = [out['N'][N]['R0c_N'] for N in NS]
    print('differences: %.4f %.4f  (first order in da);  Richardson 2*R(3600)-R(1800) = %.4f' % (r[1] - r[0], r[2] - r[1], 2 * r[2] - r[1]))
    out['richardson'] = 2 * r[2] - r[1]
    print('--- check 2 (N=900): sign of the growth in the simulation (pde.simulate) ---')
    Rc9 = out['N'][900]['R0c_N']
    for dR in [-0.02, 0.02]:
        R0 = Rc9 + dR
        _GUESS.clear()
        l = lam_N(R0, 900)
        g, per = sim_growth(R0, 900)
        print('R0=%.4f  Re lambda_N=%+.5f   simulated amplitude growth rate=%+.5f  period %.4f' % (R0, l.real, g, per))
        out['checks']['sim_R0=%.4f' % R0] = dict(re_lam=l.real, sim_rate=g, period=per)
    with open(HERE / 'out_hopf_discrete_threshold.json', 'w') as fh:
        json.dump(out, fh, indent=1)
