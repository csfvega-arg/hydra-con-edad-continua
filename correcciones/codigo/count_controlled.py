"""Root count of the characteristic equation (4.5) with explicit error control
(Referee 2, Major 2).  Replaces count_rhp of model.py in the revised computations.

Delta(lambda) is evaluated with the closed forms of Section 4 (model.py).  The bounds and the
sampling criterion are those of the Appendix of the revised manuscript ("Bounds used in the
root count"): eq:tailbound (Phi), eq:lipbound (L), eq:sampling, eq:count.

By default the samples lie on the imaginary axis itself (eps = 0): no shift of the contour.
 1. Truncation in frequency: W is the smallest value 5*1.1^j with Phi(W) <= 0.9 < 1, so that
    |Delta-1| < 1 on {Re lambda >= 0, |lambda| >= W}, in particular for |Im lambda| >= W.
 2. Change of argument between samples: starting from a uniform grid of step h0 on [0, W], the
    grid is refined (bisection of intervals) until
        L (omega_{k+1}-omega_k) + 2 eta <= theta |Delta(eps+i omega_k)|,   theta = 0.45,
    where eta is an a posteriori estimate of the evaluation error of Delta (10 x the change of
    Delta when the number of quadrature nodes for I_S is doubled; refinement restarts if eta grows).
    This implies the criterion eq:sampling with the margin 2 eta,
        L (omega_{k+1}-omega_k + 2 eps) + 2 eta < |Delta_k| + |Delta_{k+1}|,
    which is checked explicitly (sampling_ok).
 3. Under eq:sampling the sampled change of argument is exact, Delta has no zero with
    0 <= Re lambda <= eps (in particular on the imaginary axis), and
        N = -(1/pi) [ sum_k Arg(Delta_{k+1}/Delta_k) - Arg Delta(eps+iW) ]
    is the number of roots with Re lambda > 0, counted with multiplicity (eq:count).
At lambda = 0 the closed forms are 0/0; the exact value Delta(0) = ln R0 (Proposition 4.1) is used.
I_S is computed by Gauss-Legendre quadrature after the substitution s = u^3, which removes the
singularity of s^{mu_s} at s = 0 (accurate also for mu_s < 1).
L is computed in closed form (moments of eq:moments).  The procedure is rigorous up to
floating-point rounding and up to the quadrature error of I_S, which is not bounded rigorously:
it is estimated a posteriori (eta) and checked against the hypergeometric expression (eq:IS)
evaluated with mpmath (diagnostics.py).  No interval arithmetic.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def _stage_int(M, f):
    """int_0^{a_dag} f(a) da split at the stage boundaries (f smooth on each stage)"""
    tot = 0.0
    for lo, hi in [(0, M.a1), (M.a1, M.a2), (M.a2, M.ad)]:
        tot += quad(f, lo, hi, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
    return tot


def lipschitz_bound_quad(M):
    """L of eq:lipbound with the moments computed by adaptive quadrature (cross-check only)"""
    a1 = M.a1
    beta_eq = M.R0 * M.bA * np.exp(-M.K)
    b = lambda a: beta_eq if M.a1 <= a < M.a2 else 0.0
    g = lambda a: float(M.gamma(a))
    Pi = lambda a: float(M.Pi(a))
    mn = lambda a: min(a, a1)
    H = lambda a: a * a / 2 if a < a1 else a * a1 - a1 * a1 / 2
    Bs, mu1 = M.B, M.mu1
    n00 = _stage_int(M, lambda a: b(a) * Pi(a))                       # = 1
    n00p = _stage_int(M, lambda a: a * b(a) * Pi(a))                  # = a1 + s_A
    n10 = _stage_int(M, lambda a: g(a) * Pi(a))                       # = v
    n10p = _stage_int(M, lambda a: a * g(a) * Pi(a))                  # = v1
    n01 = Bs * mu1 * _stage_int(M, lambda a: b(a) * Pi(a) * mn(a))    # = B* mu1 a1
    n01p = Bs * mu1 * _stage_int(M, lambda a: b(a) * Pi(a) * H(a))    # = B* mu1 a1 (a1/2 + s_A)
    n11 = Bs * mu1 * _stage_int(M, lambda a: g(a) * Pi(a) * mn(a))    # = B* mu1 q0
    n11p = Bs * mu1 * _stage_int(M, lambda a: g(a) * Pi(a) * H(a))    # = B* mu1 q1
    return n00p * (1 + n11) + (1 + n00) * n11p + n10p * (Bs + n01) + n10 * n01p


def lipschitz_bound(M):
    """L of eq:lipbound, with the moments v1, q0, q1 of eq:moments in closed form
    (no quadrature error; agrees with lipschitz_bound_quad to ~1e-12)"""
    a1, a2, h, T, m, ma, ms = M.a1, M.a2, M.h, M.ad - M.a2, M.m, M.ma, M.ms
    sA = 1 / ma - h * np.exp(-ma * h) / (1 - np.exp(-ma * h))
    E = np.exp(-m * a1)
    J1 = (1 - (1 + m * a1) * E) / m ** 2                          # int_0^a1 a e^{-ma} da
    J2 = (2 - (2 + 2 * m * a1 + (m * a1) ** 2) * E) / m ** 3      # int_0^a1 a^2 e^{-ma} da
    bA, rS = M.be * M.At, M.rho * M.St
    tS = a2 + T / (ms + 2)                                        # mean age of seniors
    v1 = M.al * J1 + bA * (a1 + sA) + rS * tS
    q0 = M.al * J1 + a1 * (bA + rS)
    q1 = M.al * J2 / 2 + a1 * (bA * (a1 / 2 + sA) + rS * (tS - a1 / 2))
    Bs, mu1 = M.B, M.mu1
    return ((a1 + sA) * (1 + mu1 * Bs * q0) + 2 * mu1 * Bs * q1 + (1 + mu1 * a1) * Bs * v1
            + mu1 * a1 * (a1 / 2 + sA) * M.K)


def phi_tail(M, r):
    """Phi(r) of eq:tailbound: |Delta(lambda)-1| <= Phi(|lambda|) for Re(lambda) >= 0, lambda != 0.
    Since |lambda| >= |Im lambda|, Phi(W) < 1 bounds |Delta-1| on {Re lambda >= 0, |Im lambda| >= W}."""
    a1, h, m, ma = M.a1, M.h, M.m, M.ma
    F0 = (1 - np.exp(-ma * h)) / ma
    cS = np.exp(-m * a1 - ma * h)
    Em = np.exp(-m * a1)
    c00 = (1 + np.exp(-ma * h)) / F0
    c10 = M.al * (1 + Em) + M.be * Em * (1 + np.exp(-ma * h)) + 2 * M.rho * cS
    c11 = M.al * (1 + Em) + 2 * M.be * Em * (1 + np.exp(-ma * h)) + 4 * M.rho * cS
    e11 = M.mu1 * M.B * (M.al * M.Jt / r + c11 / r ** 2)
    return c00 / r + e11 * (1 + c00 / r) + M.B * c10 / r * (1 + 2 * M.mu1 * c00 / r ** 2)


def _delta(M, lam, nGL, p=3):
    """Delta(lam) with I_S by n-point Gauss-Legendre after s = u^p; Delta(0) = ln R0"""
    x, wq = roots_legendre(nGL)
    u = 0.5 * (x + 1)
    s0, w0 = M.gl_s, M.gl_w
    M.gl_s, M.gl_w = u ** p, 0.5 * wq * p * u ** (p - 1)
    try:
        lam = np.atleast_1d(np.asarray(lam, complex))
        out = np.empty(lam.shape, complex)
        z = lam == 0
        out[z] = np.log(M.R0)
        if (~z).any():
            out[~z] = M.Delta(lam[~z])
        return out
    finally:
        M.gl_s, M.gl_w = s0, w0


def count_rhp_controlled(M, eps=0.0, theta=0.45, h0=0.02, max_iter=80, nGL=None, strict=True):
    """Controlled count of the roots with Re(lambda) > 0.  If the procedure cannot certify the
    count (root on/extremely close to the axis, non-integer raw count, criterion violated), it
    raises RuntimeError (strict=True, default) or returns count=None with a 'reason'."""
    L = lipschitz_bound(M)
    W = 5.0
    while phi_tail(M, W) > 0.9:
        W *= 1.1
    T = M.ad - M.a2
    if nGL is None:
        nGL = int(max(300, 3 * W * T + 150))
    w = np.arange(0.0, W + h0 / 2, h0)
    w[-1] = W
    D = _delta(M, eps + 1j * w, nGL)
    eta = 10 * np.max(np.abs(_delta(M, eps + 1j * w, 2 * nGL) - D))
    for it in range(max_iter):
        bad = L * np.diff(w) + 2 * eta > theta * np.abs(D[:-1])
        if not bad.any():
            # final a posteriori error estimate on the accepted grid
            eta2 = 10 * np.max(np.abs(_delta(M, eps + 1j * w, 2 * nGL) - D))
            if eta2 <= eta:
                break
            eta = eta2
            continue
        mid = 0.5 * (w[:-1] + w[1:])[bad]
        if np.min(np.diff(w)[bad]) < 1e-13:
            return _fail(dict(count=None, reason='root on or extremely close to the contour', W=W, L=L), strict)
        w = np.concatenate([w, mid]); D = np.concatenate([D, _delta(M, eps + 1j * mid, nGL)])
        o = np.argsort(w); w, D = w[o], D[o]
    else:
        return _fail(dict(count=None, reason='max_iter', W=W, L=L), strict)
    assert abs(D[0].imag) < 1e-12 and D[0].real > 0
    Phi = np.sum(np.angle(D[1:] / D[:-1]))
    N = -(Phi - np.angle(D[-1])) / np.pi
    aD = np.abs(D)
    sampling_ok = bool(np.all(L * (np.diff(w) + 2 * eps) + 2 * eta < aD[:-1] + aD[1:]))
    # lower bound of |Delta| on the sampled segment (eq:sampling proof), minus evaluation error
    m_low = float(np.min((aD[:-1] + aD[1:] - L * np.diff(w)) / 2 - eta))
    res = dict(count=int(round(N)), N_raw=float(N), W=float(W), Phi_W=float(phi_tail(M, W)), L=float(L),
               nsamples=int(len(w)), delta_eval=float(eta), sampling_ok=sampling_ok,
               m_low=m_low, ok_steps=sampling_ok, min_absD=float(np.min(aD)), eps=eps,
               # the strip check (no root with 0 <= Re lambda <= eps) is only meaningful for eps > 0;
               # for eps = 0 it is part of eq:sampling
               strip_ok=bool(m_low > L * eps) if eps > 0 else None)
    if abs(N - round(N)) > 1e-6:          # (eq:count) must give an integer
        res.update(count=None, reason='non-integer raw count %.3g' % N)
        return _fail(res, strict)
    if not sampling_ok:
        res.update(count=None, reason='sampling criterion (eq:sampling) not satisfied')
        return _fail(res, strict)
    return res


def _fail(res, strict):
    if strict:
        raise RuntimeError('controlled root count failed: %s (W=%.3g, L=%.3g)' % (res['reason'], res['W'], res['L']))
    return res
