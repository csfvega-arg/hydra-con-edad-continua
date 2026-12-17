"""Root count of the characteristic equation (4.5) with explicit error control
(Referee 2, Major 2).  Replaces count_rhp of model.py in the revised computations.

Notation: Delta(lambda) as in model.py (closed forms of Section 4); the contour is the line
Re(lambda)=eps (eps=1e-7 as in the submitted version) closed by a large half-circle.

Three controls:
 1. Frequency truncation (tail bound).  For Re(lambda)>=0 and |lambda|>=r,
        |Delta(lambda)-1| <= C(r)   (explicit, decreasing in r; function tail_bound),
    obtained by integrating by parts each transform (|L[f](lambda)| <= (|f(0+)|+TV(f))/|lambda|
    for Re(lambda)>=0) and using |lambda+m|,|lambda+mu_a|>=|lambda|.  We take W with C(W)<=1/2;
    then Re(Delta)>1/2 on the line for |omega|>=W and on the half-circle, so these parts of the
    contour contribute exactly the principal value of the argument (no hidden turns).
 2. Change of argument between samples (Lipschitz bound).  For Re(lambda)>=0,
        |Delta'(lambda)| <= L,
    L = n00'(1+n11) + (1+n00) n11' + n10'(B*+n01) + n10 n01',  n_ij = int|k_ij|, n_ij' = int a|k_ij|
    (function lipschitz_bound; the kernels k_ij are those of (4.4), the lambda-dependence of
    G(a,lambda) being bounded by mu1*min(a,a1) and mu1*int_0^min(a,a1)(a-s)ds).
    Consecutive samples omega_k < omega_{k+1} on [0,W] are accepted only if
        L (omega_{k+1}-omega_k) + 2 delta_eval <= theta |Delta(eps+i omega_k)|,  theta=1/2,
    so Delta stays in the disc of radius theta|Delta_k| around Delta_k, which excludes 0:
    the increment of arg Delta on that interval is the principal value of arg(Delta_{k+1}/Delta_k),
    and |Delta| >= (1-theta)|Delta_k| - delta_eval on the interval.  delta_eval is an a-posteriori
    estimate of the evaluation error (10 x the change of Delta when the Gauss-Legendre order of
    I_S is doubled).
 3. Roots near the imaginary axis.  With m_low = min over the contour of the lower bound of |Delta|,
    if m_low > L*eps there is no root with 0 <= Re(lambda) <= eps (a root lambda_0 there would give
    |Delta(eps+i Im lambda_0)| <= L*eps).  Then the count equals the number of roots with
    Re(lambda) >= 0, and none lies on the imaginary axis.  strip_ok reports this check.

The count (with multiplicity) of roots with Re(lambda)>eps is
    N = (Arg Delta(eps+iW) - Phi(W))/pi,   Phi = continuous argument along [0,W], Phi(0)=0,
by the symmetry Delta(conj)=conj(Delta) (Delta(eps) is real and positive, checked).
The procedure is rigorous up to floating-point rounding (no interval arithmetic).
"""
import numpy as np
from scipy.integrate import quad


def _stage_int(M, f):
    """int_0^{a_dag} f(a) da split at the stage boundaries (f smooth on each stage)"""
    tot = 0.0
    for lo, hi in [(0, M.a1), (M.a1, M.a2), (M.a2, M.ad)]:
        tot += quad(f, lo, hi, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
    return tot


def lipschitz_bound(M):
    a1 = M.a1
    beta_eq = M.R0 * M.bA * np.exp(-M.K)
    b = lambda a: beta_eq if M.a1 <= a < M.a2 else 0.0
    g = lambda a: float(M.gamma(a))
    Pi = lambda a: float(M.Pi(a))
    mn = lambda a: min(a, a1)
    H = lambda a: a * a / 2 if a < a1 else a * a1 - a1 * a1 / 2
    Bs, mu1 = M.B, M.mu1
    n00 = _stage_int(M, lambda a: b(a) * Pi(a))
    n00p = _stage_int(M, lambda a: a * b(a) * Pi(a))
    n10 = _stage_int(M, lambda a: g(a) * Pi(a))
    n10p = _stage_int(M, lambda a: a * g(a) * Pi(a))
    n01 = Bs * mu1 * _stage_int(M, lambda a: b(a) * Pi(a) * mn(a))
    n01p = Bs * mu1 * _stage_int(M, lambda a: b(a) * Pi(a) * H(a))
    n11 = Bs * mu1 * _stage_int(M, lambda a: g(a) * Pi(a) * mn(a))
    n11p = Bs * mu1 * _stage_int(M, lambda a: g(a) * Pi(a) * H(a))
    return n00p * (1 + n11) + (1 + n00) * n11p + n10p * (Bs + n01) + n10 * n01p


def tail_bound(M, r):
    """upper bound of |Delta(lambda)-1| for Re(lambda)>=0, |lambda|>=r"""
    a1, h, m, ma = M.a1, M.h, M.m, M.ma
    F0 = (1 - np.exp(-ma * h)) / ma
    cS = np.exp(-m * a1 - ma * h)
    Fb = (1 + np.exp(-ma * h)) / r              # |F(lambda)|
    Eb = np.exp(-m * a1)                        # |E(lambda)| <= e^{-m a1}
    ISb = 2.0 / r                               # |I_S(lambda)| (f decreasing from 1 to 0)
    b00 = Fb / F0
    b01 = M.B * M.mu1 * (2.0 / r) * Fb / F0     # |g E F| / F0 style bound: |1-e^{-lambda a1}|<=2
    b10 = M.al * (1 + Eb) / r + M.be * Eb * Fb + M.rho * cS * ISb
    b11 = M.B * M.mu1 * (M.al / r * (M.Jt + (1 + Eb) / r) + M.be * Eb * (2.0 / r) * Fb
                         + M.rho * cS * (2.0 / r) * ISb)
    return b00 + b11 + b00 * b11 + b10 * (M.B + b01)


def _delta(M, lam, nGL):
    """Delta with nGL Gauss-Legendre nodes for I_S"""
    from scipy.special import roots_legendre
    x, w = roots_legendre(nGL)
    s0, w0 = M.gl_s, M.gl_w
    M.gl_s, M.gl_w = 0.5 * (x + 1), 0.5 * w
    try:
        return M.Delta(lam)
    finally:
        M.gl_s, M.gl_w = s0, w0


def count_rhp_controlled(M, eps=1e-7, theta=0.5, h0=0.02, max_iter=60, nGL=None):
    L = lipschitz_bound(M)
    # tail: smallest W (on a doubling/bisection search) with C(W) <= 1/2
    W = 10.0
    while tail_bound(M, W) > 0.5:
        W *= 1.5
    T = M.ad - M.a2
    if nGL is None:
        nGL = int(max(200, 1.5 * W * T + 100))
    w = np.arange(0.0, W + h0 / 2, h0)
    w[-1] = W
    D = _delta(M, eps + 1j * w, nGL)
    for it in range(max_iter):
        bad = L * np.diff(w) > 0.9 * theta * np.abs(D[:-1])   # leave 10% for delta_eval
        if not bad.any():
            break
        mid = 0.5 * (w[:-1] + w[1:])[bad]
        w = np.concatenate([w, mid]); D = np.concatenate([D, _delta(M, eps + 1j * mid, nGL)])
        o = np.argsort(w); w, D = w[o], D[o]
        if len(w) > 5_000_000:
            return dict(count=None, reason='root on/near the contour', W=W, L=L)
    else:
        return dict(count=None, reason='max_iter', W=W, L=L)
    D2 = _delta(M, eps + 1j * w, 2 * nGL)
    delta_eval = 10 * np.max(np.abs(D2 - D))
    ok_steps = bool(np.all(L * np.diff(w) + 2 * delta_eval <= theta * np.abs(D[:-1])))
    assert abs(D[0].imag) < 1e-12 and D[0].real > 0
    inc = np.angle(D[1:] / D[:-1])
    Phi = np.sum(inc)
    N = (np.angle(D[-1]) - Phi) / np.pi
    m_low = float(np.min((1 - theta) * np.abs(D[:-1]) - delta_eval))
    return dict(count=int(round(N)), N_raw=float(N), W=float(W), C_W=float(tail_bound(M, W)), L=float(L),
                nsamples=int(len(w)), delta_eval=float(delta_eval), ok_steps=ok_steps,
                m_low=m_low, strip_ok=bool(m_low > L * eps), min_absD=float(np.min(np.abs(D))))
