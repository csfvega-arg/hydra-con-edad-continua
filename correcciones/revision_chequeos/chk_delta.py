import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
"""Chequeo independiente 1: Delta(lambda) desde las DEFINICIONES (eq. Ahat-def) con
cuadratura adaptativa (scipy.quad) y la forma hipergeometrica de I_S (mpmath), comparado con
las formas cerradas de model.py / count_controlled._delta."""
import sys
sys.path.insert(0, _ROOT)
sys.path.insert(0, _ROOT + '/correcciones/codigo')
import numpy as np, mpmath as mp
from scipy.integrate import quad
from model import Model
from count_controlled import _delta

mp.mp.dps = 30


def cquad(f, a, b):
    re = quad(lambda x: f(x).real, a, b, limit=2000, epsabs=1e-14, epsrel=1e-12)[0]
    im = quad(lambda x: f(x).imag, a, b, limit=2000, epsabs=1e-14, epsrel=1e-12)[0]
    return re + 1j * im


def delta_def(R0, al, be, rho, lam, a1=0.3, a2=0.6, ad=0.9, mj=0.3, ma=0.7, ms=4.1, mu1=0.5):
    # equilibrium written from scratch (Lemma 3.2, eq. occ, pstar)
    h = a2 - a1
    bA = 1.0 / (np.exp(-mj * a1) * (1 - np.exp(-ma * h)) / ma)
    K = np.log(R0) / (1 + mu1 * a1)
    m = mj + mu1 * K
    def Pi(a):
        if a < a1: return np.exp(-m * a)
        if a < a2: return np.exp(-m * a1 - ma * (a - a1))
        return np.exp(-m * a1 - ma * h) * ((ad - a) / (ad - a2)) ** ms
    gam = lambda a: al if a < a1 else (be if a < a2 else rho)
    v = sum(quad(lambda a: gam(a) * Pi(a), lo, hi, epsabs=1e-14)[0] for lo, hi in [(0, a1), (a1, a2), (a2, ad)])
    B = K / v
    bK = R0 * bA * np.exp(-K)
    G = lambda a: mu1 * (np.exp(lam * min(a, a1)) - 1) / lam
    segs = [(0, a1), (a1, a2), (a2, ad)]
    A00 = cquad(lambda a: np.exp(-lam * a) * bK * Pi(a), a1, a2)
    A01 = -B * cquad(lambda a: np.exp(-lam * a) * bK * Pi(a) * G(a), a1, a2)
    A10 = sum(cquad(lambda a: np.exp(-lam * a) * gam(a) * Pi(a), lo, hi) for lo, hi in segs)
    A11 = -B * sum(cquad(lambda a: np.exp(-lam * a) * gam(a) * Pi(a) * G(a), lo, hi) for lo, hi in segs)
    return (1 - A00) * (1 - A11) - A10 * (-B + A01)


def IS_hyp(lam, ms, T=0.3, ad=0.9):
    lam = mp.mpc(lam)
    return complex(T / (ms + 1) * mp.exp(-lam * ad) * mp.hyp1f1(ms + 1, ms + 2, lam * T))


if __name__ == '__main__':
    rng = np.random.default_rng(123)
    worst = 0
    print('--- Delta: definiciones (quad) vs formas cerradas (_delta de count_controlled) ---')
    for _ in range(25):
        R0 = float(np.exp(rng.uniform(np.log(1.05), np.log(60))))
        al, be, rho = rng.uniform(0, 6), rng.uniform(0, 6), rng.uniform(0, 80)
        ms = float(rng.choice([0.25, 1.0, 4.1, 12.0]))
        lam = complex(rng.uniform(-0.5, 1.0), rng.uniform(0.01, 40))
        M = Model(R0, al, be, rho, nGL=200, ms=ms)
        d1 = _delta(M, lam, 400)[0]
        d2 = delta_def(R0, al, be, rho, lam, ms=ms)
        err = abs(d1 - d2)
        worst = max(worst, err)
        print('R0=%6.2f al=%.2f be=%.2f rho=%5.1f ms=%5.2f lam=%s  |diff|=%.2e' % (R0, al, be, rho, ms, np.round(lam, 3), err))
    print('max |diff| =', worst)
    print('--- I_S: cuadratura con s=u^3 (como count_controlled) vs 1F1 (mpmath) ---')
    from scipy.special import roots_legendre
    for ms in [0.25, 0.5, 1.0, 4.1, 7.0, 12.0]:
        worst = 0; worst_plain = 0
        for w in [0.5, 5, 20, 50, 100, 150, 210, 300, 400]:
            lam = 1j * w
            W = w
            nGL = int(max(300, 3 * W * 0.3 + 150))
            x, wq = roots_legendre(nGL); u = 0.5 * (x + 1)
            s, ws = u ** 3, 0.5 * wq * 3 * u ** 2
            Iq = 0.3 * np.exp(-lam * 0.9) * np.sum(np.exp(lam * 0.3 * s) * s ** ms * ws)
            # plain Gauss-Legendre with nGL=200/400 as in model.py (used by count_rhp/leading_root)
            x2, w2 = roots_legendre(200); s2 = 0.5 * (x2 + 1); w2 = 0.5 * w2
            Ip = 0.3 * np.exp(-lam * 0.9) * np.sum(np.exp(lam * 0.3 * s2) * s2 ** ms * w2)
            Ih = IS_hyp(lam, ms)
            worst = max(worst, abs(Iq - Ih)); worst_plain = max(worst_plain, abs(Ip - Ih))
        print('ms=%5.2f  max|I_S(u^3, nGL adapt.) - 1F1| = %.2e   max|I_S(GL plano, n=200) - 1F1| = %.2e' % (ms, worst, worst_plain))
