import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
"""Chequeo independiente 2: espectro del esquema de caracteristicas de pde.py linealizado.
Se calcula el equilibrio DISCRETO del esquema (punto fijo exacto del paso, sin simular), la
jacobiana analitica del paso p^n -> p^{n+1} y sus autovalores mu; lambda_N = log(mu)/da.
Se compara (i) el autovalor dominante con la raiz principal de Delta (independiente de la
formula cerrada) y (ii) el umbral discreto R0c_N (biseccion en |mu|=1) con R0c = 4.9967 y con
los R0c_N = 4.964/4.976/4.983 que el manuscrito obtiene ajustando amplitudes de ciclos."""
import sys
sys.path.insert(0, _ROOT)
import numpy as np
from scipy.optimize import brentq
from model import Model


def setup(R0, al, be, rho, N, **kw):
    M = Model(R0, al, be, rho, **kw)
    ad, a1, a2 = M.ad, M.a1, M.a2
    da = ad / N
    edges = np.arange(N + 1) * da
    lo = edges[:-1] + da / 2; hi = lo + da
    seg = lambda x0, x1, A, Bb: np.clip(np.minimum(x1, Bb) - np.maximum(x0, A), 0, None)
    lj = seg(lo, hi, 0, a1); la = seg(lo, hi, a1, a2)
    s0 = np.maximum(lo, a2)
    with np.errstate(divide='ignore', invalid='ignore'):
        sen = np.where(hi > a2, np.where(hi < ad, M.ms * np.log((ad - s0) / (ad - hi)), np.inf), 0.0)
    S0 = np.exp(-(M.mj * lj + M.ma * la + sen))
    ctr = edges[:-1] + da / 2
    gam = M.gamma(ctr)
    adult = ((ctr >= a1) & (ctr < a2)).astype(float)
    return M, da, lj, S0, gam, adult


def discrete_eq(M, da, lj, S0, gam, adult):
    N = len(S0)
    def prof(K):
        fac = S0 * np.exp(-M.mu1 * K * lj)
        q = np.ones(N)
        q[1:] = np.cumprod(fac[:-1])
        return q, fac
    def F(K):  # birth condition with unit B
        q, _ = prof(K)
        return M.R0 * M.bA * np.exp(-K) * da * np.dot(adult, q) - 1
    K = brentq(F, 1e-12, 50)
    q, fac = prof(K)
    B = K / (da * np.dot(gam, q))
    return K, B * q, fac


def jacobian(M, da, lj, S0, gam, adult):
    K, p, fac = discrete_eq(M, da, lj, S0, gam, adult)
    N = len(p)
    J = np.zeros((N, N))
    # newp[i+1] = p[i]*fac_i(K),  K = da*gam.p
    idx = np.arange(N - 1)
    J[idx + 1, idx] = fac[:-1]
    J[1:, :] += np.outer(p[:-1] * fac[:-1] * (-M.mu1 * lj[:-1]), da * gam)
    # newp[0] = R0 bA e^{-K} da sum(adult*newp)
    c = M.R0 * M.bA * np.exp(-K) * da
    S = np.dot(adult, p)              # at the fixed point newp = p
    J[0, :] = c * (adult @ J) - c * S * da * gam
    return J, K, p


def leading(R0, N, al=1, be=1, rho=20, **kw):
    args = setup(R0, al, be, rho, N, **kw)
    J, K, p = jacobian(*args)
    mu = np.linalg.eigvals(J)
    da = args[1]
    lam = np.log(mu.astype(complex)) / da
    lam = lam[np.isfinite(lam)]
    o = np.argsort(-lam.real)
    return lam[o], K, p, args[0]


if __name__ == '__main__':
    print('--- equilibrio discreto vs exacto (alpha=beta=1, rho=20) ---')
    for N in [900, 1800, 3600]:
        for R0 in [1.3, 4.0]:
            args = setup(R0, 1, 1, 20, N)
            K, p, _ = discrete_eq(*args)
            M, da = args[0], args[1]
            print('N=%d R0=%.1f  rel.err K*=%.2e  P*=%.2e' % (N, R0, abs(K / M.K - 1), abs(p.sum() * da / M.P - 1)))
    print('--- autovalor dominante del esquema vs raiz de Delta ---')
    for R0 in [3.0, 4.0, 4.5, 5.5, 6.0, 7.0]:
        z = Model(R0, 1, 1, 20).leading_root()[0]
        s = []
        for N in [900, 1800]:
            lam, *_ = leading(R0, N)
            l1 = lam[0]
            s.append(l1)
        rich = 2 * s[1] - s[0]
        print('R0=%.1f  Delta: %.5f%+.5fi | esquema N=900: %.5f%+.5fi  N=1800: %.5f%+.5fi  Richardson: %.5f%+.5fi' % (
            R0, z.real, abs(z.imag), s[0].real, abs(s[0].imag), s[1].real, abs(s[1].imag), rich.real, abs(rich.imag)))
    print('--- umbral del esquema discreto R0c_N (biseccion en Re lambda_N = 0) ---')
    out = {}
    for N in [900, 1800]:
        f = lambda R: leading(R, N)[0][0].real
        Rc = brentq(f, 4.6, 5.2, xtol=1e-5)
        out[N] = Rc
        print('N=%d  R0c_N=%.4f' % (N, Rc), flush=True)
    print('extrapolacion Richardson (orden 1): R0c = %.4f' % (2 * out[1800] - out[900]))
