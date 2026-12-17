import numpy as np
from model import Model, BASE

a1, a2 = BASE['a1'], BASE['a2']; h = a2 - a1


def R0_of(mj, ma, b):
    return b * np.exp(-mj * a1) * (1 - np.exp(-ma * h)) / ma


def Pstar(al, be, rho, b, mj=0.3, ma=0.7, ms=4.1):
    R0 = R0_of(mj, ma, b)
    if R0 <= 1:
        return 0.0
    return Model(R0, al, be, rho, mj=mj, ma=ma, ms=ms, nGL=16).P


def fd(f, x, eps=1e-6):
    return (f(x + eps) - f(x - eps)) / (2 * eps)


def prop7(al, be, rho, R0, mj=0.3, ma=0.7, ms=4.1):
    """formulas (39)-(41) of the paper, relative derivatives"""
    M = Model(R0, al, be, rho, mj=mj, ma=ma, ms=ms, nGL=16)
    L, c, m, mu1 = M.L, M.c, M.m, M.mu1
    fJ, fA, fS = M.J / M.P, M.A / M.P, M.S / M.P
    w = np.array([al, be, rho]); f = np.array([fJ, fA, fS])
    wbar = M.K / M.P
    tauJ = 1 / m - a1 * np.exp(-m * a1) / (1 - np.exp(-m * a1))
    sA = 1 / ma - h * np.exp(-ma * h) / (1 - np.exp(-ma * h))
    cov = lambda x: np.sum(f * (x - np.sum(f * x)) * (w - wbar))
    d_s = fS * (rho - wbar) / ((ms + 1) * wbar)
    wAS = (be * M.A + rho * M.S) / (M.A + M.S)
    d_j = -a1 / L + c * fJ * (1 - fJ) * (a1 - tauJ) * (wAS - al) / wbar
    delta = np.array([c * mu1 * sA * tauJ, -c * sA, -h + c * mu1 * a1 * sA])
    d_a = -sA / L - cov(delta) / wbar
    # alternative check of the covariance identity for mu_j
    d_j2 = -a1 / L - cov(-c * np.array([tauJ, a1, a1])) / wbar
    return d_s, d_j, d_a, d_j2, M


def fd_all(al, be, rho, R0, mj=0.3, ma=0.7, ms=4.1):
    M0 = Model(R0, al, be, rho, mj=mj, ma=ma, ms=ms, nGL=16)
    b = R0 * M0.bA
    P0 = M0.P
    ds = fd(lambda x: Pstar(al, be, rho, b, mj, ma, x), ms) / P0
    dj = fd(lambda x: Pstar(al, be, rho, b, x, ma, ms), mj) / P0
    dA = fd(lambda x: Pstar(al, be, rho, b, mj, x, ms), ma) / P0
    return ds, dj, dA
