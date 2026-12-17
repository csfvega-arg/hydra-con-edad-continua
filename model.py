"""Independent re-implementation of the 3-stage Gurtin-MacCamy model
(Moreno & Sanchez de la Vega).  Used to verify every number in the paper.
"""
import numpy as np
from scipy.special import roots_legendre

BASE = dict(a1=0.3, a2=0.6, ad=0.9, mj=0.3, ma=0.7, ms=4.1, mu1=0.5)


class Model:
    def __init__(self, R0, al, be, rho, nGL=400, **kw):
        p = dict(BASE); p.update(kw)
        self.__dict__.update(p)
        self.R0, self.al, self.be, self.rho = R0, al, be, rho
        self.h = self.a2 - self.a1
        # normalisation (15)
        self.bA = self.ma * np.exp(self.mj * self.a1) / (1 - np.exp(-self.ma * self.h))
        self.L = np.log(R0)
        self.c = 1.0 / (1 + self.mu1 * self.a1)
        self.K = self.c * self.L                      # (18)
        self.m = self.mj + self.mu1 * self.K          # (19)
        a1, h, m, ma = self.a1, self.h, self.m, self.ma
        self.Jt = (1 - np.exp(-m * a1)) / m
        self.At = np.exp(-m * a1) * (1 - np.exp(-ma * h)) / ma
        self.cS = np.exp(-m * a1 - ma * h) * (self.ad - self.a2)
        self.St = self.cS / (self.ms + 1)
        self.v = al * self.Jt + be * self.At + rho * self.St
        self.B = self.K / self.v                      # (20)
        self.J, self.A, self.S = self.B * self.Jt, self.B * self.At, self.B * self.St
        self.P = self.J + self.A + self.S
        x, w = roots_legendre(nGL)
        self.gl_s = 0.5 * (x + 1); self.gl_w = 0.5 * w

    # ---------- survival and kernels --------------------------------------
    def Pi(self, a):
        a = np.asarray(a, float)
        a1, a2, ad = self.a1, self.a2, self.ad
        out = np.where(a < a1, np.exp(-self.m * a),
              np.where(a < a2, np.exp(-self.m * a1 - self.ma * (a - a1)),
                       np.exp(-self.m * a1 - self.ma * self.h) *
                       np.clip((ad - a) / (ad - a2), 0, None) ** self.ms))
        return np.where(a >= ad, 0.0, out)

    def gamma(self, a):
        a = np.asarray(a, float)
        return np.where(a < self.a1, self.al, np.where(a < self.a2, self.be,
                        np.where(a < self.ad, self.rho, 0.0)))

    # ---------- closed forms of the paper ----------------------------------
    def IS(self, lam):
        lam = np.atleast_1d(np.asarray(lam, complex))
        T = self.ad - self.a2
        s = self.gl_s[None, :]
        integ = np.exp(lam[:, None] * T * s) * s ** self.ms
        return T * np.exp(-lam * self.ad) * (integ @ self.gl_w)

    def Ahat(self, lam):
        """closed forms in Section 3.1 of the paper"""
        lam = np.atleast_1d(np.asarray(lam, complex))
        a1, a2, h, m, ma, K, B, mu1 = self.a1, self.a2, self.h, self.m, self.ma, self.K, self.B, self.mu1
        E = np.exp(-(lam + m) * a1)
        F = -np.expm1(-(lam + ma) * h) / (lam + ma)
        A00 = self.R0 * self.bA * np.exp(-K) * E * F
        IS = self.IS(lam)
        cSr = np.exp(-m * a1 - ma * h)
        A10 = self.al * (-np.expm1(-(lam + m) * a1)) / (lam + m) + self.be * E * F + self.rho * cSr * IS
        g = np.expm1(lam * a1) / lam
        X = -np.expm1(-m * a1) / m
        Y = -np.expm1(-(lam + m) * a1) / (lam + m)
        A01 = -B * mu1 * g * A00
        # paper's A11 (beta-term written with e^{-[m-mu_a]a1}(...))
        bterm = g * np.exp(-(m - ma) * a1) * (np.exp(-(lam + ma) * a1) - np.exp(-(lam + ma) * a2)) / (lam + ma)
        A11 = -B * mu1 * (self.al * (X - Y) / lam + self.be * bterm + self.rho * g * cSr * IS)
        return A00, A10, A01, A11

    def Delta(self, lam):
        A00, A10, A01, A11 = self.Ahat(lam)
        a01 = -self.B
        return (1 - A00) * (1 - A11) - A10 * (a01 + A01)

    # ---------- brute-force quadrature of the DEFINITIONS (22) -------------
    def Ahat_quad(self, lam, n=40000):
        """Laplace transforms computed directly from the definitions of the
        kernels, without the paper's algebra (midpoint rule in age)."""
        ad = self.ad
        t = (np.arange(n) + 0.5) * ad / n; dt = ad / n
        Pi = self.Pi(t)
        beta = np.where((t >= self.a1) & (t < self.a2), self.R0 * self.bA * np.exp(-self.K), 0.0)
        gam = self.gamma(t)
        e = np.exp(-lam * t)
        A00 = np.sum(e * beta * Pi) * dt
        A10 = np.sum(e * gam * Pi) * dt
        # direct eigenfunction form: U(a)=Pi e^{-lam a}[b0 - B k0 G(a)],
        # G(a)=mu1 int_0^{min(a,a1)} e^{lam s} ds
        G = self.mu1 * np.expm1(lam * np.minimum(t, self.a1)) / lam
        A01 = -self.B * np.sum(e * beta * Pi * G) * dt
        A11 = -self.B * np.sum(e * gam * Pi * G) * dt
        return A00, A10, A01, A11

    def Delta_quad(self, lam):
        A00, A10, A01, A11 = self.Ahat_quad(lam)
        return (1 - A00) * (1 - A11) - A10 * (-self.B + A01)

    # ---------- root counting (argument principle) -------------------------
    def count_rhp(self, W=150.0, eps=1e-7, dw=0.01):
        w = np.arange(0, W + dw, dw)
        D = self.Delta(eps + 1j * w)
        ph = np.unwrap(np.angle(D))
        # winding over [-W,W] = 2*(ph(W)-ph(0)) by conjugate symmetry
        wind = 2 * (ph[-1] - ph[0]) / (2 * np.pi)
        return int(round(-wind)), np.max(np.abs(D[w > W - 5] - 1))

    def roots_near(self, guesses, tol=1e-12, it=60):
        out = []
        for z in guesses:
            z = complex(z)
            for _ in range(it):
                f = self.Delta(z)[0]
                d = 1e-7
                fp = (self.Delta(z + d)[0] - self.Delta(z - d)[0]) / (2 * d)
                dz = f / fp
                z -= dz
                if abs(dz) < tol:
                    break
            if abs(self.Delta(z)[0]) < 1e-9:
                out.append(z)
        return out

    def leading_root(self, W=150.0, wgrid=None):
        """locate leading root: scan |Delta| on a grid of the strip, then Newton"""
        if wgrid is None:
            wgrid = np.arange(0, 40, 0.25)
        xs = np.arange(-3, 1.5, 0.1)
        X, Y = np.meshgrid(xs, wgrid)
        Z = (X + 1j * Y).ravel()
        D = np.abs(self.Delta(Z)).reshape(X.shape)
        # local minima as guesses
        idx = np.argsort(D.ravel())[:60]
        guesses = Z[idx]
        roots = self.roots_near(guesses)
        roots = [r for r in roots if r.imag >= -1e-9]
        uniq = []
        for r in roots:
            if all(abs(r - u) > 1e-6 for u in uniq):
                uniq.append(r)
        uniq.sort(key=lambda r: -r.real)
        return uniq


def threshold_R0(al, be, rho, lo=1.0001, hi=60.0, tol=1e-4, **kw):
    """smallest R0 in (lo,hi] at which a root crosses to Re>0 (bisection on count)"""
    if Model(hi, al, be, rho, **kw).count_rhp()[0] == 0:
        return np.nan
    if Model(lo, al, be, rho, **kw).count_rhp()[0] > 0:
        return lo
    while hi - lo > tol * hi:
        mid = np.sqrt(lo * hi)
        if Model(mid, al, be, rho, **kw).count_rhp()[0] > 0:
            hi = mid
        else:
            lo = mid
    return hi
