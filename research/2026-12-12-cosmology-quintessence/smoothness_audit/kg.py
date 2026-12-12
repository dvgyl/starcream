"""Canonical scalar field with an explicit potential-slope cap (Klein-Gordon engine).

Units: reduced Planck mass M_Pl = 1 (8 pi G = 1). N = ln a = -t, t = ln(1+z).
Densities are in units of 3 H100^2 M_Pl^2, so H^2/H100^2 = B(y) + X(y).

State per trajectory: p = dphi/dN and lnU, with U = V/(3 H100^2).
  dlnU/dN = -lam(t) p                       (lam = -dlnV/dphi, exact by construction)
  dp/dN   = -(3 + eps_H) p + 3 lam U/(B+X)   (Klein-Gordon)
  X       = (U + B p^2/6) / (1 - p^2/6)      (rho = K + V, K/(3H100^2) = (B+X) p^2/6)
  eps_H   = dlnH/dN = 0.5 (dlnB/dN B/(B+X) - p^2)
Then w = (K-V)/(K+V) lies in (-1, 1) and V > 0 for every trajectory.
The field starts at rest at z = 2980 (Hubble friction freezes it there).
lam(t) is piecewise linear on knots of spacing dt_knot in 0 <= t <= T_KNOT, and constant above.
|lam| <= lam_max on every knot gives |dlnV/dphi| <= lam_max everywhere on the trajectory.
The field is monotonic when p >= 0 everywhere; then V(phi) is single-valued. A penalty enforces p >= 0.
"""
import numpy as np
from lik import (B as Bfun, BZ, BV, BK, BCF, CMB_MEAN, CMB_ICOV, C100, ALPHA, RAD, NU, NW, NK,
                 rulers, AX_B, AX_C, SN, cho_solve)

T_KNOT = 1.5                      # knots cover 0 < z < 3.48
TGRID = np.unique(np.r_[np.arange(0, 1.5, 0.0025), np.arange(1.5, 3.0, 0.01), np.arange(3.0, 8.0 + 1e-9, 0.05)])
TGRID = np.round(TGRID, 10)
TOP = TGRID[-1]


def dB_dt(y, b, c, mu):
    """dB/dt with t = ln y, vectorised over y (last axis) and parameters (first axis)."""
    yk = y[..., None] * NK
    root = np.sqrt(mu[..., None, None] ** 2 + yk ** 2)
    nus = root @ NW
    dnus = (y[..., None] * NK ** 2 / root) @ NW
    core = b[..., None] + c[..., None] + RAD * y + NU * nus
    Bv = y ** 3 * core
    dBdy = 3 * y ** 2 * core + y ** 3 * (RAD + NU * dnus)
    return Bv, y * dBdy


class Engine:
    pen_w = 1e6          # penalty weight for p < 0 (non-monotonic field)

    def __init__(self, sn, knots):
        self.sn = sn
        self.knots = np.asarray(knots, float)
        zsn = sn.zhd if sn is not None else np.array([])
        self.ze = np.unique(np.r_[BZ, zsn])
        T = TGRID
        self.T = T
        self.h = np.diff(T)
        mid = 0.5 * (T[:-1] + T[1:])
        self.tt = np.empty(2 * len(T) - 1); self.tt[0::2] = T; self.tt[1::2] = mid
        self.yy = np.exp(self.tt)
        # lambda interpolation matrix: tt -> knot values (linear, constant beyond last knot)
        K = len(self.knots)
        M = np.zeros((len(self.tt), K))
        for j in range(K):
            e = np.zeros(K); e[j] = 1
            M[:, j] = np.interp(self.tt, self.knots, e) if K > 1 else 1.0
        self.M = M
        # evaluation points for distances
        te = np.log1p(self.ze)
        self.e_idx, self.e_s, self.e_h = self._loc(te)
        tb = np.log1p(BZ)
        self.b_idx, self.b_s, self.b_h = self._loc(tb)
        self.idx_b = np.searchsorted(self.ze, BZ)
        self.idx_s = np.searchsorted(self.ze, zsn) if sn is not None else None
        if sn is not None:
            if sn.mode == 'cov':
                self.W = cho_solve(sn.cf, np.eye(sn.n))
                self.W = 0.5 * (self.W + self.W.T)
            else:
                self.W = sn.W

    def _loc(self, t):
        j = np.clip(np.searchsorted(self.T, t) - 1, 0, len(self.T) - 2)
        h = self.T[j + 1] - self.T[j]
        return j, (t - self.T[j]) / h, h

    @staticmethod
    def _herm(s, h, y0, y1, d0, d1):
        h00 = 2 * s ** 3 - 3 * s ** 2 + 1; h10 = s ** 3 - 2 * s ** 2 + s
        h01 = -2 * s ** 3 + 3 * s ** 2; h11 = s ** 3 - s ** 2
        return h00 * y0 + h10 * h * d0 + h01 * y1 + h11 * h * d1

    def solve(self, b, c, mu, lnU0, lam_knots):
        """b, c, mu, lnU0: (nb,), lam_knots: (nb, K). Returns node arrays (nb, nT)."""
        nb = len(b)
        Bv, dBt = dB_dt(self.yy[None, :], b, c, mu)          # (nb, ntt)
        dlnB_dN = -dBt / Bv
        lam = lam_knots @ self.M.T                            # (nb, ntt)
        nT = len(self.T)
        P = np.zeros((nb, nT)); LU = np.zeros((nb, nT))
        p = np.zeros(nb); lu = lnU0.copy()
        P[:, -1] = p; LU[:, -1] = lu

        def rhs(p, lu, i):
            U = np.exp(lu); Bi = Bv[:, i]
            q = p * p
            X = (U + Bi * q / 6) / (1 - q / 6)
            H2 = Bi + X
            epsH = 0.5 * (dlnB_dN[:, i] * Bi / H2 - q)
            la = lam[:, i]
            return -(3 + epsH) * p + 3 * la * U / H2, -la * p

        for k in range(nT - 2, -1, -1):
            hN = self.h[k]                                    # N increases as t decreases
            i1, im, i0 = 2 * (k + 1), 2 * k + 1, 2 * k
            a1, b1 = rhs(p, lu, i1)
            a2, b2 = rhs(p + 0.5 * hN * a1, lu + 0.5 * hN * b1, im)
            a3, b3 = rhs(p + 0.5 * hN * a2, lu + 0.5 * hN * b2, im)
            a4, b4 = rhs(p + hN * a3, lu + hN * b3, i0)
            p = p + hN / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            lu = lu + hN / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            P[:, k] = p; LU[:, k] = lu
        Bn = Bv[:, 0::2]
        U = np.exp(LU); q = P * P
        X = (U + Bn * q / 6) / (1 - q / 6)
        return dict(P=P, LU=LU, X=X, B=Bn, lam=lam[:, 0::2], Bmid=Bv[:, 1::2])

    def chi2(self, theta, want=False):
        """theta: (nb, 4+K) = b, c, mu, lnU0, lam knots. Returns chi2 (nb,) and penalty (nb,)."""
        theta = np.atleast_2d(theta)
        b, c, mu, lnU0 = theta[:, 0], theta[:, 1], theta[:, 2], theta[:, 3]
        S = self.solve(b, c, mu, lnU0, theta[:, 4:])
        X, Bn, P = S['X'], S['B'], S['P']
        T = self.T; h = self.h
        lnX = np.log(X)
        gX = (Bn + X) * P * P / X                             # dlnX/dt = g
        f = np.exp(T) / np.sqrt(Bn + X)                       # dD/dt in units c/H100
        lnXm = 0.5 * (lnX[:, :-1] + lnX[:, 1:]) + h / 8 * (gX[:, :-1] - gX[:, 1:])
        fm = np.exp(0.5 * (T[:-1] + T[1:])) / np.sqrt(S['Bmid'] + np.exp(lnXm))
        seg = h / 6 * (f[:, :-1] + 4 * fm + f[:, 1:])
        D = np.concatenate([np.zeros((len(b), 1)), np.cumsum(seg, axis=1)], axis=1)
        nb = len(b)
        out = np.zeros(nb); parts = []
        j, s, hh = self.e_idx, self.e_s, self.e_h
        De = self._herm(s, hh, D[:, j], D[:, j + 1], f[:, j], f[:, j + 1])
        jb, sb, hb = self.b_idx, self.b_s, self.b_h
        lnXb = self._herm(sb, hb, lnX[:, jb], lnX[:, jb + 1], gX[:, jb], gX[:, jb + 1])
        RU = np.array([rulers(b[i], c[i], mu[i]) for i in range(nb)])
        CS = np.zeros(nb)
        if self.sn is not None:                               # batched SN term (one BLAS-3 product)
            Rm = ALPHA * np.log((1 + self.sn.zhel) * (C100 / RU[:, :1]) * De[:, self.idx_s]) - self.sn.obs
            num = Rm @ self.sn.W1
            CS = np.einsum('ij,ij->i', Rm, Rm @ self.W) - num * num / self.sn.S
        for i in range(nb):
            rd, rs, zs = RU[i]
            A = C100 / rd
            m = A * De[i]
            ts = np.log1p(zs)
            jj = int(np.searchsorted(T, ts) - 1); ss = (ts - T[jj]) / h[jj]
            mstar = A * self._herm(ss, h[jj], D[i, jj], D[i, jj + 1], f[i, jj], f[i, jj + 1])
            theta_s = rs / rd / mstar
            mb = m[self.idx_b]
            Bbi = Bfun(1 + BZ, b[i], c[i], mu[i])
            dh = A / np.sqrt(Bbi + np.exp(lnXb[i]))
            pred = np.where(BK == 'DM', mb, np.where(BK == 'DH', dh, np.cbrt(BZ * mb * mb * dh)))
            rb = pred - BV
            cb = rb @ cho_solve(BCF, rb)
            rc = np.array([theta_s, b[i], c[i]]) - CMB_MEAN
            cc = rc @ CMB_ICOV @ rc
            cs = CS[i]
            out[i] = cb + cc + cs
            if want:
                Xs = np.exp(np.interp(ts, T, lnX[i])); Bs = float(Bfun(1 + zs, b[i], c[i], mu[i]))
                parts.append(dict(total=out[i], bao=cb, cmb=cc, sn=cs, theta=theta_s, xs_over_bs=Xs / Bs,
                                  x0=X[i, 0], H0=100 * np.sqrt(Bn[i, 0] + X[i, 0])))
        pen = self.pen_w * np.sum(np.minimum(P, 0) ** 2, axis=1)
        if want:
            return out, pen, parts, S
        return out, pen
