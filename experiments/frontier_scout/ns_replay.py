"""Zero-dependency TOV + tidal-Love replay (standard library only).

Uses the Lindblom (1992) enthalpy form. The independent variable is the log-enthalpy
h = int dP/(eps + P). A first-order phase transition keeps P (and h) fixed, so each
density jump happens at one known h node. Fixed-step RK4 between nodes is enough.

EOS = SLy crust (Read et al. 2009, Table II) + one outer-core polytrope through
(n_t, P_t) + staircase above P_t (c_s^2 = 1/3 segments, jumps d_eps at P nodes).
Units: pressures and energy densities in MeV/fm^3; TOV in km; G = c = 1.
"""
import math

MEV_FM3 = 1.32335e-6         # MeV/fm^3 -> km^-2
MSUN_KM = 1.476625
GCC = 5.60959e-13            # (g/cm^3) c^2 -> MeV/fm^3
M_U_G = 1.66054e-24
C2 = 1.0 / 3.0
_G = [1.58425, 1.28733, 0.62223, 1.35692]
_K = [6.80110e-9, 1.06186e-6, 1.06186e-6 * 3.78358e11 ** (1.28733 - 0.62223), 3.99874e-8]
_RHO = [0.0, 2.44034e7, 3.78358e11, 2.62780e12]


class ReplayEOS:
    def __init__(self, n_t, P_t, Gc, steps):
        rho_t = n_t * 1e39 * M_U_G
        Kc = (P_t / GCC) / rho_t ** Gc
        rho_j = (_K[3] / Kc) ** (1.0 / (Gc - _G[3]))
        if not (_RHO[3] < rho_j < rho_t):
            raise ValueError("bad crust-core join")
        self.G, self.K, self.rb = _G + [Gc], _K + [Kc], _RHO + [rho_j]
        a = [0.0]
        for i in range(1, 5):
            r = self.rb[i]
            e_prev = (1 + a[i - 1]) * r + self.K[i - 1] / (self.G[i - 1] - 1) * r ** self.G[i - 1]
            a.append(e_prev / r - 1 - self.K[i] / (self.G[i] - 1) * r ** (self.G[i] - 1))
        self.a = a
        # enthalpy at each polytrope boundary: e^h = 1 + a + K G/(G-1) rho^(G-1)
        self.hb = [0.0] + [math.log(1 + a[i] + self.K[i] * self.G[i] / (self.G[i] - 1) * self.rb[i] ** (self.G[i] - 1))
                           for i in range(1, 5)]
        self.P_t = P_t
        self.eps_t = GCC * ((1 + a[4]) * rho_t + Kc / (Gc - 1) * rho_t ** Gc)
        self.h_t = math.log((self.eps_t + P_t) / (GCC * rho_t))
        # staircase segments: (h_start, P_start, eps_start)
        self.segs = [(self.h_t, P_t, self.eps_t)]
        for Pn, de in steps:
            h0, P0, e0 = self.segs[-1]
            if Pn < P0:
                raise ValueError("nodes must increase")
            hn = h0 + 0.25 * math.log((4 * Pn + e0 - 3 * P0) / (e0 + P0))
            en = e0 + (Pn - P0) / C2
            if Pn == P0:
                self.segs[-1] = (h0, P0, e0 + de)
            else:
                self.segs.append((hn, Pn, en + de))

    def state(self, h):
        """(P, eps, c_s^2) at log-enthalpy h; at a node h, returns the high-density side."""
        if h < self.h_t:
            i = max(j for j in range(5) if h >= self.hb[j])
            G, K, a = self.G[i], self.K[i], self.a[i]
            x = (math.exp(h) - 1 - a) * (G - 1) / (K * G)
            if x <= 0:
                return 0.0, 0.0, 1e-9
            rho = x ** (1 / (G - 1))
            P = GCC * K * rho ** G
            e = GCC * ((1 + a) * rho + K / (G - 1) * rho ** G)
            return P, e, G * P / (e + P)
        h0, P0, e0 = self.segs[0]
        for s in self.segs:
            if h >= s[0]:
                h0, P0, e0 = s
        P = ((e0 + P0) * math.exp(4 * (h - h0)) - (e0 - 3 * P0)) / 4
        return P, e0 + (P - P0) / C2, C2

    def h_of_P(self, P):
        if P <= self.P_t:
            raise ValueError("central pressure must exceed P_t")
        h0, P0, e0 = self.segs[0]
        for s in self.segs:
            if P >= s[1]:
                h0, P0, e0 = s
        return h0 + 0.25 * math.log((4 * P + e0 - 3 * P0) / (e0 + P0))

    def jump_nodes(self):
        out = []
        for k, (h, P, e_above) in enumerate(self.segs):
            if k == 0:
                below = self.eps_t
            else:
                hp, Pp, ep = self.segs[k - 1]
                below = ep + (P - Pp) / C2
            if e_above - below > 0:
                out.append((h, e_above - below))
        return out


def _rhs(eos, h, r, m, y):
    P, e, c2 = eos.state(h)
    P *= MEV_FM3
    e *= MEV_FM3
    drdh = -r * (r - 2 * m) / (m + 4 * math.pi * r ** 3 * P)
    lam = 1 / (1 - 2 * m / r)
    nup = 2 * lam * (m + 4 * math.pi * r ** 3 * P) / r ** 2
    Q = 4 * math.pi * lam * (5 * e + 9 * P + (e + P) / c2) - 6 * lam / r ** 2 - nup ** 2
    dydr = -(y * y + y * lam * (1 + 4 * math.pi * r * r * (P - e)) + r * r * Q) / r
    return drdh, 4 * math.pi * r * r * e * drdh, dydr * drdh


def star(eos, Pc, nsteps=1600):
    """(M [Msun], R [km], Lambda) for central pressure Pc [MeV/fm^3]."""
    hc = eos.h_of_P(Pc)
    _, ec, _ = eos.state(hc)
    Pck, eck = Pc * MEV_FM3, ec * MEV_FM3
    dh0 = 1e-7 * hc
    r = math.sqrt(3 * dh0 / (2 * math.pi * (eck + 3 * Pck)))
    m = 4 * math.pi / 3 * eck * r ** 3
    y = 2.0
    nodes = sorted([(h, de) for h, de in eos.jump_nodes() if h < hc], reverse=True)
    # integrate in t = sqrt(hc - h): removes the 1/sqrt(hc - h) behaviour of dr/dh at the centre
    edges = [math.sqrt(dh0)] + [math.sqrt(hc - h) for h, _ in nodes] + [math.sqrt(hc)]

    def f(t, rr, mm, yy, side):
        hh = hc - t * t + side
        d = _rhs(eos, max(hh, 1e-15), rr, mm, yy)
        return (-2 * t * d[0], -2 * t * d[1], -2 * t * d[2])

    tmax = edges[-1]
    for k in range(len(edges) - 1):
        ta, tb = edges[k], edges[k + 1]
        n = max(60, int(nsteps * (tb - ta) / tmax))
        dt = (tb - ta) / n
        t = ta
        for i in range(n):
            k1 = f(t, r, m, y, -1e-13)
            k2 = f(t + dt / 2, r + dt / 2 * k1[0], m + dt / 2 * k1[1], y + dt / 2 * k1[2], 0.0)
            k3 = f(t + dt / 2, r + dt / 2 * k2[0], m + dt / 2 * k2[1], y + dt / 2 * k2[2], 0.0)
            k4 = f(t + dt, r + dt * k3[0], m + dt * k3[1], y + dt * k3[2], 1e-13)
            r += dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            m += dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            y += dt / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            t = ta + (i + 1) * dt
        if k < len(nodes):
            de = nodes[k][1] * MEV_FM3
            P = eos.state(nodes[k][0])[0] * MEV_FM3
            y -= 4 * math.pi * r ** 3 * de / (m + 4 * math.pi * r ** 3 * P)
    C = m / r
    num = 8 * C ** 5 / 5 * (1 - 2 * C) ** 2 * (2 + 2 * C * (y - 1) - y)
    den = (2 * C * (6 - 3 * y + 3 * C * (5 * y - 8)) + 4 * C ** 3 * (13 - 11 * y + C * (3 * y - 2) + 2 * C * C * (1 + y))
           + 3 * (1 - 2 * C) ** 2 * (2 - y + 2 * C * (y - 1)) * math.log(1 - 2 * C))
    return m / MSUN_KM, r, 2 / 3 * (num / den) / C ** 5


def summarize(eos, m_target=1.4, n=48, Pmax=3000.0):
    """Global M_max over all branches; min R and min Lambda over stable stars with M = m_target."""
    lo = math.log(eos.P_t * 1.02)
    grid = [math.exp(lo + (math.log(Pmax) - lo) * i / (n - 1)) for i in range(n)]
    seq = [(P,) + star(eos, P) for P in grid]
    Ms = [s[1] for s in seq]
    Mmax = max(Ms)
    gr = (math.sqrt(5) - 1) / 2
    for k in range(1, n - 1):
        if Ms[k] >= Ms[k - 1] and Ms[k] >= Ms[k + 1]:
            a, b = math.log(grid[k - 1]), math.log(grid[k + 1])
            for _ in range(24):
                x1, x2 = b - gr * (b - a), a + gr * (b - a)
                if star(eos, math.exp(x1))[0] > star(eos, math.exp(x2))[0]:
                    b = x2
                else:
                    a = x1
            Mmax = max(Mmax, star(eos, math.exp(0.5 * (a + b)))[0])
    Rmin, Lmin = math.inf, math.inf
    for k in range(n - 1):
        if Ms[k] < m_target <= Ms[k + 1]:
            a, b = math.log(grid[k]), math.log(grid[k + 1])
            for _ in range(34):
                mid = 0.5 * (a + b)
                if star(eos, math.exp(mid))[0] < m_target:
                    a = mid
                else:
                    b = mid
            _, R, L = star(eos, math.exp(0.5 * (a + b)))
            Rmin, Lmin = min(Rmin, R), min(Lmin, L)
    return Mmax, Rmin, Lmin
