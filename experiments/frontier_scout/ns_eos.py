"""Neutron-star EOS class 'conformal above n_t': TOV + tidal Love number engine.

EOS class (all pressures/energy densities in MeV/fm^3):
  * crust: SLy 4-piece polytrope (Read et al. 2009, PRD 79 124032, Table II)
  * outer core: one polytrope P = Kc rho^Gc through (rho_t, P_t), rho_t = n_t * m_u,
    Gc and P_t free (chiral-EFT band superset)
  * above P_t: staircase EOS. Segments with c_s^2 = c2max separated by jumps
    (first-order phase transitions, c_s^2 = 0). Every EOS with 0 <= dP/deps <= c2max
    above eps_t is a uniform limit of such staircases.
Units in TOV: km, Msun = 1.4766 km, 1 MeV/fm^3 = 1.3234e-6 km^-2 (G = c = 1).
"""
import numpy as np
from scipy.integrate import solve_ivp

MEV_FM3 = 1.32335e-6
MSUN_KM = 1.476625
GCC_TO_MEV = 5.60959e-13           # (g/cm^3) c^2 -> MeV/fm^3
M_U_G = 1.66054e-24                # g
N0 = 0.16

# Read et al. 2009 SLy crust: P[(g/cm^3)c^2] = K rho^Gamma
CRUST_G = [1.58425, 1.28733, 0.62223, 1.35692]
CRUST_K = [6.80110e-9, 1.06186e-6, 0.0, 3.99874e-8]
CRUST_K[2] = CRUST_K[1] * 3.78358e11**(1.28733 - 0.62223)   # continuity (= 53.3)
CRUST_RHO = [0.0, 2.44034e7, 3.78358e11, 2.62780e12]


class EOS:
    def __init__(self, n_t, P_t, Gc, steps, c2max=1/3):
        """steps: list of (P_node, d_eps) with P_node >= P_t increasing; jump d_eps at P_node."""
        self.c2max = c2max
        rho_t = n_t * 1e39 * M_U_G
        Pt_g = P_t / GCC_TO_MEV
        Kc = Pt_g / rho_t**Gc
        # crust join with core polytrope: K3 rho^G3 = Kc rho^Gc
        rho_j = (CRUST_K[3] / Kc) ** (1 / (Gc - CRUST_G[3]))
        if not (CRUST_RHO[3] < rho_j < rho_t):
            raise ValueError("bad crust-core join")
        self.G = CRUST_G + [Gc]
        self.K = CRUST_K + [Kc]
        self.rho_b = CRUST_RHO + [rho_j]
        a = [0.0]
        for i in range(1, 5):
            r = self.rho_b[i]
            e_prev = (1 + a[i-1]) * r + self.K[i-1] / (self.G[i-1] - 1) * r**self.G[i-1]
            a.append(e_prev / r - 1 - self.K[i] / (self.G[i] - 1) * r**(self.G[i] - 1))
        self.a = a
        self.P_b = [self.K[i] * self.rho_b[i]**self.G[i] for i in range(5)]   # g/cm^3 units
        self.P_t = P_t
        self.eps_t = self._eps_poly(Pt_g)[0] * GCC_TO_MEV
        # high-density staircase: list of (P_start, eps_start) for each c2max segment
        segs = []
        P_prev, e_prev = P_t, self.eps_t
        merged = []
        for Pn, de in sorted(steps):          # merge nodes at the same pressure into one jump
            if merged and Pn - merged[-1][0] <= 1e-9 * Pn:
                merged[-1] = (merged[-1][0], merged[-1][1] + de)
            else:
                merged.append((Pn, de))
        for Pn, de in merged:
            if Pn < P_prev:
                raise ValueError("nodes must increase")
            e_at = e_prev + (Pn - P_prev) / c2max
            segs.append((Pn, e_at, e_at + de))
            P_prev, e_prev = Pn, e_at + de
        self.segs = segs           # (P_node, eps_below, eps_above)

    def _eps_poly(self, Pg):
        i = max(j for j in range(5) if Pg >= self.P_b[j] or j == 0)
        rho = (Pg / self.K[i]) ** (1 / self.G[i])
        return (1 + self.a[i]) * rho + self.K[i] / (self.G[i] - 1) * rho**self.G[i], i, rho

    def eps(self, P):
        """MeV/fm^3 in -> (eps, c_s^2)."""
        if P < self.P_t:
            Pg = P / GCC_TO_MEV
            e, i, rho = self._eps_poly(Pg) if P > 0 else (0, 0, 0)
            if P <= 0:
                return 0.0, 1e-9
            e_mev = e * GCC_TO_MEV
            # c_s^2 = dP/deps = Gamma P / (eps + P)
            return e_mev, self.G[i] * P / (e_mev + P)
        e0, P0 = self.eps_t, self.P_t
        for Pn, e_below, e_above in self.segs:
            if P >= Pn:
                e0, P0 = e_above, Pn
        return e0 + (P - P0) / self.c2max, self.c2max

    def jumps(self):
        return [(Pn, ea - eb) for Pn, eb, ea in self.segs if ea - eb > 0]


def star(eos, Pc_mev, love=True):
    """Return (M [Msun], R [km], Lambda). Integrate in r; apply Love jump conditions at density jumps."""
    jumps = sorted([j for j in eos.jumps() if j[0] < Pc_mev], reverse=True)
    Pc = Pc_mev * MEV_FM3
    ec, _ = eos.eps(Pc_mev)
    r0 = 1e-5
    y = [4/3*np.pi*r0**3*ec*MEV_FM3, Pc, 2.0]

    def rhs(r, s):
        m, P, yy = s
        Pm = max(P / MEV_FM3, 1e-14)
        e, c2 = eos.eps(Pm)
        e *= MEV_FM3
        lam = 1 / (1 - 2*m/r)
        dP = -(e + P) * (m + 4*np.pi*r**3*P) * lam / r**2
        nup = 2 * lam * (m + 4*np.pi*r**3*P) / r**2
        Q = 4*np.pi*lam*(5*e + 9*P + (e + P)/c2) - 6*lam/r**2 - nup**2
        dy = -(yy**2 + yy*lam*(1 + 4*np.pi*r**2*(P - e)) + r**2*Q) / r
        return [4*np.pi*r**2*e, dP, dy]

    r = r0
    targets = [Pn * MEV_FM3 for Pn, _ in jumps] + [Pc * 1e-13]
    deps = [de * MEV_FM3 for _, de in jumps] + [None]
    for tgt, de in zip(targets, deps):
        ev = lambda rr, s, tgt=tgt: s[1] - tgt
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(rhs, [r, 200], y, events=ev, rtol=1e-9, atol=1e-13, method="RK45", max_step=0.2)
        r = sol.t[-1]
        y = list(sol.y[:, -1])
        if de is not None:
            m, P, yy = y
            y[2] = yy - 4*np.pi*r**3*de / (m + 4*np.pi*r**3*P)
            r *= 1 + 1e-12
    M, R, yR = y[0], r, y[2]
    if y[1] > Pc * 1e-9 or R > 150:            # surface not reached: invalid configuration
        return np.nan, np.nan, np.nan
    C = M / R
    if not love:
        return M / MSUN_KM, R, np.nan
    if not (0 < C < 0.5):
        return np.nan, np.nan, np.nan
    num = 8*C**5/5 * (1-2*C)**2 * (2 + 2*C*(yR-1) - yR)
    den = (2*C*(6 - 3*yR + 3*C*(5*yR - 8)) + 4*C**3*(13 - 11*yR + C*(3*yR - 2) + 2*C**2*(1 + yR))
           + 3*(1-2*C)**2*(2 - yR + 2*C*(yR - 1))*np.log(1 - 2*C))
    k2 = num / den
    lam_t = 2/3 * k2 / C**5
    if not (lam_t > 0):
        return np.nan, np.nan, np.nan
    return M / MSUN_KM, R, lam_t


def mr_curve(eos, n=56, Pmax=3000.0, love=True):
    """Full M(Pc) sequence up to Pmax; no early stop, so third-family (twin) branches are kept."""
    Ps = np.geomspace(eos.P_t * 1.02, Pmax, n)
    return np.array([(P,) + star(eos, P, love) for P in Ps])


def _golden(f, a, b, it=22):
    g = (np.sqrt(5) - 1) / 2
    x1, x2 = b - g*(b-a), a + g*(b-a); f1, f2 = f(x1), f(x2)
    for _ in range(it):
        if f1 > f2: b, x2, f2 = x2, x1, f1; x1 = b - g*(b-a); f1 = f(x1)
        else: a, x1, f1 = x1, x2, f2; x2 = a + g*(b-a); f2 = f(x2)
    return max(f1, f2)


def summarize(eos, m_targets=(1.4,), love=True):
    """Global M_max over all branches, and min R / min Lambda over stable configurations with M = m."""
    c = mr_curve(eos, love=love)
    if np.isnan(c[:, 1]).any():
        raise ValueError("invalid configuration in sequence")
    M = c[:, 1]
    fM = lambda lp: star(eos, np.exp(lp), love=False)[0]
    Mmax = M.max()
    for k in range(1, len(c) - 1):          # refine every local maximum
        if M[k] >= M[k-1] and M[k] >= M[k+1]:
            Mmax = max(Mmax, _golden(fM, np.log(c[k-1, 0]), np.log(c[k+1, 0])))
    if M[-1] >= M[-2]:
        Mmax = max(Mmax, M[-1])
    res = {"Mmax": Mmax}
    for mt in m_targets:
        best = (np.inf, np.inf)
        for k in range(len(c) - 1):
            if M[k] < mt <= M[k+1]:          # stable (rising) segment crossing mt
                a, b = np.log(c[k, 0]), np.log(c[k+1, 0])
                for _ in range(36):
                    mid = 0.5*(a+b)
                    if fM(mid) < mt: a = mid
                    else: b = mid
                _, R, L = star(eos, np.exp(0.5*(a+b)), love=love)
                best = (min(best[0], R), min(best[1], L))
        res[mt] = best
    return res
