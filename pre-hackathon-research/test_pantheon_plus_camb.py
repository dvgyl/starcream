import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize
import pandas as pd

SCR = str((__import__("pathlib").Path(__file__).resolve().parent.parent / "datasets" / "cosmology"))

# 1. CAMB 2.0.5 interpolant
cg = np.load(f"{SCR}/camb_grid.npy")
obs_g, ocs_g = np.unique(cg[:, 0]), np.unique(cg[:, 1])
n_ob, n_oc = len(obs_g), len(ocs_g)
spl_lrd = RectBivariateSpline(obs_g, ocs_g, np.log(cg[:, 2].reshape(n_ob, n_oc)), kx=3, ky=3)
spl_lrs = RectBivariateSpline(obs_g, ocs_g, np.log(cg[:, 3].reshape(n_ob, n_oc)), kx=3, ky=3)
spl_zs  = RectBivariateSpline(obs_g, ocs_g, cg[:, 4].reshape(n_ob, n_oc), kx=3, ky=3)
def early_camb(ob, oc):
    return float(np.exp(spl_lrd(ob, oc, grid=False))), float(np.exp(spl_lrs(ob, oc, grid=False))), float(spl_zs(ob, oc, grid=False))

# 2. Load DESI DR2 ALL 13
rows = []
with open(f"{SCR}/mean.txt") as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"): continue
        z, val, qty = line.split()
        rows.append((float(z), float(val), qty))
desi_d13 = np.array([r[1] for r in rows])
desi_Cinv13 = np.linalg.inv(np.loadtxt(f"{SCR}/cov.txt"))

# 3. Load Planck PR4 Early-LCDM
cmb_mean = np.array([1.04103e-2, 0.02223, 0.1192])
cmb_cov = np.array([
    [ 6.62099420e-12,  1.24442058e-10, -1.31731741e-09],
    [ 1.24442058e-10,  2.13441666e-08, -1.15345007e-07],
    [-1.31731741e-09, -1.15345007e-07,  1.69776300e-06],
])
cmb_Cinv = np.linalg.inv(cmb_cov)
S22_inv = np.linalg.inv(cmb_cov[1:, 1:])
S12 = cmb_cov[0, 1:]
th_cond_sig = np.sqrt(cmb_cov[0, 0] - float(S12 @ S22_inv @ S12))

# 4. Load Pantheon+ (official Brout+22 / DESI DR2 cut: zHD > 0.01, m_b_corr, full STAT+SYS cov!)
df = pd.read_csv(f"{SCR}/pantheon_plus.dat", sep=r"\s+")
with open(f"{SCR}/pantheon_plus_cov.txt") as f:
    n_tot = int(f.readline().strip())
    cov_flat = np.fromstring(f.read(), sep="\n")
cov_pp = cov_flat.reshape((n_tot, n_tot))
# Official Pantheon+ cosmological cut (without SH0ES calibrators): zHD > 0.01
mask = (df["zHD"].values > 0.01)
pp_zcmb = df["zHD"].values[mask].astype(np.float64)
pp_zhel = df["zHEL"].values[mask].astype(np.float64)
pp_mb   = df["m_b_corr"].values[mask].astype(np.float64)
cov_cut = cov_pp[np.ix_(mask, mask)]
Cinv_pp = np.linalg.inv(cov_cut)
print(f"Pantheon+ cosmological sample (zHD > 0.01): n={mask.sum()} / {n_tot}, z in [{pp_zcmb.min():.4f}, {pp_zcmb.max():.4f}]")

def make_sn_eval(Cinv, mask_lowz):
    U1 = np.ones((len(mask_lowz), 1))
    U2 = np.column_stack([np.ones(len(mask_lowz)), mask_lowz.astype(float)])
    CU1 = Cinv @ U1; A1 = np.linalg.inv(U1.T @ CU1)
    CU2 = Cinv @ U2; A2 = np.linalg.inv(U2.T @ CU2)
    def chi2_and_grad(delta, two_offsets=False):
        cd = Cinv @ delta
        if not two_offsets:
            v = U1.T @ cd; av = A1 @ v
            return float(delta @ cd - v @ av), 2.0*(cd - CU1 @ av), 0.0
        else:
            v = U2.T @ cd; av = A2 @ v
            return float(delta @ cd - v @ av), 2.0*(cd - CU2 @ av), float(av[1])
    return chi2_and_grad

pp_eval = make_sn_eval(Cinv_pp, pp_zcmb <= 0.10)

C_OVER_H100 = 2997.92458
OMEGA_GAMMA = 2.4728e-5
OMEGA_NU_MASSIVE_0 = 0.06 / 93.14
OMEGA_R_MASSLESS = OMEGA_GAMMA * (1.0 + 0.2271073 * 2.0328)
def omega_nu_massive(z):
    return ((OMEGA_NU_MASSIVE_0*(1+z)**3)**1.83 + (OMEGA_GAMMA*0.2271073*1.0112*(1+z)**4)**1.83)**(1/1.83)
def B_func(z, ob, oc, rd):
    return (rd / C_OVER_H100)**2 * ((ob + oc)*(1+z)**3 + OMEGA_R_MASSLESS*(1+z)**4 + omega_nu_massive(z))

GL_X, GL_W = np.polynomial.legendre.leggauss(48)
GL_T, GL_WT = 0.5*(GL_X+1), 0.5*GL_W

z_grid = np.unique(np.concatenate([np.linspace(0.0, 0.15, 25), np.linspace(0.15, 1.20, 71), np.linspace(1.20, 2.33, 25), [r[0] for r in rows]]))
n_bins = len(z_grid) - 1; dz = np.diff(z_grid); z_mid = 0.5*(z_grid[:-1]+z_grid[1:])
log1p_z = np.log1p(z_grid); dlog1p = np.diff(log1p_z); dlog1p_half = np.log1p(z_mid) - log1p_z[:-1]
desi_idx = [int(np.argmin(np.abs(z_grid - r[0]))) for r in rows]
pp_idx = np.clip(np.searchsorted(z_grid, pp_zcmb, side="right") - 1, 0, n_bins - 1)
pp_t = (pp_zcmb - z_grid[pp_idx]) / (z_grid[pp_idx+1] - z_grid[pp_idx])

def fit_pp(two_offsets):
    def solve_wmax_at(ob, oc, w_max):
        rd, rs, zs = early_camb(ob, oc)
        Bn = B_func(z_grid, ob, oc, rd); Bm = B_func(z_mid, ob, oc, rd)
        la, lb = np.log1p(2.33), np.log1p(zs); zhi = np.expm1(la + (lb-la)*GL_T)
        jhi = GL_WT*(lb-la)*(1.0 + zhi); Bhi = B_func(zhi, ob, oc, rd)
        dx = np.array([ob - cmb_mean[1], oc - cmb_mean[2]])
        c2e = float(dx @ S22_inv @ dx); thm = cmb_mean[0] + float(S12 @ S22_inv @ dx)

        def vg(p):
            logX0 = p[0]; w = p[1:]
            lXn = np.empty(n_bins+1); lXn[0] = logX0; lXn[1:] = logX0 + np.cumsum(3*(1+w)*dlog1p)
            lXm = lXn[:-1] + 3*(1+w)*dlog1p_half
            Xn, Xm = np.exp(np.clip(lXn, -40, 20)), np.exp(np.clip(lXm, -40, 20))
            qn, qm = 1/np.sqrt(Bn+Xn), 1/np.sqrt(Bm+Xm)
            mn = np.concatenate([[0.0], np.cumsum((dz/6)*(qn[:-1]+4*qm+qn[1:]))])
            qhi = 1/np.sqrt(Bhi + Xn[-1]); ms_star = mn[-1] + float(np.sum(jhi*qhi))
            th = (rs/rd)/ms_star
            pred = np.array([qn[desi_idx[i]] if q=="DH_over_rs" else (mn[desi_idx[i]] if q=="DM_over_rs" else (z*mn[desi_idx[i]]**2*qn[desi_idx[i]])**(1/3)) for i,(z,_,q) in enumerate(rows)])
            rd13 = pred - desi_d13; cd13 = desi_Cinv13 @ rd13
            c2 = c2e + float(rd13 @ cd13) + ((th - thm)/th_cond_sig)**2
            ms = (1-pp_t)*mn[pp_idx] + pp_t*mn[pp_idx+1]
            delta = 5.0*np.log10((1.0 + pp_zhel)*ms) - pp_mb
            c2_sn, g_mu, _ = pp_eval(delta, two_offsets)
            c2 += c2_sn
            g_m = np.zeros(n_bins+1); g_q = np.zeros(n_bins+1)
            g_ms = g_mu*(5.0/(np.log(10.0)*ms))
            np.add.at(g_m, pp_idx, g_ms*(1-pp_t)); np.add.at(g_m, pp_idx+1, g_ms*pp_t)
            gp = 2.0*cd13
            for i,(z,_,q) in enumerate(rows):
                k = desi_idx[i]
                if q=="DH_over_rs": g_q[k] += gp[i]
                elif q=="DM_over_rs": g_m[k] += gp[i]
                else: g_m[k] += gp[i]*(2/3)*pred[i]/mn[k]; g_q[k] += gp[i]*(1/3)*pred[i]/qn[k]
            gm_s = 2*((th-thm)/th_cond_sig**2)*(-(rs/rd)/ms_star**2)
            g_m[-1] += gm_s; g_lXhi = (gm_s*jhi)*(-0.5*qhi**3*Xn[-1])
            g_dm = np.cumsum(g_m[1:][::-1])[::-1]
            g_q[:-1] += g_dm*(dz/6); g_q[1:] += g_dm*(dz/6); g_qm = g_dm*(4*dz/6)
            g_lXn = g_q*(-0.5*qn**3*Xn); g_lXm = g_qm*(-0.5*qm**3*Xm)
            g_lXn[-1] += float(np.sum(g_lXhi)); g_lXn[:-1] += g_lXm
            g_inc = np.cumsum(g_lXn[1:][::-1])[::-1]
            grad = np.zeros_like(p); grad[0] = float(np.sum(g_lXn))
            grad[1:] = 3*dlog1p*g_inc + 3*dlog1p_half*g_lXm
            return c2, grad

        X0i = max(1e-6, (rd*0.68/C_OVER_H100)**2 - Bn[0])
        p0 = np.concatenate([[np.log(X0i)], np.full(n_bins, -0.98)])
        bnds = [(-12, -3)] + [(-1.0, w_max)]*n_bins
        r = minimize(vg, p0, jac=True, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 600})
        return r.fun, r.x

    def prof(w_max):
        best = (1e9, None)
        for ob in [0.02228, 0.02238, 0.02248]:
            for oc in [0.1165, 0.1175, 0.1185]:
                v, _ = solve_wmax_at(ob, oc, w_max)
                if v < best[0]: best = (v, (ob, oc))
        r = minimize(lambda p: solve_wmax_at(p[0], p[1], w_max)[0], best[1], method="Nelder-Mead", options={"maxiter": 35, "xatol": 2e-5})
        v, x = solve_wmax_at(r.x[0], r.x[1], w_max)
        return v, r.x, x

    def eval_cpl(p):
        ob, oc, h, w0, wa = p
        rd, rs, zs = early_camb(ob, oc); B0 = B_func(0.0, ob, oc, rd)
        X0 = (rd*h/C_OVER_H100)**2 - B0
        if X0 <= 0: return 1e9
        def e2(z): return B_func(z, ob, oc, rd) + X0*(1+z)**(3*(1+w0+wa))*np.exp(-3*wa*z/(1+z))
        en, em = e2(z_grid), e2(z_mid)
        if np.any(en <= 0) or np.any(em <= 0): return 1e9
        qn, qm = en**-0.5, em**-0.5
        mn = np.concatenate([[0.0], np.cumsum((dz/6)*(qn[:-1]+4*qm+qn[1:]))])
        pred = np.array([qn[desi_idx[i]] if q=="DH_over_rs" else (mn[desi_idx[i]] if q=="DM_over_rs" else (z*mn[desi_idx[i]]**2*qn[desi_idx[i]])**(1/3)) for i,(z,_,q) in enumerate(rows)])
        rd13 = pred - desi_d13; c2 = float(rd13 @ desi_Cinv13 @ rd13)
        la, lb = np.log1p(2.33), np.log1p(zs); zhi = np.expm1(la + (lb-la)*GL_T); ehi = e2(zhi)
        if np.any(ehi <= 0): return 1e9
        th = (rs/rd)/(mn[-1] + float(np.sum(GL_WT*(lb-la)*(1+zhi)/np.sqrt(ehi))))
        dc = np.array([th - cmb_mean[0], ob - cmb_mean[1], oc - cmb_mean[2]])
        c2 += float(dc @ cmb_Cinv @ dc)
        ms = (1-pp_t)*mn[pp_idx] + pp_t*mn[pp_idx+1]
        c2_sn, _, _ = pp_eval(5.0*np.log10((1.0 + pp_zhel)*ms) - pp_mb, two_offsets)
        return c2 + c2_sn

    c2_l, _, _ = prof(-1.0)
    c2_q, _, xq = prof(1.0)
    rc = minimize(eval_cpl, [0.02230, 0.1185, 0.670, -0.85, -0.6], method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-7})
    wq = xq[1:]
    act = [(round(z_grid[i],3), round(z_grid[i+1],3), round(wq[i],3)) for i in range(n_bins) if wq[i] > -0.95]
    return c2_l, c2_q, rc.fun, rc.x, act

print("\n=== CAMB 2.0.5 DESI DR2 (ALL 13) + PLANCK PR4 + PANTHEON+ (1,590 SNe, zHD>0.01) ===")
for two_off, tag in [(False, "Standard (1 global M)"), (True, "+ Free Low-z Offset (z<=0.10)")]:
    c2_l, c2_q, c2_c, pc, act = fit_pp(two_off)
    print(f"  {tag:<30s}: LCDM={c2_l:8.3f} | Q[-1,+1]={c2_q:8.3f} (Δ={c2_q-c2_l:+6.3f}) | CPL={c2_c:8.3f} (Δ={c2_c-c2_l:+6.3f}, w0={pc[3]:.2f}, wa={pc[4]:.2f}) | Q-CPL={c2_q-c2_c:+6.3f}")
    print(f"     active Q bins: {act[:6]}")
