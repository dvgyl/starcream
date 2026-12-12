"""Build smooth_curves.json and the Markdown tables from runs/verified.json (all chi2 values are quad replays)."""
import json
import numpy as np

V = json.load(open('runs/verified.json'))
CATS = ['BAO', 'Pantheon', 'Dovekie', 'Union']
NAME = dict(BAO='DESI+CMB', Pantheon='DESI+CMB+Pantheon+', Dovekie='DESI+CMB+DES-Dovekie', Union='DESI+CMB+Union3.1')
LAMS = [1.0, 2.0, 3.0, 5.0, 10.0, 50.0]
DTS = ['exp', '0.5', '0.2', '0.1', '0.05', '0.02']
WDTS = ['0.5', '0.2', '0.1', '0.05', '0.02']

out = dict(
    description='Smoothness-versus-fit trade-off for canonical scalar dark energy (-1 < w < 1, V > 0) in the '
                'compressed DESI DR2 BAO + early-Planck likelihood, alone and with each SN catalogue. '
                'All chi2 values are scipy.integrate.quad replays (epsabs = epsrel = 1e-13).',
    families=dict(
        slope_cap='Klein-Gordon field, lam(t) = -dlnV/dphi piecewise linear on knots of spacing dt (exp = one constant '
                  'slope, exponential potential), |lam| <= lam_max, field starts at rest at z = 2980, monotonic phi. '
                  'lam_max is in reduced Planck units.',
        width_cap='w(t) piecewise linear (knots 0.005 in t), |dw/dt| <= 2/dt, no slope cap. lam_implied is the potential '
                  'slope that this history needs, from the inverse problem.'),
    references={}, slope_cap={}, slope_cap_grid={}, width_cap={})

for cat in CATS:
    R = V['references'][cat]
    lc, cpl, ext = R['LCDM']['chi2_quad'], R['CPL']['chi2_quad'], R['switch']['chi2_quad']
    out['references'][cat] = dict(data=NAME[cat], LCDM=lc, CPL=cpl, extremal_canonical=ext)
    gain_ext = lc - ext
    grid = {}
    for key, r in V['kg'].items():
        c, dt, lam = key.split('|')
        if c != cat:
            continue
        grid.setdefault(dt, {})[float(lam)] = dict(
            chi2=r['chi2_quad'], chi2_engine=r['chi2_engine'], dLCDM=r['chi2_quad'] - lc, dCPL=r['chi2_quad'] - cpl,
            frac_of_extremal_gain=(lc - r['chi2_quad']) / gain_ext, lam_reconstructed=r['lam_rec_max'],
            w_min=r['w_min'], w_max=r['w_max'], dwdt_max=r['dwdt_max'], dphi_total=r['dphi_total'],
            p_min=r['p_min'], xs_over_bs=r['xs_over_bs'], theta=r['theta'])
    out['slope_cap_grid'][cat] = grid
    env = {}
    for lam in LAMS:
        c = [(grid[dt][lam]['chi2'], dt) for dt in grid if lam in grid[dt]]
        if not c:
            continue
        v, dt = min(c)
        env[lam] = dict(chi2=v, best_dt=dt, dLCDM=v - lc, dCPL=v - cpl, frac_of_extremal_gain=(lc - v) / gain_ext,
                        lam_reconstructed=grid[dt][lam]['lam_reconstructed'],
                        w_range=[grid[dt][lam]['w_min'], grid[dt][lam]['w_max']])
    env['inf'] = dict(chi2=ext, best_dt='extremal witness', dLCDM=ext - lc, dCPL=ext - cpl, frac_of_extremal_gain=1.0)
    out['slope_cap'][cat] = env
    out['width_cap'][cat] = {}
    for dt in WDTS:
        r = V['width'].get(f'{cat}|{dt}')
        if r is None:
            continue
        out['width_cap'][cat][dt] = dict(
            chi2=r['chi2_quad'], dLCDM=r['chi2_quad'] - lc, dCPL=r['chi2_quad'] - cpl,
            frac_of_extremal_gain=(lc - r['chi2_quad']) / gain_ext, dwdt_cap=r['dwdt_cap'],
            lam_implied_kinetic_ge_1pct=r['lam_implied_kinetic_ge_1pct'], lam_implied_g_ge_1em4=r['lam_implied_g_ge_1em4'],
            w_range=[r['w_min'], r['w_max']], theta=r['theta'])

D = json.load(open('runs/describe.json'))
BK_ = json.load(open('runs/backstep.json'))
for cat in CATS:
    e = out['slope_cap_grid'][cat]['exp'][1.0]
    out.setdefault('exponential_potential', {})[cat] = dict(chi2=e['chi2'], dLCDM=e['dLCDM'], dCPL=e['dCPL'],
                                                            lam_best=e['theta'][4], note='cap not binding for lam_max >= 1')
    for lam, d in D[cat].items():
        if lam in ('exp',):
            continue
        out['slope_cap'][cat][float(lam)].update(H0=d['H0'], Omega_X0=d['Omega_X0'], w_of_z=d['w_of_z'],
                                                 dphi_total=d['dphi_total'], dphi_back=d['dphi_back'])
out['max_backward_field_excursion_Mpl'] = max(v['dphi_back'] for v in BK_.values())
out['notes'] = [
    'lam_max <= 5 rows: 3-6 multi-starts per cell plus warm starts; knot spacing converged to ~0.01 in chi2 (dt 0.05 vs 0.02).',
    'lam_max >= 10 rows: warm starts only; they are upper bounds on the true constrained minimum.',
    'Rows are made monotone by polish.py (a subset configuration restarts a superset configuration).',
    'All fits sit at sum m_nu = 0.06 eV and use the trilinear CAMB ruler surrogate of the original study.',
    'Some fields stop and move back by at most max_backward_field_excursion_Mpl (total excursion 0.1-0.18 M_Pl).',
    'No penalty for model flexibility is applied; Delta chi2 values are not significances.']
json.dump(out, open('smooth_curves.json', 'w'), indent=1)

# ---------------- Markdown tables
L = []
L.append('| Data | ΛCDM | CPL | ' + ' | '.join(f'λ≤{int(l)}' for l in LAMS) + ' | λ=∞ (extremal) |')
L.append('|---|' + '---:|' * (len(LAMS) + 3))
for cat in CATS:
    e = out['slope_cap'][cat]; r = out['references'][cat]
    L.append(f'| {NAME[cat]} | {r["LCDM"]:.3f} | {r["CPL"]:.3f} | ' +
             ' | '.join(f'{e[l]["chi2"]:.3f}' if l in e else '–' for l in LAMS) + f' | {r["extremal_canonical"]:.3f} |')
L.append('')
L.append('| Data | ' + ' | '.join(f'λ≤{int(l)}' for l in LAMS) + ' | λ=∞ |')
L.append('|---|' + '---:|' * (len(LAMS) + 1))
for cat in CATS:
    e = out['slope_cap'][cat]
    L.append(f'| {NAME[cat]} | ' + ' | '.join(
        f'{e[l]["dLCDM"]:+.2f} ({100 * e[l]["frac_of_extremal_gain"]:.0f} %)' if l in e else '–' for l in LAMS) +
        f' | {e["inf"]["dLCDM"]:+.2f} (100 %) |')
L.append('')
L.append('| Data | ' + ' | '.join(f'λ≤{int(l)}' for l in LAMS) + ' | λ=∞ |')
L.append('|---|' + '---:|' * (len(LAMS) + 1))
for cat in CATS:
    e = out['slope_cap'][cat]
    L.append(f'| {NAME[cat]} | ' + ' | '.join(f'{e[l]["dCPL"]:+.2f}' if l in e else '–' for l in LAMS) +
             f' | {e["inf"]["dCPL"]:+.3f} |')
L.append('')
for cat in CATS:
    g = out['slope_cap_grid'][cat]
    L.append(f'**{NAME[cat]}** (rows: knot spacing; columns: λ_max)')
    L.append('')
    L.append('| knots | ' + ' | '.join(f'λ≤{int(l)}' for l in LAMS) + ' |')
    L.append('|---|' + '---:|' * len(LAMS))
    for dt in DTS:
        if dt in g:
            L.append(f'| {dt} | ' + ' | '.join(f'{g[dt][l]["chi2"]:.3f}' if l in g[dt] else '–' for l in LAMS) + ' |')
    L.append('')
L.append('| Data | ' + ' | '.join(f'Δt={dt}' for dt in WDTS) + ' |')
L.append('|---|' + '---:|' * len(WDTS))
for cat in CATS:
    w = out['width_cap'][cat]
    L.append(f'| {NAME[cat]} | ' + ' | '.join(
        f'{w[dt]["chi2"]:.3f} ({w[dt]["dLCDM"]:+.2f}; λ≈{w[dt]["lam_implied_kinetic_ge_1pct"]:.0f})' if dt in w else '–'
        for dt in WDTS) + ' |')
open('runs/tables.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
