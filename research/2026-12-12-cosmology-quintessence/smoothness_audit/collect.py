"""Verify every optimum with scipy quad and write smooth_curves.json.

References (LCDM, CPL, extremal canonical witness) are re-evaluated here with lik.chi2_quad from the
certificate parameters. Every Klein-Gordon optimum is re-solved with solve_ivp and replayed with quad.
Every width-cap optimum is replayed with quad and its implied potential slope is reconstructed.
"""
import json, glob
import numpy as np
from multiprocessing import Pool
from lik import SN, RES, History, chi2_quad
from fit_kg import knots_for
from verify import verify, reconstruct

CATS = ['BAO', 'Pantheon', 'Dovekie', 'Union']
SNC = {}


def sn_of(cat):
    if cat not in SNC:
        SNC[cat] = None if cat == 'BAO' else SN(cat)
    return SNC[cat]


def ref_task(cat):
    cert = json.loads((RES / 'certificates' / (cat + '.json')).read_text())
    out = {}
    for kind in ['LCDM', 'CPL', 'switch']:
        r = cert['cases'][kind]['reference']
        b, c, mu = r['params'][:3]
        h = History(kind, r['x0'], r['ends'], *(r['eq'] if kind == 'CPL' else (-1, 0)))
        q = chi2_quad(cat, sn_of(cat), h, b, c, mu)
        out[kind] = dict(chi2_quad=float(q['total']), chi2_cert_reference=r['total'])
    return cat, out


def kg_task(args):
    np.seterr(all='ignore')
    key, rec = args
    cat, dt, lam = key.split('|')
    th = np.array(rec['theta'])
    v = verify(cat, sn_of(cat), th, knots_for(dt))
    return key, dict(cat=cat, dt=dt, lam_max=float(lam), chi2_engine=rec['chi2'], src=rec['src'], theta=rec['theta'], **v)


def width_task(args):
    np.seterr(all='ignore')
    from fit_width import WidthHistory
    cat, dt, rec = args
    p = np.array(rec['theta'])
    h = WidthHistory(p)
    q = chi2_quad(cat, sn_of(cat), h, *p[:3])
    rec2 = reconstruct(h)
    t = np.linspace(0, 2.0, 40001)
    # implied slope where the kinetic share is at least 1 % of the dark energy (g >= 0.06)
    X = np.array([h.X(np.exp(v)) for v in t])
    from lik import B as Bf
    Bv = Bf(np.exp(t), *p[:3]); g = np.gradient(np.log(X), t)
    lnV = np.log(X) + np.log(np.clip(6 - g, 1e-300, None)); dlnV = np.gradient(lnV, t)
    ph = np.sqrt(np.clip(g * X / (Bv + X), 0, None)); ok = g >= 0.06
    lam1 = float(np.max(np.abs(dlnV[ok]) / ph[ok])) if ok.any() else 0.0
    return cat, dt, dict(chi2_engine=rec['chi2'], chi2_quad=float(q['total']), bao=float(q['bao']), cmb=float(q['cmb']),
                         sn=float(q['sn']), xs_over_bs=float(q['xs_over_bs']), lam_implied_g_ge_1em4=rec2['lam_rec_max'],
                         lam_implied_kinetic_ge_1pct=lam1, w_min=rec2['w_min'], w_max=rec2['w_max'],
                         dwdt_max=rec2['dwdt_max'], dwdt_cap=2.0 / float(dt), theta=rec['theta'])


if __name__ == '__main__':
    with Pool(8) as pool:
        refs = dict(pool.map(ref_task, CATS))
        kgf = json.load(open('runs/kg_final.json'))
        kg = dict(pool.map(kg_task, list(kgf.items())))
        wjobs = []
        for cat in CATS:
            d = json.load(open(f'runs/width_{cat}.json'))
            for dt, rec in d['results'].items():
                wjobs.append((cat, dt, rec))
        width = {}
        for cat, dt, r in pool.map(width_task, wjobs):
            width[f'{cat}|{dt}'] = r
    json.dump(dict(references=refs, kg=kg, width=width), open('runs/verified.json', 'w'), indent=1)
    print('done', len(kg), len(width))
