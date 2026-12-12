import json
from multiprocessing import Pool
from collect import width_task, CATS
if __name__=='__main__':
    jobs=[(c,dt,r) for c in CATS for dt,r in json.load(open(f'runs/width_{c}.json'))['results'].items()]
    with Pool(4) as p:
        for c,dt,r in p.map(width_task,jobs):
            print(c,dt,'eng %.6f quad %.6f d %.1e lam(g>1e-4) %.3g lam(kin>1%%) %.3g w[%.3f,%.3f] dwdt %.2f cap %.2f X*/B* %.1e'%(r['chi2_engine'],r['chi2_quad'],r['chi2_engine']-r['chi2_quad'],r['lam_implied_g_ge_1em4'],r['lam_implied_kinetic_ge_1pct'],r['w_min'],r['w_max'],r['dwdt_max'],r['dwdt_cap'],r['xs_over_bs']),flush=True)
