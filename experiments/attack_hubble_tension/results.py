"""Collect direct model comparisons without adding overlapping supernova catalogs."""
import csv
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from astropy.io import fits
import sky_audit as sc
from sky_screen import cost, eligible
from likelihood import DATA, HERE, Supernova, dump
from polish import HLOCAL, SIGLOCAL

CATS=('Pcal','Pshape','DES','Union')
LABELS={'LCDM':'ΛCDM','CPL':'CPL','canonical_CPL':'Canonical CPL','Neff':'Extra radiation',
        'YHe':'Free helium','Recfast':'Recfast','axion':'Axion fluid','scalar':'Axion scalar',
        'Neff_CPL':'Radiation + CPL','fluid_EDE_CPL':'EDE fluid + CPL',
        'fluid_EDE_canonical':'EDE fluid + canonical','axion_mnu':'Axion fluid + neutrino mass',
        'Neff_YHe_CPL':'Radiation + helium + CPL','scalar_mnu':'Axion scalar + neutrino mass'}


def read(name):return json.loads((HERE/name).read_text())


def build():
    pts=read('sky_points.json')
    size=len(pts)
    trans=read('transition_points.json') if (HERE/'transition_points.json').exists() else []
    pts+= [p for p in trans if 'error' not in p]
    for i,p in enumerate(pts):p['point_id']=('main-'+str(i)) if i<size else ('zc-'+str(i-size))
    lookup={p['point_id']:p for p in pts}
    source={}
    for name,(ex,mode) in sc.FAMILIES.items():
        source[name]=[p for p in pts if any(eligible(np.array(p['x']),mode,zc,p,sc.COMMON+ex)
                                           for zc in [3000,4000,5000])]
    base={cat:min(cost(p,cat) for p in source['LCDM']) for cat in CATS}
    cpl={cat:min(cost(p,cat) for p in source['CPL']) for cat in CATS}
    records=[]; pulls={};calibration={}
    for fam,points in source.items():
        for cat in CATS:
            for h in (None,72.,73.):
                sub=points if h is None else [p for p in points if abs(p['H0']-h)<1.e-6]
                if not sub:continue
                p=min(sub,key=lambda p:cost(p,cat));score=cost(p,cat)
                pars=p['parameters'];parts=p['parts']
                rec=dict(family=fam,fit_catalog=cat,fixed_H0=h,point_id=p['point_id'],
                      chi2=score,delta_LCDM=score-base[cat],delta_CPL=score-cpl[cat],
                      Plik_high=parts['high_ell'],low_TT=parts['low_TT'],
                      Planck_615=parts['high_ell']+parts['low_TT'],lensing=parts['lensing'],
                      DESI=parts['BAO'],cal_prior=parts['calibration'],tau_prior=parts['tau_prior'],
                      **{c:p['SN'][c]['chi2'] for c in CATS},H0=p['H0'],rd=p['rdrag'],S8=p['S8'],
                      omega_c=p['omega_c'],ns=p['ns'],ombh2=pars['ombh2'],tau=pars['tau'],
                      w0=pars['w0_plus1']-1,wa=pars['w_early_plus1']-pars['w0_plus1'],
                      Neff=3.044+pars['delta_neff'],YHe=p['YHe'],YHe_BBN=p['YHe']-pars['delta_YHe'],
                      mnu=pars['mnu'],fde=pars['fde'],transition_z=p['signature'][1] or None,
                      recfast_fudge=pars['recfast_fudge'],MB_at_Pcal=p['SN']['Pcal']['offset'])
                records.append(rec)
            if cat!='Pcal':
                pair=min(points,key=lambda p:cost(p,cat)+(p['H0']-HLOCAL)**2/SIGLOCAL**2)
                low=min(points,key=lambda p:cost(p,cat))
                diff=cost(pair,cat)+(pair['H0']-HLOCAL)**2/SIGLOCAL**2-cost(low,cat)
                pulls.setdefault(fam,{})[cat]=dict(H0_shape=low['H0'],H0_with_local=pair['H0'],
                        delta_chi2=diff,sqrt_delta=float(np.sqrt(max(0,diff))),point_id=pair['point_id'])
        best=min(points,key=lambda p:cost(p,'Pcal'))
        def splitcost(p):return sum(p['parts'].values())+p['SN']['Pcal']['shape_chi2']
        separate=min(points,key=splitcost)
        calibration[fam]=dict(fitted_offset_cost=cost(best,'Pcal')-splitcost(separate),
                     one_offset_point=best['point_id'],two_offset_point=separate['point_id'])
    by_id=lambda p:{'point_id':p['point_id'],'H0':p['H0'],'rd':p['rdrag'],
                     'S8':p['S8'],'omega_c':p['omega_c'],'ns':p['ns'],'YHe':p['YHe'],
                     'parameters':p['parameters'],'zc':p['signature'][1],'parts':p['parts'],
                     'SN':p['SN'],'costs':{c:cost(p,c) for c in CATS},
                     'delta_LCDM':{c:cost(p,c)-base[c] for c in CATS},
                     'delta_CPL':{c:cost(p,c)-cpl[c] for c in CATS}}
    comparison={}
    for fam in ('scalar','axion','fluid_EDE_CPL','Neff_CPL','Neff_YHe_CPL','fluid_EDE_canonical','axion_mnu','scalar_mnu'):
        group=[p for p in source[fam] if abs(p['H0']-73)<1.e-6]
        if not group:continue
        comparison[fam]=by_id(min(group,key=lambda p:max(cost(p,c)-cpl[c] for c in ('Pcal','DES','Union'))))
    # The earlier Union release uses the same redshift nodes. A common offset cancels.
    old=np.array(fits.getdata(DATA/'union3.fits'),dtype=float);union=sc.SAMPLES['Union']
    if not np.array_equal(old[0,1:],union.z):raise ValueError('The two Union node grids differ.')
    oldlike=Supernova(old[0,1:],old[0,1:],old[1:,0],np.linalg.cholesky(old[1:,1:]),precision=True)
    archive=np.load(HERE/'sky_bank.npz')['r']
    oldchecks={}
    for fam in ('LCDM','CPL','scalar'):
        r=next(r for r in records if r['family']==fam and r['fit_catalog']=='Union' and
               r['fixed_H0']==(73. if fam=='scalar' else None))
        p=lookup[r['point_id']]
        if not p['point_id'].startswith('main-'):continue
        i=int(p['point_id'].split('-')[1])
        observed=union.obs+solve_triangular(union.factor.T,archive[i,-len(union.z):],lower=False)
        w=oldlike.whiten(observed-oldlike.obs);w-=oldlike.unit*(oldlike.unit@w)
        oldchecks[fam]=dict(Union3=float(w@w),Union3p1=p['SN']['Union']['chi2'],point_id=p['point_id'])
    with (HERE/'components.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]))
        writer.writeheader();writer.writerows(records)
    return dict(main_direct_points=size,extra_transition_points=len(pts)-size,
                transition_failures=sum('error' in p for p in trans),
                primary_rows=records,reference_LCDM=base,reference_CPL=cpl,
                local_comparison=pulls,one_vs_two_magnitude_offsets=calibration,
                same_point_across_catalogs=comparison,Union3_sensitivity=oldchecks)


if __name__=='__main__':
    sky=build()
    lower={k:Fraction(int(read(k+'_certificate.json')['claim'][0]),10**6) for k in ('sn','free','fixed')}
    upper={k:Fraction(*map(int,v['upper_rational'])) for k,v in read('primal_bounds.json')['chi2'].items()}
    bounds={k:[lower[k],upper[k]] for k in lower}
    bounds['ruler_penalty']=[lower['fixed']-upper['free'],upper['fixed']-lower['free']]
    bounds['independent_shape_cost']=[lower['free']-upper['sn'],upper['free']-lower['sn']]
    output=dict(unrestricted={k:list(map(float,v)) for k,v in bounds.items()},
                unrestricted_rational={k:list(map(str,v)) for k,v in bounds.items()},ladder=read('ladder_checks.json'),
                relative_ladders=read('relative_ladders.json'),smooth_lower=read('slope_bounds.json'),
                smooth_upper=read('smooth_upper_bounds.json'),constant_history=read('constant_history.json'),
                step_tests=read('steps.json')['Pcal']['steps'],fixed_outer_steps=read('fixed_steps.json'),
                compensated_step=read('endpoint_bounds.json'),
                sky=sky,proofs=read('verification.json'),
                integration_checks=read('accuracy_checks.json'),higher_accuracy_comparisons=read('cross_accuracy.json'))
    dump('summary.json',output)
    print('Components',len(sky['primary_rows']),'direct points',sky['main_direct_points'],
          'transition checks',sky['extra_transition_points'])
