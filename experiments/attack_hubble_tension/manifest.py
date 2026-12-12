"""Record the raw release hashes, dependencies, software choices, and output hashes."""
from pathlib import Path
import hashlib
import importlib.metadata as meta
import json
import platform
import sys
import camb
from likelihood import HERE, DATA, ROOT, dump
import sky_audit as sc

INPUTS=('mean.txt','cov.txt','plik.npz','lens_response.npz','pantheon_plus.dat','pantheon_plus_cov.txt',
        'des_dovekie_hd.csv','des_dovekie_cov.npz','des_dovekie_lik.py','union3p1.fits','union3.fits')


def hash_file(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


if __name__=='__main__':
    upstream=[HERE.parent/'attack_neutrino_quintessence'/v for v in ('sky.py','models.py','profiles.py','admit_peak.py','admit_response.py')]
    upstream += [HERE.parent/'cosmology_breakthrough'/v for v in ('calibrate.py','spectra_profile.py',
                          'physical_floors.py','lens_validation.json','plik_sources.json','lens_sources.json')]
    upstream += [ROOT/'starcream/js/verify.mjs',ROOT/'starcream/verifier.py']
    files=[p for p in sorted(HERE.iterdir()) if p.is_file() and p.suffix in ('.py','.sh','.md','.csv','.png','.json','.npz')
           and p.name not in ('manifest.json','audit.json')]
    deps={n:meta.version(n) for n in ('starcream','camb','numpy','scipy','astropy','matplotlib','act-dr6-lenslike')}
    manifest=dict(input_directory=str(DATA),input_sha256={n:hash_file(DATA/n) for n in INPUTS},
            reusable_source_sha256={str(p.relative_to(ROOT)):hash_file(p) for p in upstream},
            environment=dict(python=sys.version,executable=sys.executable,platform=platform.platform(),
                             packages=deps,camb_path=camb.__file__,OMP_NUM_THREADS=2,OPENBLAS_NUM_THREADS=2),
            camb_dark_energy_classes=[k for k in ['DarkEnergyFluid','DarkEnergyPPF','AxionEffectiveFluid',
                'Quintessence','EarlyQuintessence','EarlyDarkEnergy'] if hasattr(camb.dark_energy,k)],
            camb_recombination_interfaces=[k for k in ['Recfast','HyRec','CosmoRec'] if hasattr(camb.recombination,k)],
            recombination_used='Recfast',theory=dict(flat=True,curvature=0,nonlinear='Mead 2016',lmax=4000,
                lens_output_margin=1250,lens_potential_accuracy=4,baseline_neff=3.044,baseline_mnu_eV=.06,
                tau_prior=[.054,.007],calibration_prior=[1,.0025],scalar_index=3,initial_angle=2.8,
                zc=[3000,4000,5000],single_massive_species=True),
            physical_coordinate_bounds=dict(zip(sc.NAMES,zip(sc.LOW.tolist(),sc.HIGH.tolist()))),
            data_definition=dict(pantheon_total=1701,pantheon_calibrated_rows=1657,calibrator_rows=77,
                pantheon_shape_rows=1590,DES_rows=1820,Union3p1_nodes=22,BAO_distances=13,
                primary_high_bins=613,primary_low_TT_bins=2,lensing_bins=19,
                local_rate_sensitivity=[73.04,1.04],DES_Union_absolute_zero_point='unidentified'),
            reproduce=['./run.sh verify','./run.sh point main-194','./run.sh ladder','./run.sh sky','./run.sh report'],
            output_sha256={p.name:hash_file(p) for p in files})
    dump('manifest.json',manifest)
