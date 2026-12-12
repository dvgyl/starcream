import json,hashlib,subprocess
from pathlib import Path
D=Path('../Starcream/datasets/cosmology')
urls={
 'mean.txt':'CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt',
 'cov.txt':'CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt',
 'union3p1.fits':'rubind/union3_release/main/mu_mat_union3.1_UNITY1.8_template_cosmo=2_0_mu.fits',
 'des_dovekie_hd.csv':'des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/DES-Dovekie_HD.csv',
 'des_dovekie_cov.npz':'des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/STAT+SYS.npz',
 'des_dovekie_lik.py':'des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py',
 'pantheon_plus.dat':'PantheonPlusSH0ES/DataRelease/main/Pantheon+_Data/4_DISTANCES_AND_COVAR/Pantheon+SH0ES.dat',
 'pantheon_plus_cov.txt':'PantheonPlusSH0ES/DataRelease/main/Pantheon+_Data/4_DISTANCES_AND_COVAR/Pantheon+SH0ES_STAT+SYS.cov',
 'Planck.md':'cmbant/PlanckEarlyLCDM/b1b60b5381fc88d4bf63a6df3ebf97fd8afef467/README.md'}
def sha(data):return hashlib.sha256(data).hexdigest()
if __name__=='__main__':
 out={}
 for f,p in urls.items():
  url='https://raw.githubusercontent.com/'+p
  raw=Path('provenance/Planck.md') if f=='Planck.md' else D/f
  data=subprocess.check_output(['curl','--fail','--silent','--show-error','--location','--retry','2',url])
  out[f]=dict(url=url,archive=sha(raw.read_bytes()),public=sha(data),match=data==raw.read_bytes())
  print(f,out[f]['match'],len(data),flush=True)
  Path('provenance/release_checks.json').write_text(json.dumps(out,indent=2))
