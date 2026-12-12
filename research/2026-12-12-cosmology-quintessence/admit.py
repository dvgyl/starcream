import sys,json,hashlib,copy,os
from pathlib import Path
if not __debug__:raise RuntimeError('Enable assertions for verification.')
from lower import *
from upper import upper
from sampling import rigorous
from fractions import Fraction as F
BASE=Path(__file__).resolve().parent
assert Path.cwd()==BASE
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def inputcheck():
 assert digest('inputs.json')=='03095e82cf047610e3cb01a23a010f9f5af438d66546c333a94949e38fe30c19'
 hashes=json.loads(Path('inputs.json').read_text())
 for k,h in hashes.items():
  assert digest(k if k in ('grid.json','provenance/Planck.md') else D/k)==h,k
 checkgrid()
 return hashes
def weights(r):
 d=[F(row.split()[1]) for row in (D/'mean.txt').read_text().splitlines()[1:]]
 c=[list(map(F,row.split())) for row in (D/'cov.txt').read_text().splitlines()]
 u=[F(str(x))-y for x,y in zip(r['bao'],d,strict=True)]
 t=[u[0]/c[0][0]]
 for j in range(1,13,2):
  i=j+1
  det=c[i][i]*c[j][j]-c[i][j]**2
  t.extend([(u[j]*c[i][i]-c[i][j]*u[i])/det,(u[i]*c[j][j]-c[i][j]*u[j])/det])
 assert all(sum(x*y for x,y in zip(row,t))==z for row,z in zip(c,u))
 return [[str(v.numerator),str(v.denominator)] for v in t]
def checks(cat,kind,r):
 assert r['cat']==cat and r['kind']==kind and len(r['bao'])==13
 assert len(r['ms'])==len(sn(cat)[0])
 assert len(r['q'])==len(r['mb'])==13 and min(r['mb'])>0 and min(r['q'])>0
 if kind=='CPL':assert -2<=r['eq'][0]<=0 and -4<=r['eq'][1]<=1
 if kind=='switch':assert len(r['ends'])<=100 and all(0<=u<v<1.21 for u,v in r['ends'])
 assert len(r['params'])==6
def payload(cat,inputs,existing=None):
 item=dict(schema='canonical-DR2-cells-1',catalog=cat,sha256=inputs,
           scale='1000000000000',chi_scale='1000000',sn_scale='100000000',
           grid=json.loads(Path('grid.json').read_text(),parse_float=str),
           smooth=dict(width='0.000002',epsilon='1e-10'),cases={})
 for kind in ['switch','LCDM','CPL']:
  r=(json.load(open('scratch/'+cat+kind+'fit.json')) if existing is None else existing['cases'][kind]['reference'])
  checks(cat,kind,r)
  case=dict(reference=r,primal=upper(cat,r))
  if kind!='CPL':
   tags=None if existing is None else existing['cases'][kind]['bound']['dual']['tags']
   case['bound']=solve(cat,r,tags)
   case['bound']['bao_rational']=weights(r)
   assert case['bound']['lower']<case['primal']['upper']
  item['cases'][kind]=case
 return item
def certfile(cat):return Path('certificates')/(cat+'.json')
def check_equal(x,y):
 if json.dumps(x,sort_keys=True,allow_nan=False)!=json.dumps(y,sort_keys=True,allow_nan=False):raise ValueError('Admission mismatch.')
def mutations(cert):
 for path in [('sha256','mean.txt'),('cases','switch','bound','lower'),('cases','switch','reference','x0'),('cases','LCDM','bound','constant'),('cases','CPL','primal','upper'),('cases','switch','bound','bao_rational')]:
  cp=copy.deepcopy(cert);x=cp
  for j in path[:-1]:x=x[j]
  x[path[-1]]=None
  try:check_equal(cert,cp)
  except ValueError:continue
  raise ValueError('Mutation accepted.')
def main():
 build='--build' in sys.argv
 raw=inputcheck()
 for cat in cats:
  old=None if build else json.loads(certfile(cat).read_text())
  cert=payload(cat,raw,old)
  if build:
   certfile(cat).write_text(json.dumps(cert,separators=(',',':'),allow_nan=False))
   for kind in ['switch','LCDM']:
    Path('scratch/'+cat+('' if kind=='switch' else kind)+'proof.json').write_text(json.dumps(cert['cases'][kind]['bound']))
  else:check_equal(cert,old)
  mutations(cert)
  print('ADMITTED',cat,digest(certfile(cat)),flush=True)
if __name__=='__main__':main()
