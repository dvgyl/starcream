import os,numpy as np,runpy
from pathlib import Path
from scipy.spatial import ConvexHull
O=runpy.run_path('order.py');globals().update({k:v for k,v in O.items() if k[0]!='_'})
base=edge['kernel'](Path(os.environ['root']))
K={(i-35,j-35):v for i,row in enumerate(base) for j,v in enumerate(row) if v}
def hull(K,pos=False):
 z=np.array([k for k,v in K.items() if v>0 or not pos])
 v=ConvexHull(z).vertices
 return [tuple(map(int,p)) for p in z[v]]
def show(K):
 print('hull',[(x,('%.2g'%float(K[x]))) for x in hull(K)])
 print('positive hull',[(x,('%.2g'%float(K[x]))) for x in hull(K,True)])
if __name__=='__main__':
 show(K)
 for t in [1e-14,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5]:print('cut',t,'neg',sum(-t<v<0 for v in K.values()),'pos',sum(0<v<t for v in K.values()))
 print('weak',[(k,('%.4g'%float(K[k]))) for k in sorted(K,key=lambda k:abs(K[k]))[:30]])
