"""Enclose both foreground rules at every input position."""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import subprocess
import tempfile
import numpy as np

Q=1<<36
T=1<<30
HERE=Path(__file__).resolve().parent


def fields(L):
    require=L['require']
    unit=L['Q']//Q
    require(L['Q']==unit*Q,'grid conversion')
    c,s=L['scaled_trig']()
    entries=[c//unit,s//unit]
    orders=[]
    require(F(27,10)**40>1<<54,'exponential tail')
    for m in range(13):
        low,_=L['sigma2'](m)
        v=low//unit
        require((2500*v)**6<=300**m*Q**6<(2500*(v+1))**6,'width')
        factor=3*F('.06')**4*(1+F('0.46839')**(-2))**2/(180*F(v,Q)**2)
        n=2
        while factor/n**4>F('1e-8'):
            n+=2
        orders.append(n)
        entries.extend([v,v+1,n,ceil(factor*T/n**4)])
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'field'
        subprocess.run(['c++','-std=c++17','-O3','-Wall','-Wextra','-Werror','-Wconversion',
                        '-ffp-contract=off','-fno-fast-math','-fsanitize=undefined','-fno-sanitize-recover=all',
                        str(HERE/'field.cc'),'-o',str(exe)],check=True)
        raw=subprocess.run([str(exe)],input=(' '.join(map(str,entries))+'\n').encode(),stdout=subprocess.PIPE,check=True).stdout
    result=np.frombuffer(raw,dtype=np.int64).reshape(171,171,13,2,2)
    require(np.all(result[:,:,:,:,0]<=result[:,:,:,:,1]) and result.min()>=0 and result.max()<=T,'mean field range')
    return result,orders
