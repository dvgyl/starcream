"""Solve the zero-slope limit by two independent quadratic fits."""
import numpy as np
from likelihood import C_LIGHT, dump, load_bao, load_samples

if __name__=='__main__':
    s=load_samples()['Pcal']
    separate=s.split(s.z)
    q=10**(separate['difference_mag']/5)
    z,k,y,c=load_bao()
    template=np.where(k=='DH',1.,z)
    p=np.linalg.solve(c,template)
    a=(p@y)/(p@template)
    h=C_LIGHT/q;rd=q/a
    if h<73 or rd<145:raise ValueError('The unconstrained optimum violates an anchor bound.')
    r=a*template-y
    b=float(r@np.linalg.solve(c,r))
    out=dict(K=0.,H0=float(h),rd=float(rd),M_B=separate['cal_intercept'],bao=b,
             sn=separate['shape_chi2'],chi2=b+separate['shape_chi2'])
    dump('constant_history.json',out)
    print(out)
