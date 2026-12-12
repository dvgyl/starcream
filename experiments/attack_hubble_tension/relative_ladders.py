"""Test relative supernova shape with a freely fitted magnitude zero point."""
from likelihood import load_samples, dump
from order_fit import Ordered

if __name__=='__main__':
    out={}
    for name,s in load_samples().items():
        if name=='Pcal':continue
        solver=Ordered(s)
        sn=solver.fit('sn');joint=solver.fit('fixed')
        out[name]=dict(n=len(s.z),sn_only=sn['chi2'],joint=joint['chi2'],
                       joint_sn=joint['chi2_sn'],joint_bao=joint['chi2_bao'],
                       shape_cost=joint['chi2']-sn['chi2'],identifiable_ruler=False)
        print(name,out[name],flush=True)
    dump('relative_ladders.json',out)
