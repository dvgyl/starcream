"""Quantize the dual fit and enforce the ordering and calibration identities."""
import json
import numpy as np
from likelihood import HERE, dump, load_samples, load_bao

DEN=10**7


def convert(row, sample):
    ws=np.rint(np.asarray(row['w_sn'])*DEN).astype(np.int64)
    wb=np.rint(np.asarray(row.get('w_b',[]))*DEN).astype(np.int64)
    if row['branch']=='free': wb[np.argmax(abs(wb))]-=wb.sum()
    if row['branch']=='fixed' and wb.sum()<0: raise ValueError('Invalid ruler multiplier.')
    z,k,_,_=load_bao()
    zb=z[k=='DM'] if len(wb) else np.array([])
    cal=sample.cal
    ws[np.flatnonzero(cal)[-1]] += wb.sum()-ws[cal].sum()
    nodes=np.unique(sample.z[~cal])
    total=0
    for j,zn in enumerate(nodes):
        flow=np.flatnonzero((sample.z==zn)&(~cal))
        at=int(wb[zb==zn].sum())
        after=wb[(zb>zn)&(zb < (nodes[j+1] if j+1<len(nodes) else np.inf))]
        tail=np.r_[0,np.cumsum(after)]
        target=max(total+int(ws[flow].sum())+at,-int(tail.min()))
        if j==len(nodes)-1: target=-int(tail[-1])
        ws[flow[0]]+=target-(total+int(ws[flow].sum())+at)
        total=target+int(tail[-1])
    return {'denominator':DEN,'sn':ws.tolist(),'bao':wb.tolist()}


if __name__=='__main__':
    fits=json.loads((HERE/'order_fits.json').read_text())
    sample=load_samples()['Pcal']
    dump('dual_weights.json',{key:convert(row,sample) for key,row in fits.items()})
