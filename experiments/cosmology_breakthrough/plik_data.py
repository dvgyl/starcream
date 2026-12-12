"""Prepare the foreground-marginalized Planck PR3 bandpowers for calibration."""
import hashlib
import io
import json
from pathlib import Path
import subprocess
import numpy as np
import struct

ROOT=Path(__file__).resolve().parent
URL="https://raw.githubusercontent.com/heatherprince/planck-lite-py/2c0d0f67e59ce781654cf62dd7fb10757b0e60be/data/"
sources=[]
def fetch(path):
    raw=subprocess.check_output(["curl","-fsSL","--max-filesize","4000000",URL+path])
    sources.append(dict(url=URL+path,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw)))
    return io.BytesIO(raw)

def main():
    hi="planck2018_plik_lite/"
    low="planck2018_low_ell/"
    data=np.loadtxt(fetch(hi+"cl_cmb_plik_v22.dat"))[:,1]
    raw=fetch(hi+"c_matrix_plik_v22.dat").getvalue()
    if len(raw)!=613**2*8+8 or raw[:4]!=raw[-4:] or struct.unpack("<I",raw[:4])[0]!=len(raw)-8:
        raise ValueError("Invalid Fortran record")
    lower=np.tril(np.frombuffer(raw[4:-4],dtype="<f8").reshape(613,613))
    cov=lower+np.tril(lower,-1).T
    ell=np.arange(2509)
    fac=2*np.pi/(np.maximum(ell,1)*(ell+1))
    def windows(prefix,names,offset,count):
        blmin,blmax,w=[np.loadtxt(fetch(prefix+k)) for k in names]
        matrix=np.zeros((count,len(ell)))
        for i,(a,b) in enumerate(zip(blmin[:count].astype(int),blmax[:count].astype(int))):
            matrix[i,a+offset:b+offset+1]=w[a:b+1]*fac[a+offset:b+offset+1]
        return matrix
    wt=windows(hi,["blmin.dat","blmax.dat","bweight.dat"],30,215)
    wl=windows(low,["blmin_low_ell.dat","blmax_low_ell.dat","bweight_low_ell.dat"],2,2)
    low_y=np.loadtxt(fetch(low+"CTT_bin_low_ell_2018.dat"))
    np.savez_compressed(ROOT/"plik.npz",data=data,chol=np.linalg.cholesky(cov),win=wt,
                        low_data=low_y[:,1],low_err=low_y[:,2],low_win=wl)
    (ROOT/"plik_sources.json").write_text(json.dumps(sources,indent=2)+"\n")
if __name__=="__main__":
    main()
