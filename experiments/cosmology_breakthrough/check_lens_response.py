"""Compare the compact response with saved outputs of ACT lenslike v1.2.1."""
import importlib.util
import json
import os
from pathlib import Path
import sys
import numpy as np
from calibrate import LENS,ROOT

def main():
    base=Path(os.environ["PYTHONPATH"].split(os.pathsep)[0]).parent
    path=base/"cosmology.py"
    spec=importlib.util.spec_from_file_location("previous_geometry_run",path)
    old=importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode=True
    spec.loader.exec_module(old)
    outputs=[]
    for row in json.loads((base/"joint.json").read_text()):
        if row["smooth"]:
            continue
        fixed=row["fixed"]
        kk,cl,_=old.spectra(row["x"],row["mass"],row["ordering"],False,fixed["As"])
        ell=np.arange(kk.size)
        dl=cl*(ell*(ell+1)/(2*np.pi))[:,None]
        inp=np.vstack([dl[:,0],dl[:,3],dl[:,1],dl[:,2],kk])
        th=np.einsum("bsl,sl->b",LENS["response"][:,:,:len(kk)],inp)-LENS["offset"]
        if not np.array_equal(LENS["data"],np.array(fixed["data"])):
            raise ValueError("Data vectors differ")
        diff=(th-np.array(fixed["theory"]))/np.sqrt(np.diag(LENS["cov"]))
        r=th-LENS["data"]
        chi=float(r@np.linalg.solve(LENS["cov"],r)*LENS["hartlap"])
        outputs.append(dict(mass=row["mass"],order=row["ordering"],official=fixed["lens"],compact=chi,
                            difference_sigma=diff.tolist()))
    (ROOT/"lens_validation.json").write_text(json.dumps(outputs,indent=2)+"\n")
    print("Maximum ACT and Planck band differences in standard deviations",
          np.max(abs(np.array([v["difference_sigma"][:10] for v in outputs]))),
          np.max(abs(np.array([v["difference_sigma"][10:] for v in outputs]))))


if __name__=="__main__":
    main()
