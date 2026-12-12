"""Fetch the published inputs at fixed versions. Record content hashes."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import json

HERE = Path(__file__).resolve().parent
JESTER = "https://raw.githubusercontent.com/nuclear-multimessenger-astronomy/jester/0159aa68fd77e025131c5ba44557768cb35969e2/jesterTOV/inference/"
INPUTS = {
    "nsm_chiral_scaled.npz": "https://raw.githubusercontent.com/asemposki/neutron-rich-bmm/fbc19ac09dfe4e79c79160594f129c5aeb21ba25/data/NSM_data/chiral_nsm_n3lo.npz",
    "nsm_free_pressure.npz": "https://raw.githubusercontent.com/asemposki/neutron-rich-bmm/fbc19ac09dfe4e79c79160594f129c5aeb21ba25/data/NSM_data/pqcd_fg_data_NSM.npz",
    "eft_low.dat": JESTER+"data/chiEFT/2402.04172/low.dat",
    "eft_high.dat": JESTER+"data/chiEFT/2402.04172/high.dat",
    "toast.h5": "https://git.ligo.org/api/v4/projects/francisco.hernandez%2Ftoast/repository/files/toast%2Finterpolation_points%2FGW170817.h5/raw?ref=75bcce663b914e4d410df85345000c9d4310c864",
    "gw170817.npz": JESTER+"data/gw170817/gw170817_low_spin_posterior.npz",
    "j0740.npz": JESTER+"flows/models/nicer/j0740/salmi/samples.npz",
    "j0030.npz": JESTER+"flows/models/nicer/j0030/riley/samples.npz",
}
if __name__ == "__main__":
    folder=HERE/"inputs"
    folder.mkdir(exist_ok=True)
    old = json.loads((folder/"sources.json").read_text()) if (folder/"sources.json").exists() else {}
    sources={}
    for name,url in INPUTS.items():
        data=urlopen(url, timeout=45).read()
        digest=sha256(data).hexdigest()
        if name in old and digest!=old[name]["sha256"]:
            raise ValueError("The remote input has changed.")
        (folder/name).write_bytes(data)
        sources[name]=dict(url=url,sha256=digest,bytes=len(data))
    (folder/"sources.json").write_text(json.dumps(sources,indent=2)+"\n")
