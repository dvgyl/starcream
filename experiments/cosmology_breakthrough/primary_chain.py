"""Extract a primary CMB compression from selected Planck archive members."""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
URL = ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/"
       "cosmoparams/COM_CosmoParams_fullGrid_R3.01.zip")


class RemoteZip(io.RawIOBase):
    """Read small, verified byte ranges. Reject a full-file HTTP response."""

    def __init__(self):
        with urlopen(Request(URL, method="HEAD"), timeout=25) as response:
            self.size = int(response.headers["Content-Length"])
        self.pos = 0
        self.received = 0

    def seekable(self):
        return True

    def seek(self, offset, whence=0):
        self.pos = [0, self.pos, self.size][whence] + offset
        if self.pos < 0:
            raise OSError("Invalid position")
        return self.pos

    def tell(self):
        return self.pos

    def read(self, size=-1):
        length = min(size if size >= 0 else self.size, self.size-self.pos)
        if not length:
            return b""
        if length < 0 or length + self.received > 49_000_000:
            raise ValueError("Archive transfer exceeds the byte budget")
        span = f"{self.pos}-{self.pos+length-1}"
        req = Request(URL, headers={"Range": f"bytes={span}", "Accept-Encoding": "identity"})
        with urlopen(req, timeout=35) as response:
            if response.status != 206 or response.headers["Content-Range"] != f"bytes {span}/{self.size}":
                raise ValueError("Server did not return the requested range")
            data = response.read(length+1)
        if len(data) != length:
            raise OSError("Incomplete range")
        self.pos += length
        self.received += length
        return data


def extract(archive, family):
    import numpy as np
    prefix = f"{family}/plikHM_TTTEEE_lowl/{family}_plikHM_TTTEEE_lowl"
    names = [line.split()[0].rstrip("*") for line in archive.read(prefix+".paramnames").decode().splitlines()]
    likes = archive.read(prefix+".likelihoods").decode().splitlines()
    settings = archive.read(prefix+".properties.ini").decode()
    if any("lensing" in s or "lowE" in s for s in likes) or "burn_removed=T" not in settings:
        raise ValueError("Unexpected chain configuration")
    fields = ["thetastar", "omegabh2", "omegach2", "logA", "tau", "ns"]
    cols = [0]+[2+names.index(v) for v in fields]
    samples, weights, inputs = [], [], []
    for chain in range(1,5):
        member = prefix+f"_{chain}.txt"
        data = archive.read(member)
        w, th100, ob, oc, log_a, tau, ns = np.loadtxt(io.BytesIO(data),usecols=cols,unpack=True)
        samples.append(np.column_stack([th100/100,ob,oc,log_a-2*tau,ns]))
        weights.append(w)
        inputs.append(dict(member=member, sha256=hashlib.sha256(data).hexdigest(), rows=len(w)))
    x, w = np.vstack(samples), np.concatenate(weights)
    mean = np.average(x,weights=w,axis=0)
    dx = x-mean
    cov = (dx.T*w)@dx/w.sum()
    chain_offsets = [(np.average(v,weights=wt,axis=0)-mean)/np.sqrt(cov.diagonal())
                     for v,wt in zip(samples,weights)]
    out=dict(url=URL, chains=inputs, likelihoods=likes, fields=["theta_star","omega_b","omega_c",
             "ln(1e10 As)-2 tau","ns"],mean=mean.tolist(),cov=cov.tolist(),
             max_chain_mean_offset_sigma=np.max(np.abs(chain_offsets),axis=0).tolist())
    (ROOT/(family+"_primary.json")).write_text(json.dumps(out,indent=2)+"\n")
    print(family, mean, np.sqrt(cov.diagonal()),flush=True)


if __name__ == "__main__":
    source = RemoteZip()
    with zipfile.ZipFile(source) as archive:
        extract(archive, "base_Alens")
        extract(archive, "base")
    print("Compressed bytes transferred", source.received)
