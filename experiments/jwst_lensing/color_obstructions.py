"""Find a negative exposed PSF sample and export the exact sign bracket."""
import json
import math
import numpy as np
from scipy.spatial import ConvexHull
from discovery import *
from admit_color_obstructions import admit, kernel


def find_direction(p):
    ij=np.argwhere(p!=0)
    hull=ConvexHull(ij)
    points=ij[hull.vertices]
    for k,vertex in enumerate(points):
        if p[tuple(vertex)]>=0:continue
        before=vertex-points[k-1]
        after=points[(k+1)%len(points)]-vertex
        def normal(edge):
            y,x=edge
            return np.array([x,-y])//math.gcd(int(x),int(y))
        direction=normal(before)+normal(after)
        direction//=math.gcd(*map(int,direction))
        degree=ij@direction
        if np.max(degree)==vertex@direction and sum(degree==max(degree))==1:
            return list(map(str,direction))
    raise ValueError("No exposed negative PSF sample")


def main():
    claims=[]; (ROOT/"color_proofs").mkdir(exist_ok=True)
    for row in screen():
        if not row["selected"]:continue
        lens=row["lens"]
        for band in BANDS:
            p=fits.getdata(DATA/lens/band/"psf_71x71.fits")
            m=admit(lens,band,find_direction(p))
            prefix="color_proofs/"+lens+"_"+band
            mn=prefix+".model.json"; cn=prefix+".certificate.json"
            save(mn,m)
            c=dict(schema="StarcreamCertificate/v1",kind="feasible",model_sha256=digest(ROOT/mn),x=m["d"],x_denominator="1")
            kernel(m,c); save(cn,c); claims.append(dict(model=mn,certificate=cn))
    save("color_release.json",dict(claims=claims))
if __name__=="__main__":main()
