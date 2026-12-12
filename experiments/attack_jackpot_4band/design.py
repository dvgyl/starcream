"""Fixed sample, aperture geometry, and units for the two experiments."""
import itertools
import json
import math
import re
from fractions import Fraction as F
from pathlib import Path

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[1]
M25 = PROJECT/"datasets/cowls/M25"
HST = PROJECT/"experiments/frontier_scout/jackpot_hst_cutouts"
LENSES = ("COSJ095920+015851","COSJ095921+020638","COSJ095953+023319","COSJ100018+022138",
          "COSJ100025+015245","COSJ100028+021928","COSJ100119+014849")
JW = ("F150W","F277W")
HB = ("F336W","F438W","F814W","F160W")
Q = 10**6
DEN = 100000
PQ = 10**8

def grid(lens,band):
    if lens not in LENSES or band not in JW:
        raise ValueError("Unknown discovery image")
    p=M25/lens
    data=json.loads((p/"positions.json").read_text(),parse_float=F)
    pos=data["arguments"]["values"]["array"] if isinstance(data,dict) else data
    pos=[[F(v) for v in pair] for pair in pos]
    i,j=max(itertools.combinations(range(len(pos)),2),key=lambda ij:sum((a-b)**2 for a,b in zip(pos[ij[0]],pos[ij[1]])))
    cell=F(15,1000)
    radius=min(12,math.floor(max(abs(a-b) for a,b in zip(pos[i],pos[j]))/(3*cell)))
    centers=[[round(v/cell) for v in pos[t]] for t in (i,j)]
    result=(p/band/"result/sie_model.results").read_text().split("instances")[-1]
    m=[re.search(r"grid_offset_"+str(t)+r"\s+([^\s]+)",result) for t in (0,1)]
    if any(m) and not all(m): raise ValueError("Incomplete registration")
    shift=[F(v[1]) for v in m] if all(m) else [F(0),F(0)]
    return centers,radius,shift,cell,(F(3,100) if band=="F150W" else F(6,100))

def layout(lens,band,n,foot):
    centers,radius,shift,cell,s=grid(lens,band)
    mid=n//2
    sections=[tuple(foot)]
    apertures=[]
    for c in centers:
        native=[mid+round((v*cell+t/2)/s) for v,t in zip(c,shift)]
        bounds=[]
        for v,t in zip(c,shift):
            low=(v-radius)*cell; high=(v+radius)*cell
            near,far=min(0,t),max(0,t)
            whole=[k for k in range(n) if (k-mid-F(1,2))*s-far>=low and (k-mid+F(1,2))*s-near<=high]
            touch=[k for k in range(n) if (k-mid+F(1,2))*s-near>low and (k-mid-F(1,2))*s-far<high]
            bounds.append(([min(whole),max(whole)+1],[min(touch),max(touch)+1]))
        apertures.append({key:[*bounds[0][i],*bounds[1][i]] for i,key in enumerate(("whole","touch"))})
        for center in [native,[2*mid-k for k in native]]:
            for mas in (65,105,145,190,240,310):
                h=round(F(mas,1000)/s)
                y,x=center
                sections.append((y-h,y+h+1,x-h,x+h+1))
    for h in (2,5,9,15):
        sections.append((mid-h,mid+h+1,mid-h,mid+h+1))
    sections=list(dict.fromkeys(sections))
    for y0,y1,x0,x1 in sections:
        if not(foot[0]<=y0<y1<=foot[1] and foot[2]<=x0<x1<=foot[3]):
            raise ValueError("A measurement crosses the exposure boundary")
    return sections,apertures
