"""Verify that one weight vector bounds both kinds of source."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable assertions.")
ap=argparse.ArgumentParser()
ap.add_argument('root',type=Path)
ap.add_argument('rectangle',type=Path)
ap.add_argument('disk',type=Path)
def read(path):
    return json.loads(path.read_bytes())
a=ap.parse_args()
r=read(a.rectangle)
d=read(a.disk)
w=read(a.root/'pre-hackathon-research/tenth-round/records/rectangle-weights.json')
for key in ('weight_denominator','weights','pair_weights'):
    assert r[key]==d[key]==w[key]
for key in ('lens_decimal','core_radius_arcsec','foreground_rules','foreground_upper',
            'budget','required_before_systematic','projection_denominator','signal_denominator','sky_floor','cap'):
    assert r[key]==d[key]
for key in ('data.fits','psf_71x71.fits','lensing-extended-aperture.json','continuous_area.cpp','rectangle.cpp'):
    assert r['inputs_sha256'][key]==d['inputs_sha256'][key]
n=r['projection_denominator']
u=r['signal_denominator']
for x,v in ((r,r['source']['maximum']),(d,d['source']['upper_numerator'])):
    assert x['source']['upper']==(v*u+n-1)//n
    assert x['peak']==max(0,x['source']['upper'],*map(max,x['foreground_upper']))
b=r['budget']
D=b['signal']-b['stat']-b['sky']-1
P=max(r['peak'],d['peak'])
E=b['systematic']
assert D==r['required_before_systematic'] and E>0
s=Fraction(D-r['cap']*P,E)
assert s==min(Fraction(*r['systematic_lower']),Fraction(*d['systematic_lower']))
print('Joint maximum',P,'systematic lower bound',s,float(s))

