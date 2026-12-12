"""Read only literal data from the four hash-locked NumPy object archives."""
from fetch import check, FILES
import zipfile, pickletools, numpy as np
from pathlib import Path
import json
ART=Path('artifacts')
ATTR=dict(creator="E. Fonseca et al. (2021)",title="Refined Mass and Geometric Measurements of the High-Mass PSR J0740+6620: Probability Density Functions and their Credible Intervals",source="https://doi.org/10.5281/zenodo.4773599",version="v1",license="https://creativecommons.org/licenses/by/4.0/",changes="Literal extraction, sums, normalization, comparisons and derived statistics.")
def save(name,obj):
    (ART/(name+'.json')).write_text(json.dumps(obj,separators=(',',':'),allow_nan=False)+'\n')
def load(model):
    with zipfile.ZipFile(check(model)) as z:
        assert z.namelist()==['grid_PDF_data.npy']
        data=z.read('grid_PDF_data.npy')
    assert data[:10]==b'\x93NUMPY\x01\x00v\x00' and data[128:130]==b'\x80\x03'
    a={}
    key=order=None
    for op,v,pos in pickletools.genops(data[128:]):
        if op.name=='BINUNICODE' and v not in ['<','|','f8','O8']:
            key=v
        if op.name=='BINFLOAT': a[key]=v
        if op.name=='SHORT_BINBYTES' and len(v)==8:
            a.setdefault(key,[]).append(float(np.frombuffer(v,'<f8')[0]))
        if op.name in ('NEWFALSE','NEWTRUE'):order='F' if op.name=='NEWTRUE' else 'C'
        if op.name=='BINBYTES':
            x=np.frombuffer(v,'<f8')
            assert x.size in (500,250000) and key not in a
            assert order==('F' if model!='ModelAveraged' and key.startswith('pdf2D_DIST') else 'C')
            a[key]=x.reshape((500,-1),order=order).squeeze()
            order=None
    return a
def norm(a):return a/a.sum()
def tv(a,b):return abs(norm(a)-norm(b)).sum()/2
