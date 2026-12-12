"""Check the number and locations of deletions for the nominal direct limits."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from inputs import *
from math import floor,ceil
if not __debug__:raise RuntimeError('Enable assertions.')
HERE=Path(__file__).resolve().parent
D=10**8
SCALE=10**12
ORIG=[(0,-6),(0,-7),(1,-6)]
PI=[offsets.index(list(o)) for o in ORIG]
ZONE=[F('.400') if i*i+j*j<=16 else F('.185') for i,j in offsets]
SCENES=[
 [1186422471,489773390,0,939047860,0,48858348,73065928,0,0,1119931,0,0,17467435,-1500000],
 [1187425902,489757840,0,938852685,0,48983264,72977897,0,0,1433987,0,0,14174723,1500000]]
def lo(x):return floor(x*SCALE)
def hi(x):return ceil(x*SCALE)
