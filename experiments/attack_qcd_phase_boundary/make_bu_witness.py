"""Construct the rational polygon used for the selected microscopic witness."""
from microscopic import ef,low
from starcream.qcd.eos import knots
from fractions import Fraction as F
r,p,e,_,_=low("BU-high",1.8395)
# The original crust values have finite decimal representations.
pts=[(a,b) for a,b in knots("soft") if a<=F(".4054")]
k=len(pts)-1
data=[(str(a),str(b)) for a,b in pts]
data.extend((format(pp,".12g"),format(ee,".12g")) for pp,_,ee,_ in r[k+1:])
data.append((format(p,".12g"),format(e,".12g")))
(ef.HERE/"inputs/bu_high_witness.dat").write_text("".join(a+" "+b+"\n" for a,b in data))
