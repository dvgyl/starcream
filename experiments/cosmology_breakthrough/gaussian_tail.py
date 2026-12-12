"""Enclose the Gaussian orthant tail with Arb real-ball arithmetic."""
import json
from fractions import Fraction
from flint import arb,ctx,fmpq
from verify import HIGH,ROOT,admit,raw_data


def ball(x):
    x=Fraction(x)
    return arb(fmpq(x.numerator,x.denominator))


def main():
    model=(ROOT/"high_h_model.json").read_bytes()
    proof=json.loads((ROOT/"high_h_certificate.json").read_text())
    bound=admit(model,proof,HIGH)
    _,cov=raw_data()
    # The orthant mixture factorizes for one singleton and six independent pairs.
    blocks=[(0,)]+[(i,i+1) for i in range(1,13,2)]
    for ia,first in enumerate(blocks):
        for second in blocks[ia+1:]:
            if any(cov[i][j] for i in first for j in second):
                raise ValueError("Block independence failed")
    ctx.prec=160
    weights=[arb(1)/2,arb(1)/2]
    for i,j in blocks[1:]:
        rho=ball(cov[i][j])/(ball(cov[i][i])*ball(cov[j][j])).sqrt()
        angle=rho.asin()/(2*arb.pi())
        pair=[arb(1)/4+angle,arb(1)/2,arb(1)/4-angle]
        result=[arb(0) for _ in range(len(weights)+2)]
        for k,x in enumerate(weights):
            for l,y in enumerate(pair):
                result[k+l]+=x*y
        weights=result
    u=ball(bound)/2
    tail=[arb(0),u.sqrt().erfc(),(-u).exp()]
    for k in range(1,12):
        a=arb(k)/2
        tail.append(tail[k]+u**a*(-u).exp()/(1+a).gamma())
    probability=sum(x*y for x,y in zip(weights,tail,strict=True))
    upper=Fraction(5475892,10**12)
    if not probability<ball(upper):
        raise ValueError("Requested tail bound failed")
    out=dict(chi2=[bound.numerator,bound.denominator],corner_tail=str(probability),
             conservative_upper=[upper.numerator,upper.denominator],precision_bits=ctx.prec)
    (ROOT/"gaussian_tail.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()
