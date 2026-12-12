"""Evaluate physical Lambda CDM mass spectra at fixed lightest mass."""
import argparse
import numpy as np
from scipy.optimize import brentq
from spectra_profile import run


def masses(order,lightest):
    solar=7.49e-5
    squared=(0,solar,2.513e-3) if order=="NO" else (2.484e-3-solar,2.484e-3,0)
    return tuple(np.sqrt(np.array(squared)+lightest**2))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("order",choices=("NO","IO"))
    parser.add_argument("lightest",help="Lightest mass in eV, or 'rounded' for the quoted sum")
    args=parser.parse_args()
    if args.lightest=="rounded":
        target=.059 if args.order=="NO" else .100
        m=brentq(lambda m:sum(masses(args.order,m))-target,0.,target)
    else:
        m=float(args.lightest)
        if m<0:
            raise ValueError("Lightest mass must be nonnegative")
    run(masses(args.order,m),f"{args.order}_{args.lightest}")
