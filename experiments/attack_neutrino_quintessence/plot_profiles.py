"""Plot the two numerical profiles and the exact affine response."""
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR",str(ROOT/".plot_cache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from fractions import Fraction as F
from matplotlib.lines import Line2D
from scipy.interpolate import PchipInterpolator
from sky import read
from tables import fixed_depth
import admit_response as v


def main():
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titlelocation":"left","axes.labelcolor":"#233041"})
    fig,axs=plt.subplots(1,2,figsize=(11.4,4.1),layout="constrained")
    a,b=axs
    curve=v.verified_curve()
    atlas=fixed_depth()
    for branch,col in [("NO","#006d77"),("IO","#944b22")]:
        t=np.linspace(.047,.121,240)
        result=[]
        for depth in t:
            tau=F(str(depth))
            result.append(float(v.value(v.at(curve,branch,tau)[0],tau)-v.value(v.at(curve,"zero",tau)[0],tau)))
        a.plot(t,result,color=col,ls="--",lw=1.4)
        chosen=[(float(z),row[branch]["chi2"]-row["zero"]["chi2"]) for z,row in atlas.items()
                if branch in row and "zero" in row]
        a.scatter(*zip(*chosen),s=20,facecolors=col,edgecolors="white",linewidths=.4,label=branch+" floor",zorder=4)
    for n in (1,4):
        a.axhline(n,color="#858c90",ls=":",lw=.9)
        s=a.get_yaxis_transform()
        a.text(.01,n+.23,f"Δχ² = {n}",color="#535b61",fontsize=8,transform=s)
    h,l=a.get_legend_handles_labels()
    a.legend(h+[Line2D([],[],color="#495963",ls="--")],l+["Exact affine profile"],frameon=False,fontsize=8)
    a.set(title="Fixed optical depth",xlabel="Reionization optical depth, τ",
          ylabel="χ² at mass floor − χ² at zero mass",xlim=(.044,.124))
    for cutoff,col in [(500,"#944b22"),(1100,"#006d77"),(1700,"#496aab"),(5000,"#885384")]:
        data=read(ROOT/f"fraction_{cutoff}.json")
        x=np.array([r["target"]*100 for r in data])
        y=np.array([r["chi2"] for r in data])
        y-=y.min()
        xx=np.linspace(0,x.max(),300)
        b.plot(xx,PchipInterpolator(x,y)(xx),color=col,linewidth=1.2,label=f"Cutoff z = {cutoff:,}")
        b.scatter(x,y,s=13,color=col)
    b.axhline(4,color="#858c90",ls=":",lw=.9)
    b.set(title="Scalar energy at last scattering",xlabel="Scalar share of the energy density (%)",
          ylabel="Primary-spectrum Δχ² within each history family",ylim=(-.3,10),xlim=(-.03,1.8))
    b.legend(frameon=True,framealpha=.95,edgecolor="none",fontsize=8,
             loc="upper center",bbox_to_anchor=(.56,1.0))
    for ax in axs:
        ax.grid(axis="y",color="#d9dfe0",lw=.45)
    fig.savefig(ROOT/"profiles.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    main()

