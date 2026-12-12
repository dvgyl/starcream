"""Plot the proved interval for the mass supremum at each tested cap."""

import json
import os
from fractions import Fraction as F
from math import ceil
from tempfile import TemporaryDirectory

from eos import HERE
from global_bound import SLOPE_CAPS


def draw():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    data = json.loads((HERE/"arb_results.json").read_text())
    caps = SLOPE_CAPS
    x = list(range(len(caps)))
    lower = [(int(data["stars"]["cap_"+s]["mass"][0])//10**13)/1000 for s in caps]
    upper = [ceil(1000*F(data["mass_upper_fractions"][s]))/1000 for s in caps]
    fig,ax = plt.subplots(figsize=(8.0,4.9),layout="constrained")
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#e4e8e9")
    ax.vlines(x,lower,upper,color="#b5c4ca",lw=3)
    ax.scatter(x,upper,marker="_",s=230,lw=2.7,color="#a04424",zorder=4)
    ax.scatter(x,lower,s=48,color="#145d70",zorder=4)
    for i,(a,b) in enumerate(zip(lower,upper)):
        ax.text(i,b+.10,f"{b:.3f}",ha="center",color="#854020",fontsize=9)
        ax.text(i,a-.13,f"{a:.3f}",ha="center",va="top",color="#145d70",fontsize=9)
    ax.axhline(2.08,ls="--",lw=1,color="#4f5557")
    ax.set_xticks(x,["1/3","0.35","0.40","0.45","0.50","1"])
    ax.set_xlim(-.45,5.45)
    ax.set_ylim(1.7,6.0)
    ax.set_xlabel("Upper limit on squared sound speed, in units of $c^2$")
    ax.set_ylabel("Gravitational mass ($M_\\odot$)")
    ax.set_title("Bounds on the maximum neutron-star mass",loc="left",fontsize=15,pad=12)
    ax.spines[["right","top"]].set_visible(False)
    handles = [Line2D([],[],marker="_",ms=14,mew=2,ls="none",color="#a04424",label="Upper bound for all admissible stars"),
               Line2D([],[],marker="o",ls="none",color="#145d70",label="Verified stable star"),
               Line2D([],[],ls="--",lw=1,color="#4f5557",label="J0740 mass estimate")]
    ax.legend(handles=handles,loc="upper left",frameon=False,fontsize=9)
    fig.savefig(HERE/"mass_bounds.png",dpi=160)
    plt.close(fig)


if __name__=="__main__":
    with TemporaryDirectory(dir=HERE) as config:
        os.environ["MPLCONFIGDIR"] = config
        draw()
