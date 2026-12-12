"""Draw the photometric limits and the retained fractions of point-source light."""
import json
import os
import tempfile
from design import OUT,HB
import numpy as np

def main():
    with tempfile.TemporaryDirectory(dir=OUT) as cache:
        os.environ["MPLCONFIGDIR"]=cache
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        h=json.loads((OUT/"hst.json").read_text())["bands"]
        j=json.loads((OUT/"jwst.json").read_text())
        c=json.loads((OUT/"colours.json").read_text())
        fig,ax=plt.subplots(figsize=(7.7,3.4),layout="constrained")
        for i,b in enumerate(HB):
            a=h[b]["aperture"];cal=h[b]["header"]["uJy_per_rate"]/1e6
            raw=a["free_upper_micro"]*cal;upper=a["host_upper_micro"]*cal
            ax.hlines(i,0,raw,color="#a1abb3",lw=2);ax.plot(raw,i,marker="|",color="#747e89",ms=11)
            ax.hlines(i,0,upper,color="#126887",lw=5);ax.plot(upper,i,marker="|",color="#126887",ms=12)
            ax.plot(.5*c["rest_bands"][b]["example_red_total_uJy"],i,marker="D",ms=6,color="#b74921")
        ax.set(yticks=range(4),yticklabels=HB,xlim=(-.25,24),ylim=(3.45,-.55),xlabel="Satellite flux in the observed aperture (µJy)")
        ax.legend(handles=[Line2D([0],[0],color="#126887",lw=5,label="Four foreground fits"),Line2D([0],[0],color="#a1abb3",lw=2,label="Free foreground"),Line2D([0],[0],color="#b74921",ls="",marker="D",label="Illustrative red satellite")],loc="upper right",frameon=False,fontsize=9)
        ax.grid(axis="x",alpha=.2);ax.spines[["top","right","left"]].set_visible(False);ax.tick_params(axis="y",length=0)
        fig.savefig(OUT/"flux_limits.png",dpi=190);plt.close(fig)
        fig,ax=plt.subplots(figsize=(7.8,3.6),layout="constrained")
        lenses=[z["lens"] for z in j[::2]];yy=np.arange(len(lenses))
        for k,colour,marker in ((0,"#126887","o"),(1,"#b74921","s")):
            vals=[z["min_retained_robust"]/z["kernel_mass"] for z in j[k::2]]
            ax.scatter(vals,yy,marker=marker,s=43,color=colour,label=j[k]["band"])
        ax.set(yticks=yy,yticklabels=lenses,ylim=(6.6,-.6),xlim=(.418,.449),xlabel="Minimum fraction of flux retained on the exposed field")
        ax.legend(loc="lower right",ncol=2,frameon=False,fontsize=8);ax.grid(axis="x",alpha=.2)
        ax.spines[["top","right","left"]].set_visible(False);ax.tick_params(axis="y",length=0)
        fig.savefig(OUT/"retained_flux.png",dpi=180);plt.close(fig)
if __name__=="__main__":main()
