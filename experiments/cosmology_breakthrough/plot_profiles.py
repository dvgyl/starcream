"""Plot the equal-mass calibration profiles from their recorded scores."""
import json
import os
import tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def main():
    with tempfile.TemporaryDirectory(dir=ROOT) as cache:
        os.environ["MPLCONFIGDIR"]=cache
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        scores=json.loads((ROOT/"calibration_stats.json").read_text())
        masses=[0,30,59,80,100,140,190]
        fig,axes=plt.subplots(1,3,figsize=(9,3.6),sharey=True,layout="constrained")
        for i,ax in enumerate(axes):
            for key,title,color,style in (("bandpowers","Primary bandpowers","#134b77","-"),
                                         ("five_free_smoothing","Five primary coordinates","#b44d1b","--")):
                row=scores[key][i]
                ax.plot(masses,row["deltas"],style,marker="o",ms=4,lw=1.6,color=color,label=title)
            mu,sd=row["prior"]
            ax.set_title(f"τ = {mu:.3f} ± {sd:.3f}",fontsize=11)
            ax.set_xticks([0,59,100,140,190])
            ax.tick_params(labelsize=8)
            ax.set_xlim(-4,194)
            ax.set_ylim(-.4,24.5)
            ax.grid(axis="y",alpha=.2)
            ax.spines[["top","right"]].set_visible(False)
        axes[0].set_ylabel("Δχ² from zero mass")
        fig.supxlabel("Sum of three equal neutrino masses (meV)",fontsize=11)
        axes[0].legend(fontsize=8,loc="upper left",frameon=False)
        fig.savefig(ROOT/"mass_profiles.png",dpi=170)
        plt.close(fig)

if __name__=="__main__":
    main()
