"""Write the released tile map and draw the full scan and three magnified windows."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import os
from discovery import ROOT,save
from search_slice import B_EDGES,G_EDGES


def summary():
    scan=json.loads((ROOT/"slice_search.json").read_text()); release=json.loads((ROOT/"release.json").read_text())
    reds={}; points=[]
    for pair in release["claims"]:
        c=json.loads((ROOT/pair["certificate"]).read_text())
        s=c["physical"]
        if s["type"]=="box":
            reds[tuple(map(int,s["box_micro"]))]=dict(certificate=pair["certificate"],margin_numerator=c["claim"][0],unit_denominator="1000000000")
        if s["type"]=="point":
            point=[v/1e6 for v in map(int,s["point_micro"])] if "point_micro" in s else scan["point"]
            points.append(dict(b_arcsec=point[0],gamma1=point[1],certificate=pair["certificate"]))
    tiles=[]
    for t in scan["tiles"]:
        proof=reds.get(tuple(t["box_micro"]))
        tiles.append(dict(tile=t["tile"],box_micro=t["box_micro"],status="RED" if proof else "AMBER",proof=proof))
    result=dict(b_edges_microarcsec=B_EDGES,gamma1_edges_millionths=G_EDGES,tiles=tiles,emerald_points=points)
    save("mass_slice.json",result)
    return result


def plot(result):
    with TemporaryDirectory(dir=ROOT) as cache:
        os.environ["MPLCONFIGDIR"]=cache
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
        fig=plt.figure(figsize=(9,5.8),layout="constrained")
        gs=fig.add_gridspec(2,3,height_ratios=[1.15,1])
        ax=fig.add_subplot(gs[0,:]); axes=[fig.add_subplot(gs[1,k]) for k in range(3)]
        windows=(1.18,1.20,1.23)
        for row in result["tiles"]:
            b,B,g,G=[v/1e6 for v in row["box_micro"]]
            color="#b54636" if row["status"]=="RED" else "#fbf6e8"
            ax.add_patch(Rectangle((b,g),B-b,G-g,facecolor=color,edgecolor="#c8bfae",linewidth=.4))
            for center,zoom in zip(windows,axes):
                if abs((b+B)/2-center)<.0001:
                    zoom.add_patch(Rectangle((1000*(b-center),g),1000*(B-b),G-g,facecolor=color,edgecolor="#776a60",linewidth=.7))
        for p in result["emerald_points"]:
            ax.plot(p["b_arcsec"],p["gamma1"],"o",mfc="#107356",mec="white",mew=.6,ms=7)
        ax.set(xlim=(B_EDGES[0]/1e6,B_EDGES[-1]/1e6),ylim=(-.23,-.13),xlabel="Mass scale b (arcsec)",ylabel="External shear γ₁",
               title="Full scan  ·  Green points have explicit feasible sources")
        for i,(center,zoom) in enumerate(zip(windows,axes)):
            zoom.set(xlim=(-.28,.28),ylim=(-.181,-.174),xticks=[-.25,0,.25],yticks=[-.180,-.178,-.176,-.174],
                     xlabel=f"b − {center:.2f}″ (milliarcsec)",title=f"b near {center:.2f}″")
            if i==0:zoom.set_ylabel("External shear γ₁")
            else:zoom.tick_params(labelleft=False)
        fig.suptitle("COSJ100018+022138  ·  F277W continuous mass exclusions",fontsize=14,fontweight="semibold")
        fig.savefig(ROOT/"mass_slice.png",dpi=170)
        plt.close(fig)

if __name__=="__main__":plot(summary())
