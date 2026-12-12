"""Plot the ordering test for each catalog, dark-energy model, and lensing choice."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator

from observations import HERE,NAMES
from physics import FAMILIES
from response import LENS, TAUS, key

COLORS=("#334155","#0072B2","#D55E00","#009078")
STYLES=("-","--","-.",":")
LABELS={"base":"No supernovae","Pantheon+":"Pantheon+","Dovekie":"DES-Dovekie","Union3.1":"Union3.1",
        "LCDM":"ΛCDM","canonical":"Smooth canonical","nonphantom":"Non-phantom CPL","crossing":"Crossing-allowed CPL"}


def draw(profiles,mc,precise=None):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
        "axes.spines.right":False,"axes.titlelocation":"left","savefig.facecolor":"white"})
    fig,ax=plt.subplots(4,2,figsize=(8.5,9.8),sharex=True,sharey=True)
    for i,f in enumerate(FAMILIES):
        for j,a in enumerate(LENS):
            p=ax[i,j]
            p.axhline(.05,color="#343434",lw=.9,ls=(0,(3,3)))
            for col,style,s in zip(COLORS,STYLES,NAMES):
                series=sorted((float(k.split("|")[-1]),v) for k,v in mc.items() if
                        k.startswith("|".join([f,s,a,""])) and k.split("|")[-1][0].isdigit())
                tau=np.array([t for t,_ in series]); vals=np.array([v["CLs"] for _,v in series])
                unc=np.array([v["CLs_se"] or 0 for _,v in series])
                p.fill_between(tau,np.clip(vals-1.96*unc,.002,3),vals+1.96*unc,color=col,alpha=.075,lw=0)
                p.plot(tau,vals,style,c=col,lw=1.65)
                if precise and a=="fixed" and "|".join([f,s,a]) in precise:
                    samples=precise["|".join([f,s,a])]["points"]
                    pairs=sorted((float(t),r["primary"]["CLs"]) for t,r in samples.items())
                    p.plot(*zip(*pairs),linestyle="none",marker="o",ms=2.2,color=col)
            p.set_yscale("log");p.set_ylim(.009,2.5);p.set_xlim(.04,.12)
            p.grid(axis="y",lw=.45,alpha=.27)
            p.set_yticks([.01,.05,.2,1.],["0.01","0.05","0.2","1"])
            p.xaxis.set_major_locator(FixedLocator([.04,.06,.08,.10,.12]))
            if i==0: p.set_title(["Physical primary lensing  ($A_L=1$)","Free primary lensing  ($A_L$ fitted)"][j],weight="bold")
            if j==0: p.set_ylabel(LABELS[f]+"\n$CL_s$")
            if i==3: p.set_xlabel("Fixed optical depth  τ")
    fig.legend([Line2D([0],[0],color=c,ls=l,lw=2) for c,l in zip(COLORS,STYLES)],
               [LABELS[n] for n in NAMES],ncol=4,frameon=False,loc="lower center",bbox_to_anchor=(.54,.005))
    fig.subplots_adjust(left=.145,right=.98,top=.96,bottom=.10,wspace=.17,hspace=.22)
    fig.savefig(HERE/"ordering_phase.png",dpi=205);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(8.9,5.0),sharey=True,sharex=True)
    for p,reg in zip(axes,["prior054","free"]):
        y=0; positions=[]; labels=[]
        for f in FAMILIES:
            for c,s in zip(COLORS,NAMES):
                fixed=mc[key(f,s,"fixed",reg)]["q"][0]
                free=mc[key(f,s,"free",reg)]["q"][0]
                p.plot([fixed,free],[y,y],lw=1.2,color=c,alpha=.8)
                p.scatter(fixed,y,s=22,color=c,zorder=3)
                p.scatter(free,y,s=26,facecolor="white",edgecolor=c,linewidth=1.4,zorder=4)
                y+=1
            positions.append(y-2.5);labels.append(LABELS[f]);y+=1.4
        p.axvline(0,lw=.65,c="#606060")
        p.grid(axis="x",alpha=.24,lw=.6)
        p.set_yticks(positions,labels);p.set_xlabel("Ordering statistic  $q$");p.set_title(
            "τ = 0.054 ± 0.007" if reg=="prior054" else "Optical depth fitted",weight="bold")
    axes[0].invert_yaxis()
    legend=[Line2D([0],[0],color=c,lw=2) for c in COLORS]
    fig.legend(legend,[LABELS[s] for s in NAMES],loc="lower center",bbox_to_anchor=(.5,.005),ncol=4,frameon=False)
    lens_symbols=[Line2D([],[],marker="o",linestyle="none",markerfacecolor=c,markeredgecolor="#253749",markersize=5.5) for c in ("#253749","white")]
    fig.legend(lens_symbols,["Physical primary lensing","Fitted primary lensing"],loc="lower center",bbox_to_anchor=(.5,.070),ncol=2,frameon=False)
    fig.subplots_adjust(bottom=.245,left=.19,right=.985,top=.92,wspace=.12)
    fig.savefig(HERE/"lensing_impact.png",dpi=205);plt.close(fig)

