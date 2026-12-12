"""Render the figures using the stored trial results and interval records."""
import json
import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR",str(HERE/".mplcache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator,ScalarFormatter
import numpy as np
from scipy.ndimage import gaussian_filter

def read(file):return json.loads((HERE/file).read_bytes())
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
    "axes.spines.right":False,"axes.labelsize":11,"axes.titlesize":12,"legend.fontsize":8,
    "axes.axisbelow":True,"savefig.facecolor":"white","figure.facecolor":"white"})
colors=("#075b7e","#cb651b","#39774f","#704a83")
def polish(ax):
    ax.grid(axis="y",color="#ddd",linewidth=.55)
def save(fig,name):
    fig.savefig(HERE/name,dpi=240,bbox_inches="tight",pad_inches=.12)
    plt.close(fig)

def pareto():
    f=read("pareto_frontier.json");rs=f["models"]
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(12.4,3.7),gridspec_kw={"width_ratios":[1.55,1,1]},layout="constrained")
    for i,(cap,sym) in enumerate(zip((1/3,.4,.5,1.),("o","s","^","D"))):
        g=next(g for g in f["finite_frontiers"] if g["branch"]=="soft" and g["nt"]==1.1 and g["X"]==2 and
               g["crust"]=="linear" and g["cap"]==cap and not g["trace_required"])
        r=[rs[k] for k in g["indices"]]
        ax.plot([v['L'] for v in r],[v['M'] for v in r],color=colors[i],marker=sym,ms=3,lw=.9,
                label=("1/3" if i==0 else f"{cap:g}"))
    ax.axvline(580,color=".5",ls="--",lw=.8);ax.axhline(2.08,color=".5",ls="--",lw=.8)
    ax.set(xlabel=r"$\Lambda_{1.4}$",ylabel=r"First mass peak ($M_\odot$)",xlim=(100,1200),ylim=(1.65,3.25),
           title="A   Sampled Pareto sets")
    ax.legend(title=r"Cap on $c_s^2$",ncol=2,loc="upper left",frameon=False)
    for panel,name,title,xlim,ylim in (
        (bx,"crust_witness","B   Same Hebeler anchor",(578.869,578.883),(2.081297,2.081312)),
        (cx,"released_crust208","C   Koehn lower curve",(577.55,579.05),(2.08116,2.08203)),
    ):
        proof=next(v for v in f["certified_stars"] if v["case"]==name)
        mass=proof["stable_mass"][0]
        left,right=proof["Lambda14"]
        midpoint=(left+right)/2
        panel.plot(578.88,2.0813,"x",color="#353535",ms=9,mew=1.8,label="Quoted reference")
        panel.errorbar(midpoint,mass,xerr=[[midpoint-left],[right-midpoint]],fmt="o",
                       color=colors[0],capsize=4,label="Verified stable star")
        panel.set(xlabel=r"$\Lambda_{1.4}$",ylabel=r"Mass ($M_\odot$)",xlim=xlim,ylim=ylim,title=title)
        panel.ticklabel_format(axis="both",useOffset=False,style="plain")
        panel.xaxis.set_major_locator(MaxNLocator(4));panel.yaxis.set_major_locator(MaxNLocator(4))
    bx.legend(frameon=False,loc="lower left")
    for a in (ax,bx,cx):polish(a)
    save(fig,"pareto_frontier.png")

def phase():
    phase_data=read("nt_phase_boundary.json");d=phase_data["cells"]
    fig=plt.figure(figsize=(9.1,5.9),layout="constrained")
    grid=fig.add_gridspec(2,2,height_ratios=[1.6,1])
    left=fig.add_subplot(grid[0,0]);right=fig.add_subplot(grid[0,1],sharey=left)
    right.tick_params(labelleft=False);axes=[left,right]
    for ax,branches,names,title in zip(axes,[("soft","intermediate","stiff"),("K-low","K-mid","K-high")],
        [("Soft","Intermediate","Stiff"),("Lower edge","Midpoint","Upper edge")],
        ["A   Hebeler table interpolants","B   Nuclear pressure band curves"]):
        for i,(br,name) in enumerate(zip(branches,names)):
            r=[v for v in d if v['branch']==br and v['X']==2]
            ax.plot([v['nt'] for v in r],[np.nan if v['largest_M_found_with_L_le580'] is None else v['largest_M_found_with_L_le580'] for v in r],
                    color=colors[i],marker=("o","s","^")[i],ms=4,lw=1.4,label=name)
        for t,ls in ((2.08,"--"),(2.01,":"),(1.97,"-.")): ax.axhline(t,ls=ls,lw=.8,color=".46")
        ax.set(title=title,xlabel=r"Matching density $n_t/n_{\rm sat}$",xlim=(1.075,2.025),ylim=(1.75,2.14))
        ax.legend(frameon=False,loc="lower left");polish(ax)
    axes[0].set_ylabel(r"Largest sampled mass at $\Lambda_{1.4}\leq 580$ ($M_\odot$)")
    ax=fig.add_subplot(grid[1,:]);limits=phase_data["certified_stellar_bounds"]
    names=(("poly_soft208","Hebeler soft, 2.08"),("poly_soft201","Hebeler soft, 2.01"),
           ("poly_band208","Pointwise pressure band, 2.08"),("drischler_high201","Microscopic upper curve, 2.01"),
           ("poly_stiff_edge","Hebeler stiff, 1.97"))
    for i,(case,name) in enumerate(names):
        row=next(r for r in limits if r["lower_case"]==case)
        if "exact_root_enclosure" in row:
            ax.scatter(row["exact_root_enclosure"][0],i,color=colors[3],marker="D",s=42,label="Exact critical density")
            continue
        low=row["lower"] if "lower" in row else row["decimal_outer"][0]
        ax.scatter(low,i,color=colors[0],s=34,zorder=3,label="Verified surviving EOS" if i==0 else None)
        if row.get("upper_outer"):
            ax.plot([low,row["upper_outer"]],[i,i],color=".45",lw=1.1)
            ax.scatter(row["upper_outer"],i,color=colors[1],marker="|",s=130,
                       label="Proved upper bound" if i==0 else None)
    ax.set(yticks=range(len(names)),yticklabels=[name for _,name in names],ylim=(4.65,-.65),
           xlim=(1.075,2.025),xlabel=r"Matching density $n_t/n_{\rm sat}$",
           title=r"C   Bounds by input and required mass ($M_\odot$), $X=2$")
    ax.grid(axis="x",color="#ddd",linewidth=.55)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.40),frameon=False,ncol=3)
    save(fig,"nt_phase_boundary.png")

def observations():
    l=read("likelihood.json")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.0,3.65),layout="constrained")
    f=np.load(HERE/"inputs/gw170817.npz",allow_pickle=False)
    q=f["mass_2_source"]/f["mass_1_source"]
    t=16/13*((1+12*q)*f['lambda_1']+(q+12)*q**4*f['lambda_2'])/(1+q)**5
    h,xe,ye=np.histogram2d(q,t,bins=(60,70),range=((.65,1.025),(0,1500)))
    h=gaussian_filter(h,1.4);p=np.sort(h.ravel())[::-1];z=np.cumsum(p)/p.sum()
    lv=[p[np.searchsorted(z,v)] for v in (.9,.5)]+[p.max()+1]
    ax.contourf((xe[1:]+xe[:-1])/2,(ye[1:]+ye[:-1])/2,h.T,levels=lv,colors=['#e3e8eb','#c5ced3'])
    for k,col,sym,label in (("crust_witness",colors[0],'o',"Crust witness"),("poly_mid201",colors[1],'s',"Intermediate polytrope")):
        r=l['witnesses'][k]['binary']
        ax.plot([a['q'] for a in r],[a['lambda_tilde'] for a in r],color=col,marker=sym,ms=3,lw=1.6,label=label)
    ax.set(title="A   GW170817 binary tides",xlabel=r"Mass ratio $q$",ylabel=r"Binary tidal deformability $\tilde{\Lambda}$",xlim=(.729,1.002),ylim=(0,1100))
    ax.legend(loc="upper left",frameon=False)
    for tr,col,mark,label in ((False,colors[0],'o',r"All trace values"),(True,colors[1],'s',r"$\Delta\geq 0$")):
        pp=[p for p in l['profile'] if p['X'] is None and p['require_nonnegative_trace']==tr]
        bx.plot([p['nt'] for p in pp],[p['delta_deviance'] for p in pp],color=col,marker=mark,
                mfc=('white' if tr else col),lw=(1.1 if tr else 2.3),label=label)
    timing=[v for v in l["alternative_j0348"]["profiles"] if not v["trace_required"]]
    bx.plot([v["nt"] for v in timing],[v["delta_deviance"] for v in timing],
            color=colors[2],lw=1.5,ls="--",label="Updated J0348 timing, all traces")
    bx.set(title="B   Joint profile over sampled EOSs",xlabel=r"Matching density $n_t/n_{\rm sat}$",
           ylabel=r"$2(\log L_{\rm causal}-\log L_{\rm conformal})$",ylim=(0,11))
    bx.legend(loc="upper left",frameon=False)
    for a in (ax,bx):polish(a)
    save(fig,"joint_likelihood.png")
if __name__=="__main__":pareto();phase();observations()
