"""Render the registered components, colour residuals and detection tests."""
from common import *
import tempfile

_cache=tempfile.TemporaryDirectory(dir=OUT)
os.environ["MPLCONFIGDIR"]=_cache.name;os.environ["XDG_CACHE_HOME"]=_cache.name
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm
from matplotlib.patches import Circle
from optics import Optics

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "figure.facecolor":"white","savefig.facecolor":"white","axes.titleweight":"normal"})
EXT=((-CENTER[0]-.5)*PIX,(149.5-CENTER[0])*PIX,(-CENTER[1]-.5)*PIX,(149.5-CENTER[1])*PIX)
T=(TARGET-CENTER)*PIX
def stamp(ax,im,norm,cmap,mark=True):
    artist=ax.imshow(im,origin="lower",extent=EXT,cmap=cmap,norm=norm,interpolation="nearest")
    if mark:
        ax.add_patch(Circle(T,.34,fill=False,lw=1.25,edgecolor="#ffbc47"))
    ax.set(xlim=(-2.40,2.40),ylim=(-2.40,2.40),xticks=[-2,0,2],yticks=[-2,0,2])
    return artist

def components(opt):
    z=np.load(OUT/"forward_maps.npz")
    im,_=read_images()
    groups=[np.array([z[b+"_"+v] for b in BANDS]) for v in ("host","ring1","ring2","residual")]
    rows=[opt.matched(im-groups[0]),opt.matched(groups[1]),opt.matched(groups[2]),opt.matched(groups[3])]
    fig,axes=plt.subplots(4,4,figsize=(9.8,9.4),layout="constrained",sharex=True,sharey=True)
    rownames=["Data minus\nforeground","Ring 1 model","Ring 2 model","Held-out fit\nresidual"]
    norms=[AsinhNorm(linear_width=1.,vmin=-1.,vmax=31.),AsinhNorm(linear_width=1.,vmin=0,vmax=31.),
           AsinhNorm(linear_width=.25,vmin=0,vmax=6.),AsinhNorm(linear_width=.6,vmin=-5.,vmax=5.)]
    for r,arr in enumerate(rows):
        for k,ax in enumerate(axes[r]):
            handle=stamp(ax,arr[k]*1000,norms[r],"BrBG_r" if r==3 else "magma")
            if r==0:ax.set_title(BANDS[k],fontsize=12)
            if k==0:ax.set_ylabel(rownames[r])
        cb=fig.colorbar(handle,ax=list(axes[r]),shrink=.84,pad=.015)
        ticks=([-1,0,1,5,15,31],[0,1,5,15,31],[0,.25,1,3,6],[-5,-1,0,1,5])[r]
        cb.set_ticks(ticks,labels=[str(v) for v in ticks]);cb.minorticks_off()
        cb.set_label("nJy / pixel")
    fig.supxlabel("Offset west (arcsec)     •     North is up",fontsize=10)
    fig.suptitle("The Jackpot in four Hubble filters",fontsize=15)
    fig.savefig(OUT/"hst_components.png",dpi=185)
    plt.close(fig)

def residual_maps(p):
    net=np.load(OUT/"colour_maps.npz")["matched_net"]
    r=np.array(p["target_ratios"])[:,1]
    imgs=[net[2]-.5*(r[0]*net[1]+r[1]*net[0]),net[3]-r[3]*net[1]]
    fig,axes=plt.subplots(1,2,figsize=(8.4,4.3),layout="constrained",sharey=True)
    for i,ax in enumerate(axes):
        handle=stamp(ax,imgs[i]*1000,AsinhNorm(linear_width=.8,vmin=-9,vmax=9),"BrBG_r")
        for pos in POSITIONS[1:9]:ax.add_patch(Circle((pos-CENTER)*PIX,.34,color="#4d5661",linestyle=":",fill=False,lw=.85))
        ax.plot(*(HE-CENTER)*PIX,marker="+",color="#111111",ms=8,mew=1.1)
        ax.set_title(BANDS[i+2]+" colour residual")
        ax.set_xlabel("Offset west (arcsec)")
    axes[0].set_ylabel("Offset north (arcsec)")
    cb=fig.colorbar(handle,ax=axes,shrink=.80,label="nJy / pixel")
    ticks=[-9,-3,-1,0,1,3,9];cb.set_ticks(ticks,labels=[str(v) for v in ticks]);cb.minorticks_off()
    fig.savefig(OUT/"colour_residuals.png",dpi=200)
    plt.close(fig)

def validation(p,s):
    fig,axes=plt.subplots(1,3,figsize=(11.7,3.8),layout="constrained")
    colors=("#27668c","#98531e")
    for k,(ax,b) in enumerate(zip(axes[:2],BANDS[2:])):
        for name,marker,c in (("colour","o",colors[0]),("forward","s",colors[1])):
            data=np.array(p["residuals"][:9] if name=="colour" else s["placebo"]["forward_measurements"])[:,k]
            ax.scatter(ANGLES[1:],data[1:],s=29,marker=marker,facecolors="none",edgecolor=c,label=name.capitalize())
            ax.scatter(ANGLES[0],data[0],s=43,marker=marker,color=c)
            ax.axhline(s["placebo"][name]["cut_uJy"][k],ls="--",c=c,lw=.9)
        ax.axhline(0,c=".65",lw=.7);ax.set(xlabel="Position angle (degrees)",xticks=[0,90,180,270,360],
                                              xlim=(-8,368),title=b)
        ax.set_ylabel("Signed aperture residual (µJy)")
    axes[0].legend(frameon=False,loc="lower right",fontsize=8)
    ax=axes[2]
    for name,marker,c in (("colour","o",colors[0]),("forward","s",colors[1])):
        table=s["injections"][name]["by_flux_native_F814W_uJy"]
        keys=sorted(table,key=float);val=[table[k]["control_pass"] for k in keys]
        ax.plot([float(k) for k in keys],[i/n for i,n in val],marker=marker,c=c,lw=1.6,label=name.capitalize())
    ax.axvline(.65,color=".45",ls=":",lw=1)
    ax.set(ylim=(-.05,1.05),xlim=(.1,4.15),xticks=[.65,2,3,4],yticks=[0,.25,.5,.75,1],
           xlabel="Injected F814W aperture flux (µJy)",ylabel="Fraction passing both filters",
           title="Recovery at eight control positions")
    fig.savefig(OUT/"injection_recovery.png",dpi=200)
    plt.close(fig)
if __name__=="__main__":
    p=read_json(OUT/"photometry.json");s=read_json(OUT/"summary.json")
    components(Optics(p["meta"]));residual_maps(p);validation(p,s)

