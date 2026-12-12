"""Fit the two lensed sources and smooth foreground directly to native HST pixels."""
from common import *
from photometry import Host
from optics import Optics, satellite
from astropy.cosmology import FlatLambdaCDM
from scipy.sparse import coo_matrix, hstack
from scipy.special import hyp2f1
from scipy.optimize import nnls
from scipy.linalg import solve_triangular
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
import argparse

# The image x axis points west. The published components use this orientation.
# b pert is the Einstein scale of a circular pseudo-Jaffe deflector, in arcsec.
FAMILIES=[
    ("reference",1.391,1.11,.984,15.,.079,-.070,.13,.65,.24,15,.085,.8),
    ("shallow",1.398,1.01,.956,-35.,.067,-.063,.085,.50,.17,15,.085,.55),
    ("steep",1.390,1.19,.97,35.,.088,-.083,.17,.80,.28,15,.085,1.1),
    ("finer",1.391,1.11,.984,15.,.079,-.070,.13,.65,.24,19,.068,.55),
    ("coarser",1.391,1.11,.984,15.,.079,-.070,.13,.65,.24,13,.100,1.3),
    ("angular_host",1.391,1.11,.984,15.,.079,-.070,.13,.65,.24,15,.085,.8)]
COSMO = FlatLambdaCDM(H0=70, Om0=.3)
def efficiency(z):
    return (COSMO.angular_diameter_distance_z1z2(.222,z)/COSMO.angular_diameter_distance(z)).value
DIST_RATIO=efficiency(2.035)/efficiency(.609)
def rays(x,y,p):
    _,ein,t,q,pa,g1,g2,bsub,rt,*_=p
    ang=np.radians(pa); rot=np.exp(1j*ang)
    # Offset allowed by the published main-lens mass fits.
    z=(x-.03+1j*(y-.035))/rot
    r=np.maximum(abs(q*z.real+1j*z.imag),1.e-8)
    phase=(q*z.real+1j*z.imag)/r
    b=ein*np.sqrt(q)
    h=hyp2f1(1.,t/2,2.-t/2,-(1-q)/(1+q)*phase**2)
    a=rot*2*b/(1+q)*(b/r)**(t-1)*phase*h
    xc,yc=(TARGET-CENTER)*PIX
    sub=(x-xc)+1j*(y-yc)
    rs=np.maximum(abs(sub),1.e-7)
    a+=bsub*(1-rs/(np.sqrt(rt*rt+rs*rs)+rt))*sub/rs
    a+=(g1*x+g2*y)+1j*(g2*x-g1*y)
    return x+1j*y-a,a

def grid_map(z,center,n,step):
    u=(z.real-center.real)/step+(n-1)/2
    v=(z.imag-center.imag)/step+(n-1)/2
    i,j=np.floor(u).astype(int),np.floor(v).astype(int)
    row=np.arange(z.size).reshape(z.shape)
    rr,cc,ww=[],[],[]
    for dx in (0,1):
        for dy in (0,1):
            ii,jj=i+dx,j+dy
            valid=(ii>=0)&(ii<n)&(jj>=0)&(jj<n)
            w=(1-abs(u-ii))*(1-abs(v-jj))
            rr.extend(row[valid]);cc.extend((jj[valid]*n+ii[valid]));ww.extend(w[valid])
    return coo_matrix((ww,(rr,cc)),shape=(z.size,n*n)).tocsr()

def sources(p,offset,sc1,sc2):
    n,step=p[-3:-1]
    result=None
    # Four rays in each native 0.04 arcsec pixel precede the PSF convolution.
    for oy in (-.25,.25):
        for ox in (-.25,.25):
            x=(X-CENTER[0]-offset[0]+ox)*PIX;y=(Y-CENTER[1]-offset[1]+oy)*PIX
            one,a=rays(x,y,p)
            delta=one-sc1
            two=x+1j*y-DIST_RATIO*a-p[9]*delta/np.maximum(abs(delta),1.e-7)
            m=hstack([grid_map(one,sc1,n,step),grid_map(two,sc2,n,step)],format="csr")
            result=m if result is None else result+m
    return result*.25

def bin2(a):
    return a.reshape(*a.shape[:-2],75,2,75,2).mean(axis=(-3,-1))

def regularizer(n,nh,weight):
    r=[]
    for src in range(2):
        for i in range(n):
            for j in range(n):
                k=nh+src*n*n+i*n+j
                if j+1<n:r.append((k,k+1))
                if i+1<n:r.append((k,k+n))
    out=np.zeros((len(r),nh+2*n*n))
    for i,(j,k) in enumerate(r):
        out[i,j],out[i,k]=weight,-weight
    return out.T@out

def build_columns(m,psf,dhost):
    extra=[]
    for i in range(0,m.shape[1],12):
        block=m[:,i:i+12].toarray().T.reshape(-1,150,150)
        light=fftconvolve(block,psf[None],mode="same",axes=(1,2))
        extra.append(bin2(light).reshape(len(block),-1).T)
    native_host=dhost.T.reshape(-1,150,150)
    return np.column_stack([bin2(native_host).reshape(len(native_host),-1).T,*extra])

def solve_fit(gram,rhs):
    scale=np.sqrt(np.maximum(gram.diagonal(),1.e-12))
    reduced=gram/scale[:,None]/scale[None,:]
    L=np.linalg.cholesky(reduced+np.eye(len(scale))*2.e-8)
    fit=nnls(L.T,solve_triangular(L,rhs/scale,lower=True),maxiter=6000)[0]/scale
    return fit

def core_position(z,residual,mask):
    values=np.maximum(residual[mask]-np.percentile(residual[mask],82),0)
    return np.sum(values*z[mask])/np.sum(values)

def source_centers(p,im,hosts):
    x=(X-CENTER[0])*PIX;y=(Y-CENTER[1])*PIX
    one,alpha=rays(x,y,p)
    blue=move(im[0]-hosts[0].predict(),-OFF[0])
    off_target=np.hypot(X-TARGET[0],Y-TARGET[1])*PIX>.60
    c1=core_position(one,blue,(R>1.12)&(R<1.70)&off_target)
    delta=one-c1
    two=x+1j*y-DIST_RATIO*alpha-p[9]*delta/np.maximum(abs(delta),1.e-7)
    red=im[2]-hosts[2].predict()
    c2=core_position(two,red,(R>1.87)&(R<2.31)&off_target)
    return c1,c2

def fit_shared_geometry(im,hosts,opt):
    # For the geometry search, predict each angular sector from the other sectors.
    # The native-pixel likelihood below re-fits all sources at the selected geometry.
    seed=FAMILIES[0];sc1,_=source_centers(seed,im,hosts)
    image=opt.matched([v-h.predict() for v,h in zip(im,hosts)])
    x=bin2((X-CENTER[0])*PIX);y=bin2((Y-CENTER[1])*PIX)
    radius=np.hypot(x,y); theta=np.arctan2(y,x)
    tx,ty=(TARGET-CENTER)*PIX
    keep=np.hypot(x-tx,y-ty)>.68
    panels=[]
    for low,high in ((1.02,1.75),(1.82,2.34)):
        mask=keep&(radius>low)&(radius<high)
        values=np.array([bin2(v)[mask] for v in image])
        values/=np.maximum(np.percentile(abs(values),90,axis=1,keepdims=True),.0001)
        fold=np.floor((theta[mask]+np.pi)/(np.pi/4)).astype(int)%4
        panels.append((x[mask],y[mask],values,fold))
    initial=np.array(seed)[[1,2,3,5,6,7]].astype(float)
    widths=np.array([.045,.19,.052,.036,.036,.055])
    def parameters(z):
        p=list(seed);p[0]="fitted_geometry"
        for k,v in zip((1,2,3,5,6,7),z):p[k]=v
        return tuple(p)
    def loss(z):
        p=parameters(z); score=.006*np.mean(((z-initial)/widths)**2)
        for ring,(xx,yy,values,fold) in enumerate(panels):
            one,alpha=rays(xx,yy,p);delta=one-sc1
            beta=one if ring==0 else xx+1j*yy-DIST_RATIO*alpha-p[9]*delta/np.maximum(abs(delta),1.e-7)
            u=beta.real/.045+30;v=beta.imag/.045+30
            iu=np.clip(np.rint(u).astype(int),0,60);iv=np.clip(np.rint(v).astype(int),0,60)
            ids=(iv*61+iu)
            for j in range(4):
                a=fold!=j;sel=~a
                density=gaussian_filter(np.bincount(ids[a],minlength=61**2).reshape(61,61),1.1)
                coord=np.array([v[sel],u[sel]])
                divisor=map_coordinates(density,coord,order=1)+.025
                for val in values:
                    num=gaussian_filter(np.bincount(ids[a],weights=val[a],minlength=61**2).reshape(61,61),1.1)
                    prediction=map_coordinates(num,coord,order=1)/divisor
                    score+=np.mean((val[sel]-prediction)**2)/32
        return score
    bounds=[(1.35,1.44),(.87,1.28),(.925,.998),(.038,.115),(-.112,-.03),(.065,.20)]
    fit=minimize(loss,initial,method="Powell",bounds=bounds,
                 options={"maxfev":260,"xtol":.002,"ftol":.001})
    return parameters(fit.x),dict(start_score=loss(initial),score=fit.fun,iterations=fit.nfev,
              returned_status=str(fit.message),bounds=bounds,marker_exclusion_arcsec=.68)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--psf-only",action="store_true",help="Append the two native PSF refits to a completed geometry run.")
    args=parser.parse_args()
    im,meta=read_images();opt=Optics(meta)
    elliptical=[Host(k,image,"elliptical") for k,image in enumerate(im)]
    angular=[Host(k,image,"harmonic") for k,image in enumerate(im)]
    masks=[circle(p,sub=6) for p in POSITIONS]
    output={};maps={};forward_injections=[]
    seds=read_json(OUT/"jwst_12088_preregistration.json")["models"]
    psf_cases=[(name,*FAMILIES[0][1:]) for name in ("PSF_narrow","PSF_broad")]
    if args.psf_only:
        prior=read_json(OUT/"forward.json")
        search=prior["geometry_search"];output=prior["families"];forward_injections=prior["injections"]
        cases=psf_cases
    else:
        optimized,search=fit_shared_geometry(im,elliptical,opt)
        cases=[*FAMILIES,optimized,*psf_cases]
    for p in cases:
        hosts=angular if p[0]=="angular_host" else elliptical
        name,n=p[0],p[-3]; cs=source_centers(p,im,hosts)
        psf_fit=Optics(meta,(name[4:],)*4) if name.startswith("PSF_") else opt
        result={"parameters":list(p[1:]),"source_centers":[[z.real,z.imag] for z in cs],
                "predictions":[],"heldout_rms":[],"source_components":[],"joint_score_terms":[]}
        for k,band in enumerate(BANDS):
            h=hosts[k];nh=h.design.shape[1];off=OFF[k]
            m=sources(p,off,*cs)
            a=build_columns(m,psf_fit.native[k],h.design)
            data=bin2(im[k]).ravel()
            xx=bin2(X-off[0]).ravel();yy=bin2(Y-off[1]).ravel()
            rad=np.hypot(xx-CENTER[0],yy-CENTER[1])*PIX
            dist=lambda pos:np.hypot(xx-pos[0],yy-pos[1])*PIX
            # Entire target remains hidden during training, including the fit used at control sectors.
            base=(rad<2.90)&(dist(TARGET)>.51)
            L=regularizer(n,nh,p[-1])
            G=a[base].T@a[base]+L; b0=a[base].T@data[base]
            pred,comps,rms=[],[],[]
            # The outer-ring validation sector lies at the same PA as the current aperture.
            for j,pos in enumerate(POSITIONS):
                outer=CENTER+(pos-CENTER)*2.04/max(np.linalg.norm(pos-CENTER)*PIX,.01)
                extra=base & ((dist(pos)<.51)|(dist(outer)<.34))
                gram=G-a[extra].T@a[extra];rhs=b0-a[extra].T@data[extra]
                coeff=solve_fit(gram,rhs)
                hmap=h.predict(coeff[:nh])
                maps0=[]
                for ring in range(2):
                    sl=slice(ring*n*n,(ring+1)*n*n)
                    maps0.append(blur((m[:,sl]@coeff[nh:][sl]).reshape(X.shape),psf_fit.native[k]))
                w=opt.weights(masks[j],k)
                comp=[float(np.sum(w*t)) for t in (hmap,*maps0)]
                pred.append(sum(comp));comps.append(comp)
                pa_mask=((dist(pos)<.34)|(dist(outer)<.28))
                err=a[pa_mask]@coeff-data[pa_mask]
                rms.append(float(np.sqrt(np.mean(err**2))))
                if j==0 and name=="reference":
                    for tag,img in zip(("host","ring1","ring2","residual"),[hmap,*maps0,im[k]-hmap-sum(maps0)]):
                        maps[band+"_"+tag]=img.astype("float32")
                    maps[band+"_source1"]=coeff[nh:nh+n*n].reshape(n,n)
                    maps[band+"_source2"]=coeff[nh+n*n:].reshape(n,n)
                if j<9 and name=="reference":
                    # Refit the full set of positive host and source amplitudes after every injection.
                    image1=satellite(pos,opt.native[k],off)
                    ref=satellite(pos,opt.native[2],OFF[2])
                    norm=np.sum(ref*circle(pos+OFF[2],sub=6))
                    inj=bin2(image1/norm).ravel()
                    rhs1=a[base&~extra].T@inj[base&~extra]
                    raw_mom=float(np.sum(w*image1)/norm)
                    for idx in (0,5):
                        for flux in (.30,.65,1.,2.,4.):
                            amp=flux*seds[idx]["ratio_to_F814W"][band]
                            cp=solve_fit(gram,rhs+amp*rhs1)
                            delta=cp-coeff
                            sky=h.predict(delta[:nh])+blur((m@delta[nh:]).reshape(X.shape),opt.native[k])
                            forward_injections.append(dict(position=j,template=idx,F814W_uJy=flux,band=band,
                                          true_matched_uJy=amp*raw_mom,
                                          incremental_uJy=amp*raw_mom-float(w.ravel()@sky.ravel())))
            result["predictions"].append(pred); result["source_components"].append(comps)
            result["heldout_rms"].append(rms)
            high=im[k]-blur(im[k],np.ones((5,5))/25)
            scale=max(mad(high[(R>2.5)&(R<2.95)]),1.e-7)
            result["joint_score_terms"].append(float(np.mean(np.array(rms[1:9])**2)/scale**2))
        result["joint_holdout_score"]=float(np.mean(result["joint_score_terms"]))
        output[name]=result
        print(name, result["joint_holdout_score"], np.round(np.array(result["predictions"])[:,0],4),flush=True)
    dump("forward.json",dict(parameter_order=["ein_arcsec","surface_density_slope","axis_ratio",
            "major_axis_deg_from_x","shear1","shear2","sub_ein_arcsec","truncation_arcsec","plane1_sis_arcsec",
            "source_nodes_per_axis","source_step_arcsec","gradient_penalty"],
            distance_ratio=DIST_RATIO, geometry_search=search,families=output, injections=forward_injections))
    if maps:np.savez_compressed(OUT/"forward_maps.npz",**maps)
if __name__=="__main__":
    main()

