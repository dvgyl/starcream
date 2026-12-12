"""Four pre-PSF aperture flux searches on the M25 discovery images."""
import re
from itertools import combinations

import numpy as np
from scipy.optimize import linprog
from scipy.signal import fftconvolve
from scipy.stats import norm
from discovery import *
from admit_color_obstructions import admit, kernel

ALPHA=.05
CELL=.015
SIGMAS=np.geomspace(.02,6,13)


def offset(folder,band):
    t=(folder/band/"result/sie_model.results").read_text().split("instances")[-1]
    m=[re.search(r"grid_offset_"+str(i)+r"\s+([^\s]+)",t) for i in (0,1)]
    if not any(m): return np.zeros(2)
    if not all(m): raise ValueError("Incomplete registration")
    return np.array([float(x[1]) for x in m])


def apertures(pos):
    i,j=max(combinations(range(len(pos)),2),key=lambda ij:np.linalg.norm(pos[ij[0]]-pos[ij[1]]))
    half=min(12,int(np.floor(np.max(np.abs(pos[i]-pos[j]))/(3*CELL))))
    return [(np.rint(pos[z]/CELL).astype(int),half) for z in (i,j)]


def active_pixels(d,valid,scale,aps,shift):
    mid=np.array(d.shape)//2
    out=set()
    for center,half in aps:
        origin=np.rint((center*CELL+shift)/scale).astype(int)
        # Include aperture pixels and one surrounding native pixel.
        radius=int(np.ceil(half*CELL/scale))+1
        for y in range(-radius,radius+1):
            for x in range(-radius,radius+1):
                out.add(tuple(origin+[y,x]))
    # Additional foreground controls sample the centre and a ring around it.
    for r in (0,.12,.30,.60,1.0):
        for angle in np.arange(12)*np.pi/6:
            out.add(tuple(np.rint(r*np.array([np.sin(angle),np.cos(angle)])/scale).astype(int)))
    return np.array(sorted((i,j) for i,j in out if valid[tuple(mid+[i,j])]))


def constraints(K,fg,target,sigma,sky,rho,obs,q):
    # K maps native pre-PSF cell averages to the admitted detector pixels.
    # Normalize each constraint, including the weak far wings of the signed PSF.
    n=len(obs)
    scale=np.max(abs(K),axis=1)
    live=(scale>0)
    if (target[~live]<0).any(): return dict(status="NO_DUAL",reason="Unobserved aperture cell")
    K=K[live]/scale[live,None]; target=target[live]/scale[live]
    fg=fg/np.max(abs(fg),axis=1)[:,None]
    # Split w=w+ - w-. Last variable bounds the absolute pedestal coefficient.
    fg_rows=np.column_stack((fg,-fg,np.zeros(len(fg))))
    one=np.ones(n)
    sky_rows=np.array([np.r_[one,-one,-1],np.r_[-one,one,-1]])
    fixed=np.vstack((fg_rows,sky_rows))
    obs=obs-sky
    objective=np.r_[q*sigma-obs,q*sigma+obs,rho]
    # A finite search norm prevents an inconsistent data fit from generating an infinite objective.
    fixed=np.r_[fixed,[np.r_[one,one,0.]]]
    rhs=np.r_[np.zeros(len(fixed)-1),2000.]
    active=set(np.flatnonzero(target<0))
    for it in range(90):
        ix=np.array(sorted(active),dtype=int)
        sub=K[ix]
        rows=np.r_[fixed,np.column_stack((sub,-sub,np.zeros(len(ix))))]
        fit=linprog(objective,A_ub=rows,b_ub=np.r_[rhs,target[ix]],bounds=(0,None),method="highs",
                    options=dict(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9))
        if not fit.success:
            fit=linprog(objective,A_ub=rows,b_ub=np.r_[rhs,target[ix]],bounds=(0,None),method="highs-ipm",
                        options=dict(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9))
        if not fit.success:
            return dict(status="SEARCH_INCONCLUSIVE",reason=fit.message,iterations=it+1)
        w=fit.x[:n]-fit.x[n:2*n]
        slack=K@w-target
        violated=np.flatnonzero(slack>3e-9)
        if not len(violated):
            return dict(status="NUMERICAL",bound=float(-fit.fun),iterations=it+1,
                        max_scaled_source_violation=float(np.max(slack)),max_scaled_foreground_violation=float(np.max(fg@w)),
                        delta_lens=0.,sky_allowance=float(rho*abs(sum(w))),noise_allowance=float(q*np.dot(sigma,abs(w))),
                        nonzero_detector_weights=int((abs(w)>1e-8).sum()))
        new=[k for k in violated[np.argsort(slack[violated])[-80:]] if int(k) not in active]
        if not new: return dict(status="NO_DUAL",reason="Numerical slack failed")
        active.update(map(int,new))
    return dict(status="NO_DUAL",reason="Constraint generation limit")


def band_search(folder,band,aps):
    d,noise,valid,psf,s=image(folder,band)
    stamps=sky_stamps(d,valid,s)
    sky,rho,cov=calibration(stamps)
    shift=offset(folder,band)
    pts=active_pixels(d,valid,s,aps,shift)
    iy,ix=pts.T; mid=np.array(d.shape)//2
    obs=d[mid[0]+iy,mid[1]+ix]
    # Sigma includes the supplied local noise in quadrature with the measured sky variance.
    sig=np.sqrt(max(cov.diagonal())+noise[mid[0]+iy,mid[1]+ix]**2)
    # The union bound is valid for correlated pixels under the conditional Gaussian model.
    q=norm.isf(.2*ALPHA/(4*valid.sum()))
    half=len(psf)//2
    ymin,xmin=pts.min(0)-half; ymax,xmax=pts.max(0)+half
    y,x=np.meshgrid(np.arange(ymin,ymax+1),np.arange(xmin,xmax+1),indexing="ij")
    K=np.zeros((len(pts),*y.shape))
    for row,(i,j) in zip(K,pts):
        sy=i-ymin-half; sx=j-xmin-half
        row[sy:sy+len(psf),sx:sx+len(psf)]=psf[::-1,::-1]
    # All 13 columns have independent nonnegative coefficients. Control weights enter the same dual.
    fg=[]
    for width in SIGMAS:
        g=np.zeros(y.shape)
        for dy in range(-2,3):
            for dx in range(-2,3):
                g+=np.exp(-.5*(((y+dy/5)*s)**2+((x+dx/5)*s)**2)/width**2)
        fg.append(K.reshape(len(pts),-1)@(g.ravel()/25))
    K=K.reshape(len(pts),-1).T.copy()
    # Tie weights within four-by-four native blocks. Keep each constituent native PSF row.
    _,group=np.unique(pts//4,axis=0,return_inverse=True)
    masks=[np.flatnonzero(group==k) for k in range(group.max()+1)]
    obs=np.array([obs[z].mean() for z in masks])
    pix_error=np.array([q*sig[z].mean() for z in masks])
    qbank=norm.isf(.8*ALPHA/(4*len(masks)))
    local_noise=noise[mid[0]+iy,mid[1]+ix]
    bank_errors=[]
    for z in masks:
        local=pts[z]-pts[z].min(axis=0)
        index=local[:,0]*5+local[:,1]
        variance=(cov[np.ix_(index,index)].sum()+sum(local_noise[z]**2))/len(z)**2
        bank_errors.append(qbank*np.sqrt(variance))
    sig=np.minimum(pix_error,bank_errors)/q
    K=np.stack([K[:,z].mean(axis=1) for z in masks],axis=1)
    fg=np.array([np.asarray(fg)[:,z].mean(axis=1) for z in masks]).T
    prefix="color_proofs/"+folder.name+"_"+band
    m=json.loads((ROOT/(prefix+".model.json")).read_text())
    c=json.loads((ROOT/(prefix+".certificate.json")).read_text())
    if m!=admit(folder.name,band,m["physical"]["direction"]) or c["model_sha256"]!=digest(ROOT/(prefix+".model.json")):
        raise ValueError("Invalid native-PSF admission")
    kernel(m,c)
    factor=(s/.06)**2
    measures=[]
    for center,size in aps:
        # Demand pointwise dominance on each native footprint. At the phased boundaries this
        # is equivalent to testing all underlying 0.015 arcsec cells for the nominal alignment.
        # Take the worst case for both nominal and catalogue registration (and all intermediate shifts).
        low=center*CELL-size*CELL
        high=center*CELL+size*CELL
        near=np.minimum(0,shift); far=np.maximum(0,shift)
        whole=np.ones(y.shape,bool); touch=np.ones(y.shape,bool)
        for axis,grid in enumerate((y,x)):
            left=(grid-.5)*s-far[axis]; right=(grid+.5)*s-near[axis]
            whole&=(left>=low[axis]-1e-13)&(right<=high[axis]+1e-13)
            touch&=(right>low[axis]+1e-13)&(left<high[axis]-1e-13)
        profiles={}
        profiles["lower"]=constraints(K,fg,(whole*factor).ravel(),sig,sky,rho,obs,q)
        profiles["lower"]["certified_floor"]=0
        profiles["upper"]=dict(status="NO_FINITE_UPPER_DUAL",proof=prefix+".certificate.json",
                               touch_native_cells=int(touch.sum()),conditional_primal_upper="UNBOUNDED_IF_FEASIBLE")
        measures.append(profiles)
    py,px=np.indices(psf.shape)
    return dict(pixel_arcsec=s,shape=list(d.shape),PSF_side=len(psf),PSF_negative_pixels=int((psf<0).sum()),
                PSF_signed_centroid_offset_yx=[float((c*psf).sum()-half) for c in (py,px)],
                noise_zeros=int((noise==0).sum()),stamps=len(stamps),sky_center=sky,sky_halfwidth=rho,
                covariance_lag_0_1=float(cov[12,13]),variance_center=float(cov[12,12]),
                valid_pixels=int(valid.sum()),q_pix=q,q_group=qbank,active_pixels=len(pts),padded_native_pixels=len(K),
                registration_yx=shift.tolist(),dual_groups=len(masks),flux_bounds=measures,
                raw_sha256={f:digest(folder/band/f) for f in ("data.fits","noise_map.fits","mask_extra_galaxies.fits","psf_71x71.fits","psf.fits","result/sie_model.results")})


def holm(rows):
    order=sorted(rows,key=lambda r:r["p_for_holm"])
    prev=0.
    for i,r in enumerate(order):
        prev=max(prev,min(1.,(len(rows)-i)*r["p_for_holm"]))
        r["holm_adjusted_p"]=prev
        r["holm_threshold"]=ALPHA/(len(rows)-i)


def main():
    rows=[]; screened=screen()
    for row in screened:
        if not row["selected"]:continue
        folder=DATA/row["lens"]; pos=positions(folder); aps=apertures(pos)
        bands={band:band_search(folder,band,aps) for band in BANDS}
        ratios=[]
        for a,b in ((0,1),(1,0)):
            v=[bands[band]["flux_bounds"][k][side].get("bound") for band,k,side in
               [(BANDS[0],a,"lower"),(BANDS[1],b,"lower"),(BANDS[1],a,"upper"),(BANDS[0],b,"upper")]]
            if all(z is not None and z>0 for z in v):ratios.append(v[0]*v[1]/(v[2]*v[3]))
        if ratios and max(ratios)>1:
            raise ValueError(f"Positive screening candidate requires exact physical admission: {folder.name}")
        rows.append(dict(lens=folder.name,snr=row["snr"],positions=len(pos),apertures=[dict(center_cell=c.tolist(),half_cells=n) for c,n in aps],
                         bands=bands,available_four_flux_ratios=ratios,status="UNCONSTRAINED",
                         certified_positive=False,delta_m_min_mag=None,p_for_holm=1.0,
                         reason="Both signed native PSFs admit a strictly positive invisible image on the full padded field. Neither aperture has a finite upper dual."))
        print(folder.name,[[v[k].get("bound") for v in bands[band]["flux_bounds"] for k in ("lower","upper")] for band in BANDS],flush=True)
    holm(rows)
    # The short-wave pixels overlap the central long-wave footprint on fine intervals [-2,2).
    fractions=[len(set(range(-2,2)).intersection(range(k-1,k+1)))/4 for k in (-2,0,2)]
    assert fractions==[.25,.5,.25]
    save("m25_color_survey.json",dict(nominal_1d_overlap=fractions,screen=screened,alpha=ALPHA,common_cell_arcsec=CELL,table=[{k:r[k] for k in ("lens","snr","positions","status","delta_m_min_mag","holm_adjusted_p")} for r in rows],rows=rows))
if __name__=="__main__":main()
