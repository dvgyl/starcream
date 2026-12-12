"""Measure colours, systematic errors, placebo residuals, and injected fluxes."""
from common import *
from photometry import *
from optics import radial_fwhm, ee
from itertools import product
from scipy.stats import beta
import zlib

def threshold(placebos,blank_floor):
    return np.median(placebos,axis=0) + 3*np.maximum([mad(x) for x in placebos.T],blank_floor)

def test_summary(residuals,floor):
    placebo=residuals[1:9]; cut=threshold(placebo,floor)
    fired=[]
    for row in range(8):
        hold=np.delete(placebo,row,axis=0)
        fired.append(placebo[row]>threshold(hold,floor))
    fired=np.array(fired)
    median=np.median(placebo,axis=0)
    scale=np.maximum([mad(x) for x in placebo.T],floor)
    score=np.min((residuals-median)/scale,axis=1)
    n=int(np.all(fired,axis=1).sum())
    return dict(cut_uJy=cut,control_median_uJy=median,control_MAD_uJy=[mad(x) for x in placebo.T],
                control_SD_uJy=np.std(placebo,axis=0,ddof=1),noise_floor=floor,
                joint_target_pass=bool(np.all(residuals[0]>cut)),
                one_sided_rank_per_band=(1+(placebo>=residuals[0]).sum(axis=0))/9,
                joint_rank=(1+int(np.sum(score[1:9]>=score[0])))/9,
                control_exceeds_each=np.sum(fired,axis=0),
                leave_one_out_joint_false_positive=[n,8],
                illustrative_binomial_95=[0. if n==0 else beta.ppf(.025,n,9-n),
                                           1. if n==8 else beta.ppf(.975,n+1,8-n)])

def response_grid(optics):
    result=[]
    # Each PSF case changes the native profile and the matching operator together.
    for tag,op in optics.items():
        if tag not in ("nominal","all_narrow","all_broad","red_narrow","red_broad"):continue
        for re,n,q,center in product((.15,.21,.29),(.7,1.,1.5),(.7,1.),("marker","He")):
            p=TARGET if center=="marker" else HE
            ratio=[];intrinsic_ratio=[];midratio=None
            for k in (2,3):
                raw=satellite(p,op.native[k],OFF[k],re,n,q)
                native=np.sum(raw*circle(TARGET+OFF[k],sub=6))
                matched=float(raw.ravel()@op.target_weights[k].ravel())
                ratio.append(native/matched)
                intrinsic=satellite(p,np.ones((1,1)),OFF[k],re,n,q)
                arcsec_per_kpc=206264.806/(1136.8e3/(1.222**2))
                inner=np.sum(intrinsic*circle(TARGET+OFF[k],arcsec_per_kpc,sub=6))
                intrinsic_ratio.append(inner/matched)
                if k==2:midratio=native/np.sum(raw*circle(MID+OFF[k],sub=6))
            result.append(dict(psf=tag,center=center,re_arcsec=re,n=n,q=q,
                               native_to_matched=ratio,intrinsic_1kpc_to_matched=intrinsic_ratio,
                               marker_to_mid_F814W=midratio))
    return result

def main():
    im,meta=read_images();masks=aperture_bank()
    opt=Optics(meta); modes={}
    for label,ts in {"nominal":["nominal"]*4,"all_narrow":["narrow"]*4,"all_broad":["broad"]*4,
                     "red_narrow":["broad","broad","narrow","narrow"],
                     "red_broad":["narrow","narrow","broad","broad"],
                     "IR_narrow":["nominal","nominal","nominal","narrow"],
                     "IR_broad":["nominal","nominal","nominal","broad"]}.items():
        modes[label]=opt if label=="nominal" else Optics(meta,ts)
    for j,(dx,dy) in enumerate(((.75,0.),(-.75,0.),(0.,.75),(0.,-.75))):
        alt=OFF.copy();alt[[0,1,3]]+=np.array([dx,dy])
        modes[f"registration_{j}"]=Optics(meta,offsets=alt)
    for op in modes.values():
        op.target_weights=[op.weights(masks[0].reshape(X.shape),k) for k in range(4)]
    weights=np.rint(np.maximum(opt.target_weights,0)*1.e9).astype("<u4")
    (OUT/"aperture_weights.u32.zlib").write_bytes(zlib.compress(weights.tobytes(),9))
    all_hosts={label:[Host(k,image,label) for k,image in enumerate(im)] for label in ("elliptical","harmonic","round")}
    hosts=all_hosts["harmonic"]
    obs=Measurement(im,opt,masks,hosts)
    profiles={};ctrlstats={};variations={}
    res=np.array([colours(obs.net,j)[1] for j in range(N_POS)])
    floor=np.array([mad(v) for v in obs.net[BLANK_SL].T])
    for name,hs in all_hosts.items():
        net=quick_net(im,opt,masks,hs)
        col,r,info=colours(net,0)
        profiles[name]=dict(target_host=(obs.sky-net)[0],target_net=net[0],
                            blank_max=np.max(abs(net[BLANK_SL]),axis=0),
                            blank_mad=[mad(v) for v in net[BLANK_SL].T],
                            ratios=col,residual=r,
                            host_coefficients=[h.coeff for h in hs])
        ctrlstats[name]=[colours(net,j)[1] for j in range(9)]
    for name,op in modes.items():
        net=quick_net(im,op,masks,hosts)
        col,r,info=colours(net,0)
        variations[name]=dict(net=net[0],ratios=col,residual=r,
                       EE034_if_true_PSF_differs=[ee(Optics.combine([op.effective[k],opt.match[k]]),.34)
                                                 for k in range(4)],
                       native_FWHM=[radial_fwhm(p) for p in op.native],
                       common_FWHM=radial_fwhm(op.common),common_EE034=ee(op.common,.34))
    nom=colours(obs.net,0)
    cutoff=test_summary(res,floor[2:])
    prereg=read_json(OUT/"jwst_12088_preregistration.json")
    inj=[];crossings=[];fraclist=(.30,.65,1.,2.,4.)
    for j in range(9):
        for idx in (0,2,5):
            sed=[prereg["models"][idx]["ratio_to_F814W"][b] for b in BANDS]
            cuts=threshold(np.delete(res[1:9],j-1,axis=0),floor[2:]) if j else cutoff["cut_uJy"]
            scan=sorted(set(np.arange(0.,8.01,.25)).union(fraclist))
            decisions=[]
            for f,net,actual,_ in obs.inject_table(j,sed,scan):
                scores=colours(net,j)[1]
                decisions.append(bool(np.all(scores>cuts)))
                if f not in fraclist:continue
                inj.append(dict(position=j,template=idx,F814W_uJy=f,truth_matched=actual,
                            residual_uJy=scores,increment_uJy=scores-res[j],joint_pass=bool(np.all(scores>cuts)),
                            band_pass=scores>cuts))
            switches=np.flatnonzero(np.diff(np.asarray(decisions,int))!=0)
            bounds=None
            if len(switches) and not decisions[0]:
                k=switches[0]
                low,high=scan[k:k+2]
                fine=np.linspace(low,high,int(np.ceil((high-low)/.01))+1)
                for f,net,_,_ in obs.inject_table(j,sed,fine):
                    if np.all(colours(net,j)[1]>cuts):
                        bounds=[low,f];break
                    low=f
            crossings.append(dict(position=j,template=idx,first_crossing_uJy=bounds,
                                  number_of_scan_transitions=len(switches),scan_max_uJy=8.))
    # Challenge the fit with compact and diffuse profiles at the actual target.
    shape_test=[]
    sed=[prereg["models"][2]["ratio_to_F814W"][b] for b in BANDS]
    for re,n,q in ((.15,.7,.7),(.29,1.5,1.)):
        for f,net,act,_ in obs.inject_table(0,sed,fraclist,(re,n,q)):
            val=colours(net,0)[1]
            shape_test.append(dict(re_arcsec=re,n=n,q=q,F814W_uJy=f,truth_matched=act,
                                   residual_uJy=val,increment_uJy=val-res[0],
                                   joint_pass=bool(np.all(val>cutoff["cut_uJy"]))))
    ratio_grid=response_grid(modes)
    mismatch=[]
    for psf_name in ("all_narrow","all_broad"):
        for j in range(9):
            for idx in (0,5):
                sed=[prereg["models"][idx]["ratio_to_F814W"][b] for b in BANDS]
                f,net,actual,_=next(obs.inject_table(j,sed,[.65],true_psfs=modes[psf_name].native))
                scores=colours(net,j)[1]
                cuts=threshold(np.delete(res[1:9],j-1,axis=0),floor[2:]) if j else cutoff["cut_uJy"]
                mismatch.append(dict(true_psf=psf_name,position=j,template=idx,F814W_uJy=f,
                       truth_matched=actual,increment_uJy=scores-res[j],joint_pass=bool(np.all(scores>cuts))))
    dump("photometry.json",dict(meta=meta,center_xy=CENTER,marker_xy=TARGET,He_xy=HE,old_xy=MID,
              radius_arcsec=SEP_SKY,PA_deg=PA_SKY,detector_PA_deg=PA,offsets_xy=OFF,controls_PA_deg=ANGLES[1:],
              positions_xy=POSITIONS,observed=obs.sky[:N_POS],net=obs.net[:N_POS],
              training_flux_uJy=obs.net[TRAIN_SL],training_xy=TRAIN,
              target_training=nom[2],target_ratios=nom[0],blank_flux_uJy=obs.net[BLANK_SL],
              position_colours=[colours(obs.net,j)[0] for j in range(N_POS)],residuals=res,
              host_cases=profiles,host_control_residuals=ctrlstats,psf_calibration=opt.description,
              stress=variations,nominal_common_EE034=ee(opt.common,.34),
              psf_normalization=[p.sum() for p in opt.native],validation=cutoff,
              injections=inj,crossings=crossings,shape_injections=shape_test,psf_injections=mismatch,
              aperture_transfer=ratio_grid))
    mm=opt.matched([image-h.predict() for image,h in zip(im,hosts)])
    np.savez_compressed(OUT/"colour_maps.npz",matched_net=mm.astype("float32"),
                        matched_sci=opt.matched(im).astype("float32"),
                        nominal_psfs=np.array([p for p in opt.native],dtype="float32"))
    print("target",nom[1],"placebo cut",cutoff["cut_uJy"],"null rank",cutoff["joint_rank"],flush=True)
    for f in fraclist:
        q=[v for v in inj if v["F814W_uJy"]==f]
        print(f,[(z["template"],z["joint_pass"]) for z in q if z["position"]==0],
              sum(z["joint_pass"] for z in q if z["position"]>0),"/24",flush=True)
if __name__=="__main__":
    main()

