"""Collect measured fluxes, validation statistics and conditional mass-to-light limits."""
from common import *
from experiment import threshold,test_summary
from fractions import Fraction
from astropy.wcs import WCS
import importlib.metadata

def magnitude(f):
    return float(-2.5*np.log10(f/3631e6)) if f>0 else None

def main():
    p=read_json(OUT/"photometry.json");fw=read_json(OUT/"forward.json");vf=read_json(OUT/"verification.json")
    b=vf["certificates"];survey={};areas=("matched","native")
    for group in ("foreground","colour","forward","coupled"):
        rows={}
        for area in areas:
            rows[area]={}
            for band in BANDS[2:]:
                ids=[f"{group}_{area}_{band}_{side}" for side in ("lower","upper")]
                lo,hi=(b[i]["flux_uJy"] for i in ids)
                rows[area][band]={"interval_uJy":[lo,hi],"exact_uJy":[b[i]["flux_uJy_rational"] for i in ids],
                                  "AB_lower_bound_from_upper_flux":magnitude(hi)}
        survey[group]=rows
    observed=np.array(p["observed"])
    ref=fw["families"]["reference"]
    residual=observed[:,2:]-np.array(ref["predictions"])[2:].T
    floor=np.array(p["validation"]["noise_floor"])
    forward_null=test_summary(residual,floor)
    f_inj=[]
    for pos in range(9):
        cuts=np.array(forward_null["cut_uJy"]) if pos==0 else threshold(np.delete(residual[1:9],pos-1,axis=0),floor)
        for idx in (0,5):
            for level in (.3,.65,1.,2.,4.):
                both=[next(z for z in fw["injections"] if z["position"]==pos and z["band"]==band and
                           z["F814W_uJy"]==level and z["template"]==idx) for band in BANDS[2:]]
                inc=np.array([z["incremental_uJy"] for z in both]); truth=np.array([z["true_matched_uJy"] for z in both])
                f_inj.append(dict(position=pos,template=idx,F814W_uJy=level,increment_uJy=inc,truth_matched=truth,
                                  band_pass=(residual[pos]+inc)>cuts,joint_pass=np.all(residual[pos]+inc>cuts)))
    tables={}
    for label,trials in (("colour",p["injections"]),("forward",f_inj)):
        rows={}
        for level in (.3,.65,1.,2.,4.):
            a=[z for z in trials if z["F814W_uJy"]==level]
            target=[z for z in a if not z["position"]];control=[z for z in a if z["position"]]
            rows[str(level)]={"target_pass":[sum(int(z["joint_pass"]) for z in target),len(target)],
                               "control_pass":[sum(int(z["joint_pass"]) for z in control),len(control)]}
        chosen=[z for z in trials if z["F814W_uJy"]==.65 and not z["position"]]
        resp=np.array([np.array(z["increment_uJy"])/np.array(z["truth_matched"])[-2:] for z in chosen])
        tables[label]=dict(by_flux_native_F814W_uJy=rows,
                           target_fraction_recovered_at_065=[resp.min(0),resp.max(0)])
    transfer=np.array([z["intrinsic_1kpc_to_matched"] for z in p["aperture_transfer"]])
    solar=read_json(PREV/"calibrated_bounds.json");ml={}
    for k,band in enumerate(BANDS[2:]):
        unit=float(Fraction(*map(int,solar[band]["solar_unit_uJy_enclosure"][0])))
        cap=survey["coupled"]["matched"][band]["interval_uJy"][1]*float(transfer[:,k].max())
        ml[band]=dict(max_intrinsic_1kpc_to_matched=transfer[:,k].max(),
                      intrinsic_1kpc_upper_uJy=cap,one_solar_luminosity_uJy=unit,
                      luminosity_upper_Lsun=cap/unit,lower_Msun_per_Lsun_at_2p2e9=2.2e9*unit/cap,
                      lower_Msun_per_Lsun_at_3p4e9=3.4e9*unit/cap)
    wcs=WCS(fits.getheader(DATA/p["meta"]["F814W"]["file"],"SCI"))
    xyz=np.array(wcs.pixel_to_world_values(*TARGET)).tolist()
    f_range={name:(observed[:,2:]-np.array(m["predictions"])[2:].T)[0] for name,m in fw["families"].items()}
    psf=[v for k,v in p["stress"].items() if not k.startswith("registration_")]
    regions=[v["EE034_if_true_PSF_differs"] for v in psf]
    grid=read_json(OUT/"jwst_12088_preregistration.json");comparison=read_json(OUT/"published_comparison.json")
    chrom=tables["colour"]
    thresholds=[v for v in p["crossings"] if v["position"]==0]
    dark_label="coupled_scene_dark"
    he_labels=["coupled_scene_red0","coupled_scene_red5"]
    summary=dict(target=dict(ra_deg=xyz[0],dec_deg=xyz[1],radius_arcsec=SEP_SKY,PA_deg=PA_SKY,
             separation_from_He_peak_arcsec=np.linalg.norm(HE-TARGET)*PIX,marker_xy=TARGET,host_xy=CENTER,
             radius_of_aperture_arcsec=.34),raw_inputs=p["meta"],safe_bounds=survey,
             past_native_uJy={"F814W":7.261,"F160W":10.013},
             published_F814W_uJy=comparison["F814W_uJy"],mass_to_light=ml,
             matched_marker=dict(colour_uJy=p["residuals"][0],forward_reference_uJy=residual[0],all_lens_cases_uJy=f_range),
             sky_position_checks=dict(He_peak_colour_uJy=p["residuals"][9],old_centre_colour_uJy=p["residuals"][10],
                                      He_peak_forward_uJy=residual[9],old_centre_forward_uJy=residual[10]),
             optics=dict(nominal_common_FWHM_arcsec=p["stress"]["nominal"]["common_FWHM"],
                         common_FWHM_stress_range_arcsec=[min(q["common_FWHM"] for q in psf),max(q["common_FWHM"] for q in psf)],
                         nominal_EE034=p["nominal_common_EE034"],EE034_actual_range_under_nominal_operator=
                         [np.min(regions,axis=0),np.max(regions,axis=0)],
                         aperture_PSF_uJy=np.array(vf["admission"]["PSF_operator_pJy"])/1e6,
                         aperture_wing_uJy=np.array(vf["admission"]["PSF_wings_pJy"])/1e6,
                         aperture_registration_uJy=np.array(vf["admission"]["registration_pJy"])/1e6),
             allowed_arc_ratio_order=["F814W/F438W","F814W/F336W","F160W/F814W","F160W/F438W"],
             allowed_arc_colours=np.array(vf["admission"]["arc_ratios_per_1000"])/1000,
             placebo=dict(colour=p["validation"],forward=forward_null,forward_measurements=residual[:9],
                          control_PA_deg=p["controls_PA_deg"]),
             injections=tables,target_joint_threshold_brackets_uJy=thresholds,
             PSF_mismatch_target065_pass=sum(x["joint_pass"] for x in p["psf_injections"] if not x["position"]),
             PSF_mismatch_control065_pass=sum(x["joint_pass"] for x in p["psf_injections"] if x["position"]),
             JWST=dict(preregistration_sha256=sha(OUT/"jwst_12088_preregistration.json"),bands=grid["bands"],
                       program=grid["program"]),
             verification=dict(certificate_pairs=len(b),all_python=all(v["python"] for v in b.values()),
                           all_js_BigInt=all(v["js_bigint"] for v in b.values()),
                           rejected_tamper_mutations=sum(v["tamper_mutations_rejected"] for v in b.values()),
                           standalone=vf["standalone"],exact_dark_scene=b[dark_label]["certificate"],
                           exact_065_native_scenes=[b[n]["certificate"] for n in he_labels]),
             interpretation="Both zero stellar light and a 0.65 uJy F814W satellite satisfy the admitted model. The signed residuals are positive. The controls and injections do not establish a detection or an exclusion at that flux.",
             versions={n:importlib.metadata.version(n) for n in ("numpy","scipy","astropy","starcream")})
    dump("summary.json",summary)
    print("Coupled native",survey["coupled"]["native"])
    print("Injections",tables)
if __name__=="__main__":main()

