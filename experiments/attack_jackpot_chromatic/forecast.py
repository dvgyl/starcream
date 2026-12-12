"""Freeze the JWST forecasts from archived filter curves and SWIRE galaxy spectra."""
from common import *
from xml.etree import ElementTree as ET

JW = ("F070W","F115W","F200W","F277W","F356W","F444W")
EXTRA = "F150W"
FILTERS = BANDS + JW + (EXTRA,)
Z = .222
def curve(b):
    path = (PREV/"calibration" if b in BANDS else CAL)/(b+".xml")
    rows = ET.parse(path).findall(".//{*}TR")
    w,t = np.array([[float(c.text) for c in r.findall("{*}TD")[:2]] for r in rows]).T
    assert np.all(np.diff(w)>0) and t.min()>=0 and t.max()>0
    return path,w,t

def predictions():
    curves = {b:curve(b) for b in FILTERS}
    models = []
    for age in (2,5):
        path = CAL/f"Ell{age}_template_norm.sed"
        wave, flam = np.loadtxt(path).T
        for av in (0., .2, .4):
            flux = {}
            for b,(_,w,t) in curves.items():
                rest = w/(1+Z)
                assert rest[0]>=wave[0] and rest[-1]<=wave[-1]
                extinction = 10**(-.4*av*(rest/5500)**(-.7))
                fnu = np.interp(rest,wave,flam)*rest**2*extinction
                flux[b] = np.trapezoid(t*fnu/w,w)/np.trapezoid(t/w,w)
            norm = flux["F814W"]
            models.append(dict(age_Gyr=age, extra_Av_mag=av,
                         ratio_to_F814W={b:float(x/norm) for b,x in flux.items()}))
    return models

def main():
    models = predictions()
    for m in models:
        r = m["ratio_to_F814W"]
        m["flux_uJy_at_pivot"] = {b:round(.65*r[b],7) for b in (*JW,EXTRA)}
        m["AB_colour_mag"] = {a+"-"+b:round(-2.5*np.log10(r[a]/r[b]),6)
                               for a,b in zip(JW,JW[1:])}
        m["AB_colour_mag"]["F150W-F200W"] = round(-2.5*np.log10(r[EXTRA]/r["F200W"]),6)
    bands = {b:dict(
        luminous_reference_uJy=[round(.65*min(m["ratio_to_F814W"][b] for m in models),6),
                                round(.65*max(m["ratio_to_F814W"][b] for m in models),6)],
        luminous_grid_uJy=[round(.45*min(m["ratio_to_F814W"][b] for m in models),6),
                           round(.85*max(m["ratio_to_F814W"][b] for m in models),6)],
        dark_stellar_uJy=0.) for b in (*JW,EXTRA)}
    doc = dict(schema="JackpotJWSTPreregistration/v1", freeze_date_UTC="2026-12-10",
        target={"ra_deg":146.736367,"dec_deg":10.114952,"PA_deg_east_of_north":float(PA_SKY),
                "radius_from_lens_arcsec":float(SEP_SKY),"aperture_radius_arcsec":.34,
                "redshift":Z},
        program={"id":12088,"PI":"Qiuhan He","status":"Flight Ready",
                 "plan_window":["2027-11-18","2027-12-16"],"module":"B",
                 "observed_pairs_s":[["F070W","F444W",5862.276],["F115W","F356W",3306.925],
                                     ["F200W","F277W",2029.25]],
                 "extra_forecast_only":EXTRA,
                 "plan_url":"https://www.stsci.edu/jwst/phase2-public/12088.pdf",
                 "visit_url":"https://www.stsci.edu/jwst-program-info/visits/?program=12088"},
        measurand="Satellite-only fnu in a 0.34 arcsec marker aperture. Use native JWST PSFs in the image fits. Render the fitted satellite at the reference ACS F814W PSF for aperture photometry in every filter. Assume no internal stellar colour gradient.",
        luminous="Two quiescent SWIRE/GRASIL elliptical templates at z=0.222, from ages 2 and 5 Gyr. Apply extra attenuation A(lambda)=Av*(lambda/5500 Angstrom)^(-0.7) at rest. Normalize within the marker aperture. The 0.45 to 0.85 uJy F814W range is a chosen tolerance around a figure-based comparison, not a measured confidence interval.",
        dark="The benchmark assumes zero stellar light from the perturber in every band. A zero spectrum has no defined colour. A partly luminous subhalo is a separate possibility.",
        decision={"primary":"Use the six scheduled filters. Fit a common positive elliptical satellite with free centroid within 0.20 arcsec of the marker, half-light radius 0.15 to 0.30 arcsec, Sersic index 0.5 to 2, axis ratio 0.6 to 1. Measure signed forced fluxes for the null test. Repeat the full centroid and profile search on null simulations.",
          "background":"Repeat with a two-source, shared-mass fit and with counter-arc colour subtraction. Include PSF, relative astrometry and foreground variation. Estimate a full six-band covariance from exposure splits and noise simulations with drizzled covariance, calibrated with same-radius controls.",
          "detection":"Reject the zero-light benchmark only for a global one-sided p <= 0.01 in both pipelines, with positive flux at >=3 standard errors in at least two scheduled filters including one long channel. Calibrate the search statistic on at least 10000 null scenes and report the binomial interval. Include the centroid search in every null trial.",
          "luminous_test":"Use the six listed age and extinction spectra and their convex mixtures in F814W-normalized flux. Profile a common F814W amplitude in [0.45,0.85] uJy and all allowed morphologies. Reject this grid only if its intersection with the simultaneous 99 percent flux region is empty in both pipelines. Calibrate this region with injected spectra, the full covariance and the same search.",
          "power":"An exclusion also requires >=90 percent recovery at the faint edge for every template in injections across control sectors. Report failure of either power or calibration as inconclusive. Publish the flux vector, covariance, masks, completeness, both pipeline results and centroid.",
          "interpretation":"A detection consistent with the grid supports the stellar component. It does not measure the dark-matter cross section. A signal outside both benchmarks, insufficient depth or method disagreement remains a separate outcome."},
        anchor_F814W_uJy=.65, anchor_grid_F814W_uJy=[.45,.85], models=models, bands=bands,
        source_urls={"spectra":"https://www.iasf-milano.inaf.it/~polletta/templates/swire_templates.html",
                     "filter_service":"https://svo2.cab.inta-csic.es/theory/fps/",
                     "luminous_comparison":"https://arxiv.org/html/2506.07978v1#S4.SS3"},
        reference_sha256={p.name:sha(p) for p in [*(curve(b)[0] for b in FILTERS),
                         *sorted(CAL.glob("*.sed")),CAL/"12088.pdf",CAL/"visit.xml"]},
        synthetic_photometry="Photon-counting mean of fnu with weight T(lambda) d(lambda)/lambda. Use the full tabulated throughput. Grid envelopes describe model choices, not all stellar populations or an instrument sensitivity.")
    original=CAL/"jwst_12088_preregistration_v1.json"
    assert sha(original)=="4a86170e3691ffae48e5e06426f9cce93bb53a77c1461de3f7211c94b812a918"
    prior=read_json(original)
    assert {k:v for k,v in doc.items() if k!="target"}=={k:v for k,v in prior.items() if k!="target"}
    doc["metadata_correction"]={"date_UTC":"2026-12-10","supersedes_sha256":sha(original),
          "description":"Use the local celestial WCS for angular distance and position angle. The original used the mosaic pixel axes. The sky coordinates, fluxes, spectra and decision rules are identical."}
    dump("jwst_12088_preregistration.json",doc)
    p = OUT/"jwst_12088_preregistration.json"
    (OUT/"jwst_12088_preregistration.sha256").write_text(f"{sha(p)}  {p.name}\n")
    print(sha(p), [(b,bands[b]["luminous_reference_uJy"]) for b in (*JW,EXTRA)])
if __name__ == "__main__":
    main()

