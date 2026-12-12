"""Write the scientific report from the verified results."""
from common import *
import math
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR

def out(x,places,up=True):
    mode=ROUND_CEILING if up else ROUND_FLOOR
    return format(Decimal(str(x)).quantize(Decimal(1).scaleb(-places),rounding=mode),"f")
def count(pair):return f"{pair[0]}/{pair[1]}"
def main():
    s=read_json(OUT/"summary.json");p=read_json(OUT/"photometry.json");f=read_json(OUT/"forward.json")
    ver=read_json(OUT/"verification.json");a=ver["admission"];g=read_json(OUT/"jwst_12088_preregistration.json")
    bounds=s["safe_bounds"];w=s["placebo"];ins=s["injections"];pr=s["published_F814W_uJy"]
    def lim(group,area,b):return bounds[group][area][b]["interval_uJy"][1]
    def ab(group,area,b):return out(bounds[group][area][b]["AB_lower_bound_from_upper_flux"],2,False)
    def pair(v):return " and ".join(f"{x:.3f}" for x in v)
    def frac_range(x):return f"{x[0]:.3f}–{x[1]:.3f}"
    ri=s["matched_marker"];c=ri["colour_uJy"];ref=ri["forward_reference_uJy"]
    native=[lim("coupled","native",b) for b in BANDS[2:]]
    match=[lim("coupled","matched",b) for b in BANDS[2:]]
    obs=p["observed"][0];m=np.array(f["families"]["reference"]["source_components"])[:,0,:]
    mt=s["mass_to_light"];op=s["optics"];tt=s["target"];rb=s["target_joint_threshold_brackets_uJy"]
    forward=np.array(list(ri["all_lens_cases_uJy"].values()))
    world=tt["ra_deg"],tt["dec_deg"]
    fine=max(i["first_crossing_uJy"][1] for i in p["crossings"] if i["position"])
    stack=[f"""# Four Hubble filters constrain stellar light at the Jackpot lens perturber

**The data admit both zero satellite light and a satellite with 0.65 µJy in F814W.** At the mass marker, the combined model gives native-aperture limits of **{out(native[0],3)} µJy in F814W** and **{out(native[1],3)} µJy in F160W**. The lower bound is zero in each filter. The signed residual is positive in both filters and larger than the residuals at the eight control positions. Eight controls give a smallest one-sided rank probability of 1/9. The result does not establish a stellar detection or exclude the model of He et al. [Exact results](summary.json) · [He et al.](https://arxiv.org/html/2506.07978v1#S4.SS3)

| Aperture and assumptions | F814W upper (µJy) | F814W AB ≥ | F160W upper (µJy) | F160W AB ≥ |
|---|---:|---:|---:|---:|
| Earlier host-only analysis, native images, earlier centre | 7.261 | 21.74 | 10.013 | 21.39 |"""]
    for label,group,area in (("Foreground fit, common PSF","foreground","matched"),
            ("Foreground and counter-arc colours, common PSF","colour","matched"),
            ("Two-source lens fit, common PSF","forward","matched"),
            ("Lens fit and colours, common PSF","coupled","matched"),
            ("Lens fit and colours, native PSFs, profile grid","coupled","native")):
        stack.append(f"| {label} | {out(lim(group,area,'F814W'),3)} | {ab(group,area,'F814W')} | {out(lim(group,area,'F160W'),3)} | {ab(group,area,'F160W')} |")
    stack.append(f"""
All apertures have a radius of 0.34 arcsec. A point spread function (PSF) describes how the telescope distributes light from a point source. The common-PSF measurements use the same blur in every filter. The native limits put the light back at each Hubble camera’s resolution. This conversion requires a satellite profile. The table rounds upper flux bounds upward and lower magnitude bounds downward. Zero flux has no finite AB magnitude. The quoted bounds hold within the stated model and error allowances. They have no assigned statistical coverage. [Earlier aperture and proofs](../attack_jackpot_4band/REPORT.md) · [Current proof results](verification.json)

The native upper bounds improve on the earlier numbers by factors of {7.261/native[0]:.2f} and {10.013/native[1]:.2f}. The centre and physical assumptions also changed. Within the new experiment, the forward model supplies the tighter ceiling. Adding the allowed colour gradients changes neither red endpoint. The blue aperture data allow too much freedom in the foreground and arc colours to require a minimum arc flux. The independent colour estimate still tests whether the marker is unusual.

## Position and flux comparison

The aperture centre is at right ascension {world[0]:.7f}° and declination +{world[1]:.7f}°. The separation from the lens centre is {tt['radius_arcsec']:.5f} arcsec at position angle {tt['PA_deg']:.3f}° east of north. The F814W pixel coordinates are (51.197, 106.550), with zero-based indices. The centre comes from a registration of the marker in Ballard et al. against the Hubble arc. The opposing parity solutions had correlations of 0.991 and 0.901. All eight control centres lie on the same circle on the sky. Their position angles increase by 40°. [Ballard et al., Figure 1](https://arxiv.org/html/2309.04535v2#S2.F1) · [Original registration](../attack_jackpot_4band/registration.json)

The transferred peak of He et al.’s stellar model lies {tt['separation_from_He_peak_arcsec']:.3f} arcsec from the mass marker. The earlier aperture was centred at (53, 108), between the two positions. We read the published F814W colour scale again. It gives **{frac_range(pr['marker_circle'])} µJy at the marker**, {frac_range(pr['He_peak_circle'])} µJy at the light peak, and {frac_range(pr['old_pixel_centres'])} µJy with the earlier pixel selection. These ranges describe the printed colour steps. The calculation assumes a count rate per original 0.05 arcsec pixel. It has additional uncertainty from alignment and display calibration. The paper reports a fitted luminosity and size. It provides no direct four-filter satellite flux measurement. [Figure photometry](published_comparison.json) · [Published satellite image](https://arxiv.org/html/2506.07978v1#S4.F1)

## Registration and instrument response

The four 150 × 150 science images have positive weight throughout the cutout and a nominal 0.040 arcsec grid. The science values are electrons per second. We converted each pixel to flux density in microjanskys (µJy) using its FITS header. The conversion is PHOTFLAM × PHOTPLAM² × 10²⁹ / (2.99792458 × 10¹⁸), with wavelength in ångströms. The analysis uses the four calibrated mosaic cutouts listed in the manifest. The weight maps establish coverage. The scatter estimates come from apertures on the images. [Raw file hashes](manifest.json) · [STScI photometric calibration](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/photometric-calibration)

| Filter | Exposure (s) | Pivot (Å) | Native offset x, y (pixels) | Effective PSF FWHM (arcsec) | Largest absolute error in reference encircled energy |
|---|---:|---:|---:|---:|---:|""")
    for k,b in enumerate(BANDS):
        row=p["meta"][b];off=p["offsets_xy"][k];desc=p["psf_calibration"][k]
        stack.append(f"| {b} | {row['exposure_s']:.1f} | {row['pivot_angstrom']:.1f} | {off[0]:+.2f}, {off[1]:+.2f} | {p['stress']['nominal']['native_FWHM'][k]:.3f} | {desc['max_reference_EE_deviation']:.3f} |")
    stack.append(f"""
FWHM is the full width at half maximum. Each offset locates the same sky point on the native image relative to F814W. We applied the measured offsets before forming colours. We fitted positive circular Gaussian mixtures to STScI encircled-energy curves from flight calibration. The narrowest widths use the header pivot wavelength, the 2.4 m telescope aperture, native pixels and a 0.014 arcsec blur term in quadrature. No star in these cutouts was used to calibrate an exposure-specific PSF. The nominal kernels retain 96.4–99.2 percent of their fitted light inside the 2 arcsec truncation before normalization. [UVIS curves](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/photometric-calibration/uvis-encircled-energy) · [ACS/WFC curves](https://www.stsci.edu/hst/instrumentation/acs/data-analysis/aperture-corrections) · [Infrared curves](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/photometric-calibration/ir-encircled-energy)

We convolved each aligned image with the effective kernels of the other three filters. Bilinear image registration is included in the kernels. At nominal calibration the four resulting PSFs have the same response. Its FWHM is {op['nominal_common_FWHM_arcsec']:.3f} arcsec. Only {100*op['nominal_EE034']:.1f} percent of a point source falls inside the aperture. The matching operation therefore costs sensitivity.

The PSF tests change component widths by ±15 percent, wing weights by ±25 percent and truncation radii from 1.6 to 2.4 arcsec. The common FWHM spans {frac_range(op['common_FWHM_stress_range_arcsec'])} arcsec. With the nominal matching kernels and altered true PSFs, the aperture encloses {100*op['EE034_actual_range_under_nominal_operator'][0][2]:.1f}–{100*op['EE034_actual_range_under_nominal_operator'][1][2]:.1f} percent in F814W and {100*op['EE034_actual_range_under_nominal_operator'][0][3]:.1f}–{100*op['EE034_actual_range_under_nominal_operator'][1][3]:.1f} percent in F160W. The matching-operator allowances are {pair(op['aperture_PSF_uJy'][2:])} µJy. The additional wing allowances are {pair(op['aperture_wing_uJy'][2:])} µJy. Shifting the non-reference filters by ±0.75 pixel along each axis adds {op['aperture_registration_uJy'][2]:.6f} and {op['aperture_registration_uJy'][3]:.6f} µJy. The common-aperture operator uses the measured field with zero extension outside the cutout. These are finite stress tests. Spectral colour terms, asymmetric diffraction features and all possible focus states remain sources of uncertainty. [Kernel construction](optics.py) · [Sensitivity measurements](photometry.json)

## Shared lens geometry and counter-arc colours

The foreground lens is at redshift 0.222. The first and second lensed sources are at 0.609 and 2.035. In geometric optics, gravitational deflection is independent of wavelength. The model uses one deflection field in all four filters for each source redshift. The brightness of each source pixel can vary with wavelength. A common mass model therefore constrains which pixels image the same source, while an independent brightness map in each filter permits colour gradients. [Second-source spectroscopy](https://arxiv.org/abs/2104.12790) · [Minor’s two-source analysis](https://arxiv.org/html/2408.11090v2)

The forward fit uses an elliptical power-law surface density, external shear and a circular, truncated pseudo-Jaffe perturber at the mass marker. Rays first reach the nearer source at θ − α₁(θ). Rays to the farther source use θ − {f['distance_ratio']:.4f} α₁(θ) and a second deflection by an isothermal mass at the first source. The distance factor uses flat cosmology with H₀ = 70 km s⁻¹ Mpc⁻¹ and Ωₘ = 0.3. Each source plane has a nonnegative bilinear brightness grid in each filter. Four rays sample each native image pixel before PSF convolution. A fit to 2 × 2 pixel means solves jointly for the source intensities and smooth foreground coefficients. Adjacent source pixels have a quadratic difference penalty. [Lens implementation](lens_fit.py) · [Elliptical power-law deflection](https://arxiv.org/abs/1507.01819)

The reference model uses an Einstein scale of 1.391 arcsec, a surface-density slope of 1.11, axis ratio 0.984 and shear components (+0.079, −0.070). Its source grids have 15 × 15 nodes at 0.085 arcsec spacing. Nine fits vary the mass geometry, source sampling, regularization, foreground angular structure or native PSF. One fit estimates six shared mass parameters from predictions of omitted angular sectors in all four filters. It gives an Einstein scale of {f['families']['fitted_geometry']['parameters'][0]:.3f} arcsec and slope {f['families']['fitted_geometry']['parameters'][1]:.3f}. The target is masked during this search. The amplitude fits exclude a circle of radius 0.51 arcsec around the marker. At each control they also exclude its local aperture and an outer-ring sector. This prevents the fitted sources from simply matching the measured target light. A resolved satellite can still contribute wings outside the mask. [Fit parameters, control residuals and source components](forward.json)

| Matched aperture at the marker (µJy) | F336W | F438W | F814W | F160W |
|---|---:|---:|---:|---:|""")
    for label,vals in (("Observed",obs),("Smooth foreground including sky",m[:,0]),("Ring 1",m[:,1]),
                       ("Ring 2",m[:,2]),("Signed residual",np.array(obs)-m.sum(axis=1))):
        stack.append("| "+label+" | "+" | ".join(f"{v:.3f}" for v in vals)+" |")
    stack.append(f"""
The table shows the reference forward fit. Across all nine fits the marker residual spans {forward[:,0].min():.3f}–{forward[:,0].max():.3f} µJy in F814W and {forward[:,1].min():.3f}–{forward[:,1].max():.3f} µJy in F160W. The F160W difference image has coherent structure both inside and outside the marker aperture. Foreground light and source reconstruction can therefore produce a residual with the same sign as a red satellite. These fits supply no independent measurement of the perturber mass or concentration.

![Reference forward fit to the four Hubble images.](hst_components.png)

*Each row uses a common flux scale across filters, in nanojanskys per native pixel at the matched resolution. The orange aperture marks the mass position. The residual row shows data minus foreground and both reconstructed rings. The first and second sources remain distinct in the model.*

The independent colour method fits circular or elliptical foreground Gaussians outside the rings. Its default foreground also permits angular modes 1, 3 and 4. It measures 120 candidate counter-arc apertures of radius 0.24 arcsec on four circles between 1.00 and 1.62 arcsec. It excludes centres within 0.85 arcsec of the marker and the position under test. Both blue fluxes must exceed their local thresholds. The F814W flux must be positive for use as a denominator. At the marker, {p['target_training']['n']} overlapping bright apertures supply colours. They are samples of the visible arc structure. Several apertures sample the same light.

| Arc flux-density ratio | Nominal weighted median | Inner / outer radial medians | Range admitted by the linear program |
|---|---:|---:|---:|""")
    for j,lab in enumerate(s["allowed_arc_ratio_order"]):
        r0,r1=p["target_training"]["radial_medians"][j];lo,hi=s["allowed_arc_colours"][j]
        stack.append(f"| {lab} | {p['target_ratios'][j][1]:.3f} | {r0:.3f} / {r1:.3f} | {lo:.3f}–{hi:.3f} |")
    stack.append(f"""
The radial split is 1.33 arcsec. For the signed estimator, nearby radii receive more weight, and the weight also depends on angle. For the bounds, each ratio spans the full retained azimuthal and radial range with an extra 0.10 dex on each side. The final range includes the foreground, PSF and registration variants. A lower ratio of zero permits infrared colour measurements lost in subtraction noise. The inner-arc template includes any outer-ring light mixed into these apertures. The forward fit separates the two source planes.

We estimate F814W arc light from the mean of the F438W and F336W predictions. We estimate F160W arc light from F438W. At the marker, the signed excesses are **+{c[0]:.3f} and +{c[1]:.3f} µJy**. The three foreground fits give {min(v['residual'][0] for v in p['host_cases'].values()):.3f}–{max(v['residual'][0] for v in p['host_cases'].values()):.3f} and {min(v['residual'][1] for v in p['host_cases'].values()):.3f}–{max(v['residual'][1] for v in p['host_cases'].values()):.3f} µJy. At the He light peak, the default excesses are {pair(s['sky_position_checks']['He_peak_colour_uJy'])} µJy. All are signed brightness differences. Attributing any one of them to stars requires a foreground and arc model. [Colour estimator](photometry.py) · [All measured aperture values](photometry.json)

![Independent colour residuals around the Jackpot lens.](colour_residuals.png)

*Brown indicates excess red light. The orange circle marks the mass position. The cross marks the transferred stellar peak. The dotted circles show the eight controls. The maps use the marker’s counter-arc colours throughout. The numerical control tests fit the colours again after masking each control.*

## Placebos, injected satellites and sensitivity

Each placebo uses a disjoint 0.34 arcsec aperture at the same angular distance from the lens as the mass marker. Its surrounding arc brightness can differ markedly. The test requires the signed residual to pass in both F814W and F160W. For each band the threshold equals the control median plus three times the larger of two scales. These are the scaled median absolute deviation of the controls and the measured off-ring aperture scatter. Each control under test is omitted from its threshold calculation. No pixel-independence or Gaussian-noise assumption supplies a detection significance.

| Method | F814W / F160W control standard deviations (µJy) | Joint rule requires each residual above (µJy) | False detections at controls | One-sided joint rank |
|---|---:|---:|---:|---:|""")
    for label,title in (("colour","Colour subtraction"),("forward","Reference lens fit")):
        z=w[label];stack.append(f"| {title} | {pair(z['control_SD_uJy'])} | {pair(z['cut_uJy'])} | {count(z['leave_one_out_joint_false_positive'])} | 1/9 |")
    stack.append(f"""
Neither unmodified marker measurement passes its joint rule. Both residuals at the marker exceed all eight control residuals for each method. Zero false detections in eight controls still allows a false-positive fraction as high as 0.369 in an illustrative two-sided 95 percent binomial interval. The rank calculation assumes the marker and controls have comparable backgrounds. Their differing arc brightness and shared PSF wings limit this interpretation.

We injected Sérsic satellite images into the calibrated native pixels before any matching or subtraction. The reference half-light radius is 0.21 arcsec, the Sérsic index is 1 and the axis ratio is 0.85. The three quiescent spectra have F160W/F814W ratios of 1.582, 1.781 and 2.220. We normalize the injected F814W light inside the native 0.34 arcsec aperture. We refit the foreground amplitudes and counter-arc colours for every realization. The forward validation refits both sources and the foreground at its reference mass geometry for the two extreme spectra. Foreground robust weights, mass geometry and PSF calibration are fixed for each reference run. The injections use the actual archived noise realization. Extra Poisson noise from a 0.65 µJy source alone would be about 0.007 µJy in the F814W aperture at the stated exposure.

| Injected native F814W (µJy) | Colour, marker | Colour, controls | Forward, marker | Forward, controls |
|---:|---:|---:|---:|---:|""")
    for level in (.3,.65,1.,2.,4.):
        k=str(level);row=[]
        for method in ("colour","forward"):
            v=ins[method]["by_flux_native_F814W_uJy"][k];row.extend([count(v["target_pass"]),count(v["control_pass"])])
        stack.append("| "+f"{level:.2f}"+" | "+" | ".join(row)+" |")
    stack.append(f"""
Each count is the number of paired detections divided by the number of trials. The trials reuse eight real backgrounds. They are not independent draws from a survey population. At 0.65 µJy the forward fit passes at the marker after adding the source to an already positive residual. It passes at zero of 16 control trials. The colour estimator passes at zero of 24 control trials and zero of three marker trials. At the marker it retains {100*ins['colour']['target_fraction_recovered_at_065'][0][0]:.0f}–{100*ins['colour']['target_fraction_recovered_at_065'][1][0]:.0f} percent of the added matched F814W light and {100*ins['colour']['target_fraction_recovered_at_065'][0][1]:.0f}–{100*ins['colour']['target_fraction_recovered_at_065'][1][1]:.0f} percent in F160W. Some light from a red galaxy enters the blue templates. The reference forward fit retains about 96 and 94 percent respectively. Thus good recovery of an **increment** can coexist with uncertainty about the **original** light.

For the three spectra, the marker’s first colour detections occur in native F814W brackets **{rb[0]['first_crossing_uJy'][0]:.2f}–{rb[0]['first_crossing_uJy'][1]:.2f}**, **{rb[1]['first_crossing_uJy'][0]:.2f}–{rb[1]['first_crossing_uJy'][1]:.2f}**, and **{rb[2]['first_crossing_uJy'][0]:.2f}–{rb[2]['first_crossing_uJy'][1]:.2f} µJy**, from the bluest to the reddest spectrum. Each scan had one transition up to 8 µJy. Across controls and spectra, the largest first-detection bracket ends at {fine:.2f} µJy. These thresholds apply to the tested profiles, spectra and backgrounds.

Neither a compact 0.15 arcsec nor a diffuse 0.29 arcsec injection at 0.65 µJy passes the marker colour test for the intermediate spectrum. The altered true-PSF tests also give {s['PSF_mismatch_target065_pass']}/4 marker detections and {s['PSF_mismatch_control065_pass']}/32 control detections at 0.65 µJy. Placing the source at He et al.’s light peak and normalizing to 0.65 µJy in the earlier aperture puts {read_json(OUT/'offset_validation.json')['results'][0]['marker_F814W_native_uJy']:.3f} µJy in the marker aperture. All three colour tests miss it. [Injection records](photometry.json) · [Forward refits](forward.json) · [Displaced injections](offset_validation.json)

![Signed control residuals and recovery of injected satellites.](injection_recovery.png)

*Filled points are the marker. Open points are controls. Dashed lines show the two band thresholds for the marker. The right panel gives the observed fraction of control trials passing both filters. The vertical line marks 0.65 µJy.*

## What the flux certificates prove

In each filter the aperture observation constrains S + C + H. S is satellite light, C is lensed light in the inner-ring field, and H is the effective foreground, including sky. The four-band linear program allows nonnegative fluxes. Four ratio ranges link the arc fluxes. Each gives an upper inequality and a lower inequality. The satellite may contribute up to 0.16 × S₈₁₄ in F336W and 0.35 × S₈₁₄ in F438W. Its two red fluxes are otherwise free. Each smooth foreground interval includes the largest absolute residual among 24 off-ring comparison apertures. These give allowances of {pair(np.array(a['off_ring_max_pJy'][2:])/1e6)} µJy in the two red bands.

For the coupled solution, C + H must also lie within the forward-model prediction range. For each of the nine fits, we enlarge its marker prediction by its largest absolute error on the eight held-out control apertures. We use the smallest lower endpoint and the largest upper endpoint across the nine fits. The resulting red background intervals are {frac_range(np.array(a['forward_background_pJy'][2])/1e6)} µJy and {frac_range(np.array(a['forward_background_pJy'][3])/1e6)} µJy. The measurement box separately includes the PSF, wing and registration allowances and 3 picojanskys for quantization. The two methods use the same photons. Intersecting their allowed sets gives a conditional bound without multiplying likelihoods.

The native-to-matched aperture flux ratios span {frac_range(np.array(a['native_ratio_per_1000'][0])/1000)} in F814W and {frac_range(np.array(a['native_ratio_per_1000'][1])/1000)} in F160W after rounding outward. The 180 cases cover half-light radii of 0.15, 0.21 and 0.29 arcsec, Sérsic indices of 0.7, 1 and 1.5, axis ratios of 0.7 and 1, two centroids and five PSF choices. The major-axis direction is fixed. Arbitrary satellite shapes, large astrometric shifts, dust patches, untested mass families or an arc colour outside the empirical envelope can violate the bounds. Extrapolating the worst control discrepancy to the marker is a substantive assumption.

The exact coupled common-PSF upper endpoints are **{match[0]}** and **{match[1]} µJy**. The exact native endpoints are **{native[0]}** and **{native[1]} µJy**. The proof bundle contains 32 upper or lower endpoint certificates. Each has a feasible point attaining the same endpoint. Three further certificates exhibit zero light and two red spectra with a native F814W flux of 0.65 µJy. Both red spectra have positive F160W light. These scenes fit the aperture constraints. The nonlinear lens fit and the empirical error model remain scientific inputs to the proof. [Zero-light witness](certificates/coupled_scene_dark.certificate.json) · [Red witness](certificates/coupled_scene_red0.certificate.json) · [Redder witness](certificates/coupled_scene_red5.certificate.json)

Python and the JavaScript BigInt verifier accepted all 35 certificates. Starcream’s tamper tests rejected {s['verification']['rejected_tamper_mutations']} mutations across the bundle. The standalone Python admitter checks the four raw FITS SHA-256 hashes, reconstructs the nominal PSF and aperture operator, evaluates the flux sums, rebuilds the integer constraints and checks the witnesses. It uses only the Python standard library. A one-byte change in each of four test copies caused four admission failures. The generic verifiers test algebra. The standalone replay connects that algebra to the named exposures, the recorded fit outputs and the physical assumptions. [Standalone admitter](admit.py) · [Verification log](verification.json)

## Conditional mass-to-light ratios

Minor’s highest-evidence dark-subhalo model gives a projected mass of 2.2–3.4 × 10⁹ solar masses inside 1 kpc. For the light, we used the same physical radius, centred on the mass marker. We used a luminosity distance of 1136.8 Mpc, the redshifted filter curves, and the earlier solar-spectrum calibration. Across our finite profile and PSF grid, the largest intrinsic 1 kpc flux divided by the common-PSF aperture flux is {mt['F814W']['max_intrinsic_1kpc_to_matched']:.3f} in F814W and {mt['F160W']['max_intrinsic_1kpc_to_matched']:.3f} in F160W. The corresponding luminosity ceilings are {out(mt['F814W']['luminosity_upper_Lsun']/1e8,2)} × 10⁸ and {out(mt['F160W']['luminosity_upper_Lsun']/1e9,2)} × 10⁹ solar luminosities in the matched rest-frame bands. [Minor’s enclosed mass](https://arxiv.org/abs/2408.11090) · [Solar calibration](../attack_jackpot_4band/calibrated_bounds.json)

At the lower assumed mass, the projected mass-to-light ratio is at least **{out(mt['F814W']['lower_Msun_per_Lsun_at_2p2e9'],2,False)}** in F814W and **{out(mt['F160W']['lower_Msun_per_Lsun_at_2p2e9'],2,False)}** in F160W, in solar units for those bands. At the upper assumed mass the two floors are {out(mt['F814W']['lower_Msun_per_Lsun_at_3p4e9'],2,False)} and {out(mt['F160W']['lower_Msun_per_Lsun_at_3p4e9'],2,False)}. Allowing satellite light can change the mass inferred from lensing. The limits give no independent preference for gravothermal core collapse or any dark-matter interaction strength.

## Frozen JWST predictions

STScI lists Program 12088 as flight ready, with a planning window of 18 November to 16 December 2027. The observing plan specifies F070W + F444W, F115W + F356W, and F200W + F277W. We include the requested F150W forecast as an extra prediction. These are expected satellite-only fluxes in the reference aperture. The zero-stellar-light benchmark predicts zero in every band and has no defined colour. [STScI observing plan](https://www.stsci.edu/jwst/phase2-public/12088.pdf) · [Visit status](https://www.stsci.edu/jwst-program-info/visits/?program=12088)

| NIRCam filter | Stellar flux at F814W = 0.65 µJy (µJy) | Stellar grid for F814W = 0.45–0.85 µJy (µJy) |
|---|---:|---:|""")
    for band in ("F070W","F115W","F200W","F277W","F356W","F444W","F150W"):
        z=g["bands"][band];name=band if band!="F150W" else "F150W (extra)"
        stack.append(f"| {name} | {frac_range(z['luminous_reference_uJy'])} | {frac_range(z['luminous_grid_uJy'])} |")
    colours=[model["AB_colour_mag"]["F200W-F277W"] for model in g["models"]]
    stack.append(f"""
The spectra use the SWIRE/GRASIL elliptical galaxy templates at ages 2 and 5 Gyr. We apply three optical attenuation values, shift each spectrum to redshift 0.222 and integrate flux density with photon-counting throughput weights. At 0.65 µJy the grid predicts F200W − F277W = {min(colours):.3f} to {max(colours):.3f} AB mag. Other ages, metallicities, dust laws and internal colour gradients could change the forecasts. The stellar flux range is a chosen falsifiable benchmark. It does not describe every possible luminous subhalo. [SWIRE spectra](https://www.iasf-milano.inaf.it/~polletta/templates/swire_templates.html) · [SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/)

The preregistration specifies a global one-sided detection threshold of 0.01 for both pipelines, with positive measurements at three standard errors or more in two scheduled filters. One must be a long-channel filter. It specifies a simultaneous six-band region, covariance estimation and injected-source power requirements for excluding the stellar grid. An initial freeze used the mosaic axes for the auxiliary position angle and separation. The archived revision corrects both from the celestial coordinates. The sky position, spectra, flux predictions and decision rules are identical in the two versions. The SHA-256 digest of the final file is `{s['JWST']['preregistration_sha256']}`. This is a local content commitment dated 10 December 2026. It has no external timestamp. [Preregistration](jwst_12088_preregistration.json) · [Digest](jwst_12088_preregistration.sha256) · [Initial freeze](calibration/jwst_12088_preregistration_v1.json)

## Reproduction

Run `sh run.sh` from this experiment directory with the specified astronomy environment. The script reads the four Jackpot cutouts and the earlier calibration files. It rebuilds the scientific products and checks the hashes. To check the released proofs alone, run `/Users/devg/.venvs/astro/bin/python3 -ISB admit.py`. To check the release inventory, run `/Users/devg/.venvs/astro/bin/python3 -ISB manifest.py --check`. [Reproduction script](run.sh) · [Machine-readable summary](summary.json) · [File inventory and input hashes](manifest.json)
""")
    (OUT/"REPORT.md").write_text("\n".join(stack))
if __name__=="__main__":main()

