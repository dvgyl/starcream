# Four-band photometry of the Jackpot lens and finite-field colour bounds for seven JWST lenses

**The four Hubble images admit both zero satellite light and a red satellite at the luminosity scale proposed by He et al.** The F814W upper limit is 7.261 µJy in a 0.34 arcsec aperture when the foreground lies within the tested range. The published satellite model contributes about 0.65 µJy to this aperture. The F160W upper limit is 10.013 µJy. A cold dark matter model with a luminous satellite and a dark perturber model both pass this photometric test. [Four-band proofs](manifest.json) · [Published F814W model](https://arxiv.org/html/2506.07978v1#S4.SS3)

**Finite support removes the positive invisible mode in all 14 JWST band images.** Each observed footprint retains at least 0.4204 of the light from every supported native pixel, including the specified point spread function (PSF) allowance. All 28 aperture fluxes have finite upper bounds. One aperture has a strictly positive lower bound. All seven lenses admit zero colour contrast in the aperture measurements. For four lenses, explicit equal-colour scenes also fit every exposed, unmasked detector pixel in both bands. The other three individual-pixel tests remain unresolved. [Exact physical replay](admission.json)

## Jackpot position and image registration

The published substructure marker is **northeast** of the lens. In the F814W image the measured lens centre is `(x, y) = (67.40, 82.13)`, with zero-based pixel indices. Registering the marked F814W panel of Ballard et al. against the local F814W arc gives the marker at (51.20, 106.55). The normalized correlation is 0.991. The reflected solution gives 0.901. On the Hubble world coordinate system (WCS), the marker is at right ascension 146.736367° and declination +10.114952°. Its separation is 1.172 arcsec at position angle 33.76° east of north. The paper marks the location inferred by Vegetti et al. [Ballard et al., Figure 1](https://arxiv.org/html/2309.04535v2#S2.F1) · [Vegetti et al.](https://arxiv.org/abs/0910.0760) · [Registration measurements](registration.json)

A separate registration of the lensed-source panel in He et al. places their luminous model peak at (54.89, 109.82), or 1.215 arcsec at 24.50°. Its correlation is 0.780. The two transferred locations differ by 0.20 arcsec. These are measurements from published figures. The paper likelihoods and an absolute coordinate catalogue would give different astrometric information. The adopted F814W aperture centre, (53, 108), lies between the two marks at (146.736347°, +10.114968°). The circle contains 225 pixel centres. Its nominal radius is 1.25 kpc at the lens. A separate measurement samples the suggested northwest position. [He et al., Figure 1](https://arxiv.org/html/2506.07978v1#S4.F1) · [Aperture sensitivity](hst.json)

| Filter | Exposure (s) | PHOTFLAM | PHOTPLAM (Å) | PHOTFNU (Jy per e⁻/s) | Aperture centre (x, y) |
|---|---:|---:|---:|---:|---:|
| F336W | 5772 | 1.286257e-18 | 3354.574 | 4.76736e-07 | (58, 105) |
| F438W | 2520 | 6.766812e-19 | 4325.688 | 4.22863e-07 | (58, 105) |
| F814W | 2096 | 7.131342e-20 | 8045.192 | absent | (53, 108) |
| F160W | 2396.926 | 1.937533e-20 | 15369.176 | 1.52661e-07 | (54, 108) |

PHOTFLAM is the mean spectral flux density per unit wavelength corresponding to one electron per second. Its units are erg s⁻¹ cm⁻² Å⁻¹ per (e⁻ s⁻¹). PHOTPLAM is the pivot wavelength. PHOTFNU is an independent header keyword when present.

All four observations have a 150 × 150 science plane (SCI) and a positive weight plane (WHT). The science units are electrons per second. Every input uses the nonnegative square drizzle kernel. The common tangent-plane header has reference pixel (99155, −10408), reference sky coordinates (145.61797752809°, 10°), and nominal scale 0.040 arcsec per pixel. Column number increases approximately westward. Row number increases approximately northward. The 256 × 256 F814W archive cutout repeats the same science values, with offset (58, 53) and maximum absolute difference zero. The two cutouts therefore count as one exposure set. [FITS metadata and raw hashes](hst.json) · [STScI mosaic documentation](https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/acs/documentation/instrument-science-reports-isrs/_documents/isr2203.pdf)

The common header leaves a measurable registration error. Matching the published ultraviolet arc to F336W gives correlation 0.983. The marker moves by (+4.57, −2.80) pixels relative to F814W. The F336W-to-F438W arc shift is (+0.50, −0.27) pixels, with correlation 0.973. From F814W to F160W, the fitted central light peak moves by (+0.51, −0.44) pixels. The arc match gives (0.00, −0.59), with correlation 0.949. The aperture centres in the table include these registration corrections and integer rounding. The faint outer arcs use the same transformations. Their shapes supply no independent subpixel registration in all four bands. [Registration script](registration.py) · [Image measurements](hst.json)

![Four registered aperture locations on the Hubble science images and on the images after foreground subtraction.](jackpot.png)

## How much satellite light can the Hubble images admit?

Let F be satellite light inside the detector aperture, S the combined lensed light, and G the main-lens light. The observation measures F + S + G + sky + error. The bounds allow arbitrary nonnegative F and S in each band. They impose no satellite profile, stellar spectrum, lens mass map, or source regularization. A model with F = 0 can assign the same photons to S. This identity concerns the aperture data. A lens mapping that connects different images of the same source adds constraints.

| Filter | Free upper (µJy) | Free AB ≥ | Four-fit upper (µJy) | Four-fit AB ≥ | Matched rest pivot (nm) | Four-fit upper (10⁹ band solar luminosities) |
|---|---:|---:|---:|---:|---:|---:|
| F336W | 1.478 | 23.47 | 1.105 | 23.79 | 274.5 | 7.584 |
| F438W | 3.381 | 22.57 | 2.249 | 23.02 | 354.0 | 2.337 |
| F814W | 13.485 | 21.07 | 7.261 | 21.74 | 658.4 | 1.463 |
| F160W | 22.581 | 20.51 | 10.013 | 21.39 | 1257.7 | 1.950 |

The intervals start at zero. Upper flux bounds in the table round upward. A flux ceiling gives a lower bound on AB magnitude, which rounds downward. Zero flux has no finite AB magnitude. The flux is the light **received inside the aperture after optical blurring**. Conversion to an intrinsic aperture or total galaxy luminosity requires a PSF and the fraction of light outside the aperture. [F814W upper certificate](certificates/jackpot_F814W_host_union_upper.certificate.json) · [F160W upper certificate](certificates/jackpot_F160W_host_union_upper.certificate.json)

![Four Hubble aperture flux intervals with free foreground light and with the four fitted foreground models. Diamonds show one test spectrum.](flux_limits.png)

The free-foreground model allows any nonnegative main-lens light. Its only foreground-related restriction is a lower bound of −σ on the constant sky per pixel. The second model fits four foreground classes separately in each band. The first class uses circular Gaussians. The second uses elliptical Gaussians with several sizes, axis ratios and position angles. The third adds angular modes m = 3 and 4. The fourth also adds m = 1 to allow lopsided light. Each modulated Gaussian remains nonnegative. The Gaussian widths span 0.07 to 3.2 arcsec. The harmonic amplitude in each modulated basis function is 0.35. A nonnegative weighted sum sets the actual amplitude. These are detector-plane foreground profiles. [Fitted Gaussian and harmonic coefficients](foreground.json)

The fits omit both ring regions and 14 control apertures. For each class, the maximum absolute error in the withheld apertures sets an allowance on the predicted foreground plus sky in the target. The released bound covers the interval from the lowest permitted prediction to the highest across all four classes. This step assumes the held-out errors also cover the target. The free-foreground result gives the limit without this assumption. At 0.22 arcsec aperture radius, the m = 1, 3, 4 fit gives F814W residuals of 0.722 and 1.159 µJy at the two published marks. The corresponding F160W values are 1.239 and 1.905 µJy. Residual light includes the arc. [Fits, validation errors and aperture measurements](hst.json)

The table gives residual flux in µJy after subtracting each fitted foreground from the same target aperture.

| Foreground fit | F336W | F438W | F814W | F160W |
|---|---:|---:|---:|---:|
| Circular | 0.039 | 0.133 | 1.317 | 1.853 |
| Elliptical | 0.041 | 0.142 | 1.384 | 2.032 |
| Elliptical with m = 3, 4 | 0.047 | 0.187 | 1.369 | 2.336 |
| Elliptical with m = 1, 3, 4 | 0.041 | 0.262 | 1.785 | 3.041 |

The certificate represents the measured count rate in units of one millionth of an electron per second. Each input pixel gets an outward rounding allowance. The aperture error limit is N(6σ + one micro-unit), with N = 225. The scale σ is the larger of the outer-field half-range from the 16th to 84th percentile and the shot-noise estimate from the brightest target pixel and the header exposure time. The four values are 0.001477, 0.003081, 0.013423 and 0.017500 electrons per second per pixel, in table order. This deliberately permits coherent noise across the entire aperture. The weight plane verifies coverage. The cutouts supply no full noise covariance. These are deterministic bounds conditional on the stated error limits. [Independent FITS admission](admit.py)

### Luminosity and the published satellite

The flux calibration uses the science-header PHOTFLAM and PHOTPLAM. In µJy per electron per second, the conversion is PHOTFLAM × PHOTPLAM² × 10²⁹ / (2.99792458 × 10¹⁸), with wavelength in ångströms. The reported solar luminosity refers to each observed filter shifted to the lens rest frame at z = 0.222. The scale uses the solar flux integrated through that shifted filter, weighted by throughput times dλ/λ for flux density per unit frequency. It uses the 1136.8 Mpc luminosity distance adopted by He et al. A separate standard-library calculation encloses every term of the throughput integral with rational numbers. It produces exact rational upper bounds in µJy and matched-band solar luminosities for all six foreground cases. The AB magnitude follows from −2.5 log₁₀ of the exact flux ratio to 3631 Jy. The published decimal AB limits round downward. [Exact calibrated limits](calibrated_bounds.json) · [Independent photometric conversion](calibrated.py)

The matched-band construction requires no assumed spectral shape for the satellite. The solar spectrum, throughput curves, distance and header calibration set the physical conversion accuracy. The ultraviolet curves use the UVIS2 reference response. [STScI photometric calibration](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/photometric-calibration) · [CALSPEC solar reference](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec) · [Filter curves and conversions](colours.json)

He et al. infer a **total** luminosity near 2.5 × 10⁸ solar luminosities and a half-light radius of 0.77 kpc from F814W. They give no measured four-band satellite spectrum. Digitizing the convolved satellite panel of their Figure 1 gives about 0.63–0.67 µJy inside our F814W aperture, assuming the displayed surface brightness is a count rate per original 0.05 arcsec pixel. This range measures printed colour quantization. Registration and photometric uncertainties are additional. It is an approximate model comparison. The admitted F814W upper limit exceeds the plotted prediction by about a factor of eleven. Minor’s 2.2–3.4 × 10⁹ solar masses is a **projected mass within 1 kpc** under his dark-subhalo model. The photometric analysis measures no dynamical or lensing mass. [He et al.](https://arxiv.org/html/2506.07978v1) · [Minor](https://arxiv.org/abs/2408.11090) · [Figure measurement](diagnostics.json)

A separate four-band test normalizes an example spectrum to 2.5 × 10⁸ solar V-band luminosities. A rest-frame spectrum with fν proportional to λ¹·⁵ predicts total fluxes of 0.364, 0.533, 1.351 and 3.573 µJy. Taking half of each total in the aperture gives the rounded test fluxes 0.182, 0.267, 0.676 and 1.786 µJy. Each has an exact feasible witness. The aperture fraction and spectral slope apply only to this comparison. A flat fν spectrum at the same V luminosity gives 1.033 µJy total in each band. Four further witnesses set the satellite flux to zero. Thus a bright infrared residual alone cannot select a satellite model. [F814W red example](certificates/jackpot_F814W_host_union_red_feasible.certificate.json) · [F814W zero-light example](certificates/jackpot_F814W_host_union_dark_feasible.certificate.json)

### Inner and outer ring colours

The inner annulus spans 1.20–1.65 arcsec. The outer annulus spans 1.88–2.25 arcsec. Their spectroscopic source redshifts are 0.609 and 2.035. All bands receive an additional Gaussian blur of standard deviation 0.12 arcsec before the annular comparison. The native instrumental PSFs still differ. The table lists ranges across the four foreground fits. These are spatially selected colours with residual foreground and arc overlap. [Spectroscopic outer-ring redshift](https://arxiv.org/abs/2104.12790) · [Sector measurements](hst.json)

| Colour in AB magnitudes | Inner annulus | Outer annulus |
|---|---:|---:|
| F336W − F438W | 0.219 to 0.228 | 0.408 to 0.600 |
| F438W − F814W | 1.197 to 1.252 | −1.334 to −0.264 |
| F814W − F160W | 0.145 to 0.176 | 0.428 to 1.095 for three fits |

The lopsided foreground fit gives outer-annulus F160W flux of −0.158 µJy after subtraction. Its F814W − F160W colour is undefined. A second test fits the target with nonnegative combinations of four-band spectra from ring sectors. It omits the 120° region around the target and uses only sectors with positive flux in all bands. Adding the example red spectrum gives fitted F814W satellite amplitudes of 0.101, 0, 0 and 0.622 µJy across the four foreground classes. The last fit reduces the four-band residual norm from 0.657 to 0.504 µJy. These diagnostics show different mean ring colours and a strong dependence on the foreground model. The data provide no source-prior-free lower bound above zero for a satellite at the lens redshift. [Colour fits and template counts](colours.json)

## Finite support and the signed JWST point spread functions

Let Ω be the exposed rectangular footprint. Set incident light outside Ω to zero. For a nonnegative native sky X and normalized signed kernel K, define c(j) = Σᵢ∈Ω K(i − j). Summing the detector signal gives the exact identity

```text
sum_detector (K * X) = sum_j c(j) X(j) >= c_min sum_j X(j).
```

If c_min > 0, every nonzero nonnegative sky gives a positive detector sum. The truncated exponential from Track 2 therefore fails at the boundary. The same inequality excludes every other nonnegative invisible mode on this footprint. It bounds total incident flux by the upper permitted detector sum divided by c_min. Summing a finite signed kernel over a cropped detector does not guarantee c_min > 0 in general. This release checks the sign on every supported native cell for every PSF. An independently justified total-flux cap would also give finite aperture ceilings. It would still allow equal-colour galaxies. [Original obstruction theorem](../jwst_lensing/REPORT.md) · [Exact retained fractions](admission.json)

Write the measured kernel as K₊ − K₋ after normalization to unit sum. Set η = ΣK₋ and P = K₊ / (1 + η). The total variation distance, one half the sum of absolute coefficient differences, between K and P is η. The measured values range from 0.0000141 to 0.000945. The exact dual calculation rounds P into a normalized integer kernel and adds an outward allowance for this rounding. It covers normalized kernels in this total variation ball on the native PSF stencil, including both the signed kernel and P. For a detector weight function w, the response error is bounded by the total variation radius times the range of w on the stencil. The code applies this inequality to each rectangular weight before combining the weights. The actual optical PSF lying in this ball is an explicit systematic assumption. The negative wings alone cannot measure that uncertainty. [Kernel decomposition and dual weights](jwst.json)

The discovery arrays have nominal shapes 419 × 419 at 0.03 arcsec per pixel and 209 × 209 at 0.06 arcsec per pixel. The files named `psf_71x71.fits` contain kernels of side 71, 73 or 75. Extra-galaxy pixels can receive positive light in the field sum. The last lens has 30,500 unexposed F150W pixels and 7,801 unexposed F277W pixels. Its support assumption sets exterior light to zero outside rows [28,419) and columns [48,419) in F150W, and rows [14,209) and columns [25,209) in F277W. Keeping the entire nominal F150W array as sky instead gives 5,920 columns with zero summed response and 20 with negative summed response. The minimum is −5.46 × 10⁻⁸. Some exterior cells cannot illuminate any detector pixel. Quiet outer sky constrains a pedestal but cannot establish zero exterior galaxy light. [Full-array boundary check](diagnostics.json)

![The robust minimum retained fraction for each of the seven lenses in each JWST band.](retained_flux.png)

### Pre-PSF fluxes and colour contrast

Seven of the 17 M25 systems have catalogue maximum source signal-to-noise ratios of at least ten in both bands. For each system, A and B are squares about the two most widely separated catalogue positions. Their half-width is 0.18 arcsec on the common 0.015 arcsec grid. The dual upper bound includes each native cell that can overlap the square between the nominal and fitted registration. The lower bound uses only cells fully inside for every admitted shift. It also excludes flagged extra galaxies from the lower target. The foreground permits any nonnegative distribution symmetric about the native catalogue centre. The verifier checks each pair of reflected cells and bounds the foreground contribution to a lower dual by zero. An asymmetric foreground would need a separate allowance. [Positions and measurements](jwst.json) · [COWLS data paper](https://doi.org/10.1093/mnras/staf1253)

| Lens | F150W A upper | F150W B upper | F277W A upper | F277W B upper | A/B in both bands, aperture witness |
|---|---:|---:|---:|---:|---:|
| COSJ095920+015851 | 34.60 | 120.71 | 75.79 | 300.76 | 1/3 |
| COSJ095921+020638 | 39.44 | 33.91 | 88.97 | 66.21 | 1 |
| COSJ095953+023319 | 33.92 | 86.93 | 74.06 | 133.05 | 1 |
| COSJ100018+022138 | 26.03 | 20.15 | 71.44 | 51.51 | 1 |
| COSJ100025+015245 | 16.79 | 15.82 | 44.70 | 39.36 | 1 |
| COSJ100028+021928 | 124.09 | 46.15 | 196.40 | 74.89 | 2 |
| COSJ100119+014849 | 5.63 | 6.15 | 4.78 | 5.18 | 1 |

Fluxes use native surface-brightness samples integrated in units of a 0.06 arcsec reference pixel. F150W native sums therefore carry an area factor of 1/4. The discovery headers supply no absolute band calibration. Each upper endpoint rounds upward. All lower endpoints are zero except **F277W aperture A of COSJ095953+023319**, with the exact bound 412007176471 / 10¹¹ = **4.12007176471**. The unknown constant calibration in each band cancels from the aperture colour difference. [Positive lower certificate](certificates/COSJ095953+023319_F277W_A_lower.certificate.json) · [Model for that certificate](certificates/COSJ095953+023319_F277W_A_lower.model.json)

The measurement bank contains 29 rectangular sums in F150W and 25 in F277W per lens. Each band has a bounded constant sky. Its centre is the median of 5 × 5 patch means at 4.0–5.7 arcsec. The half-width is three robust standard deviations of these means. The 345–2,061 accepted patches per band exclude flagged unrelated objects. Across the sample, sky centres span −0.001564 to +0.010269 native units and half-widths span 0.005536 to 0.029700. These measurements quantify the outer sky on the detector. [Sky measurements](jwst.json)

For a rectangular sum, the statistical radius is 4.5 × 3 × the square root of the summed pixel variances, rounded outward. Each pixel scale is at least its catalogue noise and the robust outer-field scatter. This event assumes Gaussian marginal sums and a largest noise-correlation eigenvalue of at most nine after scaling by the adopted pixel errors. The measured 5 × 5 sky values range from 0.3 to 6.4 for the largest eigenvalue. These local measurements do not establish the bound on larger scales. A separate calculation allows arbitrary positive correlation with the same marginal errors. In that calculation the one positive lower witness loses its margin. All finite upper witnesses retain finite errors. [Noise sensitivity](diagnostics.json)

For detector-sum weights wᵢ, let dᵢ be the sky-centred sum, nᵢ its pixel count, rᵢ its error radius, and ρ the sky half-width. Once the response summed back onto every source and foreground pixel meets the required inequality, the lower margin is

```text
sum(w_i d_i) − sum(|w_i| r_i) − rho |sum(w_i n_i)|.
```

For an upper bound the objective is minus the aperture flux. The code searches for weights numerically. The verifier checks integer weights over the complete footprint and includes the PSF error before it admits a claim. The summed-field weight corrects any small violation left by rounding the proposed weights. [Dual search](finite_field.py) · [Independent proof checks](admit.py)

An exact four-flux contrast would require L₁A L₂B > U₂A U₁B or the opposite orientation. Each of the seven aperture data sets instead admits positive A and B fluxes with the same A/B ratio in both bands. This makes the minimum absolute colour difference **exactly 0 magnitudes for this measurement bank**. The witnesses retain a positive central foreground profile and a fitted sky within the allowed interval. Other emission can vary independently on the image plane. Requiring all arc pixels to share a physical source through a particular lens map would restrict this class. Separate integer checks cover the measured signed PSF and the normalized positive PSF. The conservative test value is p = 1 for each of the seven equal-colour hypotheses. Holm’s procedure at family level 0.05 rejects none. The Gaussian union bound on the 378 rectangular measurements alone is 0.00257, conditional on the noise and sky assumptions. [Equal-colour witnesses](equal_colour.json) · [Example zero-contrast certificate](certificates/COSJ095953+023319_F277W_equal_signed.certificate.json)

### Independent test using individual pixels

Sparse equal-colour witnesses establish feasibility for the aperture sums. They leave many individual pixels poorly fitted. A second fit therefore uses a nonnegative image on the full exposed field, one constant sky, the central foreground, and a common A/B ratio. This test uses nominal registration and uniform light within each native pixel. The known fractional overlap with each common-sky aperture enters as an exact rational number. The individual-pixel allowance is six adopted marginal standard deviations. The original rectangle constraints remain in force.

| Lens | A/B in both bands | Checked pixels F150W / F277W | Largest pixel error / allowance | Largest rectangle error / allowance |
|---|---:|---:|---:|---:|
| COSJ095920+015851 | 1/4 | 166,152 / 41,365 | 0.792 | 0.875 |
| COSJ100018+022138 | 1 | 148,939 / 37,033 | 0.830 | 0.956 |
| COSJ100025+015245 | 1 | 148,091 / 36,794 | 0.558 | 0.505 |
| COSJ100119+014849 | 1 | 131,025 / 32,418 | 0.820 | 0.214 |

For the four successful lenses, the verifier reads the compressed integer sky and calculates the complete native convolution from the original FITS samples. It checks every exposed, unmasked pixel and every detector rectangle for both PSFs. It uses integer polynomial multiplication by rows. No floating-point Fourier transform enters this verification. A one-scale feasible certificate retains the largest normalized pixel residual and the largest normalized rectangle residual. Physical admission independently checks all discarded inequalities and fixes that scale to one. The same image works for both tested PSF endpoints. The four systems supply 741,817 distinct unmasked band pixels. The largest verified pixel residual uses 0.830 of its allowance or less. The largest rectangular residual uses 0.956 or less. Across all seven surveyed systems, the Gaussian union bound for the pixel and rectangle events together is 0.00513 or less. This calculation treats the selected measurements, noise scales and sky intervals as given. [Dense input scenes and hashes](dense.json) · [Independent pixel verifier](dense_admission.py) · [Example full-pixel certificate](certificates/COSJ100018+022138_F277W_pixels_signed.certificate.json)

For COSJ095921+020638, COSJ095953+023319 and COSJ100028+021928, the dense equal-colour search leaves at least one pixel beyond its allowance. Fits with freely varying aperture ratios also leave pixel residuals for these systems. A failed fit supplies neither a colour detection nor an infeasibility proof. The seven-lens result therefore rules out a requirement for positive contrast in the aperture measurements. The stronger pixel result applies to the four named systems and the stated errors. Neither result determines the true intrinsic colour of any galaxy. [All dense searches, including unsuccessful fits](pixel_check.json)

## Verification and reproduction

The release contains **158 model and certificate pairs**. The Hubble set contains 44 pairs. The JWST set contains 70 flux bounds, 28 equal-colour witnesses for aperture sums, and 16 full-pixel witnesses. Each certificate contains the SHA-256 digest of its model. The parity runs rejected all 688 negative-control mutations. The independent admission checks use the original FITS products, native masks, catalogue positions and fitted registration. They rebuild the integer models and verify the inequalities. For fitted Hubble foregrounds, admission evaluates the released template coefficients and recomputes the withheld errors. Scientific assumptions about the foreground, the exterior field, and noise remain explicit. [Manifest with all model and certificate paths](manifest.json) · [Independent results](admission.json) · [Python and JavaScript parity results](parity.json)

Run the following commands from this experiment directory. The admission and photometric scripts use only the Python standard library. The parity script invokes the installed Starcream executable on each pair and runs its JavaScript negative controls. The optional figure-registration script retrieves the published figures. The primary FITS measurements and the physical verifier use local files.

```sh
export PYTHONDONTWRITEBYTECODE=1
/Users/devg/.venvs/astro/bin/python3 -B -S admit.py
/Users/devg/.venvs/astro/bin/python3 -B -S calibrated.py
/Users/devg/.venvs/astro/bin/python3 -B parity.py
```

For production, use the same astronomy Python and set the module path shown below.

```sh
export PYTHONPATH='/Users/devg/.t3/userdata/providers/antigravity/7be9b928ae8cba283f02640839db79b9ad29c4740201527659e873129d9e1991/antigravity-acp/brain/e64b29d4-e89a-477f-b5c2-feaf89489d6b/scratch/astra_v14/deps:/Users/devg/Documents/Starcream'
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
```

The production scripts run in the following order. Run `registration.py`, `jackpot.py`, and `spectra.py` for Hubble. Run `finite_field.py`, `equal_colour.py`, and `pixel_check.py` for JWST. Run `publish.py` before verification. The two additional scripts `diagnostics.py` and `figures.py` reproduce the supporting measurements and plots. The JWST input list contains only the F150W and F277W discovery products and catalogue metadata.
