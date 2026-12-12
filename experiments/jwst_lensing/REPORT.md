# JWST strong-lensing inference on the COWLS M25 sample

**Eight closed mass-model rectangles are excluded for COSJ100018+022138. Three individual mass models admit explicit nonnegative sources.** The images come from the James Webb Space Telescope observations of the COSMOS-Web Lens Survey (COWLS). The exclusions lie near three times the published mass scale. They test a specified source basis, foreground basis and error model on 140 F277W detector pixels. The published mass scale remains compatible with the tested pixels.

**None of the seven lenses yields a positive pre-PSF colour contrast.** All 14 signed point-spread functions (PSFs) admit a positive image that contributes exactly zero to every fitted detector pixel. This makes both aperture upper bounds unavailable under the stated model. An independent verifier checks the sign evidence for each PSF. Both sealed F410M counterimages remained unopened.

## F277W mass slice

The scan covers 0.34 ≤ b ≤ 1.23025 arcsec and −0.23 ≤ γ₁ ≤ −0.13. The 10 × 10 partition uses narrow tiles near the exclusion wing found during exploratory F277W fits. Eight tiles have a continuous exclusion proof. The other 92 have no whole-tile verdict. The three feasible points lie inside these latter tiles. Their certificates apply only at the stated coordinates. [Tile map and proof links](mass_slice.json)

| Mass interval (b), arcsec | Shear interval γ₁ | Exact positive margin in native units |
|---|---|---:|
| [1.17975, 1.18025] | [−0.1800, −0.1785] | 0.020322111 |
| [1.17975, 1.18025] | [−0.1785, −0.1775] | 0.023184093 |
| [1.17975, 1.18025] | [−0.1775, −0.1750] | 0.010186612 |
| [1.19975, 1.20025] | [−0.1800, −0.1785] | 0.020587666 |
| [1.19975, 1.20025] | [−0.1785, −0.1775] | 0.023784518 |
| [1.19975, 1.20025] | [−0.1775, −0.1750] | 0.009532102 |
| [1.22975, 1.23025] | [−0.1800, −0.1785] | 0.015838366 |
| [1.22975, 1.23025] | [−0.1785, −0.1775] | 0.020811426 |

The total excluded area is 0.00000625 in arcsec times dimensionless shear. The search found a ninth candidate. Its margin failed after admission applied the final error budget. The released map leaves that tile Amber.

![F277W scan and three magnified windows. Red areas have whole-tile proofs. Green points have feasible sources.](mass_slice.png)

| Feasible mass scale (b), arcsec | γ₁ | Positive source coefficients | Positive foreground coefficients | Sky pedestal |
|---:|---:|---:|---:|---:|
| 0.385 | −0.171 | 10 | 3 | +0.015 |
| 0.400 | −0.182 | 11 | 3 | −0.015 |
| 0.4035608056006097 | −0.1777856049171243 | 12 | 2 | −0.015 |

Each exhibited solution uses less than 0.958 of every admitted pixel and filter radius, including numerical error. The search selected witnesses with pedestals in [−0.015, +0.015]. The exclusion proof permits any real pedestal. A cap of 32 on the sum of fitted amplitudes bounds numerical error for the three exhibited solutions. The exclusions impose no amplitude cap. [Mass and peak proof pairs](release.json)

### Physical assumptions and error budget

The model uses the specified softened singular isothermal ellipsoid and external shear. The F115W maximum-likelihood file gives (cᵧ, cₓ, e₀, e₁) = (−0.029, 0.080, 0.128, −0.253) at its printed precision. The F277W fit supplies b, γ₁, γ₂ = 0.02095511620674982 and the detector-grid offset (−0.0320002439118, −0.01593327260276) arcsec. Raw FITS row number increases with sky y in this implementation. The model subtracts the grid offset before tracing detector rays. The position check uses the catalogue reference frame. The catalogue summary radius of 0.3832509558574795 arcsec is a different input.

The source has 24 × 24 bilinear nodes from −0.6 to +0.6 arcsec on each axis. Edge hats taper to zero one node spacing beyond the last node. The detector model uses four source rays per native pixel. Thirteen nonnegative Gaussian profiles model foreground light. Their widths are log-spaced from 0.02 to 6 arcsec. Each native pixel uses 25 foreground samples. The fixed foreground centre, axis ratio and angle were fitted to the catalogue foreground image. The comparison uses the complete signed 71 × 71 PSF, normalized once. It retains all 349 negative samples. The observation mask selects an annulus and outer controls by geometry. It excludes pixels with invalid data, zero noise or an extra-galaxy mask.

The error event constrains 140 pixels and eight fixed pixel differences simultaneously. The calibration uses 676 nonoverlapping 5 × 5 sky stamps outside 3.5 arcsec. A guard ring removes bright fields. The calculation adds the supplied local noise variance to the empirical sky variance. Each difference uses its measured sky variance, including the covariance between its two pixels. This keeps the native noise floor of approximately 0.02 in the allowance. The final multipliers are 4.35 for pixels and 3.30 for differences. The nominal Gaussian family error is 0.01, split 0.002 and 0.008. Coverage depends on the variance model and on the blank sky representing the science region. [Frozen filter geometry](bank.json)

The systematic allowance per detector pixel is 0.08 native units plus one tenth of its largest axial one-pixel data difference. The maximum difference between the fitted Gaussian foreground and the catalogue foreground template was 0.07720 on active pixels and 0.03547 on outer controls. A 0.10-pixel axial shift of the fitted foreground changed its convolved value by up to 0.06986. These measurements motivate a conditional allowance. They do not establish a physical bound on all foreground or PSF errors. Absolute flux calibration is unavailable in the discovery headers.

For the middle rectangle at b = 1.20, the projected data give 0.248757930. The statistical support bound is 0.093099210. The systematic allowance is 0.131874201. Subtracting both and the numerical allowance of 0.000000001 gives 0.023784518. Each certificate contains the detector weights and their decomposition into pixel and filter weights. [Representative certificate](red_7_5.certificate.json)

### Continuous proof and astrometry

The mass and shear enter each ray position affinely. The verifier encloses the binary64 ray coefficients with integers before it applies the box endpoints. It bounds both one-dimensional hats and multiplies their nonnegative intervals. A positive adjoint ray weight selects the upper endpoint. A negative weight selects the lower endpoint. The verifier sums the signed FITS samples as exact binary fractions and divides by their exact sum. It also checks the free-sky equality. A nonnegative slack variable admits the one-sided bound into the standard linear kernel. The claim covers every real parameter pair in each closed box for the declared detector quadrature.

**The 0.03-arcsec point-image gate fails for the catalogue parameters.** The four reference positions trace to four different source positions. Even after allowing a ±0.03-arcsec square around each image, source x for C is above 0.05968 arcsec. Source x for D is below 0.02073 arcsec. The intervals are disjoint. A common source translation from changing the shear origin preserves their separation. One four-distinct-image fit gave A/B/C/D offsets of 0.297, 0.313, 0.246 and 0.192 arcsec. The interval test is independent of that fit. The catalogue supplies an extended, pixelized source model and no common point-source coordinate for these four marks. The data do not establish why each mark differs.

At five asymmetric positions, the upstream shear calculation agreed within 4.17 × 10⁻¹⁷ arcsec after aligning shear origins. The maximum total difference from the upstream zero-core model was 4.22 × 10⁻⁸ arcsec with the specified 0.0001-arcsec softening. The comparison executed the pinned PyAutoGalaxy and PyAutoArray numerical routines without their container decorators. The largest entrywise difference between the independent scalar forward matrix and the producer matrix was 5.19 × 10⁻¹⁰ native response or less. [Coordinate and matrix checks](diagnostics.json) · [Upstream isothermal profile](https://raw.githubusercontent.com/Jammy2211/PyAutoGalaxy/2025.5.10.1/autogalaxy/profiles/mass/total/isothermal.py) · [Upstream external shear](https://raw.githubusercontent.com/Jammy2211/PyAutoGalaxy/2025.5.10.1/autogalaxy/profiles/mass/sheets/external_shear.py)

### Image-plane peak brightness

At the catalogue point, the exact lower bound is **P* ≥ 77048922/449569861 ≈ 0.1713836462** in native F277W surface-brightness units. The numerator is the safe data margin. The denominator is an upper bound on the positive detector response in the same integer scale. The source region is the broad square [−6, +6] arcsec on each axis. It contains the image of every contributing detector tile under the lens map. The adjoint vanishes outside the padded support. This proof uses the image plane and permits arbitrary nonnegative source brightness on the region. It gives no location for the peak inside the square.

The mass-sheet transform rescales both the source grid and its support. Rebuilding the full convolved source operator gave a Frobenius norm of 3.21 × 10⁻¹⁵ for F′ − F at scale 0.73 and 6.41 × 10⁻¹⁵ at scale 1.37. In a separate numerical check, a source empty within 0.08 arcsec needed about 2.08983 times the nominal statistical radii. That check used the bilinear basis and omitted systematic allowances. It carries no released exclusion claim. [Peak proof](peak.certificate.json)

## Seven-lens colour survey

The screen used the catalogue maximum lensed-source signal-to-noise ratio in both bands. Seven of 17 entries passed the threshold of 10. The flux calculation uses detector geometry and foreground light. It requires no lens mass model. The catalogue signal-to-noise selection itself comes from fitted source models. [Survey table, native operators and calibration measurements](m25_color_survey.json)

| Lens | Positions | F150W / F277W signal-to-noise | F150W / F277W sky stamps | Certified contrast |
|---|---:|---:|---:|---|
| COSJ095920+015851 | 2 | 11.27 / 41.55 | 3202 / 766 | UNCONSTRAINED |
| COSJ095921+020638 | 4 | 21.35 / 16.39 | 2828 / 649 | UNCONSTRAINED |
| COSJ095953+023319 | 3 | 18.34 / 42.68 | 2696 / 603 | UNCONSTRAINED |
| COSJ100018+022138 | 4 | 20.16 / 30.05 | 2845 / 676 | UNCONSTRAINED |
| COSJ100025+015245 | 3 | 11.82 / 28.58 | 2727 / 615 | UNCONSTRAINED |
| COSJ100028+021928 | 2 | 10.62 / 43.73 | 2584 / 551 | UNCONSTRAINED |
| COSJ100119+014849 | 3 | 16.66 / 85.77 | 2191 / 460 | UNCONSTRAINED |

Each lens uses two disjoint squares at the most widely separated catalogue positions. Their edges lie on the 0.015-arcsec grid. The nominal one-dimensional overlap is exactly (1/4, 1/2, 1/4). Native pixel footprints bound the response pointwise, including partial overlaps and shifts between nominal and fitted registration. The operators retain the full signed PSF and its measured centroid. For the quad, the F150W kernel is 75 × 75, contains 311 negative samples and has a 0.1140-pixel row offset. COSJ100119+014849 has 30,500 zero-noise pixels in F150W and 7,801 in F277W. Both masks exclude them.

The bounded sky pedestal uses the median stamp mean plus or minus three stamp-mean standard deviations. Each band's lower-bound search includes foreground controls and 13 nonnegative Gaussian templates. It constrains the joint foreground response to be nonpositive. This gives a foreground dual allowance of zero for a valid witness, with arbitrary nonnegative template amplitudes. Detector weights are constant inside selected groups of up to 4 × 4 native pixels. Each group's allowance uses the measured 5 × 5 sky covariance and the individual pixel limits. The exact sign obstruction below applies even if weights on every observed pixel vary independently.

### Why neither aperture has a finite upper bound

Let pᵢⱼ be the native signed PSF. For each of the 14 files the verifier finds an integer direction (u, v) with a unique negative sample at the largest exponent M = ui + vj. Define the finite sum

```text
P(t) = sum p[i,j] t^(u i + v j),  t > 0.
```

The measured PSF sum gives P(1) > 0. At a sufficiently large integer T, divide the sum by Tᴹ. The negative leading coefficient remains. The absolute contribution of all other coefficients is at most their absolute sum divided by T. The released pair proves opposite signs at 1 and T using exact integers. Continuity gives a positive root t₀.

A native image with brightness I[k,l] = t₀^(−uk−vl) is positive everywhere. Its detector convolution equals I[k,l] P(t₀) = 0. The same construction works on the common grid. Use the native-to-fine pixel ratio in the exponent. Translating a native footprint by one pixel then multiplies its integral by exactly the required factor. A fractional registration shift changes only a common factor. The finite cutout needs free incident light across the full PSF padding.

Adding any positive multiple of this image to a feasible sky preserves every detector value, foreground coefficient and pedestal. It increases flux in each nonempty aperture without limit. Thus the upper dual required by the four-flux theorem cannot exist. This result is independent of calibration and measurement noise. The kernel pairs certify the sign brackets. The convolution identity supplies the unboundedness result conditional on a feasible sky. [Fourteen physically admitted PSF proof pairs](color_release.json)

The lower-bound search returned zero in 27 of 28 calls. One F150W search for COSJ095920+015851 was numerically inconclusive. Nonnegativity gives an exact lower bound of zero in that case. The independently proved upper-bound obstruction applies to all 28 aperture and band combinations. Both aperture orientations fail for all seven lenses. The Holm procedure used a family threshold of 0.05. In the absence of a positive contrast test, each lens receives the conservative value p = 1, which remains 1 after adjustment. The survey records a null magnitude field and the status `UNCONSTRAINED`. It makes no measurement of the galaxies' intrinsic colour differences.

## Verification and publication assessment

The release contains 26 model/certificate pairs. Independent standard-library scripts verify the raw SHA-256 hashes, rebuild the integer models and check every released inequality. The locked reference kernel also accepted all 26 pairs. Eleven malformed-input checks passed. The mass verifier took 14.37 s for 12 pairs, including initialization and hashing. The colour verifier took 0.174 s for 14 pairs. Measured warm kernel medians were 0.76–0.77 ms for mass boxes, 66.5–93.8 ms for feasible points, 0.076 ms for the peak and 0.012–0.038 ms for PSF brackets. [Mass timings](replay_timings.json) · [Colour timings](color_replay_timings.json) · [Independent kernel audit](audit.json)

Run these commands from this directory with standard Python. The last command also requires the locked reference verifier in its original project location.

```sh
python3 -B admit_and_verify_lensing.py
python3 -B admit_color_obstructions.py
python3 -B audit_release.py
```

For production, run `search_slice.py`, `release_proofs.py` and `summarize_slice.py` in that order with the specified astronomy environment. Run `color_obstructions.py` before `color_survey.py`. The optional upstream and interval checks in `diagnostics.py` also use the supplied `mpmath` dependency path.

**Publication assessment.** The mass boxes and peak bound support a reproducible methods example. The narrow exclusion wing, sparse observation mask, restricted foreground basis and failed astrometric gate limit the astrophysical interpretation. The sky variance and systematic allowance also need independent validation before assigning observational coverage. The colour survey supports a methods result about these signed operators and unbounded nonnegative incident light. The formal positive image can require an extreme dynamic range. A physical flux bound, boundary information or a validated optical response would change the admissible model. These data and assumptions establish neither an intrinsic colour gradient nor a new lens mass measurement. [COWLS data study](https://doi.org/10.1093/mnras/staf1253)

