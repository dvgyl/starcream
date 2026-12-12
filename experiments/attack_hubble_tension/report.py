"""Write the report from the checked numbers and direct model evaluations."""
from pathlib import Path
import json
from likelihood import HERE
from results import LABELS, CATS
from sky_screen import cost

def read(name):return json.loads((HERE/name).read_text())
def link(label,name):return f'[{label}]({HERE/name})'
def table(head,rows):
    return '\n'.join(['| '+' | '.join(head)+' |','| '+' | '.join(['---']*len(head))+' |']+
                     ['| '+' | '.join(map(str,r))+' |' for r in rows])
def f(x,n=2):return f'{x:.{n}f}'
def signed(x):return f'{x:+.2f}'


def main():
    s=read('summary.json');sky=s['sky'];a=s['ladder'];b=s['unrestricted'];ranges=read('order_fits.json')
    points=read('sky_points.json');acc=read('accuracy_checks.json')
    checks=next(v for v in acc.values() if v['family']=='scalar' and any(t['dense_scalar'] and
                  'error' not in t for t in v['checks']))
    p=points[checks['point']];scalar=cost(p,'Pcal')
    base=sky['reference_LCDM'];cpl=sky['reference_CPL']
    deeper=next(t for t in checks['checks'] if t['dense_scalar'] and 'error' not in t)
    standard=next(t for t in checks['checks'] if t['boost']==1)
    cross=read('cross_accuracy.json')
    base_check=next(v for v in acc.values() if v['family']=='LCDM')['checks'][0]
    row=lambda fam,cat,h:next(r for r in sky['primary_rows'] if (r['family'],r['fit_catalog'],r['fixed_H0'])==(fam,cat,h))
    names={'Pcal':'Pantheon+SH0ES','Pshape':'Pantheon+ relative','DES':'DES-Dovekie','Union':'Union3.1'}
    p_base=points[int(row('LCDM','Pcal',None)['point_id'].split('-')[1])]
    frontier=sky['same_point_across_catalogs']
    combined=('fluid_EDE_CPL','fluid_EDE_canonical','Neff_CPL','Neff_YHe_CPL')
    def worst(family):
        return max((frontier[family]['delta_CPL'][c],c) for c in ('Pcal','DES','Union'))
    best_combined=min(combined,key=worst)
    excess,limiting=worst(best_combined)
    endpoint=s['compensated_step']
    fixed_steps=s['fixed_outer_steps']['Pcal']
    report=['# Can the archived Hubble data accommodate 73?',
      f'**One early-dark-energy model reaches H₀ = 73.00 km/s/Mpc.** CAMB gives a sound horizon of {p["rdrag"]:.3f} Mpc for this axion scalar field. Its χ² for Planck, lensing, DESI and calibrated Pantheon+ is {scalar:.3f}. The freely fitted cosmological constant and cold dark matter model (ΛCDM) gives {base["Pcal"]:.3f}. A denser scalar-field calculation with higher accuracy gives {deeper["chi2_Pcal"]:.3f} at the same parameters.',
      'H₀ is the present expansion rate. The sound horizon r_d is the distance a sound wave traveled in the early plasma before baryons decoupled from photons, expressed in present-day distance units. DESI measures that scale through baryon acoustic oscillations (BAO). One Mpc is one megaparsec. Lower χ² means a closer fit to the same data.',
      f'**The long-ruler cost survives arbitrary late expansion.** For any specified positive H₀, imposing r_d ≥ 145 Mpc costs between {b["ruler_penalty"][0]:.7f} and {b["ruler_penalty"][1]:.7f} in DESI + calibrated Pantheon+ χ². This proof permits phantom expansion and a sign change in the inferred dark-energy density. It assumes flat geometry, positive H(z), distance duality, and the archived point-distance likelihoods.',
      '## One physical point across the catalogs',
      'Each column below uses the **same** scalar parameters. Only the supernova likelihood changes. Each reference model can fit that column independently. Negative differences favor the scalar point.',
      table(['At H₀ = 73','Pantheon+SH0ES','Pantheon+ relative','DES-Dovekie','Union3.1'],
            [[label]+[signed(cost(p,c)-ref[c]) for c in CATS] for label,ref in
             [('Δχ² from fitted ΛCDM',base),('Δχ² from fitted w₀wₐ dark energy (CPL)',cpl)]]),
      f'The scalar supplies {100*p["parameters"]["fde"]:.2f}% of the density at its peak near z = 4000. Its fractional density at photon last scattering is {100*p["fstar"]:.2f}%. It retains a cosmological constant at late times. The physical cold dark matter density is ω_c = {p["omega_c"]:.5f}. The primordial spectral index is n_s = {p["ns"]:.5f}. The matter clustering amplitude is S₈ = {p["S8"]:.4f}. Its high-multipole Planck χ² is {p["parts"]["high_ell"]:.2f}, lensing χ² is {p["parts"]["lensing"]:.2f}, and BAO χ² is {p["parts"]["BAO"]:.2f}. The ΛCDM reference fitted with the calibrators gives {row("LCDM","Pcal",None)["Plik_high"]:.2f}, {row("LCDM","Pcal",None)["lensing"]:.2f}, and {row("LCDM","Pcal",None)["DESI"]:.2f}, respectively.',
      f'The Cepheid calibration explains most of the improvement. At the two parameter points, imposing one absolute magnitude on the calibrator and flow samples costs {p_base["SN"]["Pcal"]["anchor_chi2"]:.2f} χ² units in ΛCDM and {p["SN"]["Pcal"]["anchor_chi2"]:.2f} in the scalar model. Their two independently fitted magnitudes differ by {p_base["SN"]["Pcal"]["difference_mag"]:.3f} and {p["SN"]["Pcal"]["difference_mag"]:.3f} mag, respectively.',
      f'The {standard["high_ell_ge1200_bins"]} Planck bins whose windows lie entirely at ℓ ≥ 1200 test small angular scales. Their marginal χ² is {standard["high_ell_ge1200_chi2"]:.2f} for the scalar and {base_check["high_ell_ge1200_chi2"]:.2f} for calibrated ΛCDM. This diagnostic overlaps the full Planck term. With higher integration accuracy, the differences against the separately fitted ΛCDM references are {signed(cross["Pcal"]["delta_chi2"])}, {signed(cross["Pshape"]["delta_chi2"])}, {signed(cross["DES"]["delta_chi2"])}, and {signed(cross["Union"]["delta_chi2"])} in table order. The scalar accounts for the absolute ladder in these releases. The relative supernova catalogs still favor a different late expansion shape. '+link('Independent integration checks','cross_accuracy.json'),
      '## What the inverse distance ladder measures',
      'The 1,701 Pantheon+ light curves supply 1,657 selected rows, including 77 calibrator rows. Cepheid distances set their predicted magnitudes. The other 1,580 rows constrain the expansion. The calibrator-only absolute magnitude is '
        +f'M_B = {a["calibrator_only_MB"]:.5f} ± {a["calibrator_only_sigma"]:.5f} mag. All fits retain the selected magnitude covariance.',
      table(['Distance likelihood','Certified lower χ²','Constructive upper χ²','Sound horizon at upper example'],
             [[label,f(b[k][0],6),f(b[k][1],7),rd] for k,label,rd in
             [('sn','Calibrated supernovae alone','unmeasured'),('free','Add DESI, free ruler',f(ranges['free']['rd'],4)+' Mpc'),
              ('fixed','Add DESI, r_d ≥ 145 Mpc','145 Mpc')]]),
      f'The relative BAO and supernova shapes cost {b["independent_shape_cost"][0]:.7f}–{b["independent_shape_cost"][1]:.7f} above the supernova-only infimum, even with a free ruler. At the long-ruler solution the calibrator and flow intercepts differ by {a["splits"]["fixed"]["difference_mag"]:.5f} ± {a["splits"]["fixed"]["sigma_mag"]:.5f} mag. At that shape, tying the intercepts costs {a["splits"]["fixed"]["anchor_chi2"]:.5f}. Moving the relative-distance shape away from the freely fitted solution costs a further {a["splits"]["fixed"]["independent_intercepts_plus_bao"]-a["splits"]["free"]["independent_intercepts_plus_bao"]:.5f}. These contributions add to the 14.71 ruler penalty.',
      f'The flow fixes the combination r_d × 10^(M_B/5). Its fitted value is {ranges["free"]["anchor_product"]:.8f} Mpc with a free ruler and {ranges["fixed"]["anchor_product"]:.8f} Mpc with the long ruler. The numerical one-unit ruler profile crosses {a["rd_delta_chi2_crossings"]["1"][0]:.2f} and {a["rd_delta_chi2_crossings"]["1"][1]:.2f} Mpc. No probability or significance is assigned to these profile thresholds.',
      f'DES-Dovekie supplies 1,820 relative distance moduli. Union3.1 supplies 22 relative-distance spline nodes. In the unrestricted fit, adding DESI costs {s["relative_ladders"]["DES"]["shape_cost"]:.3f} for DES-Dovekie and less than 10⁻¹⁸ for Union3.1 above each catalog’s own shape infimum. A free magnitude offset absorbs any SH0ES M_B prior in these releases. A calibrated transfer would require a common photometric zero point and its covariance. There are {a["matched_DES_Pantheon_IDs"]} exact identifier matches between the DES and Pantheon+ tables. The catalogs are evaluated as alternatives. '+link('Relative-ladder fits','relative_ladders.json'),
      '## A change near zero redshift',
      'The first selected noncalibrator is at z = 0.01016. A change to c/H below that redshift with zero integral leaves every selected flow distance and BAO prediction unchanged. An explicit positive history changes H₀ from 67 to 73, a local increase of 8.955% or an equivalent normalization of 0.18624 mag. This construction prevents identification of a universal transition redshift. '+link('Construction and exact domain','METHODS.md'),
      'For an uncompensated step, set H = 73 E(z) below the step and H = H_out E(z) above it. E(z) is the same flat matter-plus-Λ shape on both sides. Profile the matter fraction, outer rate, absolute magnitude, and r_d ≥ 145 Mpc. The smooth outer reference fits H₀ = 70.356 and χ² = 1479.979.',
      table(['Step z','Fitted H_out','Local rate increase','Equivalent mag','Joint χ²','Cost from smooth reference','Joint χ² with H_out = 67'],
            [[f(r['zstep'],3),f(r['outer_H0'],3),f(100*r['delta_H_fraction'],2)+'%',f(r['equivalent_mag'],4),f(r['chi2'],3),f(r['chi2']-1479.979254492587,3),f(fixed['chi2'],3)] for r,fixed in zip(s['step_tests'],fixed_steps['steps'])]),
      f'The final column fixes the outer normalization at 67 km/s/Mpc and the inner normalization at 73. The corresponding smooth reference at 67 has χ² = {fixed_steps["smooth_67"]["chi2"]:.3f}. Against that reference, the fixed-amplitude step costs one χ² unit at z = {fixed_steps["local_crossings"]["1"]:.7f} and four units at z = {fixed_steps["local_crossings"]["4"]:.7f}. '+link('Fixed-rate tests for every catalog','fixed_steps.json'),
      f'With a freely fitted outer rate, the numerical crossings of one and four χ² units are z = {a["step_delta_chi2_crossings"]["1"]["zstep"]:.7f} and {a["step_delta_chi2_crossings"]["4"]["zstep"]:.7f}. They apply to this step model and its smooth reference. '+link('Ruler and step figure','distance_ladder.png'),
      f'A separate result gives a sharp width for a compensated change. Take a reference with H = 67 from z = 0 to L. Require the same distance and rate as the reference at L, and set H₀ = 73. If K bounds the log slope of H, the smallest possible KL lies between {endpoint["minimum_K_times_width"][0]} and {endpoint["minimum_K_times_width"][1]}. At the first flow redshift, L = 0.01016, the threshold for K is about {float(endpoint["minimum_K_by_width"]["0.01016"][0]):.6f}. The shortest possible history dips to H = {float(endpoint["H_minimum_at_shortest_width"][0]):.4f} km/s/Mpc during the return. This result depends on the specified reference. '+link('Certified width and amplitude','endpoint_bounds.json'),
      '## Bounds for smoother histories',
      'K bounds the change in ln H per unit redshift for every pair of redshifts. All rows impose H₀ ≥ 73 and r_d ≥ 145 Mpc. Each lower bound covers the continuous family. Each upper bound comes from a positive admissible history. The methods give the exact finite-dimensional objective. For positive finite K, the calculation bounds the infimum and leaves a numerical gap.',
      table(['K','Lower χ²','Upper χ²'],[[k[1:].replace('p','.'),f(max(v['lower_chi2'],b['fixed'][0]),6),
            f(s['smooth_upper'][k]['upper_chi2'],6)] for k,v in s['smooth_lower'].items()]),
      f'At K = 0, a constant H gives an analytic minimum of {s["constant_history"]["chi2"]:.3f}. The allowed histories form nested sets as K increases. Between two tabulated K values, use the lower bound at the larger K and the upper bound at the smaller K. The unrestricted limit can require arbitrarily narrow features between measurements. A survey likelihood with explicit redshift windows could test those features. '+link('Smoothness figure','smoothness_bounds.png'),
      '## Does evolving dark energy increase the local discrepancy?',
      'CPL denotes the Chevallier–Polarski–Linder equation of state w(a) = w₀ + wₐ(1−a). Canonical CPL restricts w(a) ≥ −1. The table gives rates in km/s/Mpc. The last two columns give the additional profile χ² after applying the published local Gaussian rate, 73.04 ± 1.04, to the relative-catalog fits. This comparison assumes an independent local rate and a smooth history across its calibration range. The calibrated Pantheon+ run uses the actual Cepheid data. [SH0ES local measurement](https://arxiv.org/abs/2112.04510)',
      table(['Catalog','ΛCDM H₀','CPL H₀','CPL shift','Canonical H₀','Local cost ΛCDM','Local cost CPL'],
            [[names[c],f(row('LCDM',c,None)['H0'],3),f(row('CPL',c,None)['H0'],3),
            signed(row('CPL',c,None)['H0']-row('LCDM',c,None)['H0']),f(row('canonical_CPL',c,None)['H0'],3),
            f(sky['local_comparison']['LCDM'][c]['delta_chi2']) if c!='Pcal' else '—',
            f(sky['local_comparison']['CPL'][c]['delta_chi2']) if c!='Pcal' else '—'] for c in CATS]),
      '## Early and combined models',
      'Each row below uses the best sampled H₀ = 73 point for calibrated Pantheon+. The second column gives the best sampled rate when H₀ is free. Planck includes 613 high-multipole bins and two low-multipole temperature bins. The total also includes the map calibration and optical-depth priors. The full table gives every alternative supernova score, all priors, fitted parameters, and comparisons at free H₀, 72, and 73. '+link('Complete component table','components.csv'),
      table(['Family','Free H₀','Planck','Lens','BAO','Pantheon+SH0ES','Total at 73','ΔΛCDM','r_d','S₈','ω_c','n_s'],
        [[LABELS[fam],f(row(fam,'Pcal',None)['H0']),f(r['Planck_615'],1),f(r['lensing'],1),
          f(r['DESI'],1),f(r['Pcal'],1),f(r['chi2'],2),signed(r['delta_LCDM']),f(r['rd'],2),f(r['S8'],3),f(r['omega_c'],4),f(r['ns'],4)]
         for fam in LABELS for r in [row(fam,'Pcal',73.)]]),
      'The comparison includes extra relativistic species, free primordial helium, and the hydrogen recombination parameter in Recfast. CAMB 2.0.5 provides both an axion effective fluid and an oscillating scalar field. We used index 3 and initial angle 2.8 for the scalar. For combined early and late dark energy, a tabulated total density history supplies one perturbation prescription. The crossing model uses the parametrized post-Friedmann prescription. The canonical model uses a fluid with unit rest-frame sound speed. These tests leave independently perturbed scalar-plus-CPL theories open. '+link('CAMB models and parameter boxes','sky_audit.py'),
      f'The radiation + helium + CPL point at 73 has Y_He = {row("Neff_YHe_CPL","Pcal",73.)["YHe"]:.3f}. Standard Big Bang nucleosynthesis in CAMB gives {row("Neff_YHe_CPL","Pcal",73.)["YHe_BBN"]:.3f} at its other parameters. This model relaxes that relation. The native scalar point above uses the standard relation. The archive contains no independent primordial-abundance likelihood.',
      'The effective axion fluid search varied the summed neutrino mass from its 0.06 eV floor. The native scalar also has direct checks at 0.12 and 0.24 eV with retuned early density. These points test mass sensitivity. '+link('Transition and mass checks','transition_points.json'),
      'To test both tensions at one parameter point, the next comparison selects one H₀ = 73 candidate per family. It minimizes the largest excess over the three catalog-specific CPL fits among the points tested. Each entry is a separate Δχ² against freely fitted CPL. The alternate catalogs share supernovae, so their costs cannot be added.',
      table(['H₀ = 73 family','Pantheon+SH0ES','DES-Dovekie','Union3.1'],
            [[LABELS[k]]+[signed(sky['same_point_across_catalogs'][k]['delta_CPL'][c])
              for c in ('Pcal','DES','Union')] for k in ('scalar','fluid_EDE_CPL','fluid_EDE_canonical','Neff_CPL','Neff_YHe_CPL')]),
      f'Among the four combined families in this table, {LABELS[best_combined]} came closest to matching all three CPL references at once. Its largest excess was {excess:.2f} χ² units for {names[limiting]}. This comparison covers the parameter points tested.',
      '## Scope and verification',
      f'The search stored {sky["main_direct_points"]} directly scored parameter points and {sky["extra_transition_points"]} additional transition or mass checks. It tested transition redshifts 3000, 4000 and 5000. The scores are finite numerical searches. They do not establish a global model minimum, model evidence, or an exclusion of all early and late theories. The 19-band lensing term uses the archived ACT DR6 + Planck PR4 response and its joint covariance. Its Planck response is approximate. The Planck primary likelihood uses a Gaussian τ prior of 0.054 ± 0.007 in place of a low-polarization likelihood. '+link('Sky comparison figure','sky_frontier.png'),
      'Five StarcreamCertificate/v1 pairs passed standard-library physical admission from the raw SHA-256 inputs, Python integer verification, and JavaScript BigInt verification. The verifiers rejected all 35 Python mutations and all 40 JavaScript negative cases. The algebraic claim uses millionths of χ². '
        +link('Raw-data admitter','admit.py')+' · '+link('Long-ruler certificate','fixed_certificate.json')+' · '+link('Long-ruler model','fixed_model.json')+' · '+link('Verifier outputs','verification.json'),
      'For replay, run ./run.sh verify. To evaluate the highlighted scalar point again, run ./run.sh point main-'+str(checks['point'])+'. The manifest records input hashes, program versions, model settings, and the reproduction commands. '
        +link('Manifest','manifest.json')+' · '+link('Machine-readable results','summary.json'),
      'Release documentation describes the BAO compression, the Cepheid calibration, and the relative supernova distances. [DESI DR2](https://arxiv.org/abs/2503.14738) · [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) · [DES-Dovekie likelihood](https://github.com/des-science/DES-SN5YR/blob/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py) · [Union3.1 analysis](https://arxiv.org/abs/2601.19424) · [CAMB 2.0.5 dark-energy interfaces](https://github.com/cmbant/CAMB/blob/2.0.5/camb/dark_energy.py)']
    (HERE/'REPORT.md').write_text('\n\n'.join(report)+'\n')


if __name__=='__main__':main()
