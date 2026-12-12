# How to verify the theorem

Start in the directory that contains [verify_theorem.py](verify_theorem.py). The normal check requires no network connection. It reads the original cosmology data. It does not import a checker from an earlier study. The [report](THEOREM_REPORT.md) gives the assumptions. The [proof](PROOF.md) explains each inequality.

## 1. Environment

The reference run used macOS on ARM64, Python 3.12.13, NumPy 2.5.4, SciPy 1.18.1, Astropy 8.0.2, python-flint 0.9.0 and Apple Clang 21.0.0. A C++17 compiler named `c++` must support `__int128` and `-ftrapv`. The checker builds the two C++ kernels from source. It needs write access to `tmp/` and `home/`. It sets one thread per calculation.

The spectrum calculation used CAMB 2.0.5. Only the optional spectrum regeneration requires CAMB. The package contains the clipy 0.15 Python wheel and the Planck 2018 baseline data archive in `pr3/`. The checker verifies both files before use. It disables JAX. The standard scientific Python libraries must be available to the selected interpreter. Keep Python assertions active.

The default data directory is `../Starcream/datasets/cosmology`. The default library directory is `../starcream-breakthrough-cosmo/vendor`. To use different locations, supply `--data DIR` and `--vendor DIR`. The library directory must match the operating system and Python version. The checker also accepts packages installed in the interpreter environment.

[inputs.json](inputs.json) gives the hashes of the 13 original data files and two local files. The latter are [grid.json](grid.json) and [provenance/Planck.md](provenance/Planck.md). The model uses the decimal ruler grid. The binary grid is a provenance check. Both proof modes require the same input set.

## 2. Commands

Use the Python interpreter for this environment. The following commands use its name `python3`.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB verify_theorem.py
python3 -B tamper_tests.py
```

The second command must end with `PASS all`. It checks the file list and input hashes. It recomputes all 12 global intervals, the sign comparisons and the upper examples. It evaluates all 42 spectral examples at both accuracy settings. It also checks the public data comparisons and the five numerical result tables in the report. The third command must end with a count of passed checks. It changes copies in memory.

Use these commands to check separate parts or to repeat the numerical integrations.

```sh
python3 -IB verify_theorem.py --scope hashes
python3 -IB verify_theorem.py --scope compressed --integrate
python3 -IB verify_theorem.py --scope sky
python3 -IB verify_theorem.py --scope sky --camb pr3-Pantheon-CPL pr3-Pantheon-switch lite-Pantheon-CPL lite-Pantheon-switch
python3 -IB verify_theorem.py --scope sky --camb
```

The hash mode checks the packaged files only. The compressed mode checks both the scalar and CPL proofs. The option `--integrate` repeats the numerical Klein–Gordon integrations in addition to the analytic interval tests. The sky mode checks the likelihoods at the archived arrays. The last command also recomputes all 84 CAMB predictions. With names after `--camb`, it recomputes only those cases. The numerical comparison allows absolute error \(2\times10^{-10}\) plus relative error \(10^{-8}\) for each stored prediction. This tolerance is a reproducibility test. It does not enter a global bound.

The [manifest](SHA256SUMS) covers the code, documentation, logs, certificates, saved spectra and packaged data. It excludes itself and the working directories. Save a trusted copy or digest of the manifest separately. A local checksum cannot authenticate a replacement of the entire package. The checker also rejects duplicate JSON keys, nonfinite decimals, missing entries and unsafe relative paths. Do not run the search and certificate generation scripts during verification. They can replace saved files.

## 3. Read the distance certificates

The catalogue keys are `BAO`, `Pantheon`, `Dovekie` and `Union`. The first key has no supernova catalogue. The other three add one catalogue each. The two cap values are 1 and 2.

* The eight `certificates/<key><cap>.json` files contain a reference point, polynomial coefficients, a lower bound, a field definition and an upper bound. The checker derives the bound again from the coefficients. The reference point only proposes a linear inequality.
* Each `certificates/<key>-examples.json` contains the CPL (w0-wa), cosmological constant and uncapped examples. The uncapped example uses smoothed kinetic intervals. See section 7 of the proof.
* Each `certificates/<key>-CPL.json` has a matching `.i32` file. These files contain the lower target and the complete subdivision tree.
* [proposals.npz](certificates/proposals.npz) contains numerical proposals for the supernova calculation. The checker validates the covariance residual, the complete Gram residual and the support inequality. It does not assume that a numerical optimizer found a minimum.

| Field | Multiply the saved integer by |
|---|---:|
| `lower`, `upper`, `fixed_offset_lower` and the three score components ending in `_upper` | \(10^{-6}\) |
| `theta_upper` | \(10^{-15}\) |
| `X_over_B_upper` | \(10^{-18}\) |
| `slope_max_upper`, `g_max_upper` | \(10^{-9}\) |
| `field.samples` and `field.floor` | \(10^{-12}\) |
| `polynomial.rows`, `dual`, `R` and `tangency` within the polynomial | \(10^{-12}\) |
| `polynomial.extra`, additional redshifts | \(10^{-10}\) |
| `bound.target` in a CPL file | \(2^{-40}\) |

The first three `params` entries are the physical baryon density, the physical cold dark matter density and the neutrino mass in eV. For a capped field, `x0` is its present physical density in the units of the report. The knot spacing is the reciprocal of `resolution`. The number of polynomial pieces is the length of `samples` minus five. The checker bounds the speed, potential slope, density and distances on each piece. It also checks the tail. A fixed supernova offset gives a valid example even when a better offset exists.

The tree stores signed little-endian 32-bit words in preorder. The codes 0, 1 and 2 split that coordinate at its midpoint. The first child is the lower half. Code 3 requires a proof of exclusion. Code 4 uses the zero tangent. Code 5 reads 13 more words in units of \(2^{-16}\). Both tangent codes require the score inequality on the whole box. The checker consumes every word.

The proof uses Python integers, rational numbers, Arb intervals at 128-bit working precision and integer C++ kernels. The original text data use their decimal values. Binary measurements use their stored values with the enclosures in section 1 of the proof. A floating-point proposal can change the cost of the calculation. Each accepted bound has its own inequality check.

## 4. Read the spectral examples

[sky.json](certificates/sky.json) uses names of the form `<source>-<key>-<model>`. The source `pr3` selects the Planck 2018 baseline. The source `lite` selects the supplied Plik-lite and joint ACT DR6 and Planck PR4 arrays. The models are `LCDM`, `CPL`, `switch`, `kg1` and `kg2`. The additional suffix `-second` selects the two-episode DES-Dovekie cap 2 test.

For each case, `high.score` and `standard.score` contain lower and upper integers in units of \(10^{-6}\). The field entries use the scales in section 3. Multiply `early_ratio_upper` by \(10^{-18}\). A suffix `_e9`, `_e12` or `_e15` means a factor of \(10^{-9}\), \(10^{-12}\) or \(10^{-15}\), respectively. The raw parameter values use ordinary units. The actual calibration or the full set of 47 foreground and instrument parameters is in `nuisance`.

The corresponding `sky/<name>.npz` contains two calculations. Keys with `std_` refer to the standard setting. The other keys refer to the higher setting. The PR3 foreground sum `fg` applies to both before calibration. The array `spectrum` has five rows in the order TT, TE, EE, BB and the lensing potential. The columns run from multipole 0 through 3001. For the first four rows use \(D_\ell=\ell(\ell+1)C_\ell/(2\pi)\) in square microkelvin. For the last row use \([\ell(\ell+1)]^2 C_\ell^{\phi\phi}/(2\pi)\). Distances `DM`, `SN`, `rd` and `rs` are in megaparsecs. The rates `H` and `H0` are in kilometres per second per megaparsec. The saved `theta` is the CAMB acoustic angle.

In [sky.py](sky.py), `pars = BASE + STEP * x[:7]`. The coordinates are \(\omega_b,\omega_c,100\theta_{\rm target},\ln(10^{10} A_s)-2\tau,n_s,\tau\) and a nominal calibration. Here \(A_s\) and \(n_s\) are the primordial scalar amplitude and tilt. The optical depth is \(\tau\). The search uses the target angle to find \(H_0\). Both repeats use the saved \(H_0\). Use the actual nuisance values when evaluating the likelihood.

The entry `shape` gives `x[7:]`. For CPL it is \((w_0,w_a)\). For `switch` it is \((\epsilon,a_0,t_0,s_0,a_1,t_1,s_1)\). Define
\[
 G(t;u,s)=\frac{\exp[-(t-u)^2/(2s^2)]}
 {\sqrt{\pi/2}\,s\, [1+\operatorname{erf}(u/(\sqrt2s))]} .
\]
The uncapped spectral example uses
\[
 g(t)=\epsilon e^{-4t}+
 [1-\exp(-(t/0.0025)^4)]\sum_{j=0}^1 a_j G(t;t_j,s_j).
\]
The factor in square brackets smooths the start of the pulses. Each \(G\) integrates to one on \(t\ge0\). The proof uses an upper bound on the pulse areas.

For `kg1` and `kg2` the first two shape values are \(r\) and \(\epsilon_a\). The speed is \(k=r k_{\rm ref}+\epsilon_a e^{-2t}\). The reference is the corresponding distance field. A third value of 1 selects the separate [single-episode field](pr3/Dovekie-kg2-single.json). The usual pair is \((0.978,0.0002)\). The Union3.1 cap 2 and two-episode DES-Dovekie cap 2 cases use \((0.963,0.007)\). Set the starting density to the saved `X0`.

CAMB receives the tabulated equation of state \(w=-1+\max(g,9\times10^{-14})/3\) through \(t=20\) for each scalar. The interval check of the analytic profiles omits this numerical floor. For both settings the maximum requested multipole is 4000, the lens margin is 1250 and the lens potential accuracy is 4. The nonlinear prescription is `mead2016`. The three accuracy factors are all 1 or all 1.3. The higher setting uses approximately twice as many table intervals. The exact nodes are in `speed_table`.

The [spectral checker](sky_certificate.py) calls both the release code and the [interval score calculation](sky_exact.py). The latter takes the archived binary predictions and foreground sums as input. Its intervals bound the score conditional on those numbers. It does not enclose the exact solution of the perturbation equations.

## 5. Check data identity and test failures

[release_check.py](release_check.py) compares the supplied files with the reference data in `provenance/`. The normal check includes the Plik-lite windows, the joint 19-bin covariance, the nine PR4 responses and the effect of replacing the response matrices at the 21 stored examples. The [public data log](logs/public-data.log) also records a complete rebuild from the [ACT DR6 v1.2 archive](https://lambda.gsfc.nasa.gov/data/suborbital/ACT/ACT_dr6/likelihood/data/ACT_dr6_likelihood_v1.2.tgz). The package retains the [archive digest](provenance/act/archive.sha256) and [rebuilt response](provenance/act/rebuilt.npz). The large source archive is optional.

To repeat that rebuild, put the archive in `tmp/` and run the following commands from the package root. Set `THEOREM_COSMOLOGY` if the data directory differs from the default.

```sh
export PYTHONPATH="../starcream-breakthrough-cosmo/vendor"
export TMPDIR="$PWD/tmp" HOME="$PWD/home"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B release_check.py tmp/ACT_dr6_likelihood_v1.2.tgz
```

The rebuild verifies the source archive digest and extracts the required matrices to a temporary directory. Allow about 3 GB for the extracted data. See [the report](THEOREM_REPORT.md) for release links and the effect of each substitution.

[tamper_tests.py](tamper_tests.py) changes a byte in each listed file in memory. It also truncates each certificate, saved spectrum, seed and numerical record. The separate mathematical tests bypass the manifest check on the changed objects. They test malformed trees, incorrect bounds, invalid masses and field coefficients, incomplete matrix rows, nonfinite values, changed spectra and invalid nuisance parameters. A valid matrix control must pass. These tests check specific failure modes. They cannot establish that the implementation has no errors.

The numerical evidence is in [the field log](logs/field-replay.log), [the CAMB repeat log](logs/camb-replay.log) and [the public data log](logs/public-data.log). The CAMB repeat log covers the four Pantheon+ examples named above at both settings. Earlier logs record the package size at the time of each run. Use the current [manifest](SHA256SUMS) for the final file count.

