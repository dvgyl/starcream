# Distance likelihood and proof

## Measurements

Let $c=299792.458$ km/s. Write $D(z)=c\int_0^z H(x)^{-1}\,dx$ for the transverse comoving distance in Mpc. This relation assumes flat spatial geometry. Light propagation follows distance duality. A supernova prediction uses its Hubble-diagram redshift inside the integral and its heliocentric redshift in the factor $1+z_{\rm hel}$.

For a Pantheon+ flow light curve, the predicted corrected magnitude is $M_B+25+5\log_{10}[(1+z_{\rm hel})D(z)]$. For a calibrator it is $M_B+\mathrm{CEPH\_DIST}$. The selection is $z_{\rm HD}>0.01$ or $\mathrm{IS\_CALIBRATOR}=1$. The fit uses all selected rows and their covariance, including correlations between calibrators and flow light curves. The printed covariance has small differences between its two triangles. We use their average. DESI and the supernova release enter as independent measurement blocks. The release supplies no cross-survey BAO–supernova covariance.

DESI measures $D/r_d$, $c/(Hr_d)$, or $[zD^2c/H]^{1/3}/r_d$. The likelihood uses the published 13-component mean and covariance. Here $\chi^2$ is the squared residual weighted by the inverse covariance. Constants that do not depend on model parameters cancel in comparisons within one data combination.

## Why a nonparametric solution exists

A positive $H$ makes $D$ strictly increasing. With no bound on the change in $H$, the closure of its predictions at finitely many redshifts only requires nondecreasing positive distances. To see this, first make any equal neighbouring distances differ by an arbitrarily small positive amount. On each interval, join the required positive endpoint values of $c/H$ in narrow boundary regions. Add a positive smooth interior function to give the required integral. Shrinking the boundary regions allows every positive target interval integral. This construction admits any positive value of $H(0)$.

The six transverse BAO distances have a diagonal marginal covariance. For specified transverse residuals $e_m$, the optimum for the other seven residuals is $C_{om}C_{mm}^{-1}e_m$. The upper-bound calculation checks that each resulting BAO prediction is positive. At $z=0.295$, a free positive $c/H$ matches the volume distance for any chosen positive $D$. This proves that projecting onto the transverse entries gives the correct infimum in this unrestricted problem.

Define $t(z)=M_B+25+5\log_{10}D(z)$. The ordered nodes $t(z)$ enter the supernova predictions linearly. A transverse prediction is $b=10^{(t-M_B-25)/5}/r_d$. The numerical search pools adjacent nodes and updates the BAO logarithmic linearization. The proof uses the original BAO variables and covariance.

## Anchor and shape

At fixed dimensionless distance history $D/r_d$, fit two intercepts. The calibrators measure $a_c=M_B$. The flow light curves measure $a_f=M_B+5\log_{10}r_d$, with Mpc as the distance unit. Thus the flow measures $r_d10^{M_B/5}$. If the design matrix is $X$, the two-intercept covariance is $V=(X^TC^{-1}X)^{-1}$. Set $l=(-1,1)^T$. After profiling the common magnitude, imposing the ruler adds exactly

$$
  \frac{(5\log_{10}r_d-l^T\hat a)^2}{l^TVl}.
$$

The remainder includes the relative-distance fit. The report gives this split at the long-ruler solution and the cost of changing the relative-distance history from its freely fitted optimum. It also gives the independent cost of matching the relative BAO and supernova shapes. These are different comparisons.

## Integer lower bounds

Subtract the known heliocentric or Cepheid term from each observed magnitude to obtain $y_s$. The fitted means are $t_i$ or $M_B$. For any rational weights $w$,

$$
  \chi_s^2\ge 2w^T(y_s-\mu_s)-w^TC_sw.
$$

Put $s=2w^T\mu_s$. The admitter recomputes the right-hand side from decimal source values. It sums the covariance projection as integers. For each transverse BAO entry with datum $y$, variance $v$, and rational weight $u$, it bounds

$$
  \min_{b\ge y/2}\left[(b-y)^2/v+2u\{25+5\log_{10}(145b)\}\right].
$$

The minimum used here is at the larger root of $b^2-yb+5uv/\ln 10=0$. For $u=0$, it is at $b=y$. If any $b<y/2$, the BAO cost is at least $y^2/(4v)$. The independently proved supernova lower bound plus this cost exceeds each claimed joint bound. The admitter checks this exterior case.

For the unrestricted proofs, the calibrator and ruler weights cancel their nuisance terms or give the required sign for $r_d\ge145$. The ordered-node weights have nonnegative prefix sums and zero total. Summation by parts then bounds the weighted predictions. For a finite derivative limit, the admitter uses the support bound below.

These steps give $\chi_s^2\ge A-s$ and $\chi_b^2\ge B+s$, with downward rounding. When a prediction lies in the exterior case, the independently proved total bound guarantees an interval of admissible auxiliary $s$. Starcream eliminates the auxiliary variable and adds the two inequalities. The integer objective is measured in millionths of one unit of $\chi^2$. The small certificate verifies the linear combination. Physical admission checks the underlying 1,657 magnitude weights, the BAO weights, the nuisance conditions, the exterior case, and every source digest. The logarithm uses a range-reduced rational series with a bounded remainder. Python's integer square-root function gives an exact lower grid point. The next grid point gives the upper bound.

## Constructive upper bounds

The upper calculation rounds the ordered nodes and the absolute magnitude to rational values. It encloses the BAO predictions by rational bisection. To bound a supernova quadratic form from above, the calculation uses

$$
 e^TC^{-1}e=2w^Te-w^TCw+(e-Cw)^TC^{-1}(e-Cw).
$$

An integer Gram matrix and a bound on its row-sum error prove that the smallest eigenvalue of the selected symmetric covariance exceeds 0.0004983. The final term is at most $\lVert e-Cw\rVert_2^2/0.0004983$. The source code retains the stronger rational eigenvalue bound. The floating-point Cholesky factor only proposes the integer factor. Integer multiplication verifies it. Together with the positive interpolation construction, these calculations enclose the physical infima.

## Finite smoothness

Assume that $\ln H$ is Lipschitz continuous with constant $K$. Equivalently, it is absolutely continuous and $|d\ln H/dz|\le K$ almost everywhere. Put $F_-(z)=(1-e^{-Kz})/K$ and $F_+(z)=(e^{Kz}-1)/K$. Bounding $c/H$ between its two exponential envelopes shows that $D/F_-$ is nondecreasing and $D/F_+$ is nonincreasing. Since $F_+/F_-=e^{Kz}$, the derivative of $5\log_{10}(D/F_-)$ lies between zero and $5K/\ln10$. Its limit at the origin is at most $5\log_{10}(c/73)$. In each interval the largest possible weighted increment is the interval length times the positive suffix weight times $5K/\ln10$. The admitter sums these bounds over **all** observed nodes. It uses directed rational bounds on the exponential. The upper examples integrate piecewise-linear $\ln H$ on each segment with rational enclosures for the exponential.

There is an exact finite-dimensional formulation of the full finite-$K$ infimum. At successive distinct redshifts let $q_i=c/H(z_i)>0$, $d=z_{i+1}-z_i$, and $J=D_{i+1}-D_i$. Impose $D_0=0$, $q_0\le c/73$, $r_d\ge145$, and

$$
 e^{-Kd}q_i\le q_{i+1}\le e^{Kd}q_i,\qquad
 \frac{q_i+q_{i+1}-2\sqrt{q_iq_{i+1}e^{-Kd}}}{K}
 \le J\le
 \frac{2\sqrt{q_iq_{i+1}e^{Kd}}-q_i-q_{i+1}}{K}.
$$

The lower and upper integrals come from the lower and upper pointwise envelopes of $q$ with both endpoints fixed. Convex combinations of the envelopes realize every intermediate integral and preserve $|q'|\le Kq$. Minimizing the original likelihood over these variables is therefore an exact characterization. For positive finite $K$, the reported numerical intervals still have a gap. At $K=0$ the expansion is constant and the two quadratic fits in the report have an analytic solution.

## A local endpoint construction

Let $f=c/H$. On $0\le z<L$, add $[c/73-c/67](1-z/L)^2(1-4z/L)$ to a smooth reference with $H(0)=67$. The added term and its first derivative vanish at $L$. Its integral vanishes. For a regular reference near the origin, $f$ stays positive for sufficiently small $L$. If $L\le0.01016$, all selected flow distances and BAO predictions stay the same, and $H(0)=73$. Calibrator predictions use their Cepheid distances. This is a geometric existence proof. A smooth dynamical perturbation model would also need to predict the microwave sky.

### Shortest compensated change for a prescribed local reference

Consider a reference with $H=67$ throughout $[0,L]$. Require $H(0)=73$, $H(L)=67$, and exactly the reference distance at $L$. The history outside this interval can be any continuation of the reference. Put $r=67/73$ and $x=KL$. Matching both endpoint rates requires $x\ge\ln(1/r)$. The largest possible integral of $q=c/H$, in units of $(c/67)/K$, is $2\sqrt{r e^x}-r-1$. The target integral in the same units is $x$. A monotone path between the endpoints has an integral below this target. Convex combinations with the upper envelope realize every intervening integral. Thus a compensated history exists **if and only if**

$$ 2\sqrt{r e^x}-r-1\ge x,\qquad x\ge\ln(1/r). $$

The left side minus $x$ is negative at $\ln(1/r)$ and strictly increasing thereafter. Its unique root is the sharp minimum of $KL$. At this minimum, $q$ first increases at log slope $+K$ and then decreases at log slope $-K$. Its peak in units of $c/67$ is $\sqrt{r e^x}$. This gives the smallest value of $H$ on the shortest possible history. A continuous log slope can approach the same limit by smoothing the corner. The calculation applies to this specified local reference. The observed distance data alone do not require a constant reference on this interval. The standard-library calculation in [endpoint.py](/Users/devg/Documents/Starcream/experiments/attack_hubble_tension/endpoint.py) encloses the root, the minimum rate, and the thresholds for all four specified widths with rational arithmetic.

## Microwave sky and model fits

CAMB 2.0.5 computes temperature and polarization spectra, lensing, the sound horizon, and the late distances at each saved point. The Plik-lite likelihood uses 215 temperature-temperature, 199 temperature-polarization and 199 polarization-polarization bins. The archive adds two low-multipole temperature bins. The map calibration has mean 1 and standard deviation 0.0025. The optical depth has a Gaussian prior of $0.054\pm0.007$. The 19-band joint lensing covariance includes the ACT–Planck cross block. The compact response uses ten ACT DR6 bands and nine Planck PR4 bands. The archived Planck response is approximate. The analysis uses the Mead 2016 nonlinear prescription throughout. It omits other microwave spectra, separate weak-lensing surveys, and external elemental abundances. [Archived response validation](/Users/devg/Documents/Starcream/experiments/cosmology_breakthrough/lens_validation.json)

For the oscillating scalar, the native CAMB potential is proportional to $[1-\cos(\phi/f)]^3$ plus a cosmological constant. The critical redshift is the redshift of peak fractional density. For the native effective axion fluid, the specified redshift is the decay transition. Its density fraction there has a different definition. The initial angle is 2.8 radians. The scalar and effective-fluid spectra use their own perturbation equations. [CAMB model interfaces](https://camb.readthedocs.io/en/latest/dark_energy.html)

For the early-plus-late fluid runs, the injected density is $2\rho_c/[1+(a/a_c)^{4.5}]$, where $a_c=1/(1+z_c)$. Its equation of state evolves from −1 to +0.5. The code adds a late CPL density, enforces the requested fraction at $a_c$, and normalizes the total dark density today. It tabulates the pressure-to-density ratio of that sum. One perturbation prescription then evolves the total fluid. This tests a specified physical background with a specified closure. Two fields with independent perturbations can give different spectra at this same background.

The fits vary baryon and cold dark matter densities, the Hubble constant, primordial amplitude and tilt, optical depth, and calibration. The mass baseline has one massive neutrino with a summed mass of 0.06 eV. Extra-radiation fits use CAMB's nucleosynthesis helium relation unless the model also frees helium. A finite-difference response proposes parameter changes. Every saved likelihood and every component in the table comes from a direct CAMB calculation. A finite difference at a nearby native-scalar point can fail when CAMB cannot find the requested peak. The derivative code tries a different displacement. The highlighted solution reproduces its requested peak fraction and passes a denser integration check.

The DES-Dovekie covariance archive stores the upper triangle of the **precision**, the inverse covariance. The Union3.1 FITS matrix also stores a precision matrix. Each relative table has its own profiled constant offset. Local-rate sensitivity fits add the published Gaussian rate to one relative catalog at a time. These comparisons assume independence. They cannot recover an unknown cross-catalog absolute calibration. The older Union3 release has the same 22 redshift nodes. The summary records its alternative shape scores at selected points.
