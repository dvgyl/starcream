# A smaller rectangle cost for an inclined Gaussian

The rectangle cost C is the infimum of the total coefficient mass in a nonnegative mixture of unit-height axis-aligned rectangle indicators that equals the profile on the whole plane. This is a pre-event mathematical result. No new optical data enter it. The upper constructions use bounded closed rectangles. A superlevel set can gain a boundary point only at the level equal to the value at that point. This level has measure zero in the level integral. The lower bounds also hold for rectangles with open, mixed or unbounded ends.

## Result

For a unit-peak Gaussian let Σ be its covariance matrix. Put

    r = |Σ₁₂| / √(Σ₁₁ Σ₂₂),    h = r / √(1−r²),    μ = √((1−r)/(1+r)).

The physical minor-to-major axis ratio ρ satisfies ρ ≤ μ ≤ 1. With ρ fixed, h is largest at 45°. There h=(1/ρ−ρ)/2 and μ=ρ.

Let Z be a standard normal variable. Let U have density g(u)=u exp(−u²/2) on u>0. Take Z and U independent. Set W=1/U−U. With W′ an independent copy of W, define

    L(h) = √(π/2) E |Z+hW|,
    B(h) = √(π/2) E |Z+h(W−W′)|.

Then

    L(h) ≤ C ≤ B(h) ≤ 2 L(h) − 1,
    C ≤ 1 + √(2π/e) h.

The first lower bound is exactly one quarter of the total variation of the mixed derivative. The upper bounds are constructive. The exact cost at a general nonzero finite tilt remains open here.

A simple uniform bound for any orientation is

    C ≤ 1 + 0.65 (1/ρ−ρ)/2     for 0.82 ≤ ρ ≤ 1,
    C ≤ 0.926251 / ρ           for 0 < ρ ≤ 0.82.

Both estimates improve the earlier 1/ρ bound whenever ρ<1. At a specified orientation one may replace ρ by μ throughout. The same upper bounds apply to inclined Sérsic profiles with any index n≥1/2. Their lower bounds need a separate argument.

For small h, C=1+h² log(1/h)+O(h²). At large h the leading constant is sharp. In particular the largest cost at a given ρ is asymptotic to √(π/(2e))/ρ as ρ tends to zero.

## Normalize the axes

Translations, reflections in the axes and positive scale changes on each axis preserve the set of allowed rectangles. Scale by the square roots of the two diagonal entries of the precision matrix Σ⁻¹. Reflect one coordinate if necessary. This reduces the profile to

    F(x,y) = exp(−(x²+y²)/2+rxy)
           = m(x) exp(−(y−rx)²/2),    m(x)=exp(−δx²/2),    δ=1−r².

The formula for r follows by inverting the two-dimensional covariance matrix. If Σ has eigenvalues a²≥b²>0, then |Σ₁₂|≤(a²−b²)/2. Hence

    h = |Σ₁₂|/√det Σ ≤ (a²−b²)/(2ab) = (1/ρ−ρ)/2.

The equality angle is 45° when the lengths differ. The relation h=(1/μ−μ)/2 gives μ≥ρ. The rotation used to read the eigenvalues is not applied to any rectangle.

## Lower bound

The mixed derivative of a rectangle indicator is a signed sum of at most four corner masses. Thus 4C is at least the integral of |Fₓᵧ|. On y<rx,

    Fᵧ(x,y) = m(x) g(rx−y),
    Fₓᵧ(x,y) = m(x) g(rx−y) [−δx + r W(rx−y)],

where W(u)=1/u−u. Central reflection gives the same absolute integral on the other half-plane. Substitute z=√δ x and u=rx−y. Dividing the resulting integral by four gives L(h). Integrability follows from E|W|=∫₀^∞ |g′(u)| du=2 exp(−1/2).

## Independent interval endpoints

Extend g by zero to u≤0. Given x, draw two independent distances U,V with density g. The vertical interval [rx−U,rx+V] contains y with probability exp(−(y−rx)²/2). This follows from the survival function of U or V, according to the side of rx.

Write the endpoints as c and d. Then

    F(x,y) = ∫∫ M(x,c,d) 1{c≤y≤d} dc dd,
    M(x,c,d) = m(x) g(rx−c) g(d−rx).

For each c,d the function M is log-concave in x on its support. Indeed log g(u)=log u−u²/2 is concave for u>0. The support in x is an interval. M is continuous, nonnegative and zero at infinity. Each nonempty positive superlevel set is therefore an interval. Integrating those intervals from level zero to supₓ M gives rectangles with the fixed vertical interval [c,d]. The cost is at most ∫∫ supₓ M dc dd. All sets and levels are measurable by continuity. The construction also covers r=0.

Unimodality gives supₓ M=(1/2)∫ |∂ₓ M| dx. M has no jump at either end of its support. On the interior the logarithmic derivative is

    −δx + r [W(rx−c)−W(d−rx)].

Substitute u=rx−c, v=d−rx and z=√δ x. Nonnegative integration gives exactly B(h) for the cost of this construction.

## A short comparison with the lower bound

Take independent copies of the variables X=Z/√2+hW and Y=Z/√2. Use separate normal and Rayleigh draws in all copies. If A and D denote the distribution functions of X and Y, then

    2 E|X−Y| − E|X−X′| − E|Y−Y′| = 2 ∫ (A(t)−D(t))² dt ≥ 0.

To verify the identity, write |x−y| as the length of the interval between x and y. For independent X,Y its expectation is the integral of A(1−D)+D(1−A). Apply this rule to the three pairs. Finite first moments suffice.

The difference of the two independent normal terms is a standard normal. Multiplying by √(π/2) therefore gives 2L(h)−B(h)−1≥0. This argument needs no approximation of an optimum.

## An additional bound for a very thin ellipse

For 0<z<exp(−1/2), let a<1<b be the two roots of g(u)=z. Put p=(a+b)/2 and q=(b−a)/2. The overlap of centred intervals of half-widths p,q whose centres differ by t has length

    T(t) = (b−max(a,|t|))₊.

This is also the length of the part of [a,b] above |t|. Integrating in z gives

    ∫ T(t) dz = ∫ from |t| to infinity g(u) du = exp(−t²/2).

Set t=y−rx. Express T as the integral over v of 1{|y−v|≤p} 1{|rx−v|≤q}. The second indicator times m(x) is unimodal in x. For r>0 it has peak

    exp(−δ (|v|−q)₊² /(2r²)).

Its superlevel intervals give a nonnegative rectangle mixture. Integrating the peak in v gives 2q+√(2π) h. Integrating in z gives 1+√(2π/e) h, since ∫2q dz=1. At r=0 an aligned Gaussian already has cost one.

By dominated convergence, L(h)/h tends to √(π/2) E|W|=√(2π/e) as h tends to infinity. The lower and upper limits agree. At 45° this yields the lower estimate for the worst angle. The same upper estimate holds at every other angle. Thus the largest cost is asymptotic to √(π/(2e))/ρ.

## A second lower bound

This bound uses a different property of nonnegative rectangles. In the positive quadrant write S(x,y)=F(x,y) and O(x,y)=F(x,−y). Define

    A₋ = ∫ (−Sₓᵧ)₊,    B₋ = ∫ (−Oₓᵧ)₊,

with both integrals over x,y>0. Each signed mixed integral is 1 by the endpoint values of F. Central reflection gives

    L = 1 + A₋ + B₋.

We claim C ≥ 1+2B₋. In fact the negative region of Oₓᵧ is

    D = {(x,y) : x>0, y>0, (x+ry)(y+rx)<r}.

Inside the positive quadrant this is a downward closed set. Decreasing either positive coordinate cannot leave D. Use one copy of D in each of the two opposite-sign quadrants, after reflecting the negative coordinate. For a function H, take H(0,0) minus its mixed derivative mass in both copies, in the reflected coordinates of each copy. This linear expression equals 1+2B₋ on F.

Each rectangle contributes at most one. If it contains the origin, its restriction to either reflected open quadrant is anchored at zero on both axes. Its only possible interior corner mass is positive. If it does not contain the origin, it can meet at most one of the two opposite open quadrants. On that quadrant a rectangle has at most two negative corner masses. If both lie in D, the positive lower-left corner also lies in D by downward closure. A missing corner on an axis precludes one of the two negative interior corners. Thus the negative of the mixed mass in D is at most one. Empty or degenerate intersections give no interior mixed mass. This argument permits arbitrary open or closed boundary choices. For a finite mixture measure, integrate the rectangle corner measures. Their total variations are uniformly bounded by four. The integrated corner measure and the mixed derivative agree on smooth test functions with compact support inside the open quadrant. These finite signed measures thus agree on its Borel sets, including D. This justifies the same inequality for the exact representation.

To control A₋, assume r>0. The region Sₓᵧ<0 splits into two parts interchanged by swapping x and y. For fixed x>0 the part with y>x/r starts at the unique root u(x)>x/r of (ry−x)(y−rx)=r. Integrate the mixed derivative to infinity in y. This gives

    A₋ = 2 ∫₀^∞ Fₓ(x,u(x)) dx.

At y=u(x), put z=y−rx and t=δx/r. Then z>t≥0 and

    Fₓ(x,y) = r (z−t) exp(−δx²/2−z²/2)
             ≤ r exp(−1/2) exp(−δx²/2−t²/2).

Here z²≥t²+(z−t)² and the maximum of v exp(−v²/2) on v>0 is exp(−1/2). Hence A₋≤√(2π/e) r²/√δ. In particular A₋=O(h²) as h tends to zero.

## Small tilt

Write Ψ(t)=√(π/2) E|Z+t|. Direct differentiation gives Ψ(0)=1, Ψ′(0)=0 and Ψ″(t)=exp(−t²/2). Hence Ψ(t)=1+t²/2+O(t⁴) for |t|≤1. Also 0≤Ψ(t)−1≤min(t²/2,√(π/2)|t|).

In L(h)=E Ψ(hW), split U at h and 1 for 0<h<1. The interval U<h contributes O(h²) to the excess by the linear bound. The tail U>1 contributes O(h²) by the quadratic bound. On h≤U≤1 the fourth-order error is O(h⁴∫ₕ¹ u⁻³ du)=O(h²). The quadratic contribution is (h²/2) log(1/h)+O(h²), since W(u)²g(u)=1/u+O(u) there. Consequently

    L(h) = 1 + (h²/2) log(1/h) + O(h²).

The bounds 2L−1−2A₋=1+2B₋≤C≤2L−1 now give C=1+h² log(1/h)+O(h²). Thus the first lower bound L alone fails to give the exact cost at all sufficiently small positive tilts.

## From one ratio to all ratios

L is convex and even in h by its expectation formula. It is nondecreasing for h≥0. At κ=41/50 let h₀=(1/κ−κ)/2. The rational calculation below gives

    L(h₀) ≤ 1.064787,    2L(h₀)−1 ≤ 1.129574.

Interpolate between h=0 and h=h₀ using convexity. The chord slope for 2L−1 is at most 0.65. This proves the upper estimate for ρ≥κ.

For ρ≤κ use a Gaussian with the same orientation and minor length b. Start with major length a₀=b/κ. Convolve it along the major axis with a centred Gaussian probability law of variance a²−a₀². The new major length is a. The peak falls by the factor a₀/a=ρ/κ. Translations preserve rectangle cost. Restoring the peak therefore costs at most κ(2L(h₀)−1)/ρ. The rational calculation bounds the numerator by 0.926251. For a fixed orientation one can first scale the axes to equal marginal variances. The axis ratio then becomes μ.

For an inclined Sérsic law write F=exp(−Qᵏ), with Q a positive definite quadratic form about its centre and k=1/(2n). For 0<k<1 use the positive Gaussian rate mixture proved in section 5 of the specification. In detail, tᵏ is a positive constant times ∫₀^∞ (1−exp(−ut))u⁻¹⁻ᵏ du. Truncate the integral to [1/m,m] and exponentiate its negative. Expansion of the exponential gives a probability mixture of exp(−λt), with λ a sum of nonnegative rates. Take a weakly convergent subsequence of the rate measures on [0,∞] with infinity added. For t>0 the integrand is continuous there with value zero at infinity. Continuity at t=0 excludes mass at infinity. The limit at large t excludes mass at zero. Thus exp(−tᵏ) is an exact probability mixture of positive rates. The rate changes only the scale. Scale one rectangle construction for all rates of a given component. The upper bound therefore passes to all n≥1/2, including the Gaussian endpoint k=1.

## Rational calculation

Put A=1/μ². The lower bound equals

    L(h) = ∫₀¹ [2A(1−t²)/(1+A t²)²] exp(−(A−1)(1+A t²)/(2A(1−t²))) dt.

To derive the integral, rotate to coordinates (x+y)/√2 and (x−y)/√2. Multiply them by √(1−r) and √(1+r), respectively. The Gaussian becomes an isotropic standard normal after normalization. The ratio Fₓᵧ/F becomes r+T(cos θ−r), where T is half the squared radius and θ is twice the polar angle. T has the mean-one exponential law and θ modulo 2π is uniform. These variables are independent. The ratio has mean zero. Its expected negative part at fixed θ is (r−cos θ) exp(−r/(r−cos θ)) when cos θ<r, and zero otherwise. For one quarter of the integral of |Fₓᵧ|, multiply the expected absolute ratio by 2π/(4√(1−r²)). Use twice the negative part in the absolute integral. The symmetry of cosine reduces the angle to [0,π]. Substitution t=μ cot(θ/2) gives the displayed formula. At μ=1 use L=1 directly.

For 1<A≤4 write the integrand as P(t)G(t). Here P=2A(1−t²)/(1+A t²)², G=exp(−λ/(1−t²)+(A−1)/2) and λ=(A−1/A)/2. Set G(1)=0. Both functions decrease on [0,1]. Their derivatives first decrease and then increase. For P the sign of P″ is the opposite of the sign of

    1+2A−(8A+10A²)t²+3A²t⁴.

The polynomial decreases in t² on [0,1] and has one zero there. For G the sign of G″ is the opposite of the sign of

    (1+3t²)(1−t²)−2λt².

This polynomial also has one zero on the interval. Thus ∫|P″|≤2 sup|P′| and ∫|G″|≤2 sup|G′|. Use

    sup|P′| ≤ 4A(1+2A)/3,    sup|G′| ≤ 12/λ.

The first uses t/(1+t²)³≤1/3. The second uses v² exp(−v)≤1 at v=λ/(1−t²), and exp(3/2)<6. Since ∫|G′|≤1 and sup P≤2A, the product has

    ∫ |(PG)″| ≤ 16A(1+2A)/3 + 48A/λ.

For N equal cells, the composite midpoint error is at most this last bound divided by 8N². Indeed the integral Taylor remainder on either half of a cell has a kernel no larger than half the square of the half-width. The linear parts cancel.

The program uses N=2048. For each exponent v≥0 it checks v<2²⁴. With m=2²⁴, the inequalities

    (1−v/m)^m ≤ exp(−v) ≤ (1+v/m)^(−m)

give bounds by 24 squarings. Round outward on the integer scale 2⁸⁰ at every operation. All remaining arithmetic uses rational numbers. The final cost rounds up and the necessary systematic multiplier rounds down in millionths.

For replay, run the following command in a fresh directory. Set C to the directory of the script.

```sh
nice -n 16 "$HOME/.venvs/astro/bin/python3" -IB "$C/tilted.py" tilted.json
```

The optical comparisons use D=403906761 and E=609604741. The values of P are 9220047 for the prior rectangle result, 8356375 for the earlier joint bound and 7811325 for the finer joint bound. The fields with prefix fine use the current joint bound. With a uniform cost upper bound c≥1 and cap 32, the necessary fraction is at least (D−32Pc)/E. Negative results give no positive exclusion. The new mathematical bound does not depend on any detector premise.

