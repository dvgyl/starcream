# Which classes contain the lower example?

The archived example `poly_band208` supplies the same lower limit for the two classes below. The limits refer to a density in the pressure band. They do not identify the first density at which the squared sound speed reaches 1/3.

| Assumption | Archived lower example | Variable outer laws |
|---|---|---|
| Stellar model | Cold, static, nonrotating, spherical and isotropic matter in general relativity | Same structure assumptions |
| Density scale | n_sat = 0.16 fm⁻³ | Same scale |
| Crust through n₀ = 0.176 fm⁻³ | Soft Hebeler table, linear ε(P), omit the 0.00625 row and extend the first retained line to P = 0 | P ≤ 0.0058 ε^(4/3) and P ≤ 0.01+(ε/80)² whenever ε ≤ 165 |
| Anchor at n₀ | P = 2.163 and ε = 167.8 | P ≤ 3.6 and ε ≥ 165 |
| Pressure above n₀ | Both Koehn edges, linear in baryon density, through at least 1.583394217440 n_sat | Only the upper limits in outer-proof.md are needed for exclusion |
| First law | One density normalization at n₀, d(ε/n) = P dn/n² and constant μ through any transition | Same law |
| Speed condition | ε−3P nondecreasing throughout the star | Required only above the actual match |
| Transitions | No jump at the end of the soft polytrope. A later transition lies above both stellar centres. | Arbitrary upward jumps at fixed pressure |
| Stellar tests | A stable star heavier than 2.08 solar masses and a stable 1.4-solar-mass star with Λ ≤ 580 on the same equation of state | The exclusion uses only a mass lower limit. The other tests can be retained when defining the feasible set. |
| High endpoint | X = 2, μ = 2600 MeV, n = 6.47 fm⁻³ and P = 3823 MeV/fm³ | No high endpoint needed for exclusion |
| Constants | Nominal G, c, solar gravitational parameter and energy conversion from proof.md | Use the same nominal model. See the separate upper limits on mass below. |

All pressure and energy-density numbers use MeV/fm³. The stellar records assume barotropic radial perturbations and rapid phase conversion at a density jump. The only internal transition of the high-density continuation lies above the two central pressures. The surface-density correction is part of the tidal calculation.

## The two densities

At n₁ = 1.464 n_sat = 0.23424 fm⁻³ the soft polytrope ends. For n₀ ≤ n ≤ n₁ use r = n/n₀ and

    P = 2.163 r^(3/2),    ε = (167.8−2 × 2.163) r + 2P.

Write P₁ and ε₁ for the resulting junction values. There is no density jump at n₁. Continue with

    P = P₁ + (ε₁+P₁)[(n/n₁)^(4/3)−1]/4,    ε = ε₁ + 3(P−P₁).

This continuation has squared speed ratio 1/3. It stays inside the pressure band beyond n₁. A pressure-band match can therefore be chosen at 1.583394217440 n_sat without changing any part of either star. The first exit through the upper edge is in [1.583394217440, 1.583394217441] n_sat.

The auxiliary script lower_scope.py checks each convex pressure segment with an endpoint chord for the upper edge and a tangent for the lower edge. It checks 388 complete cells and the portion of the next cell up to the lower exit limit. It verifies a positive excess slope and the opposite sign at the upper exit limit. It evaluates the square and cube roots with rational intervals. The script also checks the global speed condition, the two low-pressure inequalities on every retained crust interval and the chemical-potential construction up to the endpoint.

## Scope of the bracket

For the exact soft crust with the pointwise band, the nominal bracket is 1.583394217440 ≤ n⋆_band/n_sat ≤ 1.595. For the class of variable outer laws with the same band, it is 1.583394217440 ≤ n⋆_outer/n_sat ≤ 1.7. Each symbol denotes the supremum of permitted matching densities in the released domain [1.1,2] n_sat. Both statements can retain the original 2.08-solar-mass, stability, tidal and X = 2 endpoint requirements. Both can use a cap from the actual matching pressure. The upper results use the continuous moving-match covers. The upper results do not require feasibility to decrease monotonically with matching density.

The lower example proves existence at one matching density. It uses one member of the variable crust class. It gives no existence guarantee for other crusts. The upper result alone does not establish stability or a tidal response. The lower example has not been certified across an uncertainty range in G. The nominal two-sided bracket and the tolerance of the upper exclusion are separate statements.

## Sensitivity to the gravitational constant

Keep the nominal solar gravitational parameter, the speed of light, all matter inputs and the energy conversion fixed. Use mass in nominal solar units GM/(GM_sun)ᴺ. A mass M at G maps to M√(G/G₀) at G₀. The nominal G₀ is 6.67430 × 10⁻¹¹ in SI units. These statements concern only the upper exclusions.

- The 17 fixed-crust cases in primary, speed, tail and tail2, and both pressure-only cases keep their original thresholds for G/G₀ ≥ (9999/10000)². Each scaled record covers masses from 9999/10000 of the nominal threshold upwards. The two confirmation records use a separate arithmetic implementation.
- For the variable outer layers, the 2.08 target holds for G/G₀ ≥ (2.075/2.08)². The 2.0 target holds for G/G₀ ≥ (1.995/2.0)². This margin is relative to the targets. The lower tested masses 2.075 and 1.995 do not have the same margin.
- For both nominal brackets, the lower example still requires a check of the tidal response and stellar stability at the chosen constants. The mass scaling alone does not give those results.

## Numerical checks

The switch to the final high-density segment occurs at a pressure between 693.424877488484 and 693.424877488485. The archived heavy star has central pressure 269. Its mass is in [2.080259076597, 2.080259076598] solar masses. The central pressures 47.934299587 and 47.934299596 give opposite signs for the mass residual from 1.4 solar masses. The archived family enclosure gives 579.921485516584 ≤ Λ ≤ 579.950113126493 throughout that pressure interval. All four saved radial surface intervals are positive.

The same example exceeds each later pressure test. At 1.595 n_sat its pressure exceeds 10.20694, while the upper band is below 9.79480. At 1.61 n_sat the pressure exceeds 11.00780, above the 10.1 limit. At 1.65 n_sat it exceeds 13.15557, above the 11.5 limit. Thus the example passes the earlier density test without satisfying the assumptions of a later exclusion.

Run the following command with ROOT set to the input repository.

```sh
python3 -IB lower_scope.py "$ROOT" > lower-scope.json
```

The script checks the saved 256-bit stellar intervals and the common model hash. It does not repeat the stellar integration. The radial-stability and tidal conclusions use the archived physical calculation with its original assumptions.
