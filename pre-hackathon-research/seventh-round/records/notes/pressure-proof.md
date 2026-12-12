# A lower pressure requirement at one density

Assume the star and soft Hebeler anchor in proof.md. Above the anchor allow any cold nondecreasing pressure law, including constant-pressure transitions. Each row is a separate result. Mass is in solar masses. Pressure and energy density are in MeV/fm³.

| Density in units of n_sat | Baryon density in fm⁻³ | Test pressure P_b | Koehn upper pressure | Minimum energy at P_b | Total intervals | Core intervals |
|---|---:|---:|---:|---:|---:|---:|
| 1.61 | 0.2576 | 10.1 | 10.064988114368244 | 27126113/110000 | 47 | 507 |
| 1.65 | 0.264 | 11.5 | 10.809116329497709 | 252.7815 | 48 | 262 |

If the mass reaches 2.0799995 and ε−3P is nondecreasing above the test pressure, the pressure at the stated density must exceed the test pressure. In particular the 1.65 result excludes ceilings up to about 6.39% above the Koehn value. Neither test requires a radius, tidal deformability or high-density endpoint. No actual Koehn curve is required by the implication. The table lists Koehn values for comparison.

For a contradiction assume P(n_t) ≤ P_b. At the inner limit of P_b monotonicity gives n_b ≥ n_t. Therefore ε_b ≥ T(n_t) by the first law. For the total compactness test use only ε ≥ 167.8 between P₀ and P_b. For the core test partition ε_b−T(n_t) into the ranges recorded in pressure.json. Let g denote a finite upper endpoint of such a range. At pressure p between P₀ and P_b we have

    n ≥ n_t (p−P₀)/(p−P₀+g),
    H(P_b)−H(p) ≤ log[(T(n_t)+g+P_b)/(T(n_t)+p)].

These follow from the density and chemical-potential bounds in proof.md using the single line T. Use the larger of the initial density and the stated density lower bound. The unbounded energy range uses ε ≥ 167.8 without an enthalpy budget. Split the pressure interval into equal cells of width at most 1/12. Use the lower pressure of each cell for its density lower bound and for the cumulative enthalpy upper bound. All other steps are those of proof.md.

These results also apply if the cap starts at the actual P(n_t) for the density in the row. If P(n_t) ≤ P_b, this cap implies the cap above P_b. Otherwise the pressure already exceeds the test value. A cap that starts at another, higher matching density can leave an uncontrolled pressure interval. Use the separate moving-match result for that case.

Run the following commands from the directory of the checkers. Set ROOT to the input repository.

```sh
python3 -IB pressure_check.py "$ROOT" pressure.json
python3 -IB independent.py "$ROOT" pressure.json > pressure-independent.json
```
