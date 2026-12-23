# Elastohydrodynamic lubrication: the line contact

**English** | [한국어](../../locales/ko/pages/packages/galerkin/elastohydrodynamic.md)

`galerkin.elastohydrodynamic` computes the oil film between two cylinders pressed together so hard that they deform and the oil thickens: roller bearings, gear teeth, cams. It gives the
film thickness, the pressure with its spike near the outlet, and the friction, for a prescribed load per metre of depth. SI units. For films between stiff walls see [thin-film flow](thin_film.md).

```python
from galerkin.elastohydrodynamic import RoelandsViscosity, solve_line_contact

r = solve_line_contact(reduced_radius=0.01, force_per_depth=1e5, wall_velocity=(1.0, 1.1),        # steel rollers, 100 N per mm
                       youngs_modulus=(2.1e11, 2.1e11), poisson_ratio=(0.3, 0.3),
                       dynamic_viscosity=RoelandsViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2.2e-8))
print(r.statement)
r.smallest_gap, r.central_gap, r.hertz_pressure, r.film_friction_force_per_depth["lower"]
```

**The surfaces are taken as smooth.** Every result says so and gives its smallest film in micrometres (`statement`): 0.293 µm in this example. Compare it with the roughness of your parts. Where the
two are of the same size, the surfaces touch and this model does not hold.

## Equations

With `u` the mean wall speed and `x = 0` at the closest point of the undeformed cylinders:

| | |
|---|---|
| Reynolds | `d/dx(rho h^3/(12 mu) dp/dx) = u d(rho h)/dx`, `p >= 0`, the outlet found by the Swift–Stieber condition |
| Film | `h = h0 + x^2/(2R) - (4/(pi E')) int p(s) ln|x - s| ds`, `2/E' = (1 - nu1^2)/E1 + (1 - nu2^2)/E2` |
| Load | `int p dx = w`, which fixes `h0` |
| `RoelandsViscosity` | `mu0 exp((alpha p0/z)((1 + p/p0)^z - 1))`, `p0 = 1.9608e8 Pa`, `z = alpha p0/(ln mu0 + 9.67)` |
| `BarusViscosity` | `mu0 exp(alpha p)` |
| Density, `"dowson-higginson"` (default) | `rho/rho0 = (5.9e8 + 1.34 p)/(5.9e8 + p)`, `p` in Pa |

Steady, isothermal, Newtonian. Each body deforms as a half-space, which holds when the contact is much narrower than the parts.

## Inputs

- `reduced_radius`: `1/R = 1/R1 + 1/R2`; a bore has a negative radius. `force_per_depth`: the load in N per metre of depth.
- `wall_velocity`: the speeds of the lower and the upper wall along `x`. The mean carries oil in and must not vanish; the difference only shears it.
- `dynamic_viscosity`: a number for constant viscosity, or one of the two laws.
- `compressibility`: `"dowson-higginson"` or `"none"`. **Keep the default unless you compare with a calculation at constant density**; see below.
- `inlet_length`: how far upstream of `x = 0` the oil fills the gap. Left out, it is long enough to flood the contact.
- `node_count`: 800 by default. `rigid=True` leaves the deformation out.

## Results

Position, pressure, gap and film fraction along the line; the smallest and the central gap, the outlet and the spike; Hertz's half width and pressure; Moes' load and material parameters `M` and `L`; the flow; the
shear force on both walls; and `validity`, the numbers behind the warnings. The friction is that of an isothermal Newtonian oil: with sliding under high pressure it comes out far too large (0.24 of the load in the example), because real oil heats up and yields.

If the calculation stops, `ElastohydrodynamicConvergenceError` says why and how far it came. No unfinished film is returned.

## A constant density can leave the spike without a bound

At constant density the pressure spike grows without limit as the oil thickens more strongly with pressure. Raising `alpha` at a fixed load, with the Barus law and `M = 20`:

| Height of the spike over Hertz's pressure | 1.23 | 1.45 | 1.75 | 2.05 | 2.35 | 2.65 | 2.95 | 3.25 | 3.55 |
|---|---|---|---|---|---|---|---|---|---|
| `L` | 5.62711 | 5.68873 | 5.71407 | 5.72068 | 5.72239 | 5.72282 | 5.72293 | 5.72295 | 5.72296 |

The limit of `L` is about 7.07 at `M = 5`, 6.3 at 10, 5.72 at 20, 5.13 at 50 and 4.755 at 100. The smallest film stays finite and tends to a value. Beyond the limit no bounded solution was found, and the call raises. A solver on a fixed grid may
still return an answer there, with a spike whose height the grid sets.

The density is what matters, not the viscosity law. At constant density the same happens with Roelands' law: at `M = 3.7`, `L = 12.3`, a steel roller at 1 m/s, both solvers of the validation lose the solution. With the Dowson–Higginson density that contact has a
spike of 1.52, and the Barus oil at `M = 20`, `L = 10` one of 1.10. This is a numerical finding, not a proof.

## When the result cannot be trusted

The solver returns a result and warns (`ElastohydrodynamicWarning`) when:

| Number in `validity` | Limit | Why |
|---|---|---|
| `pressure_viscosity_exponent`, `alpha` times Hertz's pressure | above 15 with the Barus law | the law overstates the viscosity by orders of magnitude |
| `spike_step`, the pressure step next to the spike over Hertz's pressure | above 0.1 | the grid sets the height of the spike; the film is less affected |
| `gap_slope`, where the pressure is above 1 % of its largest value | above 0.3 | the Reynolds equation and the parabolic gap no longer hold |
| `outlet_nodes`, between the smallest film and the outlet | below 10 | the smallest film is 0.4 to 0.7 % low at this limit |
| `inlet_length_ratio`, over the length a flooded inlet needs | below 1 | the smallest film is 1 to 2.5 % low at this limit |

## Method

P1 pressure on control volumes along a graded line of nodes, gathered at both edges of the contact and at the spike. The deflection of a P1 pressure is integrated exactly, `rho h` crosses a face by a second-order upstream
difference, and Newton's method with the exact dense Jacobian solves for all pressures and `h0` together. The start is a contact with constant viscosity at a low speed; speed and then `alpha` are raised to their values. 800 nodes take 0.5 to 3 s.

## Limits

- One line contact, steady. No point or elliptic contact, no start, stop or impact, no waviness or roughness.
- No heat, no shear thinning, no limiting shear stress: do not use the friction of a sliding contact.
- Bodies of any other shape than a half-space, coatings and plastic deformation are not covered.

COMSOL covers several of these. Its examples include a bearing whose shaft and housing are solids of any shape and a sphere pushed at an elastic wall in time, and users' papers add heat and shear thinning. Its documentation was not read for this comparison.

## Validation

Gates E1 to E15 were registered on 2026-12-23, before the solver existed, and amended three times before it was judged, by an independent review and by the finding above. All are met. Tests: `tests/galerkin/test_elastohydrodynamic.py`. The second solver,
`tests/galerkin/ehl_second_solver.py`, shares neither code nor method: polynomials of degree 5 on adaptive panels satisfy the once-integrated equation at Gauss points, with the outlet and the spike as unknowns.

| Gate, `(M, L)` | Reference | Bound | Measured |
|---|---|---|---|
| E1 Hertz's pressure flattens the contact, 200 cells | exact | 1e-3 of `a^2/(2R)`; order 1.1, or 1.4 inside `0.8a` | 8.3e-4; order 1.2, 1.4 |
| E2 rigid, constant viscosity | quadrature | 2e-3 | 7.4e-4 |
| E3 rigid, Barus: (0.1, 1), (0.1, 10), (0.73, 10) | quadrature | 5e-3 | 7.4e-4 |
| E4 rigid, on the same gap | `galerkin.thin_film` | load 5e-3 | met; friction within 5e-3 too |
| E5 Barus, constant density: (5, 0), (20, 0), (200, 1), (20, 5), (5, 6), (20, 5.5), (100, 4) | second solver | films 0.5 %, largest pressure 1 %, outlet 0.01 `a` | 0.04 %, 0.21 %, 0.002 `a` |
| E6 Roelands, Dowson–Higginson: (20, 5), (20, 10), (100, 10) | second solver | as E5 | 0.05 %, 0.001 %, 0.0008 `a` |
| E7 films of Higashitani et al., Table 2: (0.1, 10), (0.73, 10), (200, 1), (200, 10) | published | 0.3 %, 1 %, 3 %, 3 % | 0.28 %, 0.66 %, 0.06 %, 0.18 % |
| E8 elastic, constant viscosity, `M` = 200 to 2000 | `2.05 M^(-1/5)` | exponent 0.01, constant 5 % | -0.202, 2.01 |
| E9 the same `M` and `L` from other SI data | — | 1e-8 | 4e-16 |
| E10 100 to 1600 nodes, (20, 5) | — | order 1.5; 800 nodes 0.5 % | order 2.3; 0.02 % |
| E12 warnings and refusals | see the tests | each on one side of its limit | met |
| E14 the spike: (20, 5) Barus at constant density, (20, 10) Roelands with Dowson–Higginson | second solver | place 0.01 `a`, height 2 % | 0.0001 `a`, 0.21 % |
| E15 Barus at constant density, (20, 10), beyond the limit | — | no unmarked answer | the call raises |

E11, the load and the flow, holds to 1e-10 but is an identity of the scheme. E13 repeats all gates with the instruction sets of an older processor.

- **E7:** the paper does not state its material data. The gate was judged with `alpha = 2.2e-8 1/Pa`, `mu0 = 0.04 Pa s`. With 1.5e-8 and 0.01 the four films differ by 0.33, 0.40, -0.30 and -3.0 %; with 3.0e-8 and 0.1 by 0.25, 0.87, 0.12 and 1.9 %. Judged with the second set, the first film would miss its bound of 0.3 %.
- Sources: M. Higashitani, S. Kawabata, M. Björling, A. Almqvist, Tribology Letters 70 (2022) 86. The tables of Venner and Lubrecht were not available; the second solver stands in for them. Moes' interpolation formula for line contacts is not used,
  because no version found reproduces the values printed for it. The 2.05 of E8 comes from a secondary source.
- (5, 10), (20, 10) and (100, 10) with the Barus law at constant density were first registered as comparisons in E5; no bounded solution was found for them, and the last three pairs of E5 replaced them before any run.

**Decided after a result was seen:** the limits of `outlet_nodes` and `inlet_length_ratio`, set from measured errors; the part of the film in which `gap_slope` is taken; and the default density, which was to be constant until ordinary steel rollers turned out to
have no bounded solution with it. No gate or bound was changed.

Nine registered faults, from half the deflection to a first-order upstream difference, are each caught. The halved deflection is caught by E5 and not by E1, as registered, because E1 sets the factor itself.
