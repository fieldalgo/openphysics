# Solutes in variably saturated flow

**English** | [한국어](../../locales/ko/pages/packages/galerkin/richards_solute.md)

`galerkin.richards_solute` transports dissolved, non-volatile solutes (a salt, a tracer, a nitrate) through a
variably saturated soil whose water flow is the [Richards engine](richards.md)'s own solution, in 2D, per metre of
depth, in SI units. The coupling is one way: the solute does not change the flow.

```text
d[(W + rho_b K_d) c]/dt + div(q c - theta D grad c) = -mu_w W c - mu_s rho_b K_d c
theta D = (alpha_T |q| + D_w theta^(10/3)/theta_s^2) I + (alpha_L - alpha_T) q q^T/|q|
```

`c` is the concentration in the soil water (mol/m³), `W` the water the flow stores (`theta + S_s max(h, 0)`), `q`
the flow's Darcy flux, `rho_b` the dry bulk density, `K_d` the linear distribution coefficient, `mu_w` and `mu_s`
first-order decay rate constants of the dissolved and of the sorbed solute, `alpha_L` and `alpha_T` the
dispersivities and `D_w` the diffusion coefficient in free water, with the Millington–Quirk factor and the soil's
`theta_s` as porosity. The equation is the conservative form of van Genuchten and Alves (1982) with the dispersion
tensor of Bear as restated by Wexler (1992).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.richards import VanGenuchtenMualem
from galerkin.richards_solute import Solute, solve_richards_solute

mesh = rectangle_mesh(0.5, 1.0, 5, 20)      # m: tags left, right, bottom, top
soil = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                          van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=2.9e-6)
t = np.linspace(0.0, 86400.0, 25)           # s
salt = Solute(name="chloride", diffusion_coefficient=2.0e-9, longitudinal_dispersivity=0.02,
              transverse_dispersivity=0.002)
res = solve_richards_solute(mesh, solutes=(salt,), initial_concentration={"chloride": 1.0},
                            inflow_concentration={"top": {"chloride": 0.0}},
                            soil=soil, gravity_direction=(0, -1), time=t, initial_pressure_head=-1.0,
                            inward_volumetric_flux={"top": 1e-6}, free_drainage=("bottom",))
res.flow                                   # the RichardsResult, bit-identical to solve_richards
res.concentration["chloride"]              # (S+1, N) mol/m^3
```

## The method

- **One call.** `solve_richards_solute` takes every keyword of `solve_richards`, runs the flow exactly as
  `solve_richards` does (its result is `flow`, bit for bit) and records each accepted step and substep. It then
  transports the solutes on those records: each flow (sub)step is advanced by `m` equal backward-Euler transport
  substeps, the storage `S_i` linear in time between the step's ends and the element fluxes, drainage, loads and
  reactions held at their end-of-step values, as in the flow's own step. `m` is the smallest count for which the
  largest nodal Courant number is at most `maximum_courant_number` (default 1; `None` gives one substep);
  more than `TRANSPORT_SUBSTEP_LIMIT` = 10000 in one flow step is refused.
- **Storage and advection.** The storage is the flow's lumped `S_i = sum_e |e|/3 W_e(h_i)`, specific storage
  included, plus the sorbed capacity `P_i = sum_e |e|/3 rho_b K_d`. The advection uses the flow's element terms as
  median-dual pair fluxes `g_ij = (F_i - F_j)/3`, with the upstream node's value (`advection="upwind"`, the default)
  or the mean of the two (`"central"`). Dispersion is the P1 stiffness of the tensor above.
- **Uniform concentration.** With every inflow at `c0` and no evaporation, `c = c0` solves the discrete equations to
  rounding at every substep, because the storage, fluxes and exchanges are the flow's own and the flow solver's
  free-row residual is carried at the resident concentration (reported as `residual_species_rate_per_depth`).
- **Consistent mass** is refused (the solute matrix would not be an M-matrix). The function is transient only.

## Boundaries

| Water exchange | Solute |
|---|---|
| an inward-flux tag, the water a prescribed-head or held water-level node takes in | enters at the tag's `inflow_concentration` |
| water leaving through any tag (an outward inward-flux value is a withdrawal), drainage, seepage | leaves at the resident concentration |
| an atmospheric node | `J = c_rain min(P, max(a + E, 0)) - c max(-a - E, 0)`: `P` the rain part, `E = P - b` the evaporation, `a` the actual inflow |
| rain that runs off without entering | reported as `rejected_species_rate_per_depth`, not in the balance |
| rain on a dry atmospheric node | deposited; see below |

- **Rain and evaporation in one step.** Evaporation is pure water, so all the rain's salt stays: with 3 mm/day of
  rain and 2 mm/day of evaporation the salt load is `c_rain × 3 mm/day`, not `× 1`. The engine's potential is a net
  rate, so the rain part is given separately by `atmospheric_rain={tag: rain}` (the forms of
  `potential_inward_volumetric_flux`), or a tag is declared `"potential"` (pure rain) or `0.0` (pure evaporation).
  A tag whose potential is a constant declares itself; any other tag without an entry is refused, and a step whose
  rain part and potential give a negative rain or evaporation at a node is refused, naming the node and step. Only
  a tag that brings rain needs an `inflow_concentration`.
- **Nodes two atmospheric tags share** take each tag's concentration weighed by that tag's own rain at the node, and
  split the node's rates among the tags by the same weights (post hoc, review: a plain mean let the salt of a
  drizzle beside a downpour enter 3.5 times too strongly).
- **The deposit.** At a dry node (the soil there is drier than `critical_pressure_head`, so the flow takes no water
  in) the rain evaporates at once and leaves its salt on the surface: it is kept as a deposit `D_i`
  (`deposited_species_per_depth`, per node), counted in the balance, and dissolves into the node's water
  at the first substep in which the node is no longer dry. While a node holds a deposit its concentration is not
  defined and `concentration` holds NaN there; the minimum, maximum and negative counts use the finite values.
- **Inflow concentrations** are a constant, an object with `integral(t0, t1)` (its exact step mean; simcase passes
  its tables so), or a callback `(t)` whose 3-point Gauss–Legendre step mean is taken (post hoc, review: that rule
  misses a short pulse between its points or counts it several times; a plain callback still does, with no warning:
  a pulse over 0.52–0.58 or 0.20–0.45 of one step enters as 0, one over 0.45–0.55 4.4 times too strongly; give an
  `integral` for anything that changes inside a step). The solute entering in a step is the step
  mean of `c` times the step mean of the water: a concentration pulse and a rain pulse inside one step are averaged
  separately.
- `prescribed_concentration={tag: {name: value or callback (points[, t])}}` holds `c` at the tag's nodes (first-type
  inlet) for that solute only. The solute it takes in is the residual of those rows; it is the tag's
  `inward_species_rate_per_depth`, shared equally among the tags that hold a node (post hoc, review: a held tag of
  one solute set every other solute to 0 there, and the inflow was booked in no public rate).

## Results and warnings

`RichardsSoluteResult` holds, per solute, `concentration`, `stored_species_per_depth` (dissolved and sorbed),
`deposited_species_per_depth`, `inward_species_rate_per_depth` per tag, `runoff_species_rate_per_depth`,
`rejected_species_rate_per_depth`, `decay_species_rate_per_depth`, `residual_species_rate_per_depth`,
`relative_species_balance` (SM1) and `cumulative_relative_species_balance` (SM2), `minimum_concentration`,
`maximum_concentration`, `negative_node_count` and `molecular_diffusion` (False when `diffusion_coefficient` is left
out: no molecular diffusion); and `transport_substeps`, `maximum_courant_number`,
`maximum_numerical_dispersion_ratio` and `maximum_transverse_numerical_dispersion_ratio`.

- SM1 divides each step's defect by the largest step scale, at least `1e-6` of the largest stored amount and at least
  `100 eps` times the sum of `|(S_i + P_i) c_i|`.
- **Numerical dispersion.** The upwind scheme adds about `|q| l/2` along the flow (`l` the element's streamline
  length) and backward Euler `|q| |v| delta/2`; their ratio to the physical dispersion is reported always. Above
  `NUMERICAL_DISPERSION_RATIO_LIMIT` = 0.22 a front's spread is 10 % too wide (`sqrt(1 + r) - 1` at ratio `r`), and
  `warnings` says so with the number and the direction. A step counts this ratio only where its solved concentration's
  range over the body is above `RANGE_TOLERANCE` of its largest `|c|` (post hoc, recheck S6: a uniform concentration
  has no front to spread: the recheck's ditch with 3 mol/m^3 everywhere warned at 0.507 along the flow). Across the flow the upwind scheme adds crosswind dispersion;
  its ratio is `CROSSWIND_FACTOR |q| l_perp/(2 (theta D)_T)`, `CROSSWIND_FACTOR` = 0.706, with the same limit. It is
  weighed by the solved gradient, `rho_T D_T |g_perp| / (D_L |g_par| + D_T |g_perp|)`, and counts only where the
  gradient across the flow is at least `TRANSVERSE_GRADIENT_SHARE` = 0.1 of the body's largest gradient (post hoc,
  review: a vertical column, where nothing spreads sideways, warned at 3.25). It is 0 where the concentration's range
  over the body is below `RANGE_TOLERANCE` of its largest `|c|` (a uniform concentration's gradient is rounding: the
  second review's ditch with 3 mol/m^3 everywhere warned at 2.36) and on elements across whose flow the body is not
  wider than 1.5 element widths (a strip one element wide has no width to spread into). On elements
  elongated along the flow the transverse ratio overstates the crosswind part by about 2 (H2 below), so the warning
  comes early there, never late in the cases checked.
- **Under an evaporating surface** (post hoc, second review) upwind underestimates the salt built up beneath it even
  at a small ratio: the build-up layer holds its salt over a thickness `D/v`, which upwind widens by about `r`. Where
  an evaporating node's concentration has risen above every supplied one, its longitudinal ratio `r` (the largest of
  its elements') warns above `EVAPORATION_LAYER_LIMIT` = 0.1, and the sentence says the salt there may be up to about
  `EVAPORATION_LAYER_ERROR_SHARE` = 0.5 `r` low. In the reviewer's 12 columns (0.3 to 1 m of loam over a water table,
  0.3 to 3 mm/day, 20 to 400 days, `r` 0.094 to 0.193) the surface salt was low by 0.34 to 0.51 `r`, and every error
  above 5 % had `r > 0.1`. A first measure, calibrated on a misread column, is withdrawn. The surface salt also varies
  across a column's width at its end nodes; read its mean over the surface. The example uses 2 × 200 cells, where
  `r` at its surface is 0.07. Salt that builds up under the surface but stays at or below the highest supplied
  concentration gets no such warning, though upwind widens its layer the same way.
- **The supplied range** (post hoc, review). Where no water evaporates, no deposit dissolves and (for the lower end)
  nothing decays, the concentration stays within the range of its initial, inflow and prescribed values; when it
  leaves that range by more than `RANGE_TOLERANCE` = 1e-6 of the range's largest magnitude, `warnings` says so. Central
  advection at a front sharper than the mesh overshoots so (2.246 against an inflow of 2 in the review's case).
- **Negative concentrations** are not clipped. `NegativeConcentrationWarning` (the species engine's class and
  tolerance, 1e-3 of the solute's largest |c|) names each solute that falls below it. Dispersion on obtuse or
  anisotropic elements and central advection can make them; upwind advection with storage cannot.

## Validation

`tests/galerkin/test_richards_solute.py` (default) and `tests/galerkin/test_richards_solute_convergence.py`
(slow). The gates were registered before code and their bounds fixed by probes; a criterion the probes did not meet
is asserted at its measured value with a margin and listed below.

| Gate | Check | Bound | Measured (probe) |
|---|---|---|---|
| TU1–TU6 | uniform `c` through rain, drainage, ponding, runoff, exfiltration, seepage, water levels, specific storage, halved steps and transport substeps, both schemes | `max |c - 1|` ≤ 1e-11 | ≤ 2.1e-13 |
| TM2 | SM2 on every run | ≤ 1e-11 | ≤ 2.9e-13 |
| TE1, TE2 | evaporation leaves the salt; a water table brings it | 1e-12; 1e-11 | 4.0e-15; 2.5e-13 |
| TE3 | rain and evaporation in one step keep all the rain's salt | 1e-12; order ≥ 0.9 | 9.7e-15; 1.000 |
| TR1, TR2, TS1, TS2 | the solute of infiltration, runoff, exfiltration, seepage and drainage against the test's own assembly | 1e-12 | ≤ 1.0e-15 |
| TA1, TA2, TK1 | first- and third-type inlets, retardation, upwind, nz 50–400 | order ≥ 0.8 | 0.92–1.05 |
| TK2, TK3, TK4 | steady decay profile; sorbed decay; decay in a closed box | orders 0.8 / 1.6; 1e-12; 1e-12 | 1.04 / 2.20; 3.7e-14; 7.9e-14 |
| TD1, TD2, TD3 | rotation by 90° and 30°; Millington–Quirk diffusion (order ≥ 1.8) | 1e-12; 1.8; 1e-10 | 6.7e-16; 1.996; 7.8e-15 |
| TW1 central | Wexler's strip source (eq. 91a, checked against his sample problem 7) | order ≥ 1.6 | 1.64 |
| TX1, TX1B, TX2 | infiltration, drainage and evaporation against an independent method-of-lines solution | order ≥ 0.7 | ≥ 0.87 |
| TT1 (a), (c), TT2, TT3 | Courant limit; like for like; halved steps; substep counts | as registered | met |
| TP1 | the deposit on a dry node and its dissolution | 1e-12 | ≤ 5.6e-16 |
| H1, H3, H4 | the transverse ratio on unseen cases | within 25 % | −1.4 %, −8.4 %, +3.6 % |

### Misses against the registered criteria

The defect of SM1 on a run that exchanges almost no solute is the rounding of the stored amount itself. With a fixed
Courant limit and flow steps proportional to h, backward Euler's error is first order in h and wins on fine meshes.
The crosswind dispersion of the upwind scheme exceeds the small transverse dispersion of TW1 and TW2, and it depends
on the elements' shape. Each item keeps its registered bound; the tests assert the measured values with a margin.

- TM1 (SM1 ≤ 1e-11): registered, not met on TE1 (5.28e-10) and on TX2 at nz 100 and 200 (1.03e-11, 1.57e-11
  upwind; 1.30e-11 central at nz 200); the 100 eps floor does not move them.
- TA1, TA2, TK1 with central advection at Courant 0.05: registered order ≥ 1.6, not met (1.33–1.39 at the first
  mark); with the substep proportional to h² the order is 2.03 (TA2c).
- TW1 upwind: registered order ≥ 0.8, not met (0.67 and 0.61); TW2: the two lateral spreads differ by 1.83, registered
  more than 3.78 (5 × the finest error), not met.
- TT1 (b): registered within 10 % of the run on 60 s flow steps, not met (−18.1 %, −14.7 %; that run has the larger
  time error).
- H2 (the transverse ratio on cells twice as long along the flow): registered within 25 %, not met (−49 %).

## Limits

- One way: the solute changes neither density, viscosity nor conductivity. No solubility limit: evaporation
  concentrates without bound (the largest concentration is reported). No surface storage or mixing layer: rejected
  rain runs off at the rain's concentration.
- Upwind numerical dispersion along and across the flow, central advection's oscillations; no flux limiter.
  Backward Euler, first order in time; substeps follow a Courant limit, not an error estimate.
- Millington–Quirk with `theta_s` as porosity; linear equilibrium sorption; first-order decay without daughters;
  lumped mass only; per-tag rates at shared nodes are mesh dependent (as the flow's).
