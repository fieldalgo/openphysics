# Elastohydrodynamic lubrication: the point contact

**English** | [한국어](../../locales/ko/pages/packages/galerkin/elastohydrodynamic_point.md)

`galerkin.elastohydrodynamic.solve_point_contact` computes the oil film between a ball and its race, or any two bodies that touch at a point and flatten to a circle or an ellipse. For a prescribed force it gives the
film thickness, the pressure and the friction. The oil laws, the density and the assumptions are those of the [line contact](elastohydrodynamic.md); SI units.

```python
from galerkin.elastohydrodynamic import RoelandsViscosity, solve_point_contact

r = solve_point_contact(reduced_radius=(0.01, 0.01), force=20.0, wall_velocity=(1.0, 1.1),        # a steel ball of 20 mm on a plate, 20 N
                        youngs_modulus=(2.1e11, 2.1e11), poisson_ratio=(0.3, 0.3),
                        dynamic_viscosity=RoelandsViscosity(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2.2e-8))
print(r.statement)
r.smallest_gap, r.central_gap, r.hertz_pressure, r.film_friction_force["lower"]
```

**The surfaces are taken as smooth.** Every result says so and gives its smallest film (`statement`), 0.163 µm in this example. Compare it with the roughness of your parts.

## Equations

`x` runs along the motion, `y` across it, and `x = y = 0` is the closest point of the undeformed bodies:

| | |
|---|---|
| Reynolds | `d/dx(rho h^3/(12 mu) dp/dx) + d/dy(rho h^3/(12 mu) dp/dy) = u d(rho h)/dx`, `p >= 0`, the outlet found by the Swift–Stieber condition |
| Film | `h = h0 + x^2/(2 Rx) + y^2/(2 Ry) + (2/(pi E')) int p/r dA`, `2/E' = (1 - nu1^2)/E1 + (1 - nu2^2)/E2` |
| Force | `int p dA = F`, which fixes `h0` |
| Moes' parameters | `M = F/(E' Rx^2 (2U)^(3/4))`, `L = alpha E' (2U)^(1/4)`, `U = mu0 u/(E' Rx)`, `u` the mean wall speed |

## Inputs

- `reduced_radius`: `(Rx, Ry)`, along and across the motion, `1/Rx = 1/Rx1 + 1/Rx2` and `1/Ry = 1/Ry1 + 1/Ry2`. A groove has a negative radius. The motion must run along one of the two principal directions.
- `force`: the load in N. The other inputs are as for the [line contact](elastohydrodynamic.md#inputs).
- `inlet_length`: leave it out for a contact with plenty of oil. Given, the oil starts there and the pressure is zero at the edge of the grid.
- `node_count`: nodes along and across the rectangle, 129 by default; one number or two, the second odd.

## Results

`pressure`, `gap` and `film_fraction` on the grid `position_x` by `position_y`; the smallest and the central gap; Hertz's half widths, pressure and approach of the dry contact; `M` and `L`; the friction on both bodies; `validity`,
the numbers behind the warnings. Do not use the friction of a sliding contact: the oil here neither heats up nor yields, and in this example the friction comes out at 1.9 times the load.

`force_beyond_grid` is the part of the load carried by oil outside the grid. Between lightly loaded or stiff bodies the pressure fades slowly, and without this part their film came out 10 to 15 % too thin.

If the calculation stops, `ElastohydrodynamicConvergenceError` says why. No unfinished film is returned.

## The working range

Measured on 144 contacts of steel with 129 nodes each way: `Rx` 3, 10 and 50 mm, circular and with `Ry/Rx` 2 and 6.7, Hertz pressures of 0.6, 1.2 and 2.2 GPa, 0.05 to 15 m/s, `mu0` 0.01 to 0.4 Pa s.

- 134 are solved, half of them within 5 s, the slowest in 88 s.
- Ten stop. Seven run at 0.05 m/s with 1.2 or 2.2 GPa, where the film is very thin; three have an ellipse at 2.2 GPa and an oil of 0.4 Pa s.
- Thin films need more nodes. `validity["grid_error"]` estimates the error of the film from the change to the coarser grid, and warns above 0.03; 43 of the 134 warn. All 134 were run again with 257 nodes. The 17 whose smallest film was more than 5 % off, and the 18 whose central film was, all warn. Where it does not warn, the smallest film was at most 1.4 % off and the central film 2.4 %. **Above the limit take the number as a sign, not as the size of the error**: at `M` = 23,000 it said 23 % of a smallest film of 4 nm, and 257 nodes gave 23 nm.
- A run with 257 nodes takes about 25 s, for a thick oil up to 30 minutes.
- **Where the smallest film matters, use 257 nodes both ways.** 257 along the motion and 129 across take half the time and are enough for the central film, but the smallest film lies at the sides of the contact and needs the nodes across: it stayed more than 3 % off in half of the contacts that warn. With twice as many nodes along as across, `grid_error` can also miss that error: 1.7 % was given for one that was 5.6 % off. See [validation](#validation).
- Contacts that are long along the motion (`Ry < Rx`) are accepted, but no published value was compared for them.

## When the result cannot be trusted

The solver returns a result and warns (`ElastohydrodynamicWarning`) when:

| Number in `validity` | Limit | Why |
|---|---|---|
| `grid_error`, the estimated error of the central and the smallest film | above 0.03 | the grid is too coarse for the film; the true error may be several times the number |
| `grid_error` is None | always | the coarser grid, half the nodes each way, did not converge |
| the smallest film itself | below 1 nm | a few molecules are no continuous oil |
| `edge_pressure_step`, the pressure lost between the edge of the grid and the next nodes, over the largest pressure | above 0.01 | the grid ends inside the contact. The 134 contacts stay below 0.002 |
| `film_lost_beyond_grid` | above 0.02 | with `inlet_length` given to stiff bodies, oil outside the grid is left out |
| `inlet_length_ratio`, over the length a flooded inlet needs; None without `inlet_length` | below 1 | the film is about 1 to 3 % low at this limit |
| `pressure_viscosity_exponent`, `gap_slope`, `contact_width_ratio`, `roelands_exponent` | 15 with the Barus law, 0.3, 0.1, 1 | as for the [line contact](elastohydrodynamic.md#when-the-result-cannot-be-trusted) |

`spike_step`, the largest pressure step between neighbouring nodes over Hertz's pressure, is no warning. Above 0.5 the `statement` says that the grid sets the height of the pressure spike. 53 of the 134 contacts are above it, and 257 nodes do not change that; the film of the 47 that had no other sign was within 0.6 %.

Before it returns, the solver puts the pressure back into the equations. If more than 1e-8 of the flow or of the load is left over, it raises.

With `compressibility="none"` a thick oil can have a pressure spike without a bound, as in the line contact. The call raises when neighbouring nodes differ by more than Hertz's pressure.

## Method

A uniform grid over half the rectangle, mirrored in `y = 0`. The deflection is the sum of uniformly loaded rectangles, taken by a zero-padded fast Fourier transform. `rho h` crosses a face by a second-order upstream difference. Newton's method solves for all pressures and
`h0` together, with GMRES for its linear equations; an active set finds the outlet. The start has constant viscosity on a coarse grid, with a faster wall if needed; then the viscosity is raised, the wall slowed to its speed and the grid refined.
Without `inlet_length`, the edge of the grid takes the pressure `12 mu0 u |x|/((3 + 2 Rx/Ry) h^2)`, which solves the Reynolds equation around a parabolic gap, and its load outside the grid is counted.

## Limits

- Steady, smooth, isothermal, Newtonian; no starting, stopping, impact or spin, and no motion at an angle to the principal directions.
- Each body deforms as a half-space: no thin rings, coatings or plastic deformation.

## Validation

Gates P1 to P13 were registered on 2026-12-23, before the solver existed. Tests: `tests/galerkin/test_elastohydrodynamic_point.py`; the check of P13, `tests/galerkin/ehl_point_residuals.py`, shares no code with the solver. All pairs are `(M, L)`, `D = Rx/Ry`.

| Gate | Reference | Bound | Measured |
|---|---|---|---|
| P1 Hertz's pressure flattens the contact, `D` = 1 and 0.2, 64 cells | exact | 1e-2 of the approach, order 1.1 | 1.6e-4, 3.5e-4; order 1.8, 1.7 |
| P2 the Fourier sum | direct sum | 1e-12 | met |
| P3 rigid bodies, `D` = 1 and 0.4 | `galerkin.thin_film` on the same gap | load 1 % | 0.06 %, 0.03 % |
| P4 constant viscosity, (20, 0) and (100, 0) | `galerkin.thin_film` on the film returned | load 2 % | 0.15 %, 0.19 % |
| P5 Barus, (30, 2) | the reduced pressure by `galerkin.thin_film` | 2 % | 0.01 % largest, 0.12 % integral |
| P6 the ellipse of Nijenbanning et al., case B, `D` = 0.125, (1000, 5) | published | 3 % | 1.2 % smallest, 0.4 % central |
| P7 central over smallest film, 12 circular contacts, `M` 10 to 300, `L` 2, 5 and 10 | Chevalier, published | 5 % | largest 2.6 % |
| P8 the same `M`, `L`, `D` from other SI data | — | 1e-8 | 2e-16 |
| P9 33 to 257 nodes, (100, 5) | — | central film order 1.5; 129 nodes 2 % | order 1.9; 1.0 % central, 0.6 % smallest |
| P10 the whole rectangle | the mirrored half | 1e-9 | 5e-14 |
| P11 warnings and refusals | see the tests | each on one side of its limit | met |
| P13.1 the returned film from the returned pressure, four contacts | uniform rectangles; bilinear pressure by quadrature | 1e-3 of the central film; order 1 | 5e-14; order 1.2 to 1.9 |
| P13.2 the flow through control volumes by central differences, (30, 2) and (100, 5) with `D` = 0.2 | — | order 0.8 of P9's | 1.66, 1.58 against 1.50 |
| P13.3 the load by Simpson's rule | the force given | 2e-3 | 4e-4 |

P12 repeats the gates with the instruction sets of an older processor. The band that P13.2 leaves out around the outlet and the spike holds 2 to 9 % of the loaded nodes on 65 to 257 nodes.

These bounds were missed or could not be judged. They are kept as registered:

| Gate | Bound | Result |
|---|---|---|
| P6 case A, `D` = 0.125, (221.6, 12.74) | 3 % of 1.268 and 1.436 µm | **registered, not met**: 1.330 and 1.518 µm, 4.9 and 5.7 % higher |
| P7, the row `L` = 0, constant viscosity | 5 % | **registered, not decidable**: 0.2 to 1.7 % off at the wall speed used for the line contact, 4.3 to 5.8 % at that of `L` = 2 |
| P9, order of the smallest film | 1.5 | **registered, not met**: 1.33 |
| P13.1, bilinear pressure at 65 nodes, (30, 2), (100, 5), (30, 10), and (100, 5) with `D` = 0.2 | 1e-3 of the approach | **registered, not met**: 1.4e-3, 1.8e-3, 5.8e-3, 1.5e-3 |
| P13.2, order of the flow left over, (100, 5) and (30, 10) | 1.50, 0.8 of P9's order | **registered, not met**: 1.46 and 1.32 |
| A1, 257 nodes along and 129 across bring the films of the contacts that warn within 3 % of the reference | 90 % of the 19 contacts judged | **registered, not met**: 9 of 19, 47 % |
| A2, on that grid every contact still more than 3 % off warns | all 10 | **registered, not met**: 8 of 10; the other two were 3.2 and 5.6 % off, with a `grid_error` of 1.3 and 1.7 % |

- **P6 case A:** the published grid starts 2.5 half widths upstream, which starves this contact of oil. On that domain this solver gives 1.267 and 1.432 µm, within 0.3 %, and 0.250 and 0.286 µm for case B. The line-contact solver, at the same Hertz pressure and half width, gives 1.330 and 1.518 µm. Both were found after the miss.
- **P7, `L` = 0:** with the Dowson–Higginson density the ratio depends on the pressure in the contact, and the registration did not fix the wall speed that sets it. With a constant density the ratios are 7.8 to 9.3 % above the published ones.
- **P9:** the smallest film is taken at a node, and the nodes do not fall on its place in the same way on every grid.
- **P13.1:** the difference falls with order 1.2 to 1.9 and is below 1e-3 at 129 nodes for three of the four contacts (3e-4, 6e-4, 2.9e-3, 4e-4). It contains the error of the solver's own rule, a uniform pressure in each cell.
- **P13.2:** at (30, 10) the spike is steep on a uniform grid.
- **A1, A2:** the central film was within 3 % in all 19, the smallest in 9, because it lies at the sides of the contact, where the nodes across count. A3, at most 0.6 of the time of 257 nodes both ways, is met with 0.51. The criteria were registered on 2026-12-24, before any of these runs. The 43 contacts that warn were split in two halves. The first half chose the grid: 257 by 129 repaired 7 of 16, 257 by 65 5 and 193 by 129 10; none reached 90 %, and the rule then sent 257 by 129 on. The reference has 257 nodes both ways, or 385 where that run warns itself; eight contacts have none that is quiet and were not judged. The advice stays at 257 nodes both ways.

**What the evidence is worth.** Chevalier's ratios are taken from a later paper that does not state the oil laws behind them. Agreement within 5 % is weak evidence. P3 to P5 use the other engine of this project, which shares its authors but no code. There is no second coupled solver for the point contact; P6 and P13 carry the coupled solution.

Reported without a bound:

- At `M = 1000` the ratio of the films is 9 to 14 % below Chevalier's.
- **Hamrock and Dowson, all 34 tabulated contacts**, on 257 nodes: the smallest film is 2.9 % off on average and 8.6 % at most, the central film 4.4 % on average and 16 % at most, in the circular contact, where their own formula misses their value by 9.4 %. The report does not give the viscosity or the elastic modulus. Taken here: `mu0 = 0.04 Pa s` and `E' = 2.28e11 Pa` for steel. At fixed dimensionless groups a viscosity 20 times as high changes the films by 2 %, but half or one and a half times the modulus changes them by 3 to 7 %, because the density depends on the pressure in Pa.
- Long ellipses, `D` = 0.2, 0.1 and 0.05, have central films of 0.991, 1.002 and 1.013 of the line contact's.
- Not compared: Table 3 of Nijenbanning et al., ratios printed to one decimal.

**Amended on 2026-12-23, after the gates were judged:** the limit of `spike_step` was 0.1, and 123 of the 134 contacts warned. It was raised to 0.5 on the condition, written before the comparison was run, that every contact whose smallest film is more than 5 % off warns through `grid_error`. That holds.

**Amended a second time, on 2026-12-24, after the counts were seen:** the pressure step is no longer a warning. With it 94 of the 134 contacts gave a warning of some kind, without it 47 (35 %): 43 for `grid_error` and 4 for the slope of the gap. The first count, 90 and 43, had left out the slope. Faults were put into the solver first, to find any that only the pressure step told of: an unconverged pressure, a disturbed one, and a grid that ends inside the contact with 80 nodes or fewer. A wrong load was told by nothing. A reviewer also found films up to 60 % too thin without any warning with 80 nodes or fewer in one direction, where no coarser grid was solved. The check of the equations and `edge_pressure_step` were added, and the film is now always compared with a grid of half the nodes each way. Each fault is refused or has its own warning.

**Decided after a result was seen:** the size of the grid and the pressure at its edge, after lightly loaded contacts were found to depend on the grid's size; the limit of `grid_error`; the preconditioner, which keeps the deflection of the node's own cell only; and the constant density of P3, P4, P5 and P8. No bound was changed.

Eleven faults, the registered ones and three of amendment 5, are each caught. Three results differ from what was registered. The halved deflection is caught by P13.1 and by no other quick gate. Exchanged radii are caught by P13.1 and P6, not by P3, which takes the returned gap. A film returned at another `h0` is
caught by P3, P4, P5 and P7, not by P13.1, which fits `h0`.

Sources: G. Nijenbanning, C. H. Venner, H. Moes, Wear 176 (1994) 217, Tables 1 and 2, with the limits extrapolated here at the first order the authors state; Chevalier's ratios in arXiv 0704.2356, Table 1; B. J. Hamrock and D. Dowson, NASA TN "Part III – fully flooded results" (1976).
