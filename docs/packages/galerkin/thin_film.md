# Thin-film flow by the Reynolds equation

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thin_film.md)

`galerkin.thin_film` computes the pressure in a film much thinner than it is wide: oil in bearings, with the breaking up of the film (cavitation), gas in bearings and
sliders with slip at small gaps, and the squeezed air under a vibrating MEMS plate. The film's mid-surface is a planar triangle mesh; the gap is data. SI units. JSON documents run it as [`flow.thin_film2d`](../simcase/thin_film2d.md).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.thin_film import solve_liquid_film, solve_squeeze_film

pad = rectangle_mesh(0.05, 0.05, 40, 40)                                              # 50 mm x 50 mm
r = solve_liquid_film(pad, gap=lambda p: 40e-6 - 4e-4 * p[:, 0], dynamic_viscosity=0.02,
                      wall_velocity={"lower": (5.0, 0.0)}, cavitation_pressure=0.0,
                      prescribed_pressure=dict.fromkeys(("left", "right", "bottom", "top"), 0.0))
r.force, r.film_friction_force["lower"], r.outward_volumetric_flow_rate

plate = rectangle_mesh(400e-6, 200e-6, 40, 40)                                         # a MEMS plate over a 2 um gap
s = solve_squeeze_film(plate, gap=2e-6, dynamic_viscosity=1.8e-5, absolute_pressure=101325.0, displacement=1e-9, frequency=1e5,
                       vented_tags=("left", "right", "bottom", "top"), slip_model="first-order", mean_free_path=68e-9)
s.film_stiffness, s.film_damping_coefficient
```

## Equations

With the gap `h`, the viscosity `mu` and the mean wall velocity `U = (U_lower + U_upper)/2`:

| Function | Equation |
|---|---|
| `solve_liquid_film`, `solve_transient_liquid_film` | `div(-(h^3/12 mu) grad p + theta h U) + d(theta h)/dt = 0` with `p >= p_c`, `theta <= 1`, `(p - p_c)(1 - theta) = 0` |
| `solve_gas_film` | `div(-(p h^3 Q/12 mu) grad p + p h U) = 0`, isothermal ideal gas |
| `solve_squeeze_film` | `div((p_a h^3 Q/12 mu) grad p) + i omega (h p + p_a w) = 0`, phasors `exp(-i omega t)`, about rest |

`theta` is the film fraction, the part of the gap that liquid fills. `Q` is the slip factor of the Knudsen number `Kn = mean_free_path p_a/(p h)`: 1; `1 + 6 ((2 - a)/a) Kn`
(`"first-order"`, `a` the accommodation coefficient); or `1 + 9.638 Kn^1.159` (`"veijola"`).

**Cavitation.** `"mass-conserving"` (the default; Jakobsson, Floberg and Olsson) lets the film break up and form again without losing liquid. `"reynolds"` (Swift and
Stieber) only keeps `p >= p_c`; the published bearing tables use it, but it creates liquid in the ruptured zone, and `balance_residual` then says how much. What it creates at an edge at the cavitation pressure is not counted as inflow there. `"none"` allows any pressure
and warns below -101325 Pa, which takes your pressures as relative to one atmosphere (gauge); with absolute pressures, look for negative values yourself.

## Inputs

- `gap`: a scalar, nodal values, a callback of points, or a table per region, which may jump (a step bearing). **It is fixed in space.** If the wall whose shape makes the gap vary carries
  that shape along, say so with `gap_moves_with="lower"` or `"upper"`: the term `dh/dt = -U . grad h` is added, steps of the gap between regions included. Without it such a problem gets the wrong sign or size.
  `film_gap_rate` gives any other `dh/dt`. Both are solutions of one instant and are refused with `"mass-conserving"`, where the change of `theta` would be unknown: use
  `solve_transient_liquid_film`, whose gap is a callback `(points, t)` or one row of nodal values per instant.
- `wall_velocity`: `{"lower": (Ux, Uy), "upper": (Ux, Uy)}` in m/s; a wall left out is at rest.
- `prescribed_pressure`: at least one edge tag; without one the pressure level (and the oil content) is not determined, and the call is refused. Every separate piece of the mesh needs one. Other exterior edges are sealed.
- An edge above the cavitation pressure is full film. **An edge at the cavitation pressure only drains.** The one supply there is what the walls carry in; it is flooded
  unless `prescribed_film_fraction` says otherwise; a fraction below 1 at an edge above that pressure is refused.
- `periodic_tags`: two edges that are translates of each other, joined: a full journal bearing unwrapped to `x = R theta`. `film_resultant(mesh, pressure=, direction=)` gives its
  load components with `direction = (cos theta, sin theta)`. 
- **A film needs a supply.** If every prescribed edge of a piece of film is at the cavitation pressure and the walls carry no liquid in through one, the film runs empty. With
  `"mass-conserving"` the call is refused and says so: give a groove, an inlet or a side a higher pressure, prescribe the edge through which the walls carry the liquid in, or use `"reynolds"`, which assumes a flooded film.
- `absolute_pressure` is the ambient pressure of a gas film: `force` counts from it, flow rates are measured at it, and `mean_free_path` holds at it.

## Results

Pressure and film fraction per node, `outward_volumetric_flow_rate` per tag, `force` (the integral of the pressure) and `moment`, `film_friction_force` on both walls, `balance_residual`, and
`validity`, the numbers behind the warnings. With slip the wall-driven shear of a gas is `mu dU/(h (1 + 2 ((2 - a)/a) Kn))`; with `"veijola"` the friction is `None`, because
that law describes pressure-driven flow only. For a squeeze film `int p (w/z) dA = -(k - i omega c) z`, with `z` the largest displacement.

## When the thin-film assumption fails

The solvers return a result and warn (`ThinFilmWarning`) when:

| Number | Above | Why |
|---|---|---|
| gap slope | 0.3 | in a plane wedge the model's flow resistance is 0.35 % low at a slope of 0.1, 3.1 % at 0.3, 8.1 % at 0.5 and 27 % at 1 (exact radial Stokes flow) |
| gap over width (2 area / open edge length) | 0.025 | the pressure outside the open edges is neglected; about 10 % in damping here, if a plate acts about 1.3 gaps wider, a figure seen only as a secondary citation |
| `rho U h^2/(mu L)` or `rho omega h^2/mu` | 1 | inertia of the film; checked only when `mass_density` is given, else `None` |
| `rho U h/mu` | 1000 | possible turbulence, an order of magnitude; also needs `mass_density` |
| Knudsen number | 0.01, 0.1, 880 | no slip, `"first-order"`, `"veijola"`; checked when `mean_free_path` is given |
| displacement over gap | 0.1 | the squeeze film is linear |
| cell Peclet number (gas) | 2 | the wall-driven gas flux is central: refine along the motion, near the trailing edge first |
| `gap_change_per_element`, the gap's relative change within an element along the flow | 0.13 | see below |

**Elements across a closing gap** (added 2026-12-24). An element takes the mean of `h^3`, which is exact across the flow; along the flow the resistance needs the mean of `h^-3`. A pad that closes 14.9 times with
5 elements along it carried 32 % less load and 40 % more flow than the closed form, with no word. The number is each triangle's largest gap over its smallest, less 1, times the cosine between the gap's and the pressure's gradient,
as a root mean square weighted by the dissipation of the pressure-driven flow; the warning says how many times smaller the elements should be. The solution is unchanged.

| Check (registered before the judged runs) | Criterion | Measured |
|---|---|---|
| 720 new document films with a closed form (pads in oil and air, journals, steps, squeezed strips): off by more than 5 % without a warning | 0 | 0 of 23: met |
| 900 new films against a fine grid (gaps that close obliquely, linearly, exponentially, as a parabola or a journal; wall- and pressure-driven, squeezed), those over 5 % with 12 or more elements along them: not warned of | at most 3 % | 2 of 64, 5.9 and 6.0 %: **registered, not met** |
| films within 1 % that get this warning, both samples | at most 1 %; oblique gaps 3 % | 0 of 867; 0 of 106: met |
| after the advice the error is within 5 %, and at most 10 % still warn | all | 50 of 50 quiet and within 5 %: met |

This is the third form. The first two took the largest ratio of any triangle that mattered: an independent review found that a narrow corner the flow avoids then raised 32 false warnings on 88 films whose gap closes obliquely.
A second review of this form with 1,050 further films: 23 of 514 within 1 % are warned of (4.5 %, over the 1 % above), 13 wall-driven parabolic gaps with 37 to 44 elements and 10 gas pads with 25 to 37, all 0.6 to 1.0 % off and at 0.13 to 0.17; 5 of 229
over 5 % are missed, all with fewer than 12 elements, none of 122 with more.

## Method

P1 pressure on vertex-centred control volumes (the median dual). The pressure term is the P1 stiffness matrix with the exact mean of `h^3` per triangle; the wall-driven flux
crosses each dual face with `h` linear and `theta` of the upwind node. Each node is either full or ruptured, and an active-set iteration finds which; every node's
balance then holds to rounding. A front can move one cell per iteration, so a fine mesh with a long ruptured zone takes hundreds of cheap linear solves. The gas film
uses Newton's method with the exact Jacobian and, if needed, a ramp of the wall speed. The squeeze film is one complex linear solve.

## Limits

- No heat, no pressure-dependent viscosity, no elastic walls (the lubricated contact of two cylinders is in [`galerkin.elastohydrodynamic`](elastohydrodynamic.md)), no film inertia, no perforated plates, no correction for open edges.
- No gas film in time and no dynamic coefficients of gas bearings. The squeeze film is linearised about rest at uniform pressure.
- **Few elements along the film are not always warned of.** With fewer than about 12 from one open edge to the next, the force can be off by more than 5 % without a warning, even where the gap is uniform: the pressure is linear in each
  element and its crest is cut. In the sample above 21 of 271 such films over 5 % were missed, the worst 36 % off with 5 elements. Halve the elements to check.
- `theta` is first order in the cell size, and the front lies somewhere inside one cell. The transient solver is first order in time.
- Obtuse triangles can push `theta` slightly outside 0 to 1 (down to -0.009 was seen); the liquid balance still holds. Use right or acute triangles in a ruptured film.
- Forces are those of the pressure on the flat mid-surface and of the shear on the walls. On an inclined wall the pressure also has a tangential part, `int p grad h dA`, which is not included.

## Validation

Gates G1 to G21 were registered on 2026-12-23 before the module existed and changed once, after an independent review and before any run. G9b and the second form of G3 were added after those runs, at a second review, and before they were run themselves. Tests:
`tests/galerkin/test_thin_film.py`; references: `tests/galerkin/thin_film_references.py`.

| Gate | Reference | Bound | Measured |
|---|---|---|---|
| G1 infinite slider, 64 cells | closed form | 1e-3; order 1.9 | load 4.5e-4, friction 4.6e-5, flow 4.3e-5; order 2.00 |
| G2 step bearing | closed form | 1e-10 | met |
| G3 full journal, joined by `periodic_tags`, 180 cells | Sommerfeld | 2e-3 | met |
| G4 long journal, `"reynolds"`, 360 cells | 1D quadrature | load 0.5 %, attitude 0.3°, rupture 1.5 cells | 2.1e-4, 0.002°, 1.33 cells |
| G5 narrow limit, L/D = 0.02 | Ocvirk | 1 % | 0.44 %, 0.49 %, 0.67 % |
| G6a finite bearing, L/D = 0.5 and 1, 28 rows | Lund and Thomsen, Table 1 | S 3 % plus rounding, load direction 1°, side flow 3 % | 1.2 %, 0.38°, 2.6 % |
| G6b its stiffness and damping, 48 values | same | 5 % or 0.1 | largest difference 0.02 |
| G7 rupture and reformation, 180 to 1440 cells | 1D closed form | load 1.2 × cell size, fronts 2 cells | 0.009 × cell size, 0.71 cells |
| G9b opening plates, 1600 steps per unit time (added later) | front equation, solved apart | centre pressure 1 % of the edge pressure up to rupture, then front 2 cells | 0.48 %, 0.59 cells |
| G8 liquid balance, finite ruptured bearing | — | 1e-10 per bearing, node and sub-region | 3e-15, 1e-16, met |
| G10, G20 gas slider, Lambda 10 to 1000, three slip laws | 1D ODE | load and friction 0.5 %, flow 0.1 % | 5.8e-5, 5.4e-6, 1.8e-5 |
| G11 rectangular plates, squeeze number 1 to 100 | Blech's series | 0.5 %; order 1.9 | 0.23 %; order 1.99 |
| G12 wide plate and disc | closed forms | 0.2 %, 0.5 % | 0.024 %, 0.20 % |
| G13 manufactured solutions, distorted meshes | — | order 1.9 | met, liquid and gas |
| G14 to G16, G18, G19, G21 | slip as a viscosity, units, warnings, axes, moving gap, mean of `h^3` | see the tests | met |

- **G11 at squeeze number 1000: registered, not met.** On the registered 64 × 64 uniform cells the damping is 1.06 % (square) and 2.05 % (2:1) low against a bound of 0.5 %; the stiffness meets it. The pressure falls to ambient within
  two cells of the edge. A graded mesh of the same size, chosen afterwards, meets the bound for both: grade the mesh towards vented edges when the squeeze number is large.
- **G9, plates that open and close: registered, not met.** The liquid balance holds to 1e-14 in every step, but with the registered 400 steps the front is more than 2 cells off at 3 of 285 instants and the centre pressure more than 1 % off at 37 of 96, by up to 7.7 %. Backward
  Euler takes the gap's rate half a step late, which shows when the film has just ruptured and when the plates come to rest. With 800 steps the front meets its bound and the largest pressure error halves: halve the step to check a transient result.

The finite-bearing reference is J. W. Lund and K. K. Thomsen, "A calculation method and data for the dynamic coefficients of oil-lubricated journal bearings" (year not confirmed), read as page images. One entry is damaged in
the scan: S at L/D = 0.5, eccentricity 0.165, reads 2.534 or 2.634. It was read as 2.634, which continues the column, before any run; the solver is 0.13 % from that. Read as 2.534, the row would miss by about 4 % against its bound of 3 %. Blech (1983) and Veijola et al. (1995) were not read: Blech's damping series was read in Sumali and Epp (2007, OSTI 1148221), and
both of its series were derived again and checked against the wide-plate solution; Veijola's law was read in Sumali and Epp (2006, OSTI 1264206). The Raimondi and Boyd tables were not available.
**Decided after a result was seen:**

- G7's 1 % on the film fraction leaves out the last ruptured node before the film forms again. Its cell holds the front, and at 720 cells its `theta` is 0.57 where the closed form gives 0.32.
- Two mistakes in the tests were corrected: the sub-region of G8 was ruptured throughout, and the starved-inlet test, which is not a registered gate, asked for 1e-9 where the upwind `theta` lies up to half a cell off.
- The stopping target of the gas film's Newton iteration now allows for the rounding of the pressures. Before that the case Lambda = 0.01 of G10 stopped without a solution.
- The graded mesh for squeeze number 1000, and the 800-step run of G9.
- The side flow with `"reynolds"` at first took off the liquid created at the ruptured part of an edge, as if it flowed in: 1.6 to 12.7 % low on 64 to 8 uniform cells. A third review found it; it is now within 0.2 % of the exact short-bearing value from 8 cells on. On the graded mesh of G6a the largest difference went from 2.4 % to 2.6 %.

Fifteen deliberate faults, from a wrong factor to a side edge that supplies oil, are each caught by the gate registered for them.
