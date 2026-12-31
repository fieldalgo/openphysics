# 2D transient conjugate heat transfer (advection–diffusion in time)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_conjugate_heat.md)

`galerkin.transient_conjugate_heat` solves heat transport through solid and fluid regions together in time, in
2D, per metre of depth, in SI units:

```text
rho_c (dT/dt + u . grad T) - div(k grad T) = Q(x, t)
```

It is the time-dependent form of [`galerkin.conjugate_heat`](conjugate_heat.md), on the same meshes, with the
same velocity inputs, boundary conditions, P1 or P2 temperature and SUPG. The temperature is one continuous field
over the whole mesh. The coupling is one-way: the velocity is given and the temperature does not act on it.
There is no buoyancy.

```python
from galerkin.transient_conjugate_heat import solve_transient_conjugate_heat
```

## Inputs

The arguments of `solve_conjugate_heat` keep their meaning (see its [Inputs](conjugate_heat.md#inputs)), with
these differences:

| Argument | Meaning |
|---|---|
| `volumetric_heat_capacity` | `rho_c`, the product of density and specific heat (rho × c), in J/(m³ K), not the specific heat `c` in J/(kg K); `> 0` in every region: a solid stores heat in time, so the steady engine's `0` for a solid is refused. A scalar or a region table. |
| `thermal_conductivity` | `k` in W/(m K), `> 0`, constant per region. A callable (a `k(T)`) is refused. |
| `prescribed_velocity` | As in the steady engine (a steady `StokesResult` or `NavierStokesResult`, a P2 array, a constant 2-vector or a callable `(x, y)`), all frozen in time; a callable `(x, y, t) -> (..., 2)`, evaluated at every stage time; or a `TransientNavierStokesResult` on the mesh or a sub-mesh of it, interpolated linearly between its stored times (a moving mesh, or a run outside the stored times, is refused). A table `{region name: velocity}` gives each region its own velocity in any of these forms, the regions not named at rest; the velocity may then jump across an interface. |
| `prescribed_temperature` | `{tag or dof index: K}`; each value may be a callable of `t`. Where two tags share a dof and give it different values, the tag that is a wall (the velocity zero at all its dofs, at `time[0]`) holds it when the other is not, as at an inlet beside a held wall; two walls, or two tags that are not walls, that disagree are refused (also mid-run, at the first time they differ). A connected part with neither a prescribed temperature nor a positive convection is insulated, and it is taken, unlike in the steady engine: `rho_c > 0` makes it well posed in time, as in [`galerkin.transient_heat`](transient_heat.md). Its temperature is stepped relative to its initial value at one dof, so that the rounding at absolute temperatures does not accumulate into its stored heat. The reported rates and balance closure are computed from the same relative temperature: started at 3000 K instead of 300 K they are the same to the bit (closure 3.4e-12 of the stored heat). The engine has no steady initial state, so no start is refused. |
| `heat_source_density` | `Q` in W/m³: a scalar, a region table, or a callback of the `(Q, 2)` positions or of `(positions, t)`. |
| `inward_heat_flux` | `{tag: q}` in W/m², each `q` a number or a callable of `t`. As in the steady engine, two tags on one edge may not both have a flux or a convection, and an edge of a prescribed temperature tag takes neither (temperatures given by dof index take every load). A flux and a convection on one edge add. |
| `convection` | `{tag: (h, ambient_temperature)}`, each a number or a callable of `t`. |
| `time` | Increasing output times in s, at least two. The first is the initial state's. |
| `initial_temperature` | K at the temperature dofs (`(n,)`, the nodes, then with P2 the midpoints of `edges`), or a scalar. Prescribed dofs take their values at `time[0]`, and the largest difference from the field given is reported. |
| `time_integration` | `"tr-bdf2"` (the default; L-stable, second order) or `"backward_euler"` (first order; the scheme of [`galerkin.transient_heat`](transient_heat.md)). |
| `time_step_limit` | The longest step in s. Adaptive steps never grow past it; by default it is `MAX_STEP_SHARE` (1/8) of the output interval the step lies in (near equilibrium the error estimate is 0 and the steps grew fivefold per step, past a load pulse between two stages). Fixed steps split each output interval into equal steps no longer than it; by default a fixed run takes one step per interval. It replaces `time_step` of the unreleased first version (no alias). |
| `breakpoint_times` | Times in s at which a load given as a function of time switches (its on and off times). No step crosses one: a step ends exactly at each, and the data of the steps on either side are evaluated `1e-9` of the step inside them (one-sided). A breakpoint at an output time is one-sided on both sides. The stored times of a `TransientNavierStokesResult` are breakpoints of the run. |
| `time_stepping` | `"adaptive"` (the default; TR-BDF2 only): error-controlled steps that land on every output time and breakpoint, with `relative_tolerance` (default `1e-6`) and `temperature_tolerance` (default `1e-6` K). `"fixed"`: one step per output interval and breakpoint, or equal steps of at most `time_step_limit`. Backward Euler needs `"fixed"`. |

A callable is read by its positional signature, which must be unambiguous: the frozen form (`f(x, y)` for a velocity, `f(points)` for a source), or the frozen form and one positional time, `f(x, y, t)`, `f(points, t)`, `f(t)` for a load. The time may be required under any name, and defaulted parameters after it are constants (`lambda t, p=p: ...`); or it may be defaulted when it is named `t` or `time` and is the one parameter after the required ones (`Q(p, t=0.0)` receives the time). Any other signature is refused with `ValueError`: `*args`, a required keyword-only parameter, and, when the time is not required, `**kwargs`, a keyword-only parameter (`Q(p, *, t=0.0)`), a defaulted parameter not named `t` or `time` (`Q(p, t_s=0.0)`) or other defaulted parameters (`Q(p, q=1e5, t=0.0)`, `u(x, y, U=1e-3, t=0.0)`). Bind such constants in a closure, or put them after a required time. A callable whose signature cannot be inspected (some builtins) is taken in its frozen form, and a load as `f(t)`.

## Results

`TransientConjugateHeatResult` (arrays are read-only):

| Field | Meaning |
|---|---|
| `time`, `temperature` | the output times (s) and the temperature at every one, `(Nt, n)` K |
| `edges`, `element_order`, `stabilization`, `time_integration` | as given; `edges` names the P2 midpoints |
| `step_size` | the accepted steps (s) |
| `heat_storage_rate_per_depth`, `generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`, `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`, `advective_heat_rate_per_depth` | the step-averaged heat rates, W/m: storage, the source, the heat injected by the prescribed temperatures, the prescribed flux out, convection out, and `int rho_c u . grad T`. The last is the net enthalpy leaving with the flow only when `div u = 0` and `rho_c u . n` is continuous across interior edges. Otherwise it differs from it by the divergence and jump terms that the steady engine reports |
| `exterior_enthalpy_outflow_rate_per_depth` | the net enthalpy `int rho_c T u . n` leaving through the exterior edges per step, W/m, the heat that leaves with the flow: the steady engine's `exterior_enthalpy_outflow_per_depth` by the same quadrature, averaged over the step with the weights of the step balance (TR-BDF2's three stages; the end of a backward Euler step) |
| `temperature_extremes_by_region` | {region name: (largest K, its time s, smallest K, its time s)} over the end state of every accepted step and the outputs, at the dofs of the region's cells (a dof two regions share counts to both) |
| `excursion_above_data`, `excursion_below_data` | the two sides of `temperature_excursion`, K |
| `step_error_estimate` | each accepted TR-BDF2 step's embedded error estimate, its largest over the free dofs, K, fixed steps too; `None` for backward Euler |
| `balance_gross_scale_per_depth` | the larger of each step's gross enthalpy through the exterior (`int rho_c \|T u . n\|`) and its stored heat at absolute temperature over the step, W/m: the scale at which the net balance terms are rounded |
| `reaction_heat_rate_at_output` | (Nt, n) the heat each prescribed dof puts in, W/m, averaged over the step that ends at each output time; zero at the first time and at the free dofs |
| `step_start_temperature_at_output`, `step_size_at_output` | (Nt, n) K and (Nt,) s: the start state and the size of the step that ends at each output time (the initial field and 0 at the first); the heat a part of the mesh stores in that step, its mass times (temperature − start) / size, is the storage in `reaction_heat_rate_at_output` |
| `balance_closure_per_depth` | storage − (generated + reaction − prescribed − convective − advective) per step, W/m: the solve's residual |
| `stored_heat_per_depth`, `generated_heat_per_depth`, `reaction_heat_per_depth`, `outward_prescribed_heat_per_depth`, `outward_convective_heat_per_depth`, `advective_heat_per_depth`, `balance_closure_heat_per_depth`, `exterior_enthalpy_outflow_heat_per_depth` | the run totals, J/m: each rate summed with the step sizes |
| `temperature_excursion` | the largest amount (K) by which the temperature at the output times leaves the range spanned by the initial field and by the prescribed temperatures and ambients at every stage time. The steps between the outputs are not judged: the first steps after an initial field that disagrees with a prescribed temperature (a quench) overshoot with the Galerkin mass for a few diffusion times of a cell, and refining does not remove that (water at 400 K held at 300 K: 3.4 % on 8 cells, 3.8 % on 64; the outputs every 100 s stay in range) |
| `initial_prescribed_mismatch` | the largest difference (K) between the initial field given and the prescribed values at `time[0]` |
| `accepted_steps`, `rejected_steps`, `factorization_count` | step counts and sparse LU factorizations made |
| `probe_cut_steps` | the adaptive steps the time-data probe cut (also counted in `rejected_steps`) |
| `peclet_number` | each triangle's cell Peclet number ρc \|u\| h / (2k), defined as in the steady engine, the largest over the output times |
| `time_step_limit` | the bound of the steps in each output interval, s (a fixed run without `time_step_limit`: the interval) |

Four warnings flag likely mistakes:

- `ExcursionWarning`: the excursion exceeds 1% of the range the data and the source explain. A heat source widens the
  data's range by the most it can heat or cool any point: the integral over the run of its largest `Q / rho_c` above
  the range and of its largest `-Q / rho_c` below it (the bound of the maximum principle with a source; with a
  callable, of the values at the stage times). 1 W/m³ for 20 s explains 4.8e-6 K, so the coarse P2 front's 1.1 K
  overshoot still warns beside it. A flux has no such local bound, so it excuses
  a side: one that heats (inward somewhere, or given as a function) the side above the data, one that cools (outward
  somewhere, or a function) the side below; both excuse both. The other side is still judged:
  `excursion_above_data` and `excursion_below_data` give the two sides, and the warning names the side it judges.
  Before 2026-12-24 any nonzero flux turned the warning off. An inward flux, however small, leaves an overshoot above
  the data silent. Convection only widens the range through its ambient temperature. The warning means an overshoot of a coarse mesh, of
  P2 at a sharp front, or of fixed steps too long for a sudden start.
- `AdvectedRegionsWarning`: one velocity, not given per region, moves every region with `rho_c > 0`, and there is more than one. A constant or a callable moves every region it is not zero in, a solid included. The engine cannot tell which region is meant to rest. Give `{region name: velocity}` for the fluid (the others rest), or a velocity that is zero in the solid. When a region with `rho_c > 0` rests, the engine does not warn: two fluid gaps beside a wall at rest are a confined flow. A flow result solved on a sub-mesh is zero outside it, so it does not warn either. Two fluid regions that are the whole body still warn; the region form silences it. A velocity that varies in time is judged at the stage times of every accepted step and warns once, so one ramped from rest warns too.
- `LoadResolutionWarning`: a load given as a function of time changes within a step faster than the step's stage times see it, and the step was kept: a fixed step, an adaptive step cut down to the step floor, or a datum that halving does not resolve (noise, or switching more than about 256 times in a step). It names the datum, the count of such steps and the first time; see [Time-dependent data](#time-dependent-data). `from galerkin.transient_conjugate_heat import LoadResolutionWarning` is the class the 2D species engine gives too.
- `HeatCapacityRangeWarning`: a region's `rho_c` is outside 1e2 to 1e7 J/(m³ K). Gases near 1 atm are about 1.2e3,
  water 4.2e6 and metals 2e6 to 4e6, so a value given in kJ instead of J is caught. **A specific heat in J/(kg K)
  given instead of a volumetric one is not caught:** 100 to 4,200 lies inside the range.

## Discretization

- Space: the steady engine's P1 or P2 Galerkin form, with the same SUPG weight `tau (rho_c u_K . grad phi)`. The
  time derivative is part of the SUPG residual, which gives a consistent SUPG mass term. Without it the scheme is
  first order in space wherever advection dominates (G8 (c)).
- Time: TR-BDF2 with gamma = 2 − √2: a trapezoidal stage to `t + gamma h`, then a BDF2 stage to `t + h`. Each stage
  holds its own SUPG weight, at the time its formula is centred on: the trapezoid at `t + gamma h / 2`, the BDF2
  stage at `t + h`. A single weight held for the whole step need not keep the second order when the velocity varies
  in time. On the manufactured G5 case at a cell Péclet number of about 0.2, a weight at the middle of the step gave
  orders 1.90, 1.71, 1.68 and one at its start 2.01, 1.27, 1.12. At a cell Péclet number above 5, every choice gave
  about 2 (2.16, 1.99, 2.03), and a review measured 1.99 to 2.02 for the middle on its own case. The adaptive steps
  use the embedded error estimate of TR-BDF2.
- Each stage is linear (constant `k` and `rho_c`). Where the matrix does not change (a frozen flow, constant
  convection coefficients, one step size), its factorization is reused: with fixed steps and a frozen flow, one
  factorization serves the whole run.
- The step balance: the SUPG mass rows and residual rows each sum to zero, so the heat balance is independent of
  the weight and closes to round-off.

## Time-dependent data

A step of TR-BDF2 sees its data only at its stage times `t`, `t + gamma h` and `t + h`, and backward Euler only at
`t + h`. A load that switches on and off between them was skipped or counted whole: a 20 s source pulse delivered
0 J/m instead of 5000. Every candidate step is now checked by the time-data probe that the 2D species engine uses
(`galerkin._time_data`):

- **What is probed.** Each load given as a callable of time: the source (at the quadrature points), each inward
  flux, each convection coefficient and a velocity callable (at the triangles' P2 points) as rate data, judged
  against the largest value seen so far; each convection ambient and the prescribed temperatures as level data,
  judged against the range seen so far. The source and a velocity are judged per mesh region, each region against
  its own scale. Numbers, arrays, frozen velocities and flow results are not probed; a run without callables of
  time is the same to the bit (P5 below). A `TransientNavierStokesResult` is linear between its stored times, which are
  breakpoints instead.
- **The test.** The datum is sampled at eight fixed points of the step, and their integral is compared with the
  scheme's own quadrature of it: the stage times with the weights the step's heat balance gives them
  (`1/(2(2 - gamma))`, `1/(2(2 - gamma))`, `gamma/2`; backward Euler: the end of the step with weight 1). A difference
  above `1e-2` of the datum's scale times the step means the stage times do not resolve it.
- **Adaptive runs.** Such a step is halved, as long as halving resolves the datum, down to the step floor, where it
  is accepted and warned of. A datum that switches exactly at an output time makes that time a breakpoint. A
  step-floor error names the datum the probe last found unresolved, the time, and `breakpoint_times`.
- **Fixed runs** are judged at their end: one `LoadResolutionWarning` names each datum with the count of its
  unresolved steps and the first time. Nothing in a fixed run depends on the verdict.
- **Tolerances.** A source's tolerance is `rho_c atol` (the region of least `rho_c`), a flux's
  `rho_c A / (1.5 L) atol` over the edges of its tag (`A` the area of an edge's triangle, `L` its length), with
  `atol = temperature_tolerance`: a datum whose whole contribution over a step is below 8 ulps of it is resolved.

Measured (water at rest, 10 × 2.5 mm, the left edge at 300 K, outputs every 100 s to 1000 s, default tolerances;
before the probe every pulse below delivered 0):

| Id | Case | Criterion | Measured |
|---|---|---|---|
| P2 | the ambient 40 K above the wall for 20 s (520 to 540 s) at `h = 5000` W/(m² K) on the right edge | the heat in by convection within `1e-2` of exact (the run with breakpoints and 1 s steps, 118.90985 J/m) | 118.90770 J/m (1.8e-5), 49 steps cut: met |
| P2 | `1e7` W/m³ for 513 to 537 s and for 556 to 561 s | 6000 and 1250 J/m within `1e-2` | 6000.0017 and 1249.9890 J/m (41 and 44 steps cut): met |
| P2 | water in a 100 × 5 mm channel, the inlet held at 310 K, moved at 1 mm/s for 30 s (520 to 550 s): a regression check, not a reproduction of a published case (the station was chosen to read about 9.9 K) | the mean rise at `x = 22.5` mm at 600 s within `1e-2` of exact (with breakpoints, 9.91083 K) | 9.91085 K, 28 steps cut: met (the error control alone found this pulse before: 9.91068 K) |
| P3 | square waves of `1e5` W/m³ with periods `h/8` and `h/4` (`h = time_step_limit = 0.125` s) over `[0, 2h]` | the heat within `1e-2` of the mean | −4.2e-3 and 5.6e-3 (132 and 76 steps cut): met |
| P4 | `1e5 sin²(t / 30 s)` W/m³ at `time_step_limit` 1, 5, 50 s and the default | no `LoadResolutionWarning` | none: met |
| P4 | the same | the heat within the scheme's tolerance of exact, read as `relative_tolerance` | `1e-6`: **registered, not met** (−5.0e-5 at the default bound, −6.2e-5 at 5 s, −2.0e-6 at 1 s); with both tolerances `1e-3`: −3.4e-4 at the default bound, −1.2e-3 at 50 s |
| P5 | 13 runs with data constant in time: the G1b wall (adaptive P1 and P2, fixed with backward Euler and with a bound), the G3r velocity per region, the plates (fixed and adaptive), the G2 chip, the room, the insulated body, a strip under convection and a channel with SUPG | the same to the bit; the default bound equal to `time_step` = 1/8 of the interval before | equal digests: met; a source, a flux and a prescribed temperature given as constant callables equal the numbers to the bit |
| Regions | two regions of the strip, `1000` W/m³ steady in the right and `9` W/m³ for 513 to 518 s in the left | the pulse's heat within `1e-2` | −9.83e-3, 11 steps cut: met; without regions in the mesh it is not seen (0 J/m of it, the limit below) |
| A | an insulated box, hourly outputs over a day, a source of 1 from 9:00 and for 9:00 to 10:00 | equal to the run with breakpoints to `1e-9`, both within `1e-9` of exact, no warning | equal to the bit: met |
| GJ | a flux of 1 W/m² on the right edge and a source of 1 W/m³, each on for 0.3, 1 and 3.6 h (`h` = 12.5 s), starting at 50 positions within one step | the largest shortfall of a run without a `LoadResolutionWarning` below `1e-2` | **registered, not met**: up to 7.4 % short (flux, 0.3 h) and 12.8 % in excess (source, 0.3 h); 3.6 h: 2.8 % short |
| GJ | held out: pulses of 0.1, 0.55 and 2.3 h and a double pulse (on 0.2 h, off 0.25 h, on 0.15 h), 20 seeded phases each, both loads | the same | **registered, not met**: 0.1 h: 5 of 20 missed whole, without a warning; the double pulse up to 21 % short (flux); 0.55 h up to 9.1 %, 2.3 h up to 2.8 % |

Tests: `tests/galerkin/test_transient_conjugate_heat_time_probe.py`.

**Cause of the P4 amount.** The step's quadrature of a smooth source is the scheme's own: the probe accepts a step
whose stage times resolve the source to `1e-2` of its scale, and the error control bounds the temperature, not the
delivered heat (with a 1 s bound the amount is within 2.0e-6). Next action: give a smaller `time_step_limit` when
the delivered heat must be within a tolerance.

**Cause of GJ.** The probe compares two quadratures of the datum, and samples inside one step cannot tell every
pattern of jumps from a smooth curve: a jump between the samples at 0.2842 and 0.4281 of a step, where the samples'
integral and the scheme's agree within `1e-2`, is not cut for, although both miss it by up to 0.0745 of the step; with
several jumps in a step, or a pulse shorter than a gap between the samples, the same happens elsewhere. These numbers
are what an undeclared jump can cost in this engine without a warning (a pulse that the temperature feels is found by
the error control as well: the same 45 s flux pulse of `1e4` W/m² is within 3.8e-8). Next action: declare the jumps in
the data: give their switching times as `breakpoint_times`.

Stated limits:

- An excursion shorter than the gap between two of the samples, up to 0.193 of the step across a step edge (about
  1/41 of the output interval with the default bound), that falls between them can be missed. Breakpoints remove
  it for timed data: give the switching times as `breakpoint_times`.
- The scale is per region: a small pulse beside a large steady load in the same region is judged against the
  large one.
- The probe compares two quadratures of the datum. A jump that falls where they agree (about a third into a step,
  between the third and fourth samples) is not cut for, although both miss it by up to 0.0745 of the step: a 45 s
  flux pulse of 1 W/m² delivered 2.8 % too little, without a warning, and GJ above measured up to 21 % short and
  12.8 % in excess. Breakpoints remove it.
- The probe calls a callable more often than the steps alone (eight samples and the stage times of every judged
  step, and more where it halves a step), and out of order within a step: a callable that keeps a history gets
  calls out of order.
- A callable that returns random values (noise) cannot converge: it is accepted with the warning above. Within the
  32 steps that a datum taken as noise is not tested again, a real change of it is warned, not cut for.
- A fixed run is judged strictly: a smooth datum that its steps resolve to only about 1 % warns.

## Validation

The criteria G0–G8 were registered on 2026-12-23 before any code, and amendment 1 before the first run. Amendment 2
is post hoc: it records what was found and changed after the first runs, and relaxes nothing. Amendment 3 answers
the review of the registration. It was written before its gates ran, and each of them was run once. Where its
thresholds come from the reviewer's measurements, or were chosen with earlier results known, the row says so. This
page covers the 2D engine. G6, G7 and the 3D cases come later. A criterion that was not met is recorded
with its numbers and is not asserted by the tests. Tests: `tests/galerkin/test_transient_conjugate_heat.py` and
`tests/refsol/test_plug_flow_wall_reference.py` (G1b, G3a, G3b, G3c, the G5 space orders, the P1 G5 time order at a cell Péclet number above 5, the adaptive gate and the
microkelvin room are marked slow).

| Id | Case | Criterion | Measured |
|---|---|---|---|
| G0 | the steady engines | results unchanged; the velocity helpers moved unchanged into a shared module | a digest of steady results through every velocity path is equal before and after. The 2D steady engine has since gained `AdvectedRegionsWarning`, a warning only |
| G1 | zero flow, two regions, time-dependent source and flux, convection, backward Euler; one step size and two | equal to `solve_transient_heat` within `1e-10` of the rise | `1.5e-14` (both) |
| G1b | the two-layer wall at zero flow, P1 `n = 16`, TR-BDF2 at `h = 10, 5, 2.5, 1.25` s against the same mesh's semi-discrete limit (TR-BDF2 at `h/64`) (amendment 3) | order `>= 1.85` on the three pairs; backward Euler's order in `[0.9, 1.1]` | 2.02, 2.01, 2.02; backward Euler 0.9985 |
| G1b | the same | `abs(TR(h/8) − BE(h/64)) <= 3 abs(BE(h/64) − BE(h/128))` + the TR-BDF2 time error estimate (max norms; factor 3 set from the reviewer's measurements) | `1.0959e-2` K against `1.633e-2` K: met |
| G1b | the same, as first registered | the same with factor 2 | **registered, not met: `1.0959e-2` K against `1.0952e-2` K** |
| G2 | long time (geometric steps to `1e12` s): the plates (P1, P2) and the chip of the steady suites (P1, P2, level 0, Navier–Stokes flow) | equal to `solve_conjugate_heat` within `1e-8` of the temperature span | chip `2.5e-13` (P1), `3.0e-13` (P2); plates `4.6e-12` (P1, `ny = 8`), `2.5e-12` (P2, `ny = 4`) |
| G2c | the plates on a coarse mesh at a cell Péclet number above 10, SUPG | as G2: the transient SUPG term's steady limit is the steady engine's | `5.8e-13` (P1, `ny = 4`, cell Péclet up to `6.3e3`) |
| G3a | two-layer wall (steel, water), a plug flow along the layers given as `{"water": profile}`, the exact series prescribed at the inlet and the outlet (amendment 3), P1 `n = 2 … 16`, P2 `n = 2 … 8` | max error `<= 1e-3` of the 50 K step at the finest level; L2 order at the last pair in `[1.85, 2.15]` (P1), `>= 2.8` (P2) | P1 max error `8.4e-3` K, orders 1.94, 1.98, 1.99; P2 `9.1e-4` K, orders 2.97, 2.99 |
| G3a | the same with the outlet left natural, as first registered (now a limit, reported) | max error `<= 1e-3` of the step | **P1 registered, not met: `0.080` K at `n = 16`**; P2 `8.4e-3` K |
| G3b | a plug flow (water, Pe = `1e3`) over a thin wall (`H_s = H_f / 100`, heat capacity ratio 1), an inlet step; the station `x = Pe H_f`; the bulk temperature history over `[0, 4 x/U]` without `abs(t − x/U) <= 0.05 x/U`, against `refsol.plug_flow_wall` (amendment 3); P1 with SUPG, 132 × 8, 264 × 16, 528 × 32 cells | the history norm `<= 2 %` at the finest mesh; the two finest meshes differ by `<= 0.5 %` | 0.461, 0.245, 0.152 %; meshes 0.097 %: met |
| G3b | the same at Pe = `4e3` (the station and the domain scale with Pe) | the norm at most half of that at Pe = `1e3` | **registered, not met: 0.15215 % against 0.15218 %** |
| G3c | a copper block (2 × 10 mm) under a plug flow of air (1 m/s), the solid kept only under the block; h from a steady run with the block held 1 K above the inlet (amendment 3) | Biot `< 0.01`, `lambda L / U <= 0.01`; the fitted cooling rate of the block's mean temperature within 1 % of `h A / (rho_c V)` | h 63.3 W/(m² K), Biot `3.2e-4`, `lambda L / U` `9.2e-5`; rate within `9.6e-5`, `9.7e-5` (two meshes): met |
| G3r | a velocity per region (amendment 3): each region's triangles see its velocity at their six P2 points, the others zero; the region form against the same profile as one callable | exact; `1e-12` of the span | met (P1, P2; constant, callable of time, and a flow result per region) |
| G4 | every step and the run totals of G1, G1b, G2, G3a and the P1 and P2 plates | closure `<= 1e-10` of the largest term | met |
| G5 | manufactured `T(x, y, t)`, solid and fluid, a velocity varying in time, SUPG, `k = 1e-3`: the largest cell Péclet number `>= 5` on every mesh (amendment 3) | space: L2 order at the last pair `>= 1.85` (P1, `n = 4, 8, 16`), `>= 2.8` (P2, `n = 2, 4, 8`), no upper bound | P1 2.08, 2.04; P2 3.21, 3.66 |
| G5 | the same, time: steps 8, 16, 32 against the same mesh's limit at 512 steps, P1 `n = 8`, P2 `n = 4` | order `>= 1.85` on both pairs | P1 2.05, 1.98; P2 1.91, 1.88 |
| G5 | the registered `k = 1` case (cell Péclet about 0.2), kept as a regression | space as above without an upper bound; time `>= 1.85` | met |
| G5 | a slab with a convection ambient varying in time | time order `>= 1.85` | 2.11, 2.03 |
| A2 | an inlet step on a coarse P2 mesh without SUPG; an inlet ramped over 10 cell transit times on a fine P1 mesh with SUPG (amendment 3) | the first warns and reports an excursion `> 0.1` K; the second does not warn | met |
| A12 | adaptive steps on the G1b wall (P1 `n = 8`), `rtol = atol` (K) from `1e-4` to `1e-8`, against 2560 fixed steps (amendment 3, judged as chosen after the results at `1e-6` to `1e-8` were known) | the error falls on every pair; it stays within `10 × tol × (1 + max abs T)` at `1e-4` to `1e-6` | falls: met; within: met at `1e-4` to `1e-6` (0.08, 0.78, 5.6 ×); **registered, not met at `1e-7` and `1e-8` (13 ×, 29 ×)** |
| A12 | a `TransientNavierStokesResult` on the chip's fluid sub-mesh, against a callable that interpolates the same stored values linearly | `1e-12` of the span, P1 and P2; a run outside the stored times refused | met |
| A12 | an isothermal room at 300 K, adaptive, 1e6 s; the same room with a `1e-6` K initial difference | stays at 300 K to `1e-12` K within 20 steps; within the data's range to `1e-12` K and equal to 4096 fixed steps to `1e-7` K | met |
| G8 | injections, one run each | each fails its gate | all caught: see below |

**Injections (G8).** Each was run once against its gate:
- (a) `rho_c` of solid and fluid swapped: G3a P2 fails (max error `0.38` K).
- (b) the advection with `u(t)` frozen at the step's start (amendment 3): the new G5 time gate fails (P1 0.88, 0.99;
  P2 0.91, 0.99).
- (c) the SUPG mass dropped: the new G5 space gate fails (P1 1.03, P2 0.99). Its time gate does not see it: the
  injection changes the spatial scheme, and the time gate compares the scheme with itself.
- (d) the advective term dropped from the BDF2 stage (amendment 3): G4 fails.
- (e) a factorization kept across a change of step size: G1 with two step sizes fails.
- (f) the convection ambient at the step's start: G5 ambient fails (orders 1.35, 0.91).

The earlier forms of (b), one SUPG weight at the step's start (orders 2.01, 1.27), and of (d), the advective term
counted twice in the balance, are kept as recorded extras. In the first G5 cases (cell Péclet about 0.2), (c) went
unseen, which is why G5 was moved to a cell Péclet number above 5.

**Amendment 2 (post hoc).**
- The SUPG weight is taken per stage. Registered: one weight at the step's middle, held for both stages. With it,
  G5's time order was 1.90, 1.71, 1.68 and failed.
- G3a uses the L2 norm by quadrature, as registered. A nodal RMS, used first, gave P1 1.20, 1.57, 1.96.
- The chip case was added to G2, and every G1–G3 case to G4, as registered.
- The default `time_stepping` is `"adaptive"`, and the initial mismatch and the run totals were added, as
  registered.
- The excursion of resolved source-free cases is 0, so the 1% level stays. It was measured after the first runs,
  not before as amendment 1 asked.

**The G3b reference.** `refsol.plug_flow_wall` derives the bulk temperature of the plug-flow wall model by a
Laplace transform in t and x. The inversion in s is exact, which leaves one numerical inversion in the variable
conjugate to x. Amendment 1 said "in t"; the two are equivalent. The checks before use:
- the fixed Talbot and de Hoog inversions agree to `5.3e-13` (gate `1e-8`);
- an independent finite-volume run of the same model in characteristic variables agrees to `1.4e-5` at its finest
  grid (gate `1e-4`), at order 2.01 and 2.00;
- the jump at the front is 0.0687.

The model's conditions hold at both Péclet numbers: wall Biot number `5e-3`, wall axial Péclet number `5e4`, axial
wall conduction `2e-8`, and the outlet more than `10 H_f Pe^(1/2)` beyond the station. They are met with a thin wall
of large heat capacity (`rho_c_s = 4.18e8` J/(m³ K), which warns as outside the usual range). No physical pair of
materials meets both wall conditions at this Péclet number:
- The wall axial Péclet number is `U H_f / alpha_s = Pe Bi_w beta (H_f / H_s)^2`.
- With `Bi_w <= 1e-2` at `Pe = 1e3`, reaching `1e3` needs `beta (H_f / H_s)^2 >= 100`.
- For a heat capacity ratio `beta` near 1, as G3b has, that means a wall at least 10 times thinner than the fluid
  layer with at least 10 times its volumetric heat capacity, about `4e7` J/(m³ K) beside water.
- Solids reach about `4e6` J/(m³ K).

### Causes of the criteria not met

**G3b, the halving at Pe × 4.** The case is self-similar in `x* = x / (H_f Pe)` and `t* = t alpha_f / H_f^2`: the
station, the domain, the meshes and the steps are the same in those variables at both Péclet numbers. The error that
is left (0.152 %) is the discretization's; the difference between the two finest meshes is of the same size
(0.097 %). The model's neglected axial conduction, which the halving was meant to show, lies below it (post hoc).
Next action: none in the engine; a halving test needs a mesh error well below the model error.

**G3a P1 max error with a natural outlet.** The error is largest on the outflow wall; why it is largest there was
not tested. The reviewer's explanation is that P1 SUPG drops `k lap T`, so `rho_c dT/dt` is left alone in the SUPG
term, and the rows at a natural outlet do not cancel. With the series also prescribed at the outlet, the P1 max
error falls to `8.4e-3` K and the gate is met (amendment 3). Next action: a documented limit (Limits).

**G1b, backward Euler against TR-BDF2, factor 2.** The bound `2 |BE(h/64) − BE(h/128)|` is backward Euler's error at
`h/64` only at order 1 exactly. Its measured order is 0.9985, and its error at `h/64` (`1.0771e-2` K, from TR-BDF2
at `h/64`) exceeds `1.0760e-2` K. The inequality falls short by `6.6e-6` K (post hoc). Next action: the form with
factor 3 (amendment 3), met.

**Adaptive steps at tolerances `1e-7` and `1e-8`.** The controller bounds the local error, and the global error grows
with the number of steps (33 and 58 accepted steps). Next action: a documented limit (Limits, with the table of
tolerances and errors).

## Choosing a tolerance

On the G1b wall (steel and water, 40 s, P1 `n = 8`), with `relative_tolerance = temperature_tolerance = tol`, the
largest error against 2560 fixed steps on the same mesh was:

| tol | largest error | accepted steps |
|---|---|---|
| `1e-4` | `2.9e-3` K | 13 |
| `1e-5` | `2.9e-3` K | 13 |
| `1e-6` (the default) | `2.0e-3` K | 19 |
| `1e-7` | `4.7e-4` K | 33 |
| `1e-8` | `1.1e-4` K | 58 |

Both tolerances are in kelvin of the absolute temperature: `relative_tolerance` multiplies `abs(T)`, about 300 K here, not the rise. For a small rise, give `temperature_tolerance` as a fraction of the rise and a small `relative_tolerance`. With the defaults, a reviewer's runs had errors of 0.7 % of a 0.01 K rise, 2 % of a 1e-3 K rise and 9 % of a 1e-3 K oscillation.

The table is for `time_step_limit = 5` s (the output interval, the registered case). At loose tolerances the 5 s output intervals cap the step size, so the error stays flat. With the default bound (1/8 of the interval, 0.625 s) the bound caps the steps instead: `5.6e-5` K at `1e-4` to `1e-6` (67 steps), `4.8e-5` K at `1e-7` and `4.6e-5` K at `1e-8`. The error is the time
error only. On this mesh the space error is about `0.19` K. Use `time_stepping="fixed"` with small steps when the
time error must be bounded globally.

## Limits

- 2D only in this version, one-way coupling: no buoyancy, no `k(T)` or `rho_c(T)`, no transient flow on a moving
  mesh, no radiation.
- P1 with SUPG and a natural outlet: `k lap T` drops out of the P1 SUPG residual, and the outlet rows do not cancel.
  The two-layer wall with a flow then needs `n = 32` (`0.023` K) for a max error of `1e-3` of the step, where
  `n = 16` gives `0.080` K. With the outlet temperature prescribed, `n = 16` gives `8.4e-3` K (G3a). Prefer P2, or a
  finer mesh near a natural outlet.
- The adaptive steps bound the local error. The global error grows with the number of steps, and at tolerances of
  `1e-7` and below it exceeds 10 times the tolerance scale (A12; see Choosing a tolerance).
- SUPG removes the oscillations along streamlines, not crosswind ones, and P2 is not monotone at sharp fronts:
  check `temperature_excursion` (and `ExcursionWarning`).
- A specific heat in J/(kg K) given as `rho_c` is not caught by `HeatCapacityRangeWarning`.
- Each step solves sparse LU systems: the cost grows with the mesh as a direct solve does.
