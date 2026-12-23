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
| `prescribed_temperature` | `{tag or dof index: K}`; each value may be a callable of `t`. A connected part with neither a prescribed temperature nor a positive convection is insulated, and it is taken, unlike in the steady engine: `rho_c > 0` makes it well posed in time, as in [`galerkin.transient_heat`](transient_heat.md). Its temperature is stepped relative to its initial value at one dof, so that the rounding at absolute temperatures does not accumulate into its stored heat. The reported rates and balance closure are computed from the same relative temperature: started at 3000 K instead of 300 K they are the same to the bit (closure 3.4e-12 of the stored heat). The engine has no steady initial state, so no start is refused. |
| `heat_source_density` | `Q` in W/m³: a scalar, a region table, or a callback of the `(Q, 2)` positions or of `(positions, t)`. |
| `inward_heat_flux` | `{tag: q}` in W/m², each `q` a number or a callable of `t`. As in the steady engine, two tags on one edge may not both have a flux or a convection, and an edge of a prescribed temperature tag takes neither (temperatures given by dof index take every load). A flux and a convection on one edge add. |
| `convection` | `{tag: (h, ambient_temperature)}`, each a number or a callable of `t`. |
| `time` | Increasing output times in s, at least two. The first is the initial state's. |
| `initial_temperature` | K at the temperature dofs (`(n,)`, the nodes, then with P2 the midpoints of `edges`), or a scalar. Prescribed dofs take their values at `time[0]`, and the largest difference from the field given is reported. |
| `time_integration` | `"tr-bdf2"` (the default; L-stable, second order) or `"backward_euler"` (first order; the scheme of [`galerkin.transient_heat`](transient_heat.md)). |
| `time_step` | `None`, or the longest step in s. Fixed steps split each output interval into equal steps no longer than it; adaptive steps never grow past it. Give it shorter than the shortest load pulse: near equilibrium the error estimate is 0 and the adaptive steps grow fivefold per step, past a pulse that falls between two stages. |
| `time_stepping` | `"adaptive"` (the default; TR-BDF2 only): error-controlled steps that land on every output time, with `relative_tolerance` (default `1e-6`) and `temperature_tolerance` (default `1e-6` K). `"fixed"`: one step per output interval. Backward Euler needs `"fixed"`. |

A callable is read by its positional signature, which must be unambiguous: the frozen form (`f(x, y)` for a velocity, `f(points)` for a source), or the frozen form and one positional time, `f(x, y, t)`, `f(points, t)`, `f(t)` for a load. The time may be required under any name, and defaulted parameters after it are constants (`lambda t, p=p: ...`); or it may be defaulted when it is named `t` or `time` and is the one parameter after the required ones (`Q(p, t=0.0)` receives the time). Any other signature is refused with `ValueError`: `*args`, a required keyword-only parameter, and, when the time is not required, `**kwargs`, a keyword-only parameter (`Q(p, *, t=0.0)`), a defaulted parameter not named `t` or `time` (`Q(p, t_s=0.0)`) or other defaulted parameters (`Q(p, q=1e5, t=0.0)`, `u(x, y, U=1e-3, t=0.0)`). Bind such constants in a closure, or put them after a required time. A callable whose signature cannot be inspected (some builtins) is taken in its frozen form, and a load as `f(t)`.

## Results

`TransientConjugateHeatResult` (arrays are read-only):

| Field | Meaning |
|---|---|
| `time`, `temperature` | the output times (s) and the temperature at every one, `(Nt, n)` K |
| `edges`, `element_order`, `stabilization`, `time_integration` | as given; `edges` names the P2 midpoints |
| `step_size` | the accepted steps (s) |
| `heat_storage_rate_per_depth`, `generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`, `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`, `advective_heat_rate_per_depth` | the step-averaged heat rates, W/m: storage, the source, the heat injected by the prescribed temperatures, the prescribed flux out, convection out, and `int rho_c u . grad T`. The last is the net enthalpy leaving with the flow only when `div u = 0` and `rho_c u . n` is continuous across interior edges. Otherwise it differs from it by the divergence and jump terms that the steady engine reports. Those are not reported here yet |
| `balance_closure_per_depth` | storage − (generated + reaction − prescribed − convective − advective) per step, W/m: the solve's residual |
| `stored_heat_per_depth`, `generated_heat_per_depth`, `reaction_heat_per_depth`, `outward_prescribed_heat_per_depth`, `outward_convective_heat_per_depth`, `advective_heat_per_depth`, `balance_closure_heat_per_depth` | the run totals, J/m: each rate summed with the step sizes |
| `temperature_excursion` | the largest amount (K) by which the temperature leaves the range spanned by the initial field and by the prescribed temperatures and ambients at every stage time |
| `initial_prescribed_mismatch` | the largest difference (K) between the initial field given and the prescribed values at `time[0]` |
| `accepted_steps`, `rejected_steps`, `factorization_count` | step counts and sparse LU factorizations made |

Four warnings flag likely mistakes:

- `ExcursionWarning`: the excursion exceeds 1% of the data's range, without a heat source or an inward flux that is
  nonzero somewhere or given as a function (with either, the true solution may leave that range, so the warning is off and the excursion is only reported). It
  means an overshoot of a coarse mesh or of P2 at a sharp front.
- `AdvectedRegionsWarning`: one velocity, not given per region, moves every region with `rho_c > 0`, and there is more than one. A constant or a callable moves every region it is not zero in, a solid included. The engine cannot tell which region is meant to rest. Give `{region name: velocity}` for the fluid (the others rest), or a velocity that is zero in the solid. When a region with `rho_c > 0` rests, the engine does not warn: two fluid gaps beside a wall at rest are a confined flow. A flow result solved on a sub-mesh is zero outside it, so it does not warn either. Two fluid regions that are the whole body still warn; the region form silences it.
- `LoadResolutionWarning`: a load given as a function of time (a prescribed temperature, a flux, a convection coefficient or ambient, a source) is sampled at four points inside every accepted step. If it leaves the range of the values the step's stages saw by more than 1% of its scale, the engine warns once per load and names the step. A pulse shorter than an eighth of a step can still be missed. A smooth load that the steps resolve poorly also warns.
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

At loose tolerances, the 5 s output intervals cap the step size, so the error stays flat. The error is the time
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
