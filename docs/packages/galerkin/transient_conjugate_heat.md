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
| `volumetric_heat_capacity` | `rho_c` in J/(m³ K), `> 0` in every region: a solid stores heat in time, so the steady engine's `0` for a solid is refused. A scalar or a region table. |
| `thermal_conductivity` | `k` in W/(m K), `> 0`, constant per region. A callable (a `k(T)`) is refused. |
| `prescribed_velocity` | As in the steady engine (a steady `StokesResult` or `NavierStokesResult`, a P2 array, a constant 2-vector or a callable `(x, y)`), all frozen in time; or a callable `(x, y, t) -> (..., 2)`, evaluated at every stage time. A transient flow result is refused by name in this version. |
| `prescribed_temperature` | `{tag or dof index: K}`; each value may be a callable of `t`. |
| `heat_source_density` | `Q` in W/m³: a scalar, a region table, or a callback of the `(Q, 2)` positions or of `(positions, t)`. |
| `inward_heat_flux` | `{tag: q}` in W/m², each `q` a number or a callable of `t`. |
| `convection` | `{tag: (h, ambient_temperature)}`, each a number or a callable of `t`. |
| `time` | Increasing output times in s, at least two. The first is the initial state's. |
| `initial_temperature` | K at the temperature dofs (`(n,)`, the nodes, then with P2 the midpoints of `edges`), or a scalar. Prescribed dofs take their values at `time[0]`, and the largest difference from the field given is reported. |
| `time_integration` | `"tr-bdf2"` (the default; L-stable, second order) or `"backward_euler"` (first order; the scheme of [`galerkin.transient_heat`](transient_heat.md)). |
| `time_stepping` | `"adaptive"` (the default; TR-BDF2 only): error-controlled steps that land on every output time, with `relative_tolerance` (default `1e-6`) and `temperature_tolerance` (default `1e-6` K). `"fixed"`: one step per output interval. Backward Euler needs `"fixed"`. |

## Results

`TransientConjugateHeatResult` (arrays are read-only):

| Field | Meaning |
|---|---|
| `time`, `temperature` | the output times (s) and the temperature at every one, `(Nt, n)` K |
| `edges`, `element_order`, `stabilization`, `time_integration` | as given; `edges` names the P2 midpoints |
| `step_size` | the accepted steps (s) |
| `heat_storage_rate_per_depth`, `generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`, `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`, `advective_heat_rate_per_depth` | the step-averaged heat rates, W/m: storage, the source, the heat injected by the prescribed temperatures, the prescribed flux out, convection out, and the net enthalpy leaving with the flow |
| `balance_closure_per_depth` | storage − (generated + reaction − prescribed − convective − advective) per step, W/m: the solve's residual |
| `stored_heat_per_depth`, `generated_heat_per_depth`, `reaction_heat_per_depth`, `outward_prescribed_heat_per_depth`, `outward_convective_heat_per_depth`, `advective_heat_per_depth`, `balance_closure_heat_per_depth` | the run totals, J/m: each rate summed with the step sizes |
| `temperature_excursion` | the largest amount (K) by which the temperature leaves the range spanned by the initial field, the prescribed temperatures and the ambients |
| `initial_prescribed_mismatch` | the largest difference (K) between the initial field given and the prescribed values at `time[0]` |
| `accepted_steps`, `rejected_steps`, `factorization_count` | step counts and sparse LU factorizations made |

Two warnings flag likely mistakes:

- `ExcursionWarning`: the excursion exceeds 1% of the data's range, without a heat source or an inward flux (with
  either, the true solution may leave that range, so the warning is off and the excursion is only reported). It
  means an overshoot of a coarse mesh or of P2 at a sharp front.
- `HeatCapacityRangeWarning`: a region's `rho_c` is outside 1e2 to 1e7 J/(m³ K). Gases near 1 atm are about 1.2e3,
  water 4.2e6 and metals 2e6 to 4e6, so a value given in kJ instead of J is caught. **A specific heat in J/(kg K)
  given instead of a volumetric one is not caught:** 100 to 4,200 lies inside the range.

## Discretization

- Space: the steady engine's P1 or P2 Galerkin form, with the same SUPG weight `tau (rho_c u_K . grad phi)`. The
  time derivative is part of the SUPG residual, which gives a consistent SUPG mass term. Without it the scheme is
  first order in space wherever advection dominates (G8 (c)).
- Time: TR-BDF2 with gamma = 2 − √2: a trapezoidal stage to `t + gamma h`, then a BDF2 stage to `t + h`. Each stage
  holds its own SUPG weight, at the time its formula is centred on: the trapezoid at `t + gamma h / 2`, the BDF2
  stage at `t + h`. A single weight held for the whole step (at its start or its middle) loses the second order
  when the velocity varies in time. The adaptive steps use the embedded error estimate of TR-BDF2.
- Each stage is linear (constant `k` and `rho_c`). Where the matrix does not change (a frozen flow, constant
  convection coefficients, one step size), its factorization is reused: with fixed steps and a frozen flow, one
  factorization serves the whole run.
- The step balance: the SUPG mass rows and residual rows each sum to zero, so the heat balance is independent of
  the weight and closes to round-off.

## Validation

The criteria G0–G8 were registered on 2026-12-23 before any code, with amendment 1 before the first run.
Amendment 2 is post hoc: it records what was found and changed after the runs, and relaxes nothing. This page
covers the 2D engine (plan steps 1 and 2). G3b, G3c, G6, G7 and the 3D cases come later. A criterion that was not
met is recorded with its numbers and is not asserted by the tests. Tests:
`tests/galerkin/test_transient_conjugate_heat.py` (G1b, G3a and the G5 space orders are marked slow).

| Id | Case | Criterion | Measured |
|---|---|---|---|
| G0 | the steady engines | unchanged | not touched by this module |
| G1 | zero flow, two regions, time-dependent source and flux, convection, backward Euler; one step size and two | equal to `solve_transient_heat` within `1e-10` of the rise | `1.5e-14` (both) |
| G1b | the two-layer wall at zero flow, P1 `n = 16`, TR-BDF2 at `h = 10, 5, 2.5, 1.25` s | order `>= 1.85` against the exact series until the spatial error; backward Euler's order in `[0.9, 1.1]` | met; backward Euler 0.9985, 0.9993 |
| G1b | the same | `abs(TR(h/8) − BE(h/64)) <= 2 abs(BE(h/64) − BE(h/128))` + the TR-BDF2 time error estimate (max norms) | **registered, not met: `1.0959e-2` K against `1.0952e-2` K** |
| G2 | long time (geometric steps to `1e12` s): the plates (P1, P2) and the chip of the steady suites (P1, P2, level 0, Navier–Stokes flow) | equal to `solve_conjugate_heat` within `1e-8` of the rise | chip `2.5e-13` (P1), `3.0e-13` (P2); plates `4.6e-12` (P1, `ny = 8`), `2.5e-12` (P2, `ny = 4`) |
| G2b | the plates on a coarse mesh at a cell Péclet number above 10, SUPG | as G2: the transient SUPG term's steady limit is the steady engine's | `5.8e-13` (P1, `ny = 4`, cell Péclet up to `6.3e3`) |
| G3a | two-layer wall (steel, water), a plug flow along the layers, the exact series as the inlet temperature, P1 `n = 2 … 16`, P2 `n = 2 … 8` | L2 order in `[1.85, 2.15]` (P1; P2 `[2.8, 3.2]`, the band of G5); max error `<= 1e-3` of the 50 K step at the finest level | P1 orders 1.96, 1.95, 1.97; P2 2.94, 2.99, max error `8.4e-3` K; **P1 max error registered, not met: `0.080` K at `n = 16`** |
| G4 | every step and the run totals of G1, G1b, G2, G3a and the P1 and P2 plates | closure `<= 1e-10` of the largest term | met |
| G5 | manufactured `T(x, y, t)`, solid and fluid, a velocity varying in time, SUPG | time order `>= 1.85` on three pairs | 2.12, 2.07 (steps 8 … 64); 2.04 with 128 steps |
| G5 | the same, space | L2 order P1 `[1.85, 2.15]`, P2 `[2.8, 3.2]` | P1 1.98, 1.99; P2 2.99, 3.00 |
| G5 | the same with `k = 1e-3` (cell Péclet of order `10^2`), P1 (amendment 2) | L2 order in `[1.85, 2.15]` | 2.08, 2.04 |
| G5 | a slab with a convection ambient varying in time | time order `>= 1.85` | 2.11, 2.03 |
| G8 | injections, one run each | each fails its gate | all caught: see below |

**Injections (G8).** Each was run once against its gate: (a) `rho_c` of solid and fluid swapped, G3a P2 fails
(max error `0.38` K); (b) one SUPG weight at the step's start, G5 time fails (orders 2.01, 1.27); (c) the SUPG mass
dropped passes every registered G5 case, whose cell Péclet number is about 0.2, so the G5 case at `k = 1e-3` was
added (amendment 2): it fails (order 1.03); (d) the advective term counted twice in the balance, G4 fails (the
temperature is continuous, so the balance has no interface term to count twice, as first registered); (e) a
factorization kept across a change of step size, G1 with two step sizes fails; (f) the convection ambient at the
step's start, G5 ambient fails (orders 1.35, 0.91).

**Amendment 2 (post hoc).**
- The SUPG weight is taken per stage. Registered: one weight at the step's middle, held for both stages. With it,
  G5's time order was 1.90, 1.71, 1.68 and failed.
- G3a uses the L2 norm by quadrature, as registered. A nodal RMS, used first, gave P1 1.20, 1.57, 1.96.
- The chip case was added to G2, and every G1–G3 case to G4, as registered.
- The default `time_stepping` is `"adaptive"`, as registered.
- The initial mismatch and the run totals were added, as registered.
- Adaptive steps have no registered gate. A check set after measuring tests them: the output times are met
  exactly, and tightening the tolerance from `1e-6` to `1e-8` cuts the difference to 320 fixed steps from
  `2.0e-3` to `1.1e-4` K.
- The excursion of resolved source-free cases (G3a, P1 `n = 16` and P2 `n = 8`, with and without the flow) is 0,
  so the 1% level stays. This was measured after the first runs, not before as amendment 1 asked.

### Causes of the criteria not met

**G3a P1 max error.** The error is largest on the outflow wall; why it is largest there was not tested. At
`n = 32` it is `0.023` K (reported only), so P1 needs about twice the registered finest level to meet `0.05` K.
The order gate is met. Next action: a documented limit (Limits).

**G1b, backward Euler against TR-BDF2.** The bound `2 |BE(h/64) − BE(h/128)|` is backward Euler's error at
`h/64` only at order 1 exactly. Its measured orders are 0.9985 and 0.9993, and its error at `h/64` (`1.0771e-2` K,
from TR-BDF2 at `h/64`) exceeds `1.0760e-2` K. The inequality falls short by `6.6e-6` K (post hoc). Next action:
none in the engine; the inequality's form leaves no margin for an order just below 1.

## Limits

- 2D only in this version, one-way coupling: no buoyancy, no `k(T)` or `rho_c(T)`, no transient flow result
  (give a callable `u(x, y, t)` instead), no radiation.
- P1 on coarse meshes: the two-layer wall with a flow needs `n = 32` (`0.023` K) for a max error of `1e-3` of the
  step, where `n = 16` gives `0.080` K (G3a).
- SUPG removes the oscillations along streamlines, not crosswind ones, and P2 is not monotone at sharp fronts:
  check `temperature_excursion` (and `ExcursionWarning`).
- A specific heat in J/(kg K) given as `rho_c` is not caught by `HeatCapacityRangeWarning`.
- Each step solves sparse LU systems: the cost grows with the mesh as a direct solve does.
