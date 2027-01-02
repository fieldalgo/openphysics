# Temperature-dependent conductivity in steady heat

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thermal_nonlinear_conductivity.md)

`galerkin.thermal.solve_steady_heat` takes a temperature-dependent thermal conductivity k(T),
−∇·(k(T)∇T) = Q, with every boundary condition of the [steady solve](thermal_flux_robin.md),
[surface radiation](thermal_radiation.md), [natural convection](thermal_radiation.md#natural-convection-ht-steady-2d)
and [radiation exchange between surfaces](enclosure_radiation.md) (planar) included, in planar and axisymmetric coordinates; `galerkin.thermal3d.solve_steady_heat_3d` takes it on
tetrahedra ([steady 3D](#steady-3d)), `galerkin.transient_heat.solve_transient_heat` in 2D transient heat
([transient 2D](#transient-2d)) and `galerkin.transient_heat3d.solve_transient_heat_3d` in 3D
([transient 3D](#transient-3d)).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import ThermalConductivityModel, solve_steady_heat

mesh = rectangle_mesh(0.1, 0.02, 20, 4)
fixed = {int(n): t for side, t in (("left", 500.0), ("right", 300.0)) for n in mesh.boundary[side]}
k = ThermalConductivityModel(lambda t: 10*np.exp(2e-3*(t-300)), (200.0, 800.0),
                             derivative=lambda t: 2e-2*np.exp(2e-3*(t-300)))
result = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=fixed)
result.thermal_conductivity       # (M,) W/(m K) on the triangles, at the solution
result.newton_residuals           # the Newton convergence record
```

## Model and discretization

`ThermalConductivityModel(evaluate, temperature_range, derivative=None)`: `evaluate` takes a
read-only one-dimensional array of temperatures in K and returns k > 0 in W/(m K) of that shape;
`temperature_range` is the inclusive valid interval in K (0 ≤ min < max); `derivative`, optional,
returns dk/dT in W/(m K²). `thermal_conductivity` is one model, or a region table whose values are
models or constants. k is evaluated on each triangle's mean nodal temperature, once per triangle,
after checking that its three nodes lie inside the range; no clipping or extrapolation occurs.
Callbacks must be deterministic and must not change their input.

## Solve

Newton's method on the exact tangent of that discretization: K(k(T)) plus, per triangle,
(dk/dT / 3)(E T) ⊗ 1, E the stiffness of k = 1. Without `derivative` the tangent uses central
differences of `evaluate` (step eps^(1/3) max(1 K, |T|), one-sided at the ends of the range).
There is no relaxation. The first iterate is the linear solve with k at the start temperature T_s:
the mean of the prescribed temperatures or, without any, the mean of the components' anchors (the
ambient temperature of their first convection or radiation edge); with radiation, the radiation is
linearized at the ambient temperature as in the [radiation solve](thermal_radiation.md), and natural
convection as its own solve starts. Natural convection with a model joins the same Newton loop; no
registered gate covers that combination. The loop,
its stopping test (the normalized free residual at its rounding floor, below 1e-8 and no longer
halving), 50 iterations and 30 step halvings are shared with radiation (`galerkin._heat_newton`). A
step is halved while a node of a model's triangles would leave the range (or a radiating node would
reach 0 K). The solve's own normalized residual and heat-balance checks (1e-10) follow.

**A second try for steep laws** (steady and transient, 2D and 3D). A k that changes tenfold or more within a few kelvin sends the Newton step past the
range or to and fro across the change. Where the loop above fails, the solve starts again with the milder law k(T)^p k_0^(1−p),
k_0 the value in the middle of the range, and raises p from 0 (linear) to 1 (the law itself), each stage from the solution of the one before. The advance of p
grows by half after a stage that converges and halves after one that does not, within 200 corrections in all. The last stage has the same
stopping test. A solve that the first try finishes is returned as it is. The transient solves take it in each step (2D) or
interval (3D) whose first try fails, each on its own.

## Refusals

| Case | Error |
| --- | --- |
| a prescribed temperature outside the range of a model whose triangle holds its node; a start temperature T_s outside a model's range | `ValueError` before any solve |
| an iterate outside the range (the first one, or after 30 halvings), a model value that is not finite and positive, a derivative of the wrong shape | `HeatNewtonError` (`reason`, `history`, `last_temperature`; the model's refusal is the `__cause__`) |
| no convergence in 50 iterations | `HeatNewtonError` with its history |
| neither try finishes, and the last temperatures are not at the end of the range | `HeatNewtonError`: "the conductivity changes too steeply with the temperature for these elements" |
| a model with radiation that fails | `RadiationNewtonError`, a `HeatNewtonError` |
| a model with natural convection only that fails | `HeatNewtonError` |
| a model with `motion` | `ValueError` |
| a JAX or PyTorch value with a model | `TypeError` |

## Validation

Gates registered 2026-12-07 before the results (`tests/galerkin/test_thermal_nonlinear_conductivity.py`,
`test_crosscheck_skfem_thermal_nonlinear_k.py`). ΔT is the fixed temperature difference. N1, N2
and N4 use `rectangle_mesh` with 2 cells across.

| Gate | Case | Threshold | Measured | |
| --- | --- | --- | --- | --- |
| N1 | Kirchhoff slab 1 × 0.1 m, k = 10 (1 + 2e-3 (T − 300 K)), 300 → 600 K, (n, 2), n = 8 … 64 | finest ≤ 1e-6 ΔT and order ≥ 1.8, or ≤ 1e-9 ΔT at every n | 3.4e-6; orders 0.95, 0.92, 0.99 | **registered, not met**: 3.4e-6 > 1e-6 ΔT and order 0.99 < 1.8 |
| N2 | the same slab, k = 10 exp(2e-3 (T − 300 K)) | finest ≤ 1e-5 ΔT, order ≥ 1.8 | 2.4e-6; orders 1.52, 1.28, 1.13 | **registered, not met**: order 1.13 < 1.8 (the magnitude passes) |
| N3 | annulus r 0.5–1 m, n_r 8, 16, 32, 600 / 300 K, linear k (U = a ln r + b) | finest ≤ 5e-3 ΔT, average order ≥ 1.8 | 5.6e-6; 1.99 | passed |
| N4 | axisymmetric shell r 0.5–1, z 0–0.1 m, (n, 2), the same log solution | n = 64 ≤ 1e-3 ΔT, order ≥ 1.8 | 1.06e-5; orders 1.51, 1.31, 1.17 | **registered, not met**: order 1.17 < 1.8 (the magnitude passes) |
| N5 | scikit-fem, the same discretization, convection and a source; and with radiation | ≤ 1e-9 of the span | 7.8e-15; 1.9e-14 | passed |
| N6 | a constant model against the constant-k solve | ≤ 1e-12, ≤ 2 corrections | 4.3e-15, 1 correction | passed |
| N7 | corrections on N1, N2, N5 | ≤ 8 | 4, 5, 4 (5 with radiation) | passed |
| N7 | quadratic, exact derivative: r_(k+1) ≤ 10 r_k² once r_k < 1e-2 | as stated | N5 (2.9, 7.6) | passed |
| N7 | the same on N1, N2, N5 with radiation | as stated | constants up to 3650 (N1), 19 (radiation) | **registered, not met**: 3650 > 10 (N1), 19 > 10 (N5 with radiation) |
| N7 | without `derivative` (N2 slab, n = 32) | converges, ≤ 12 corrections, ≤ 1e-9 ΔT from the derivative path | 5 corrections, 1.1e-15 | passed |
| N8 | the constant-k, radiation and Joule 2D tests; radiation results | unchanged, bit for bit | 711 passed; the radiation temperatures' SHA-256 unchanged | passed |

The tests run the passing gates at their thresholds; the failures are recorded here, not tested.
Observed after the results (post hoc), not gates: the tangent matches a central difference of the residual to
1e-11, so the N7 failures are the constant in normalized residual units, not a wrong tangent. The
slab's error lies on its top and bottom rows (± a few 1e-3 K, antisymmetric) and almost vanishes on
the middle row: the two triangles of a cell take k at one third and two thirds of the cell, and the
difference drives a flux across the strip that a mesh refined only along x does not reduce. Refined
in both directions (ny = n/5) the slab converges at order 1.91, 1.94, 1.99 (2.0e-5 to 3.6e-7 ΔT);
alternating the diagonals does not help (1.5e-4 to 2.8e-5). The registered meshes, not the solve,
limit N1, N2 and N4.

**Causes of the N1, N2, N4 and N7 misses (study after the results).** Rules were fixed before the runs
(`studies/thermal_nonlinear_conductivity_unmet_causes.py n` and `quad`). Both BLAS kernels give the same verdicts.

- **N1 and N2: confirmed; the meshes limit them, not the solve.**
  - Refined in every direction ((n, n/5), n = 10 … 80), the orders are 1.91, 1.94, 1.99 (N1) and 1.99,
    2.00, 2.00 (N2).
  - Refined across the slab only ((64, m), m = 2 … 16), the error falls to 0.132 and 0.238 of its value; the
    rule asked for at most 0.25.
  - An independent assembly of the same discretization, with its own Newton loop, agrees to at most
    8.3e-15 ΔT.
- **N4: not established, by one rule.** Refined in every direction, the shell converges at 1.99, 2.00 and
  2.00, and one more correction from the returned temperature changes it by at most 7.8e-15 ΔT. Refined
  across the shell only, its error falls to 0.2503 of its value, just above the rule's 0.25.
- **N7: not established by the registered rule; every evaluated number fits an exact tangent, with the
  constant set by the residual's units.**
  - The iterate errors in units of ΔT are the same on every mesh: 5.77e-2, 7.94e-4 and 1.48e-7 for N1 at
    n = 16 … 64.
  - In those units the constant is 0.238 to 0.242 along the N1 ladder, 0.305 on N2 and 0.133 on N5 with
    radiation. The residual's constant grows from 118 to 3636 along the same ladder.
  - The last error ratio is at most 1.9e-4, against at least 0.1 for an inexact tangent.
  - The Taylor test of the residual and its tangent gives slope 2.000 wherever the floor rule leaves three
    ε: N1 at n ≤ 32, and N5 with radiation.
  - At N1 n = 64 and N2 n = 64, only two ε stay above 100 times the rounding floor, so the slope there is not
    evaluated.
- Next action: gates on a varying k use meshes refined in every direction, as M1–M3 and T2 do. A
  quadratic-convergence gate is stated in temperature units, e_(k+1) ≤ C e_k² with C fixed in 1/ΔT.

## Steady 3D

`solve_steady_heat_3d(mesh, thermal_conductivity=ThermalConductivityModel(...) or a region table, ...)`
takes the same model on P1 tetrahedra: k on each tetrahedron's mean nodal temperature, the tangent
K(k) + (dk/dT / 4)(E T) ⊗ 1, the same start, loop, stopping test and refusals as in 2D, with surface
radiation and natural convection (`radiation=`, `natural_convection=`) in the same Newton solve.
Direct sparse solves only, also above the 10,000 free unknowns where the constant-k solve iterates;
thermal contact and `motion` are refused with a model. The result's `thermal_conductivity` holds k on
the tetrahedra at the solution and `newton_residuals` the Newton record.

Gates registered 2026-12-07 before the results (`tests/galerkin/test_thermal3d_nonlinear_conductivity.py`,
`test_crosscheck_skfem_thermal3d_nonlinear_k.py`); every mesh refined in all directions together, ΔT the
fixed temperature span:

| Gate | Case | Threshold | Measured | |
| --- | --- | --- | --- | --- |
| M1 | Kirchhoff bar `box_mesh(1, 0.2, 0.2, 10m, 2m, 2m)`, m = 1, 2, 4, 8, 300 → 600 K, linear k | m = 8 ≤ 5e-6 ΔT, the last two orders ≥ 1.8 | 2.3e-6; 1.93, 1.98 | passed |
| M2 | the same bar, exponential k | ≤ 1e-5 ΔT, the last two orders ≥ 1.8 | 1.7e-6; 1.97, 1.99 | passed |
| M3 | unit cube, n = 4 … 32, U = 300 x + 200 y + 100 z W/m, every face at its Kirchhoff value, linear k | n = 32 ≤ 1e-4 ΔT, the last two orders ≥ 1.8 | 8.8e-9; 1.97, 1.99 | passed |
| M4 | scikit-fem, the same discretization, convection and a source; and with radiation | ≤ 1e-9 of the span | 2.0e-14; 2.2e-14 | passed |
| M5 | a constant model against constant k | ≤ 1e-12, ≤ 2 corrections | 2.1e-15, 2 | passed |
| M6 | corrections (M1, M2 at their two finest, M3 at n = 16, M4) | ≤ 8 | 3 – 5 | passed |
| M7 | quadratic, exact derivative: r_(k+1) ≤ 1e4 r_k² once r_k < 1e-3 (M1, M2, M4) | as stated | M2 up to 8865, M4 5.8 and 6.3, M1 up to m = 4: 3490 | passed |
| M7 | the same on M1 at m = 8 | as stated | 16084 | **registered, not met**: 16084 > 1e4 |
| M8 | without `derivative` (M2 bar, m = 4) | ≤ 12 corrections, ≤ 1e-9 ΔT from the derivative path | 5, 5.3e-15 | passed |
| M9 | the 3D heat tests; constant-k, radiation and natural-convection results | unchanged, bit for bit | 338 passed; SHA-256 unchanged | passed |

The tests run the passing gates at their thresholds; the failure is recorded here, not tested.
Diagnosed after the results (post hoc), not a gate: the quadratic constant grows by about 4 to 5 per halving of
h in normalized residual units, faster than the factor 1/h the registered 1e4 allowed for. M3: the
registration's text said its temperatures run from 300 to about 790 K, a slip in that text; the
definition (ΔT the span of the fixed temperatures) is unchanged and the fixed temperatures span
56.8 K (300 to 356.8 K), inside the model's range of 200 to 900 K. M1 and M2 at m = 8 (23,409 nodes) take about 10 s and M3 at n = 32 (35,937 nodes) 39 s.

**Cause of the M7 miss (study after the results).** Confirmed, with rules fixed before the runs (`studies/thermal_nonlinear_conductivity_unmet_causes.py quad`),
on both BLAS kernels.

- The tangent is exact: the Taylor slope is 2.000 on M1 at m = 1, 2, 4 and 8.
- The constant in temperature units is 0.239 to 0.242 at every m, while the normalized-residual constant
  grows 80.2, 644, 3490 and 16084, by 8.0, 5.4 and 4.6 per halving of h.
- Next action: a quadratic-convergence gate stated in temperature units, as for N7.

## Transient 2D

`galerkin.transient_heat.solve_transient_heat(mesh, thermal_conductivity=ThermalConductivityModel(...) or a
region table, ...)` solves c ∂T/∂t − ∇·(k(T)∇T) = Q with c constant (a scalar or region table, as before):
consistent mass, backward Euler, k on each triangle's mean nodal temperature, planar and axisymmetric, with
every transient boundary condition (time callbacks included) and surface radiation. Every step is solved by
Newton's method on the exact tangent M/Δt + K(k) + (dk/dT / 3)(E T) ⊗ 1 + H (+ the radiation tangent) from
the previous step's state, radiation in the same Newton, with the shared loop, stopping test, halvings and
finite-difference tangent of the steady solve; the step's normalized residual and heat-balance checks (1e-10)
follow. The result's `thermal_conductivity` is then the (Nt, M) history of k on the triangles (the `heat_flux` history
uses it) and `newton_residuals` the Newton record of every step. A scalar k computes exactly as before.

| Case | Error |
| --- | --- |
| an initial temperature outside a model's range | `TransientHeatStepError` (index 0) from `ValueError` |
| a prescribed temperature (a callback's value included) outside the range of a model whose triangle holds its node, at step i | `TransientHeatStepError` (index i) from `ValueError` |
| a step whose Newton fails (an iterate outside the range after 30 halvings, no convergence in 50 iterations, a refused model value) | `TransientHeatStepError` (index i) from `HeatNewtonError`; with radiation `RadiationNewtonError` |
| a model with `motion` | `ValueError` |
| a JAX or PyTorch value with a model | `TypeError` |

Gates registered 2026-12-07 before the results (`tests/galerkin/test_transient_heat_nonlinear_conductivity.py`,
`test_crosscheck_skfem_transient_heat_nonlinear_k.py`); every mesh refined in all directions together:

| Gate | Case | Threshold | Measured | |
| --- | --- | --- | --- | --- |
| T1 | travelling exact solution of k = k0 b (T + 200 K), w = T + 200 K = A + B (D B t − x), A 600 K, B 100 K/m, D 2e-6 m²/s; 1 × 0.1 m, (10, 2) and (20, 4), Δt 100 and 25 s to 1000 s | ≤ 1e-9 ΔT (100 K) at every stored time | 2.3e-15 at most | passed |
| T2 | manufactured, T = 300 + (50 + 0.05 t) sin πx sin πy, exponential k, c 1e6, unit square n = 8 … 64, Δt 100 s to 1000 s | n = 64 ≤ 1e-3 ΔT (100 K), the last two orders ≥ 1.8 | 1.5e-4; 2.00, 2.00 | passed |
| T3 | manufactured, T = 300 + 50 sin πx sin πy (1 + sin(t / 200 s)), (32, 32), Δt = 400/8 … 400/64 s | self-convergence orders ≥ 0.9 | 1.02, 1.01 | passed |
| T4 | constant k; a constant model against constant k (T5's case) | bit for bit; ≤ 1e-12 | SHA-256 of the constant-k and radiation histories unchanged; 1.9e-16 | passed |
| T4 | the same constant model's corrections | ≤ 2 per step | 3 in the first step (2.5e-1, 1.8e-16, 9.0e-17, 9.0e-17), 2 after | **registered, not met**: 3 > 2 in the first step |
| T5 | scikit-fem, the same discretization: 1 × 0.5 m (16, 8), 300 K left, h 20 to 280 K right, Q 5e3, exponential k, c 1e6, 10 × 100 s; and with radiation (ε 0.7, 280 K) on the top | ≤ 1e-9 of the span | 4.9e-14; 3.8e-14 | passed |
| T6 | corrections on T2 (n = 32) and T5; quadratic, exact derivative, T5 without radiation: r_(k+1) ≤ 1e4 r_k² once r_k < 1e-3 | ≤ 6; as stated | 4; constants at most 2.5e-3 | passed |
| T7 | without `derivative` (T5 without radiation) | ≤ 12 corrections, ≤ 1e-9 of the span from the derivative path | 4; 9.7e-15 | passed |
| T8 | steady limit: exponential-k slab 1 × 0.1 m (20, 4) 300 / 600 K and axisymmetric shell r 0.5–1 m (20, 4) 600 / 300 K, 50 steps to 20 L² c / k0 | relative ≤ 1e-8 from the steady k(T) solve | 6.1e-15; 7.6e-16 | passed |
| T9 | the transient-heat and radiation tests; radiation results | unchanged, bit for bit | all passed; SHA-256 unchanged | passed |

The tests run the passing gates at their thresholds; the failure is recorded here, not tested. Observed after
the result (post hoc), not a gate: the first step's third correction is the shared loop's stopping rule at the rounding
floor (the residual halved once more, 1.8e-16 to 9.0e-17, so the loop took one more correction).

**Cause of the T4 miss (study after the results).** Confirmed, with rules fixed before the runs (`studies/thermal_nonlinear_conductivity_unmet_causes.py t4`),
on both BLAS kernels.

- Over 21 step sizes from 95 to 105 s, the first step takes 2 or 3 corrections: 3 at 8 sizes on one kernel
  and at 7 on the other.
- Replaying the stopping rule on each recorded residual sequence gives the count taken, in every step.
- Every correction after the first changes T by at most 1.9e-16 of max|T|.
- Every extra correction starts from a normalized residual of at most 3.1e-16.
- Next action: correction-count gates allow the rule's floor corrections, as X4 and X6 do.

## Transient 3D

`galerkin.transient_heat3d.solve_transient_heat_3d(mesh, thermal_conductivity=ThermalConductivityModel(...) or a
region table, ...)` solves c ∂T/∂t − ∇·(k(T)∇T) = Q with c constant on P1 tetrahedra: consistent capacity,
backward Euler, k on each tetrahedron's mean nodal temperature, with the 3D transient boundary conditions
(constant prescribed temperatures, inward flux, convection, and surface radiation with a constant ambient in the
same Newton solve: [transient 3D with a conductivity model](thermal_radiation.md#transient-3d-with-a-conductivity-model);
thermal contact is refused with a model). Every
interval is solved by Newton's method on the exact tangent M/Δt + K(k) + (dk/dT / 4)(E T) ⊗ 1 + H from the
previous state, with the shared loop, stopping test, halvings and finite-difference tangent; the interval's free
residual check (1e-10) follows. The whole mesh takes one reference temperature (the first initial value): the
per-region references of the constant-k solve for high conductivity contrasts are not used with a model. The
result's `thermal_conductivity` is the (S, M) history of k on the tetrahedra and `newton_residuals` the Newton
record of every interval (both None without a model). A scalar or region-table k computes exactly as before.

| Case | Error |
| --- | --- |
| an initial temperature, or a prescribed temperature of a model's tetrahedron, outside the model's range | `ValueError` before any interval |
| an interval whose Newton fails | `HeatNewtonError` naming the interval |
| a model with thermal contact | `ValueError` |
| a model with a `radiation` ambient given as `callback(time)` | `ValueError` |
| a JAX or PyTorch value with a model | `TypeError` |

Gates registered 2026-12-07 before the results (`tests/galerkin/test_transient_heat3d_nonlinear_conductivity.py`,
`test_crosscheck_skfem_transient_heat3d_nonlinear_k.py`); every mesh refined in all directions together. The 3D
transient solve takes constant prescribed temperatures only, so 2D's travelling solution (T1) has no counterpart;
X1 replaces it.

| Gate | Case | Threshold | Measured | |
| --- | --- | --- | --- | --- |
| X1 | Kirchhoff steady limit: linear k, bar `box_mesh(1, 0.2, 0.2, 10m, 2m, 2m)`, m = 1, 2, 4, 300 / 600 K, 50 intervals to 20 L² c / k0 | m = 4 ≤ 2e-5 ΔT (300 K), order m 2 → 4 ≥ 1.8 (twice the steady M1 numbers) | 9.0e-6; 1.93 | passed |
| X2 | manufactured, T = 300 + (50 + 0.05 t) sin πx sin πy sin πz, exponential k, c 1e6, unit cube n = 4, 8, 16, Δt 100 s to 1000 s, the source on the centroids at t_(i+1) | n = 16 ≤ 1e-2 ΔT (100 K), order 8 → 16 ≥ 1.8 | 1.07e-3; 1.86, 1.80 | passed |
| X3 | manufactured, T = 300 + 50 sin πx sin πy sin πz (1 + sin(t / 200 s)), n = 8, Δt = 400/8 … 400/64 s, the solver's midpoint source | self-convergence orders ≥ 0.9 | 0.28, 0.74 | **registered, not met**: orders 0.28, 0.74 < 0.9 |
| X4 | constant k (single region with convection and flux, a high-contrast region table, a thermal contact); a constant model against constant k | bit for bit; ≤ 1e-12, ≤ 3 corrections | SHA-256 unchanged; 1.9e-16, 3 | passed |
| X5 | scikit-fem, the same discretization: `box_mesh(1, 0.5, 0.5, 8, 4, 4)`, 300 K x0, h 20 to 280 K x1, Q 5e3, exponential k, c 1e6, 10 × 100 s; and with 1e3 W/m² inward on y1 | ≤ 1e-9 of the span | 7.4e-14; 2.3e-14 | passed |
| X6 | corrections (X2 n = 16, X5); quadratic, X5 only: r_(k+1) ≤ 1e4 r_k² once r_k < 1e-3 | ≤ 6; as stated | 5; constants at most 4.3e-3 | passed |
| X7 | without `derivative` (X5) | ≤ 12 corrections, ≤ 1e-9 of the span from the derivative path | 5; 9.2e-15 | passed |
| X8 | steady limit against `solve_steady_heat_3d`: exponential-k bar 300 / 600 K; and convection with a source | relative ≤ 1e-8 | 3.8e-16; 1.0e-15 | passed |
| X9 | the 3D transient tests (heat, factorizations, shifts, high contrast, contact, Joule, thermoelasticity) | unchanged | all passed | passed |

The tests run the passing gates at their thresholds; the failure is recorded here, not tested. The correction
thresholds of X4 and X6 were set before the results from the 2D transient T4 and steady 3D M7 observations (the
stopping rule may take up to two corrections at the rounding floor). Diagnosed after the results (post hoc), not a gate: the
solver samples the source at each interval's midpoint, and on this solution that error and backward Euler's
nearly cancel (the differences are about 50 times smaller than with the source at the interval's end), so the
registered steps are pre-asymptotic: continued to 400/256 s the orders rise to 0.89 and 0.95, and with the
source at the interval's end they are 1.02, 1.01, 1.00, 1.00.

**Cause of the X3 miss (study after the results).** Rules and a predicted ratio were fixed before the runs
(`studies/thermal_nonlinear_conductivity_unmet_causes.py x3`). Both BLAS kernels give the same numbers.

- **The prediction.** For y′ = −λy + f, sampling f at the midpoint leaves a leading error forcing
  −(Δt/2)λy′ in place of backward Euler's (Δt/2)y″. On this solution that is about λ·200 s ≈ 0.06 of it.
- **The model.**
  - Continued to Δt = 400/1024 s, the midpoint orders are 0.283, 0.740, 0.885, 0.946, 0.974 and 0.987.
  - With the source at the interval's end, the orders are 1.016 down to 1.001.
  - The fitted first-order coefficient with the midpoint source is 0.047 of the end-source one.
- **Constant k** (a scalar, so the solve has no model) shows the same pre-asymptotic orders at the registered
  steps, more strongly: 0.031 and 0.683, against the model's 0.283 and 0.740. Its coefficient ratio is
  0.038.
- **Verdict.** The rule asked the constant-k orders to agree with the model's within 0.15, so the cause is not
  established by the registered rule. No number points to the conductivity model.
- The 2D transient solve samples the source at the end of each step, which is why T3 met its order with the
  same time function.
- Next action: a time-order gate with the midpoint source takes steps in the asymptotic range (here from
  Δt = 400/64 s), or samples the test source at the interval's end, as X2 does.

## Limits

- Steady and transient, 2D and 3D, with c constant; one isotropic k(T) per triangle or tetrahedron; 3D by direct solves only; the start is fixed. A
  strongly varying k may still fail in a transient solve, and in a steady one where the elements are too coarse for it.
- Mesh refined in one direction only converges at first order for a varying k (above).
- Combined with natural convection (steady 2D): runs, not validated against a reference. No registered
  gate covers it; a smoke check only (a constant model against constant k, 3.4e-16 in 4 corrections).
- Transient 2D: a step can take one Newton correction more than the residual needs. Observed after the
  results (T4, post hoc), not a gate: at the rounding floor the residual may halve once more (1.8e-16 to 9.0e-17), and
  the shared stopping rule (`galerkin._heat_newton`: below 1e-8 and no longer halving) then takes another
  correction. The rule is unchanged here.
