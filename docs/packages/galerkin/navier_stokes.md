# 2D steady Navier–Stokes flow (Taylor–Hood)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/navier_stokes.md)

New here? Start with the guided example: [First cooling calculation: a chip in an air channel](conjugate_heat_tutorial.md).

`galerkin.navier_stokes` solves steady incompressible Navier–Stokes flow in 2D, per metre of depth,
in SI units, on Taylor–Hood triangles: quadratic (P2) velocity and linear (P1) pressure. It is
[`galerkin.stokes`](stokes.md) with the convective term.

```text
rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.navier_stokes import solve_navier_stokes
```

## Inputs

`dynamic_viscosity`, `prescribed_velocity`, `traction`, `body_force_density` and `element_order` are
those of [`solve_stokes`](stokes.md), with the same boundary handling, corner tolerance and pressure
gauge. The remaining inputs:

| Argument | Meaning |
|---|---|
| `mass_density` | `rho` in kg/m³: a real scalar `>= 0` or an exact region table. `0` gives Stokes flow. |
| `initial_velocity` | `None`, which starts from the Stokes solution, or a `(N + E, 2)` array at the P2 degrees of freedom, like `NavierStokesResult.velocity`. An example is the solution at a lower Reynolds number. Values at prescribed degrees of freedom are replaced by the prescribed ones. |

`traction` is `sigma n`, which is the do-nothing condition of the convective form. There is no
backflow stabilization, so an outlet with inflow through it may not converge.

## Results

`NavierStokesResult` has the fields of `StokesResult` (`velocity`, `edges`, `pressure`,
`volumetric_flow_rate_per_depth`, `wall_shear_stress`, `viscous_dissipation_per_depth`, `pressure_error_estimate`, here of the
nonlinear system: [error of the pressure](stokes.md#error-of-the-pressure)) and two more:

- `newton_residuals`: the normalized residuals after every nonlinear step, Picard steps first, then Newton.
- `iteration_count`: the number of those steps.

## Solver

The convective term is taken in the convective form `c(w; u, v) = int rho (w . grad) u . v`. The
6×6 product rule integrates it exactly. The iteration runs in three stages:

1. Start from the Stokes solution, or from `initial_velocity`.
2. Take Picard (Oseen) steps `(A + C(u_k)) u_{k+1} + B^T p = f` until the relative velocity update is
   below `1e-2`, for at most 5 steps.
3. Take Newton steps with the exact Jacobian `A + C(u) + N(u)`, where `N(u)` has the entries
   `int rho N_i N_j du_c/dx_d`, until the normalized residual is at most `1e-10` and
   [the velocity has converged](#convergence-of-the-velocity), for at most 25 steps.

Every linear solve is that of `galerkin.stokes`: sparse LU with two refinement steps. If the limit is
reached, or the residual stagnates (5 consecutive Newton steps each reducing it by less than 0.9),
the solver raises `NavierStokesConvergenceError`, whose `history` holds the residuals. To reach a
higher Reynolds number, solve at a lower one and pass that velocity as `initial_velocity`.

## Validation

The cases, criteria and pre-result numbers (interpolation errors, `beta_h`) were registered before
results on 2026-12-07. The tests are `tests/galerkin/test_navier_stokes_solver.py`, with the closed
forms in `tests/galerkin/navier_stokes_cases.py`. The convergence columns give the last orders for
velocity L2 / velocity H1 / pressure L2; the registered requirement is `>= 2.8 / 1.8 / 1.8`.

| Case | Criterion | Measured |
|---|---|---|
| N1 Poiseuille, `Re = rho U_mean H / mu` = 1, 100 | exact, and equal to `solve_stokes`, to `1e-12` | pass |
| N2 Taylor–Couette on `annulus_mesh(1, 2)`, `Re = rho Omega_o r_o (r_o - r_i) / mu` = 1, 50 | last orders | 3.00 / 2.00 / 2.00 (Re 1); 3.15 / 2.09 / 2.00 (Re 50) |
| N3 Kovasznay on `[-0.5, 1] × [-0.5, 1.5]`, Re 10, 40 | last orders; finest velocity H1 and pressure L2 within `C ×` the interpolation bound (`C` = 3, 10) | 3.01 / 2.00 / 2.04 and 3.00 / 2.00 / 2.07; finest `2.70e-2 <= 7.41e-2`, `3.31e-3 <= 3.79e-2` (Re 10), `1.04e-2 <= 1.07e-1`, `8.68e-5 <= 7.32e-3` (Re 40) |
| N4 manufactured solution with a traction boundary, `mu = 0.05` | last orders | 2.99 / 2.00 / 2.00 |
| Jacobian against a central difference (exact for a quadratic residual) | `1e-10` | pass |
| Lid-driven cavity, Re 100, `16 × 16`, against stored values of an independent scikit-fem Taylor–Hood Newton solve on the same mesh (computed blind; `tests/galerkin/test_crosscheck_navier_stokes.py`) | velocity at every P2 location and vertex pressure within `max(1e-10, 10 ×` the two round-off floors`)` = `1e-10` | velocity `9.24e-13`, pressure `3.62e-13` |
| Newton's quadratic convergence (Kovasznay Re 40, `n = 32`) | last two steps above `1e-12`: `log r_{k+1} / log r_k >= 1.8` | **missed as registered**: 1.57, 1.77 (residuals `5.5e-3, 8.9e-4, 1.7e-5, 3.5e-9, 7e-16`) |
| `rho = 0` against `solve_stokes`; small `rho` | `1e-12`; departure linear in `rho` (`1e-3`) | pass |
| discrete energy identity `a(u, u) + c(u; u, u) = load . u + reactions . prescribed values`, four setups | `1e-10` | pass |
| refusals, convergence failure and stagnation | named errors | pass |

**Registered criterion missed: Newton's quadratic convergence.** The registered measure
`log r_{k+1} / log r_k >= 1.8` gave 1.57 and 1.77 on the last two judged steps. A post-result
diagnosis, which does not replace the judgement, finds `r_{k+1} / r_k²` of 29.9, 20.8 and 12.8. That
ratio stays bounded, as quadratic convergence requires. The log-ratio measure assumes that constant
is near 1, and the residuals here are only `1e-3` to `1e-5`. The criterion is left as registered and
recorded as missed. A second attempt, registered before it ran on a new case (a manufactured flow at
Re 100 on a `24 × 24` mesh, Newton from the Stokes solution), judged `K_k = r_{k+1} / r_k²` over the
steps with `1e-10 < r_k < 1e-2`: `max K / min K <= 10` and `K_max <= 10`. It measured `K` = 4.5, 24.1
and 14.5 (residuals `7.9e-3, 2.8e-4, 1.9e-6, 5.1e-11`): the spread 5.33 met, `K_max` 24.1 did not, so
it is **not met** as well. Replacing the Jacobian by the Picard matrix made the spread `1.3e8`, so the
measure does detect linear convergence. Neither attempt is asserted by the tests; the measured values
are reported, and the criteria are not relaxed.

## Residual scales (2026-12-22)

The normalized residual of `solve_navier_stokes`, `solve_navier_stokes_3d`, `solve_transient_navier_stokes`,
`solve_transient_navier_stokes_3d` and `solve_two_phase_flow` divides each part by its own scale and takes the
largest ratio. The parts are momentum at the free velocity components, continuity and, for an enclosed flow, the
pressure gauge; a part's scale is the largest sum of the magnitudes of the terms that make it up. The stop
therefore does not depend on the units. Until this change one bound served all parts, and when the viscosity was
small next to the domain (mu / L at or below 1e-6, as for air in a room) the continuity scale hid the momentum
residual: a solve stopped early, 1e-7 to 6e-6 (dimensionless) from the same problem in other units, and 1e-5 to
7e-2 at mu / L = 1e-9.

Registered before the change (`tests/galerkin/test_flow_residual_scales_*.py`). The bounds were set after a
prototype was seen.

The per-part stop alone left the 3D GMRES path unable to meet it at small mu / L: GMRES reduces one relative
2-norm over the momentum and continuity rows, and the continuity rows filled it. Both 3D GMRES solvers now weigh the
continuity rows by `c = max|F_ij| / max|B_ij|` (the velocity block over the divergence block of the matrix being
solved), which carries the unit of a momentum row over a continuity row; the preconditioner is applied to the
unweighted residual, and the forcing rule, the iteration cap and the tolerance are unchanged
([3D iterative solver](navier_stokes3d.md#iterative-solver-gmres)). The rows "GMRES row weight" were registered before that
change.

| Check | Result |
|---|---|
| S1: the same dimensionless problem (Re 100) at five unit scalings, mu / L from 1e-9 to 1e6: direct solvers take the reference's iteration count and agree to 1e-12; gmres within 1e-9 of its reference and within its promise of the direct solve | met: direct at most 3.7e-15; steady 3D gmres at most 1.9e-10 |
| S1, transient 3D gmres, channel start-up with the mass unit times 1e-7 | met after the GMRES row weight below: within 1.3e-12 of the mass unit 1, the same GMRES iterations as times 1e-4. Before, refused with and without the per-part stop: GMRES stalled at a level that grew as 1/k (2.0e-9 to 2.4e-9 at k = 1e-7, by kernel) |
| S3: the old common bound restored | caught in all five solvers (21 failures) |
| S3: continuity removed from the stop | **registered, not met**: no S1 or S2 test fails; each linear solve leaves continuity at rounding level, so that part does not decide the stop in these cases. A unit test of the helper added after this (post hoc, `test_flow_residual_helper.py`) catches it |
| S4: a flow at rest from a moving start, a creeping flow at its Stokes start | met: zero velocity, no refusal (as before) |
| GMRES row weight, R1: closed 3D Couette u = (y, 0, 0), rho = 10 mu, mu = 1e-6 and 1e-8, zero and Stokes start, gmres within 1e-7 of direct; the transient version from rest within 1e-8 | met: at most 3.1e-9 (steady), 3.8e-11 (transient). Before: refused (Newton stagnated at 2.3e-2) or, before the per-part stop, accepted 3.0e-5 from direct; transient refused |
| GMRES row weight, R2: the 3D lid cavity, rho = 100 mu, the same viscosities and starts, within 1e-7 of direct | met: at most 4.7e-11. Before: 4.6e-6 and 3.1e-6 from the zero start |
| GMRES row weight, R3: steady 3D gmres at the five S1 scalings, the GMRES iterations of every linear solve within one of the reference's | met: equal |
| GMRES row weight, the transient 3D Couette started from its own steady solution | **registered, not met**: refused before and after, at every mu including 1 (GMRES reaches 1,000 iterations at a relative residual of 0.2, target 1e-12): the step's right-hand side is at rounding level, and the forcing floor 1e-12 is relative to it |
| GMRES row weight removed (c = 1) | caught: R1 and the mass unit times 1e-7 fail (6 failures) |

## Convergence of the velocity

The residual alone can stop too early. When a flow is pushed through a long thin channel, the pressure's terms are far larger than the
others, and the Stokes velocity met `1e-10` with convection missing. Until 2026-12-23 such answers were returned without
notice at ordinary Reynolds numbers, off by up to `9e-4` of the largest speed in the registered cases below and by `0.07` in an independent review's.

A state that meets the residual is therefore asked for its velocity as well. What it leaves of the equations, solved with
the factors of the last linear solve, estimates the velocity's error. Above `1e-8` of the largest speed another Newton step is
taken. Before it converges quadratically, Newton may shrink the estimate slowly or even raise it for some steps, so a slow step alone does
not mean rounding. The estimate must also be no larger than what roundings of the usual size do to the velocity, found with the
same factors as for the [pressure](stokes.md#error-of-the-pressure). Such an answer is accepted up to `1e-4`, and refused above
once three steps in a row have not improved it, as in [Stokes flow](stokes.md#units-and-thin-domains). An estimate that is
larger than the rounding goes on to the limit of 25 steps (30 non-Newtonian); above `1e-4` there, the solve has not converged and says so. The 2D, axisymmetric, 3D direct and non-Newtonian steady solves do this. The
iterative 3D solve (`solver="gmres"`) keeps no factors and stops at the residual alone, and so do the turbulent flows. The [transient](transient_navier_stokes.md#convergence-of-the-velocity-in-a-step) and two-phase flows ask at every step.

| Check (registered 2026-12-23 before the measurements) | Criterion | Measured |
|---|---|---|
| Three cases found before and 60 fixed random ones: a bulk with a channel of length 1 to 100 and height `1e-3` to `1e-1`, Re 0.1 to 32, pushed through or lid-driven; three in 3D, three with a Carreau fluid | velocity within `1e-7`, or ten times the rounding, of eight more Newton steps | 69 of 69, at most `9e-9`: met. Before: 13 of the 63 in 2D outside, up to `9e-4` |
| The same | none refused; at most three steps more | none; two: met. Registered, not met beyond these cases: a review's flows took up to 7 more, 17 non-Newtonian, and the first rule, which took one slow step for rounding, refused 22 of its 1,800 and let 2 of 240 go unconverged |
| The present rule, registered before it was measured: 1,800 new flows pushed through channels of height `1e-5` to `3e-2`, one bulk, two or three chambers or around a body, Re 1 to 200, and 120 with a Carreau fluid; 1,254 have a reference | the same accuracy; none refused, or not converged, whose rounding is below `1e-5` and which the residual alone answered; steps after the velocity is right at most 8 in 99 % | all accurate; none; 2, at most 3: met. The first rule: 4 inaccurate, 44 falsely refused |
| The five domains where the first rule had failed, 60 Reynolds numbers each | the same | all accurate; **one flow registered, not met**: after 25 steps it is reported as not converged, with more it would converge. The first rule: 6 inaccurate, 48 falsely refused |
| 120 axisymmetric flows through cones and holes; 2,106 of the review's flows (its domains, its Reynolds numbers in finer steps, a Carreau fluid) | the same | all accurate, none falsely refused: met |
| The estimate over the error where the error exceeds `1e-11` | 0.05 to 20 | met |
| The rule switched off | at least two of the three found cases fail | all three: met |
| Units that differ by powers of two | the same steps and bits | met |
| CPU time added where no step is added: a 64×64 flow at Re 100, a 32×32 Carreau flow | at most 3 % | registered, not decidable: alternating whole solves, the registered way, differ by 15 % from run to run. Timed inside the solve instead, a way chosen after that was seen: under 0.1 % |

## Axisymmetric form

`coordinate_system="axisymmetric"` applies here as in [`galerkin.stokes`](stokes.md#axisymmetric-form). The
convective term needs only the weight `2 pi r`, because there is no swirl and so no centrifugal term. The
result is an `AxisymmetricNavierStokesResult`, with totals over the revolution plus `newton_residuals` and
`iteration_count`. Its validation is listed with the Stokes form.

## Limits

- Steady, laminar, incompressible, Newtonian, planar or axisymmetric 2D. There is no time dependence, turbulence
  model or free surface here; [time](transient_navier_stokes.md), [turbulence](rans.md) and [3D](navier_stokes3d.md) have solvers of their own.
- No stabilization (SUPG/PSPG, backflow). Convergence at high Reynolds number may need continuation
  through `initial_velocity`. The solver does not track multiple or bifurcating solutions.
- Straight-sided triangles; NumPy only, no derivatives.
