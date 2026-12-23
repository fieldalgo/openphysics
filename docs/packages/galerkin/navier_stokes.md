# 2D steady Navier–Stokes flow (Taylor–Hood)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/navier_stokes.md)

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
`volumetric_flow_rate_per_depth`, `wall_shear_stress`, `viscous_dissipation_per_depth`) and three more:

- `newton_residuals`: the normalized residuals after every nonlinear step, Picard steps first, then Newton.
- `iteration_count`: the number of those steps.
- `rounding_level`: the factor by which rounding at the absolute pressure level limited the stop at the accepted iterate (dimensionless, [pressure reference](#pressure-reference-2026-12-23)).

## Solver

The convective term is taken in the convective form `c(w; u, v) = int rho (w . grad) u . v`. The
6×6 product rule integrates it exactly. The iteration runs in three stages:

1. Start from the Stokes solution, or from `initial_velocity`.
2. Take Picard (Oseen) steps `(A + C(u_k)) u_{k+1} + B^T p = f` until the relative velocity update is
   below `1e-2`, for at most 5 steps.
3. Take Newton steps with the exact Jacobian `A + C(u) + N(u)`, where `N(u)` has the entries
   `int rho N_i N_j du_c/dx_d`, until the normalized residual is at most `1e-10`, for at most 25
   steps.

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

## Pressure reference (2026-12-23)

**Stop rule.** The momentum part of the normalized residual is measured against the pressure from its reference.
p_ref is the median of the pressure iterate over the pressure nodes of each connected fluid region, and l' = load -
B^T (p_ref 1) the shifted load; the residual itself is unchanged. The dynamic scale S_dyn is the largest over the
free velocity rows of |A| |u| + |C| |u| (+ c |M| |u| + |history| in a transient) + |B^T| |p - p_ref| + |l'|, and
S_abs the same scale at the absolute level (|B^T| |p| + |load| in place of the last two terms). The momentum part
stops at max|r| <= max(1e-10 S_dyn, F), where F = 100 eps S_abs is the rows' own rounding
(`galerkin._rounding_floor`); continuity and the gauge are as before. Until this change the scale was S_abs: a
constant pressure p0, given as the traction -p0 n, cancels in the residual but fills the scale, and the stop accepted
an unresolved velocity with no word. On a 4 x 1 m channel (32 x 8 cells, rho = 1 kg/m^3, mu = 0.01 Pa s, no-slip
walls, tractions p0 + 0.48 Pa at the inlet and p0 at the outlet) the velocity was off by 1.4e-6 at p0 = 1e3 and 1e5 Pa,
1.8e-2 at 1e7 Pa and 0.75 at 1e9 and 1e11 Pa, where the Stokes start passed (0 Newton steps).

**Bands.** L = F / (1e-10 S_dyn) at the accepted iterate is the factor by which rounding limits the stop. It is the
result's `rounding_level` (dimensionless; the largest over the steps of a transient flow; 0.0 when S_abs = 0).

- L <= 1: the stop is not limited.
- 1 < L <= 100: the result is returned silently. The velocity is resolved to about 1e-10 L <= 1e-8 of the dynamic
  terms, below the mesh error (L = 11 on the channel at p0 = 1e5 Pa, about atmospheric).
- 100 < L <= 1e4: the result is returned with a `FlowRoundingWarning` (a `UserWarning`, raised once per solve). It
  names the pressure level, S_dyn, the achieved relative level 1e-10 L and the remedy.
- L > 1e4: the solve is refused with `ValueError` and the same text.
- At rest: when the driving max(|l'| + |B^T| |p - p_ref|) is at most F (every traction -p0 n, no body force and no
  moving wall), the flow is accepted at any L, with no warning; its velocity is then rounding-sized.

The constants are `FLOW_WARN_EXCESS = 100` and `FLOW_REFUSE_EXCESS = 1e4` in `galerkin._rounding_floor`.
`FlowRoundingWarning` is one class, exported by `galerkin.navier_stokes`, `galerkin.non_newtonian`,
`galerkin.navier_stokes3d`, `galerkin.transient_navier_stokes`, `galerkin.transient_navier_stokes3d` and
`galerkin.level_set`. The direct 3D linear solves check their momentum rows against the same bound (before, one
bound over all rows).

**Remedy.** Solve in gauge pressure: subtract a reference pressure from the tractions (a traction -p n becomes
-(p - p_ref) n) and add p_ref to the result's pressure.

**Hydrostatic pressure (a limitation).** The reference removes a constant pressure, not the linear hydrostatic
pressure that gravity balances. H5 (report, no gate): the channel with gravity across its 1 m depth and rho = 1e3
kg/m^3 (mu = 10 Pa s and a 480 Pa drop keep its Reynolds number and velocity), tractions carrying rho g (1 - y):
L = 4.4e-4, normal, and the velocity agrees with the same flow without gravity to e_u = 4.4e-14. A deeper column or a
higher hydrostatic pressure raises L in proportion to S_abs / S_dyn.

**Measured (H4, Haswell, one thread; SkylakeX gives the same L, steps and outcomes, and e_u and e_p of the same size).** p0 is added as -p0 n on every traction tag; e_u and e_p are against the p0 = 0 solution.

| Solver | Case (the smallest traction case of its tests) | p0 (Pa) | L | Steps | e_u | e_p | Outcome |
|---|---|---|---|---|---|---|---|
| `navier_stokes` | the channel above (registration, section 1) | 0 | 2.2e-4 | 7 | 0 | 0 | normal |
| | | 1e3 | 0.11 | 7 | 7.8e-12 | 3.3e-12 | normal |
| | | 1e5 | 11 | 7 | 6.1e-10 | 2.7e-10 | silent |
| | | 1e7 | 1.1e3 | 6 | 1.4e-6 | 6.8e-7 | warned |
| | | 1e9 | 1.1e5 | - | - | - | refused |
| | | 1e11 | 1.1e7 | - | - | - | refused |
| `navier_stokes`, axisymmetric | manufactured A3, rho 1, 8 x 8, traction on z = 1 | 0 | 2.3e-4 | 6 | 0 | 0 | normal |
| | | 1e3 | 0.047 | 6 | 1.7e-13 | 7.2e-13 | normal |
| | | 1e5 | 4.6 | 5 | 2.2e-8 | 3.1e-8 | silent |
| | | 1e7 | 4.6e2 | 5 | 2.1e-8 | 3.3e-8 | warned |
| | | 1e9 | 4.6e4 | - | - | - | refused |
| | | 1e11 | 4.6e6 | - | - | - | refused |
| `non_newtonian` | the Bingham channel of the result-surface test (8 cells across, creeping) | 0 | 2.2e-4 | 7 | 0 | 0 | normal |
| | | 1e3 | 2.6e-4 | 7 | 3.7e-13 | 4.4e-13 | normal |
| | | 1e5 | 7.4e-3 | 7 | 2.1e-11 | 3.2e-11 | normal |
| | | 1e7 | 0.73 | 7 | 1.5e-9 | 3.0e-9 | normal |
| | | 1e9 | 73 | 6 | 2.3e-7 | 3.3e-7 | silent |
| | | 1e11 | 7.3e3 | 5 | 9.7e-6 | 5.6e-5 | warned |
| `navier_stokes3d`, direct | plane Poiseuille P of V2, 4 x 2 x 1 cells, rho 0 | 0 | 2.5e-4 | 0 | 0 | 0 | normal |
| | | 1e3 | 0.051 | 0 | 6.5e-13 | 3.4e-13 | normal |
| | | 1e5 | 5.0 | 0 | 5.3e-11 | 4.4e-11 | silent |
| | | 1e7 | 5.0e2 | 0 | 6.6e-9 | 4.7e-9 | warned |
| | | 1e9 | 5.0e4 | - | - | - | refused |
| | | 1e11 | 5.0e6 | - | - | - | refused |
| `navier_stokes3d`, gmres | plane Poiseuille of the Krylov tests, 8 x 8 x 8 cells, rho 1 | 0 | 2.2e-4 | 1 | 0 | 0 | normal |
| | | 1e3 | 6.1e-3 | 5 | 2.0e-8 | 6.5e-9 | normal; **registered, not met**: H1 asks 1e-8 (gmres promises 1e-7 against the direct solve) |
| | | 1e5 to 1e11 | - | - | - | - | **registered, not met**: the GMRES linear solve stalls (1,000 iterations at a relative residual of 0.99 to 9e4), before and after this change; no result and no refusal |
| `transient_navier_stokes3d` | Beltrami TB, n = 2, 4 steps, traction on z1 | 0 | 2.3e-4 | 3 | 0 | 0 | normal |
| | | 1e3 | 1.6e-3 | 3 | 3.0e-14 | 2.1e-14 | normal |
| | | 1e5 | 0.15 | 3 | 3.1e-12 | 1.6e-12 | normal |
| | | 1e7 | 15 | 2 | 6.8e-9 | 1.0e-8 | silent |
| | | 1e9 | 1.5e3 | 2 | 1.8e-7 | 2.6e-7 | warned |
| | | 1e11 | 1.3e5 | - | - | - | refused |
| `transient_navier_stokes` (fixed and moving mesh) | none: its tests hold no traction case | - | - | - | - | - | - |
| `level_set` (two-phase) | none: `solve_two_phase_flow` takes no traction | - | - | - | - | - | - |
| `fsi` (steady and transient) | none: the coupled solvers take no traction | - | - | - | - | - | - |
| `buoyant_flow` (momentum parts) | not changed here | - | - | - | - | - | - |

**Gates.** Registered before the change; the tests are `tests/galerkin/test_flow_pressure_reference.py`, the channel and the 3D
direct case in the default run; `test_flow_pressure_reference_table.py`, slow, the other rows and H5. For a row with
L <= 1 the velocity and the pressure less p0 agree with the p0 = 0 solution to 1e-8 (H1); with 1 < L <= 100 there is
no warning and `rounding_level` equals L computed from the solver's own arrays, within max(1e-8, 1e-8 L) (H1'); with
100 < L <= 1e4 one `FlowRoundingWarning` states L, within the same bound (H2); above 1e4 a `ValueError` (H3). At rest
(H8: the channel with both tractions -p0 n at every p0, the 3D direct case at 0, 1e5 and 1e11 Pa) there is no error
and no warning, and max|u| <= 10 F / min diag(A) over the free rows.

| Check | Result |
|---|---|
| H1, H1', H2, H3 on every row of the table above with a traction case | met, but for `navier_stokes3d` with gmres (the row says why) |
| H8, the channel at rest, p0 from 0 to 1e11 Pa | met: max\|u\| 6.7e-12 at 1e3 Pa to 7.1e-4 at 1e11 Pa, each within 10 u_F (1.2e-9 to 0.12) |
| H8, the 3D direct case at rest at 0, 1e5 and 1e11 Pa | met |
| H5, hydrostatic pressure (report) | L 4.4e-4, normal, e_u 4.4e-14 (see above) |
| j1: p_ref = 0 (the old scale) | caught: H1 fails on the channel from 1e3 Pa (e_u 1.4e-6; 1.8e-2 at 1e7, 0.75 at 1e9 and 1e11) and in 3D at 1e11 (7.5e-5) |
| j2: the floor removed (F = 0) | caught: Newton stagnates (normalized residual 1.0e-9 on the channel, 1.3e-6 in 3D) where H3 wants a refusal; H8 fails |
| j3: the warning not raised | caught: H2, no warning at L = 1.1e3 |
| j4: \|load\| in place of \|l'\| in S_dyn | caught: H1 fails on the channel from 1e5 Pa (6.1e-3 at 1e7, 0.75 at 1e11) and in 3D at 1e11 |
| j5: the rest rule removed | caught: H8, the channel at rest is refused from 1e3 Pa (rounding_level 3e10), the 3D case at 1e5 and 1e11 |

**Existing cases (H6).** Every flow solve of the 73 test files of these solvers (537 tests, slow ones included;
1,236 solves) was recorded before and after this change (Haswell, one thread): the Newton steps of every solve (of
every time step), the residual evaluations and the velocity. 1,227 are unchanged; these 9 changed (tolerances
unchanged):

| Test | Before | After |
|---|---|---|
| `test_fsi_turek_hron_transient.py::test_cfd3_start_regression_values` (transient flow, 300 steps) | 1 Newton solve in steps 94, 95, 132, 133 and 134; 557 residual evaluations; drag 365.690697296 N/m | 2 in each; 562; the velocity moves by 1.9e-9, drag 365.690697294 N/m (the test's gate, 1e-6 relative to 365.690697296, holds) |
| `test_non_newtonian_newton.py::test_two_starts_reach_the_same_solution` and `test_non_newtonian_newtonian_identity.py::test_g1_stokes_bit_for_bit` (one law, region table) | the creeping Newtonian path evaluates no residual | one, for its `rounding_level`; the answer is the same bits |
| `test_flow_residual_scales_transient3d_gmres.py::test_s1_transient3d_gmres_does_not_depend_on_the_mass_unit` (1e-4, two solves; 1e-7), `test_transient_navier_stokes3d_gmres.py::test_t1_agreement_with_the_direct_solve` (K) and `test_navier_stokes3d_krylov.py::test_k1_gmres_matches_direct` | the same steps | the same steps; the velocity moves by 1.8e-11 to 2.2e-11 (transient) and 3.9e-12 (steady): the GMRES forcing follows the normalized residual |

One test fails before and after, on this machine, for a reason outside this change: the units scan needs JAX.

## Axisymmetric form

`coordinate_system="axisymmetric"` applies here as in [`galerkin.stokes`](stokes.md#axisymmetric-form). The
convective term needs only the weight `2 pi r`, because there is no swirl and so no centrifugal term. The
result is an `AxisymmetricNavierStokesResult`, with totals over the revolution plus `newton_residuals` and
`iteration_count`. Its validation is listed with the Stokes form.

## Limits

- Steady, laminar, incompressible, Newtonian, planar 2D. There is no time dependence, turbulence
  model, axisymmetric or 3D form, or free surface.
- No stabilization (SUPG/PSPG, backflow). Convergence at high Reynolds number may need continuation
  through `initial_velocity`. The solver does not track multiple or bifurcating solutions.
- Straight-sided triangles; NumPy only, no derivatives.
