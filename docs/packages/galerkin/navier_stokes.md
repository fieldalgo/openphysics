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
`volumetric_flow_rate_per_depth`, `wall_shear_stress`, `viscous_dissipation_per_depth`) and two more:

- `newton_residuals`: the normalized residuals after every nonlinear step, Picard steps first, then Newton.
- `iteration_count`: the number of those steps.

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
