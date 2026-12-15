# 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/navier_stokes3d.md)

`galerkin.navier_stokes3d` solves steady incompressible Navier–Stokes flow in 3D, in SI units, on
Taylor–Hood tetrahedra: quadratic (P2) velocity and linear (P1) pressure. It is
[`galerkin.stokes3d`](stokes3d.md) with the convective term, and its solver is that of the 2D
[`galerkin.navier_stokes`](navier_stokes.md).

```text
rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
result = solve_navier_stokes_3d(
    mesh, mass_density=1.0, dynamic_viscosity=1e-2,
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": (0.02, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
result.velocity, result.pressure, result.newton_residuals
```

A tetrahedron whose four vertices all lie on fully prescribed faces is refused, as in
[`solve_stokes_3d`](stokes3d.md); split such tetrahedra first (the tests use a centroid split).

## Inputs

`dynamic_viscosity`, `prescribed_velocity`, `traction`, `body_force_density` and `element_order` are
those of [`solve_stokes_3d`](stokes3d.md), with the same boundary handling, refusals and pressure gauge
(zero mean when every component is prescribed on the whole boundary). The remaining inputs:

| Argument | Meaning |
|---|---|
| `mass_density` | `rho` in kg/m³: a scalar `>= 0` or `{region: rho}`. `0` gives Stokes flow. |
| `initial_velocity` | `None`, which starts from the Stokes solution, or an `(N + E, 3)` array at the P2 nodes, like `NavierStokes3DResult.velocity`. An example is the solution at a lower Reynolds number. Values at prescribed components are replaced by the prescribed ones. |

`traction` is `sigma n`, which is the do-nothing condition of the convective form. There is no
backflow stabilization, so an outlet with inflow through it may not converge.

## Results

`NavierStokes3DResult` has the fields of `Stokes3DResult` (`velocity`, `edges`, `pressure`,
`volumetric_flow_rate`, `wall_shear_stress`, `viscous_dissipation`) and two more:

- `newton_residuals`: the normalized residuals after every nonlinear step, Picard steps first, then Newton.
- `iteration_count`: the number of those steps.

## Solver

The convective term is taken in the convective form `c(w; u, v) = int rho (w . grad) u . v`. The
collapsed 4×4×4 Gauss rule integrates it exactly (degree 5 on straight tetrahedra). The iteration is that
of the 2D solver:

1. Start from the Stokes solution, or from `initial_velocity`.
2. Take Picard (Oseen) steps `(A + C(u_k)) u_{k+1} + B^T p = f` until the relative velocity update is
   below `1e-2`, for at most 5 steps.
3. Take Newton steps with the exact Jacobian `A + C(u) + N(u)`, where `N(u)` has the entries
   `int rho N_a N_b du_i/dx_j`, until the normalized residual is at most `1e-10`, for at most 25 steps.

Every linear system is non-symmetric and is solved by sparse LU (COLAMD) with two refinement steps.
Systems above 300,000 unknowns are refused. If the step limit is reached, or the residual stagnates
(5 consecutive Newton steps each reducing it by less than 0.9), the solver raises
`galerkin.navier_stokes.NavierStokesConvergenceError`, whose `history` holds the residuals.

## Validation

The cases, criteria and measurement definitions were registered before any code or result on 2026-12-15.
The tests are `tests/galerkin/test_navier_stokes3d.py`, with the V1 orders in
`test_navier_stokes3d_orders_manufactured.py` and `test_navier_stokes3d_orders_beltrami.py`. Errors are relative (velocity L2, velocity H1
seminorm, pressure L2), measured with a collapsed 5×5×5 rule against the closed forms; orders are base-2
logarithms of successive ratios.

| Check | Case | Gate | Measured |
|---|---|---|---|
| V1 orders, n = 2, 4, 8 | M: the 3D Stokes manufactured flow plus `rho (u . grad) u` in the forcing, rho = 1 | last pair `>= 2.8 / 1.8 / 1.8` | 3.01 / 1.94 / 2.90 |
| | M, rho = 20 | same | 3.03 / 1.94 / 2.90 |
| | B: steady Beltrami flow (the Ethier–Steinman field at t = 0, a = pi/4, d = pi/2, on [-1, 1]³, `f = mu d² u`, `p = -rho |u|²/2`), rho = 1 | same | 3.03 / 2.00 / 2.24 |
| | B, rho = 10 (Re ≈ 50) | same | 3.62 / 2.53 / 2.20 |
| V2 Re → 0 | M n = 4, extruded plane Poiseuille, square duct n = 4, rho = 0 | velocity and pressure within `1e-12` of `solve_stokes_3d` | identical (0) |
| | M n = 2, rho = 1e-2, 1e-4, 1e-6 | reported: `max |u_NS - u_S| / rho` | 7.0906e-4 at all three |
| V3 Jacobian | M n = 2, rho = 20: the Stokes state and two random states, three directions | central difference against `J delta` within `1e-10` (the residual is quadratic, so the difference is exact) | 2.5e-16 |
| V3 quadratic convergence | M n = 4, rho = 20; B n = 4, rho = 10 | every pair with `r_k <= 1e-2`, `r_k+1 >= 1e-14` has `r_k+1 <= 100 r_k²`; at most 8 Newton steps | ratios 0.60; 14.6, 16.6 |
| V3 discrimination | M n = 4, rho = 20 without `N(u)` (Oseen steps) | the pair rule must break | ratios 2.4e3 to 2.2e8 |
| V4 independent tool | scikit-fem 12.0.2 stored values (same meshes, no body force or traction data): developing duct flow, Re 50 | velocity and pressure within `1e-10` of the stored field's max | 2.6e-15 / 2.7e-15 |
| | smooth-lid cavity, Re 100, zero-mean pressure | same | 1.1e-11 / 6.8e-12 |
| V5 exact flow | plane Poiseuille extruded (box 2 × 1 × 0.5, slip side walls), rho = 1, 100 | within `1e-10` of the peak velocity and pressure drop | 2.4e-15 / 5.6e-16 |
| | square duct, n = 4, 8, rho = 1, 100 | reported: flow rate against the series and 3D Stokes | n = 8: −3.6e-4 vs series; −3.2e-7 vs Stokes at rho = 100 |
| V6 identities | M n = 4, rho = 20 | weak divergence `<= 1e-12` | 1.0e-16 |
| | smooth-lid cavity (Re 100) | `v^T C(w) v = -1/2 int rho (div w) |v|²` for `v` zero on the boundary, within `1e-12` | 5.6e-18 |

The scikit-fem values (`tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py`) come from an independent
assembly with scikit-fem's own forms, Picard then Newton to a normalized residual of about 1e-16, stored before this
solver existed. Its author also wrote this solver, so the comparison is blind by order, not by person. The cavity
difference sits above the rounding floor (2.8e-15) because this solver stops at a residual of 1.7e-12, one Newton
step before the stored solve.

The tests also check the refusals (P1–P1, negative or text density, wrong `initial_velocity`, more than
300,000 unknowns, net flux through an enclosed boundary, locked tetrahedra), the convergence error with
its history, a restart from a converged velocity, and the read-only result.

The square duct is report-only: its discrete cross-section flow is not exactly unidirectional, so the
convective term is not zero. Its flow rate moves by 3.2e-7 relative at rho = 100 on n = 8.

## Rows CI does not run

The rows below are defined only when `OPENPHYSICS_NS3D_HEAVY=1` is set, and no CI job sets it. They were run
locally on 2026-12-15 (Linux, Python 3.12, one BLAS thread, each row in its own process).

| Row | Gate | Measured |
|---|---|---|
| V1 orders to n = 16, M rho = 1 | finest pair (8 → 16) `>= 2.8 / 1.8 / 1.8` | 3.03 / 1.98 / 2.92 |
| V1 orders to n = 16, M rho = 20 | same | 3.03 / 1.98 / 2.93 |
| V1 orders to n = 16, B rho = 1 | same | 3.00 / 2.00 / 2.09 |
| V1 orders to n = 16, B rho = 10 | same | 3.53 / 2.43 / 2.06 |
| V5 square duct, n = 8 | reported | as in the table above |

Size and time of the manufactured case at rho = 20 (4 nonlinear steps each):

| n | Unknowns | Wall time | Peak memory (RSS) |
|---|---|---|---|
| 4 | 2,984 | 2 s | 0.15 GiB |
| 8 | 16,908 | 33 s | 0.44 GiB |
| 12 | 51,280 | 6.2 min | 2.0 GiB |
| 16 | 115,700 | 49 min | 9.2 GiB |

At rho = 10 the Beltrami velocity orders stay above the nominal 3 and 2 through n = 16, so the convective
case is not yet in its asymptotic range at these meshes. The gates hold all the same.

The direct factorization sets the practical size: about 10 GiB at 116,000 unknowns. Beyond that, memory runs out
well before the 300,000-unknown limit.

## Limits

- Steady flow only; no turbulence model and no backflow stabilization at traction boundaries.
- Straight tetrahedra; the convective rule is exact only for affine elements.
- Direct sparse LU only: memory grows quickly with the mesh. Above 300,000 unknowns the solver refuses.
- Newton from the Stokes start can fail at high Reynolds number: continue in Reynolds number through
  `initial_velocity`.
