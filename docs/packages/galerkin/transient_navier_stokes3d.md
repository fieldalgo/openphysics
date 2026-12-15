# 3D transient Navier–Stokes flow (Taylor–Hood tetrahedra, BDF2)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_navier_stokes3d.md)

`galerkin.transient_navier_stokes3d` solves transient incompressible Navier–Stokes flow in 3D, in SI
units. Its space discretization is that of [`galerkin.navier_stokes3d`](navier_stokes3d.md):
Taylor–Hood tetrahedra (P2 velocity, P1 pressure), the convective form integrated exactly, and the
boundary conditions, pressure gauge and refusals of [`galerkin.stokes3d`](stokes3d.md). Its time
discretization is that of the 2D [`galerkin.transient_navier_stokes`](transient_navier_stokes.md).

```text
rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 8, 4, 2)
result = solve_transient_navier_stokes_3d(
    mesh, mass_density=1.0, dynamic_viscosity=1e-2, time=np.linspace(0.0, 2.0, 21),
    initial_velocity=lambda x: np.zeros((len(x), 3)),                    # start from rest
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": lambda x, t: np.tile([0.02*min(t, 1.0), 0.0, 0.0], (len(x), 1)),   # ramped pressure drop
              "x1": (0.0, 0.0, 0.0)})
result.velocity[-1], result.pressure[-1], result.wall_force["y0"][-1]
```

A tetrahedron whose four vertices all lie on fully prescribed faces is refused, as in
[`solve_stokes_3d`](stokes3d.md); split such tetrahedra first (the tests use a centroid split).

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `Mesh3D` (lifted to P2) or a `QuadraticMesh3D` |
| `mass_density`, `dynamic_viscosity`, `element_order` | as in [`solve_navier_stokes_3d`](navier_stokes3d.md) |
| `time` | `(S+1,)` instants in s: strictly increasing, uniformly spaced (to `1e-12` relative), `S >= 1` |
| `initial_velocity` | an `(N + E, 3)` array at the P2 nodes (as the result's `velocity[0]`), or a callback `points (n, 3) -> (n, 3)` evaluated there. It is used as given, not projected onto discretely divergence-free fields. |
| `prescribed_velocity`, `traction`, `body_force_density` | as in [`solve_stokes_3d`](stokes3d.md), but every callback takes `(points, t)`. Constants stay constant in time. The prescribed components must be the same at every instant; with velocity prescribed on the whole boundary, every instant must carry zero net flux. |

## Results

`TransientNavierStokes3DResult` has these fields:

- `time` `(S+1,)`.
- `velocity` `(S+1, N+E, 3)`; `velocity[0]` is the initial velocity as used.
- `edges`.
- `pressure` `(S, N)`, where **`pressure[k]` is the pressure at `time[k+1]`**. No pressure is defined at
  `time[0]`, because only a velocity is given there.
- `wall_force` `{tag: (S, 3)}` in N, for every `prescribed_velocity` tag: the force the fluid exerts on
  that part of the boundary at `time[k+1]`. It is minus the sum of the consistent reactions
  `M du/dt + A u + C(u) u + B^T p - f` at the tag's prescribed components. A node shared by two tags
  counts in both, so tags that share edges do not add up to their union; prescribe the union as one
  tag to get its force.
- `newton_residuals` `(S,)`: the final normalized residual of every step.
- `iteration_count`: the number of Newton solves over all steps.

Arrays are read-only.

## Solver

Time is integrated by BDF2, `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`, after one backward Euler
start step. Every step is solved by Newton's method with the exact Jacobian, which includes the mass
term, from the extrapolation `2 u^n - u^{n-1}` (`u^0` for the first step). Every step takes at least
one Newton solve and stops at a normalized residual of `1e-10`, with at most 10 solves; otherwise
`TransientNavierStokes3DConvergenceError` gives the `time_index` of the step and its residuals. Every
linear system is solved by sparse LU; systems above 300,000 unknowns are refused.

Cost, one thread: a linear solve takes about 0.35 s at 2,984 unknowns (`box_mesh` n = 4 on a cube) and
about 5.4 s at 16,908 unknowns (n = 8), and each step takes one to three solves.

## Validation

The cases, criteria and their risks were registered before results on 2026-12-15. The tests are
`tests/galerkin/test_transient_navier_stokes3d.py`, `test_transient_navier_stokes3d_time.py` and
`test_crosscheck_skfem_transient_navier_stokes3d.py`. The main case is the time-dependent Beltrami
flow of Ethier and Steinman (1994) on `[-1, 1]³` (`a = pi/4`, `d = pi/2`, `rho = 10`, `mu = 1`,
`T = 1`, no body force): `u = U(x) exp(-nu d² t)` and `p = -rho |U|²/2 exp(-2 nu d² t)`, with the
exact velocity on five faces and the exact traction on `z = 1`.

| Case | Criterion | Measured |
|---|---|---|
| Spatial orders, `n = 2, 4, 8`, `dt = T / round(4 (n/2)^(3/2))` (4, 11, 32 steps) | pair `4 → 8`: velocity L2 `>= 2.8`, H1 `>= 1.8`, pressure L2 `>= 1.8` | `4 → 8`: 3.72 / 2.49 / 2.20 (`2 → 4`, reported: 2.54 / 1.80 / 1.85; errors at `n = 8`: `1.5e-3`, `2.1e-2`, `1.4e-2`) |
| Time orders on `n = 4`, `dt = T/4 ... T/64`, from the differences of successive halvings at `T` | last order `>= 1.8`, velocity and pressure | 2.10 (velocity), 1.96 (pressure) |
| A steady 3D Navier–Stokes solution as the initial velocity, 10 steps | stays within `1e-9` | `1.6e-10` velocity, `1.9e-10` pressure |
| `rho = 0`: every instant against [`solve_stokes_3d`](stokes3d.md) | `1e-12` | 0 |
| A step's Jacobian against a central difference; every step's residual | `1e-10` | `3.4e-16`; pass |
| Weak divergence of every step | `1e-12` | `1.2e-16` |
| Wall force on the five prescribed faces against the exact `-∫ σ n` | pair `4 → 8` order `>= 1.8` | `4 → 8`: 3.49 (`2 → 4`, reported: 2.15; error at `n = 8`: `9.8e-4`) |
| Impulsively started smooth-lid cavity, Re 100, unit cube `n = 4`, 20 steps of `0.05`, against an independent scikit-fem solve | velocity and vertex pressure at `t = 1` within `1e-10` | registered, not met: `4.3e-4` / `1.0e-3` against the first independent run, which under-integrated the convection term; post hoc, against the same tool's rerun with an exact rule: `4.0e-14` / `3.8e-14` |
| Refusals, Newton failure | named errors | pass |

The spatial orders on the pair `4 → 8` and the wall-force order took 264 s on one core (2026-12-15).
They are defined only with `OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES=1`; pull request CI does not run
them, and the main-only job `galerkin-order-gates` ([development guide](../../development.md)) does.

Two quantities were registered as reported only and are not measured yet: the kinetic-energy decay of
the Beltrami case against the exact `exp(-2 nu d² t)`, and a size table of time and peak memory per
step for `n = 2, 4, 8` (only the per-solve times under Solver are given).

The registered 3D Taylor–Green decay check is not applicable: the 3D Taylor–Green vortex is not an
exact solution of the Navier–Stokes equations; the time-dependent Beltrami flow above checks the
decay of an exact 3D solution instead.

## Limits

- Uniform time steps only: no variable-step BDF2 and no adaptive steps.
- No projection or splitting method, and no stabilization; each step is a full coupled Newton solve.
- Direct sparse LU only: about 5 s per solve at 17,000 unknowns on one core, so long runs on fine
  meshes are slow. Above 300,000 unknowns the solver refuses. An iterative solve is not offered yet.
- The initial velocity is not made discretely divergence-free, so the first steps' pressure can carry
  an initial layer.
- Every step is stored; there is no output interval.
