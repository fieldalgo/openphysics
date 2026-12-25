# 2D transient Navier–Stokes flow (Taylor–Hood, BDF2)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_navier_stokes.md)

New here? Start with the guided example: [First flow in time: oil around a shaft that starts to turn](transient_navier_stokes_tutorial.md).

`galerkin.transient_navier_stokes` solves transient incompressible Navier–Stokes flow in 2D, per
metre of depth, in SI units. It uses the space discretization of
[`galerkin.navier_stokes`](navier_stokes.md): Taylor–Hood P2 velocity and P1 pressure, the
convective form, and the Stokes boundary conditions and pressure gauge.

```text
rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.transient_navier_stokes import solve_transient_navier_stokes
```

With `mesh_displacement` the mesh moves in time; see [Flow on a moving mesh](ale_navier_stokes.md).

As a document: [transient flow documents (`flow.transient_navier_stokes2d`)](../simcase/transient_flow.md).

## Inputs

| Argument | Meaning |
|---|---|
| `mass_density`, `dynamic_viscosity`, `element_order` | as in [`solve_navier_stokes`](navier_stokes.md) |
| `time` | `(S+1,)` instants in s: strictly increasing, uniformly spaced ([to rounding](transient_eddy_current.md#time-grid)), `S >= 1` |
| `initial_velocity` | a `(N + E, 2)` array at the P2 degrees of freedom (as the result's `velocity[0]`), or a callback `(x, y) -> (..., 2)` interpolated there. It is used as given, not projected onto discretely divergence-free fields. |
| `prescribed_velocity`, `traction`, `body_force_density` | as in [`solve_stokes`](stokes.md), but every callback takes `(x, y, t)`. Constants stay constant in time. |

## Results

`TransientNavierStokesResult` has these fields:

- `time` `(S+1,)`.
- `velocity` `(S+1, N+E, 2)`; `velocity[0]` is the initial velocity as used.
- `edges`.
- `pressure` `(S, N)`, where **`pressure[k]` is the pressure at `time[k+1]`**. No pressure is defined at
  `time[0]`, because only a velocity is given there.
- `wall_force_per_depth` `{tag: (S, 2)}` in N/m, for every `prescribed_velocity` tag: the force per metre of
  depth the fluid exerts on that part of the boundary at `time[k+1]`. It is minus the sum of the consistent
  reactions `M du/dt + A u + C(u) u + B^T p - f` at the velocity dofs on the tag's edges (the nodes and edge
  midpoints), as the 3D `wall_force`. A dof shared by two tags (a corner node) counts in both, so tags that meet at
  a corner do not add up to their union; prescribe the union as one tag to get its force. With
  `mesh_displacement` it is the same sum of the step's own system on the step's moved configuration, with the
  convecting velocity `u − w`.
- `volumetric_flow_rate_per_depth` `{tag: (S+1,)}` in m²/s, for every boundary edge tag of the mesh: the outward
  flux `∫ u · n ds` at every instant, `time[0]` included, integrated exactly for the P2 velocity; with
  `mesh_displacement`, on the mesh of that instant.
- `newton_residuals` `(S,)`: the final normalized residual of every step.
- `iteration_count`: the number of Newton solves over all steps.

## Solver

Time is integrated by BDF2, `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`, after one backward Euler
start step. The start step's local error is `O(dt²)`, so the global order stays 2.

Every step is solved by Newton's method with the exact Jacobian, which includes the mass term. The
start value is the extrapolation `2 u^n - u^{n-1}` (`u^0` for the first step). Only the velocity is
extrapolated; every Newton solve computes the pressure afresh. Every step takes at least one Newton
solve and stops at a normalized residual of `1e-10` [with a converged velocity](#convergence-of-the-velocity-in-a-step), with at most 10 solves; otherwise
`TransientNavierStokesConvergenceError` gives the `time_index` of the step and its residuals.

Because the initial velocity is not projected, the pressure of the first steps can carry an
initial layer.

The normalized residual divides momentum, continuity and the pressure gauge each by its own scale, so the stop
does not depend on the units ([Residual scales](navier_stokes.md#residual-scales-2026-12-22)).

### Convergence of the velocity in a step

The residual alone stopped some steps too early, as in [steady flow](navier_stokes.md#convergence-of-the-velocity): pushed through a long thin
channel, a step met `1e-10` with the velocity off by up to `4e-4` of the largest speed. A step now asks for its velocity too, by
the same rule. The speed it is held against is the largest of the step and of the two states it starts from, because a flow that turns
back is nearly still for a moment. Most steps need no further solve. If 10 solves leave the velocity uncertain by more than
`1e-4`, the step has not converged and the error says so.

The rule also ends an error of long steps under gravity. The weight is balanced by the pressure, but it is part of the scale of the
residual, so a slow flow could be far off and still meet `1e-10`. Measured after the rule was written, not registered: water in a
closed 10 mm box, from 1 µm/s, two steps of `1e8` s, with against without the weight. With a lid at 1 nm/s the velocities differed by
`1.6e-2` of the largest one, now by `7.8e-6`; at 0.01 nm/s by 160 %, now by `8.2e-4`. What is left has the size of the rule: `1e-8` of the
speed the step starts from, which is large against a flow that is `1e-5` of it.

| Check (registered 2026-12-23 before the measurements) | Criterion | Measured |
|---|---|---|
| 137 random runs from rest with a jump in the driving velocity: a bulk with a channel 1 to 100 long and `1e-3` to `1e-1` high, Re 0.1 to 32, 3 or 5 steps; 82 with this solver (2 on a moving mesh), 55 [two-phase](level_set.md) | the velocity at every time within `1e-7`, or ten times the rounding, of three more Newton solves in every step | 136: met; **one two-phase flow registered, not met**: `1.6e-7`, each step within `1e-8` but growing from step to step in a fast interface. The residual alone: 31 outside, up to `3.7e-4` |
| 4 runs in [3D](transient_navier_stokes3d.md), a duct | the same | met, also with the residual alone |
| 248 runs of the existing tests | none newly refused; changes over `1e-9` explained | 247 keep their bits; one, at the rounding of a weight, moves by `1e-6` of its speed: met |
| CPU time added to 20 steps on `32 × 32`: cavities at Re 1 and 100, a two-phase flow | at most 5 % | at most 1.0 %, no Newton solve more: met |

### Balance of the whole fluid in a step

The residual bounds every row of the equations. The momentum balance of the whole fluid adds the rows up, so a converged step can
leave it open by a few `1e-10` of its largest term. A step that leaves more than `1e-10` takes one Newton solve more, at most one, and
keeps it if it converged and closes the balance better. A run whose steps all close within `1e-10` is the same bit for bit as
without this rule. Criteria registered 2026-12-24, before the code (`tests/galerkin/test_flow_balance_stop.py` and C5 of the
[transient flow document type](../simcase/transient_flow.md)). [3D](transient_navier_stokes3d.md) steps follow the same rule; a moving
mesh (`galerkin.fsi`) does not. With `solver="gmres"` in a closed box the further solve may not close the balance better, and is
then dropped: in 2 of 42 random runs up to 8.4e-5 stayed open, while the velocity was that of the direct solver within 6e-12. A run
in which a step stays open says so once, with the largest share and the number of steps (`OpenBalanceWarning`).

## Validation

The cases, criteria and their risks were registered before results on 2026-12-07. The tests are
`tests/galerkin/test_transient_navier_stokes_solver.py`. The main case is the Taylor–Green vortex on
`[0, pi]²` (`rho = 1`, `nu = 0.1`, `T = 1`), with the exact time-dependent velocity on the whole
boundary.

| Case | Criterion | Measured |
|---|---|---|
| Spatial orders, `n = 8 ... 64` with `dt = T / round(8 (n/8)^(3/2))` (8, 23, 64, 181 steps), so that the `dt²` time error falls like `h³` | last orders velocity L2 `>= 2.8`, H1 `>= 1.8`, pressure L2 `>= 1.8` at `T` | 2.99 / 2.00 / 2.01 (errors at `n = 64`: `6.59e-6`, `7.27e-4`, `1.80e-4`) |
| Time orders on `n = 32`, `dt = T/8 ... T/128`, from the differences of successive halvings at `T` (the spatial error cancels) | last order `>= 1.8`, velocity and pressure | 2.05 (velocity), 2.00 (pressure); the errors against the exact solution level off at the spatial error, `5.24e-5` velocity L2 and `7.26e-4` pressure L2 (reported) |
| A steady cavity solution (Re 100) as the initial velocity, 10 steps | stays within `1e-9` | pass |
| Jacobian against a central difference; every step's residual | `1e-10` | pass |
| Impulsively started lid-driven cavity, Re 100, `16 × 16`, 20 steps of `0.05`, against stored values of an independent scikit-fem solve on the same mesh (computed blind; Newton to `1e-12` on both sides; `tests/galerkin/test_crosscheck_skfem_transient_navier_stokes.py`) | velocity and vertex pressure at `t = 1` within `max(1e-10, 10 ×` the two round-off floors`)` = `1e-10` | velocity `5.22e-14`, pressure `9.11e-15` |
| Refusals, Newton failure | named errors | pass |

The two boundary fields were registered before their code on 2026-12-22 (`tests/galerkin/test_transient_navier_stokes_boundary_fields.py`):

| Case | Criterion | Measured |
|---|---|---|
| `wall_force_per_depth` against the exact `-∮ σ n ds` of the Taylor–Green vortex per side at `T`, `n = 16 → 32` (`dt` as for the spatial orders) | order `>= 1.8` | 3.01 (errors `1.58e-4` → `1.96e-5`) |
| `volumetric_flow_rate_per_depth` against the exact flux per side, Taylor–Green, `n = 16 → 32` | order `>= 2.8` | 4.00 (errors `5.17e-7` → `3.23e-8`) |
| A steady velocity linear in `x`, `u = (a + b x, -b y)`, prescribed on every side (it is in the P2 space) | each side's flow rate equals its exact flux within `1e-12` of the largest | pass |
| The per-tag forces against the total reaction of all prescribed dofs, with the corner nodes each tag shares counted once | `1e-12` of the summed reaction magnitudes (the total itself is about `1e-15` by symmetry) | pass |
| Post hoc (2026-12-22, after the moving mesh joined the engine): `wall_force_per_depth` against `galerkin.fsi.fluid_boundary_force_history` on the same tags, a lid-driven box without body force, on a fixed and on a moving mesh | `1e-10` of the largest force | `1.2e-15` (fixed), `1.1e-15` (moving), of `0.44` N/m |

The spatial-order test takes about seven minutes on one core, almost all of it at `n = 64` with 181 steps. It is
defined only with `OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1`, and the main-only job `galerkin-order-gates`
runs it on every main push and on manual dispatch, inside the required `tests` check
([development guide](../../development.md)). Pull request CI does not run it; it runs the file's other tests.

## Limits

- Uniform time steps only: no variable-step BDF2 and no adaptive steps.
- No projection or splitting method, and no stabilization. Each step is a full coupled Newton
  solve.
- The initial velocity is not made discretely divergence-free.
- Every step is stored; there is no output interval.
- Straight-sided triangles; NumPy only, no derivatives.
