# 2D transient Navier–Stokes flow (Taylor–Hood, BDF2)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_navier_stokes.md)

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
- `rounding_level`: the factor by which rounding at the absolute pressure level limited the stop at the accepted iterate (dimensionless, [pressure reference](navier_stokes.md#pressure-reference-2026-12-23)); the largest over the steps.

## Solver

Time is integrated by BDF2, `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`, after one backward Euler
start step. The start step's local error is `O(dt²)`, so the global order stays 2.

Every step is solved by Newton's method with the exact Jacobian, which includes the mass term. The
start value is the extrapolation `2 u^n - u^{n-1}` (`u^0` for the first step). Only the velocity is
extrapolated; every Newton solve computes the pressure afresh. Every step takes at least one Newton
solve and stops at a normalized residual of `1e-10`, with at most 10 solves; otherwise
`TransientNavierStokesConvergenceError` gives the `time_index` of the step and its residuals.

Because the initial velocity is not projected, the pressure of the first steps can carry an
initial layer.

The normalized residual divides momentum, continuity and the pressure gauge each by its own scale, so the stop
does not depend on the units ([Residual scales](navier_stokes.md#residual-scales-2026-12-22)).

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

The spatial-order test takes about an hour on one core, almost all of it at `n = 64` with 181 steps. It is
defined only with `OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1`, and the main-only job `galerkin-order-gates`
runs it on every main push and on manual dispatch, inside the required `tests` check
([development guide](../../development.md)). Pull request CI does not run it; it runs the file's other tests.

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
| `transient_navier_stokes` (fixed and moving mesh) | none: its tests hold no traction case | - | - | - | - | - | - |

The gates, the injections and the comparison of the existing cases are in [the full section](navier_stokes.md#pressure-reference-2026-12-23).

## Limits

- Uniform time steps only: no variable-step BDF2 and no adaptive steps.
- No projection or splitting method, and no stabilization. Each step is a full coupled Newton
  solve.
- The initial velocity is not made discretely divergence-free.
- Every step is stored; there is no output interval.
- Straight-sided triangles; NumPy only, no derivatives.
