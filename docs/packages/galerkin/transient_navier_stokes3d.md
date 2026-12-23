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

As a document: [transient flow documents (`flow.transient_navier_stokes3d`)](../simcase/transient_flow.md).

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `Mesh3D` (lifted to P2) or a `QuadraticMesh3D` |
| `mass_density`, `dynamic_viscosity`, `element_order` | as in [`solve_navier_stokes_3d`](navier_stokes3d.md) |
| `time` | `(S+1,)` instants in s: strictly increasing, uniformly spaced ([to rounding](transient_eddy_current.md#time-grid)), `S >= 1` |
| `initial_velocity` | an `(N + E, 3)` array at the P2 nodes (as the result's `velocity[0]`), or a callback `points (n, 3) -> (n, 3)` evaluated there. It is used as given, not projected onto discretely divergence-free fields. |
| `prescribed_velocity`, `traction`, `body_force_density` | as in [`solve_stokes_3d`](stokes3d.md), but every callback takes `(points, t)`. Constants stay constant in time. The prescribed components must be the same at every instant; with velocity prescribed on the whole boundary, every instant must carry zero net flux ([what counts as zero](stokes.md#inputs)). |
| `solver` | `"direct"` (the default): sparse LU, up to 300,000 unknowns. `"gmres"`: block-preconditioned GMRES, up to 470,799 unknowns; needs the optional PyAMG extra (`pip install "galerkin[amg]"`), otherwise `AMGUnavailableError`. |
| `schur_complement` | With `"gmres"` only: `"lsc"` (the default when `None`) or `"pressure_mass"`. Refused with `"direct"`. |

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
- `volumetric_flow_rate` `{tag: (S+1,)}` in m³/s, for every face tag of the mesh: the outward flux
  `∫ u · n dA` at every instant, `time[0]` included. Measured (registered 2026-12-22,
  `tests/galerkin/test_transient_navier_stokes_boundary_fields.py`): against the exact Beltrami fluxes of the
  faces, order 4.01 on `4 → 8` (errors `3.10e-4` → `1.92e-5`; gate `>= 2.8`), and exact within `1e-12` for a
  velocity linear in `x`, `u = (a + b x, -b y/2, -b z/2)`.
- `newton_residuals` `(S,)`: the final normalized residual of every step.
- `iteration_count`: the number of Newton solves over all steps.
- `rounding_level`: the factor by which rounding at the absolute pressure level limited the stop at the accepted iterate (dimensionless, [pressure reference](navier_stokes.md#pressure-reference-2026-12-23)); the largest over the steps.

Arrays are read-only.

## Solver

Time is integrated by BDF2, `rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)`, after one backward Euler
start step. Every step is solved by Newton's method with the exact Jacobian, which includes the mass
term, from the extrapolation `2 u^n - u^{n-1}` (`u^0` for the first step). Every step takes at least
one Newton solve and stops at a normalized residual of `1e-10`, with at most 10 solves; otherwise
`TransientNavierStokes3DConvergenceError` gives the `time_index` of the step and its residuals. Every
linear system is solved by sparse LU; systems above 300,000 unknowns are refused.

With `solver="gmres"` the time and Newton scheme and the stopping rule are unchanged. Each Newton system
`[[F, B^T], [B, 0]]`, `F = c rho M + A + C(u) + N(u)` with the mass term, is solved by the right-preconditioned
GMRES of [`solve_navier_stokes_3d(solver="gmres")`](navier_stokes3d.md#iterative-solver-gmres): one
smoothed-aggregation V-cycle on the whole velocity block and a block upper-triangular preconditioner with the
`"lsc"` or `"pressure_mass"` Schur complement. Each solve is for the Newton correction from the current iterate
(velocity and pressure; for a step's first solve, the start velocity with the previous step's pressure, zero before
the first step) and stops at the relative residual `max(1e-12, min(1e-4, 1e-2 r))` of that correction system, where
`r` is the normalized residual of the iterate (inexact Newton). A solve that does not reach it in 1,000 iterations
raises `TransientNavierStokes3DConvergenceError` for that step. Its advice names `solver="direct"`. When some
tetrahedron's longest edge is more than 4 times its shortest, it states the stretched cells instead of suggesting a
smaller time step. The result agrees with the direct solve's to about
`1e-9` of the pressure scale or better (see Validation). Systems above 470,799 unknowns, the largest size measured within
13 GiB and one hour, are refused.

Cost, one thread: a linear solve takes about 0.35 s at 2,984 unknowns (`box_mesh` n = 4 on a cube) and
about 5.4 s at 16,908 unknowns (n = 8), and each step takes one to three solves.

The normalized residual divides momentum, continuity and the pressure gauge each by its own scale, so the stop
does not depend on the units ([Residual scales](navier_stokes.md#residual-scales-2026-12-22)).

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

### Iterative solver (GMRES)

`solver="gmres"` was registered before its code (T1–T5). Linux container, 4 vCPUs, 15 GiB, one BLAS thread, a fresh
process per measured run. Probes before the registration chose the method and are not counted. Cases: the Beltrami
flow TB above, and a channel start-up K (2 × 1 × 0.5, no-slip on y, slip on z, rho = 1, mu = 0.1, the plane
Poiseuille tractions of G = 1 from rest, steps of 0.05).

| Check | Gate | First form (2026-12-19) | Correction form (2026-12-20) |
|---|---|---|---|
| T1 against the direct solve: TB n = 4 (8 steps of T/8), TB n = 8 (4 steps of T/16), K n = 4 (6 steps) | every step `<= 1e-10`; velocity, pressure and wall-force max differences at every instant `<= 1e-8` of their scales | velocity `<= 1.1e-9`, wall force `<= 1.8e-9`; pressure K `5.6e-10`, **registered, not met** on TB: `1.2e-8` (n = 4), `1.7e-8` (n = 8) | residuals `<= 5.2e-11`; velocity `<= 7.7e-10`; wall force `<= 8.3e-10`; pressure `1.0e-11` (TB n = 4), `1.1e-9` (TB n = 8), `7.3e-12` (K): **met** |
| T2 time orders, TB n = 4, `dt = T/4 ... T/64` | last order `>= 1.8`; within 0.01 of the direct solve's | 2.10 / 1.96, within `3.5e-5` | 2.10 / 1.96, within `1.1e-4`: met |
| T3a iteration growth, `dt = T/(2n)`, first 3 steps, mean GMRES iterations per solve | `it(16)/it(8) <= 1.5` | 29.2 / 34.6 / 42.8: 1.24 | 26.4 / 31.7 / 43.5: 1.37, met |
| T3b `dt ∝ h²` (T/32, T/128, T/512), 3 steps | `it(16)/it(8) <= 1.3` | 21.6 / 24.9 / 24.4: 0.98 | 20.0 / 23.5 / 20.8: 0.88, met |
| T4 size: K at n = 26, 470,799 unknowns, 3 steps | peak `<= 13 GiB`, wall `<= 3,600 s`, every step converged | 2,116 s, 9.28 GiB, 10 Newton solves: met | 1,331 s, 9.29 GiB, 7 Newton solves, 110 GMRES iterations per solve on average: met |
| T5 identity Schur complement, TB n = 8, 2 steps of T/16 | `>= 3` times the LSC iterations | stalls at a cap of 3 times the LSC mean | stalls at the default cap of 1,000 (LSC: 32 per solve): met |
| Newton solves of the GMRES path, T1 cases | at most the direct count plus one per step | 25 against 18 (TB n = 4) | 18 / 8 / 14, equal to the direct counts: met |

- **Why the first form missed T1, and the fix (registered 2026-12-20 before the change).** Each Newton system was
  solved for the whole new iterate from a zero start, with the tolerance relative to the full right side. Near
  convergence the allowed linear error was far larger than the Newton correction and sat in the least well determined
  (pressure) directions. The direct path is not exact either (its final residuals reach about `7e-12`), but against a
  direct solve converged to `1e-13` it differs by `3.6e-11` (TB n = 4) and `4.2e-10` (n = 8), so the `1e-8` gate is
  sound. Solving for the correction makes the tolerance relative to the current residual: against that reference the
  GMRES path now differs by `3.9e-11` and `1.4e-9`. The registered effect gate asked for at least 100 times less than
  before; it is 322 times on n = 4 and **12 times on n = 8 (registered, not met)**, within the registered 10 times the
  direct path's own difference on both. The test now asserts the registered `1e-8`.
- The tests are in `tests/galerkin/test_transient_navier_stokes3d_gmres.py` and `test_transient_navier_stokes3d_gmres_n8.py` (T1, T5, the Schur option and the
  refusals); T2–T4 are study runs.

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
| `transient_navier_stokes3d` | Beltrami TB, n = 2, 4 steps, traction on z1 | 0 | 2.3e-4 | 3 | 0 | 0 | normal |
| | | 1e3 | 1.6e-3 | 3 | 3.0e-14 | 2.1e-14 | normal |
| | | 1e5 | 0.15 | 3 | 3.1e-12 | 1.6e-12 | normal |
| | | 1e7 | 15 | 2 | 6.8e-9 | 1.0e-8 | silent |
| | | 1e9 | 1.5e3 | 2 | 1.8e-7 | 2.6e-7 | warned |
| | | 1e11 | 1.3e5 | - | - | - | refused |

The gates, the injections and the comparison of the existing cases are in [the full section](navier_stokes.md#pressure-reference-2026-12-23).

## Limits

- Uniform time steps only: no variable-step BDF2 and no adaptive steps.
- No projection or splitting method, and no stabilization; each step is a full coupled Newton solve.
- Direct sparse LU: about 5 s per solve at 17,000 unknowns on one core, so long runs on fine meshes are
  slow; above 300,000 unknowns it refuses. `solver="gmres"` reaches 470,799 unknowns; its memory grows
  about linearly (2.3 GiB at 115,700 unknowns, 9.3 GiB at 470,799), so about 1 million unknowns would need about
  20 GiB, which was not attempted.
- The initial velocity is not made discretely divergence-free, so the first steps' pressure can carry
  an initial layer.
- Every step is stored; there is no output interval.
