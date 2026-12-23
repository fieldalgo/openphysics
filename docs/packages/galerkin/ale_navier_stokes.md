# 2D Navier–Stokes flow on a moving mesh (arbitrary Lagrangian–Eulerian)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/ale_navier_stokes.md)

[`solve_transient_navier_stokes`](transient_navier_stokes.md) takes a `mesh_displacement` keyword. It moves
the mesh in time and solves the flow in the arbitrary Lagrangian–Eulerian (ALE) form. Without the keyword
the solver is the fixed-mesh one, unchanged. A moving mesh is what a flow next to a deforming body needs;
the transient [fluid–structure coupling](fsi.md#transient-coupling) steps it together with the solid.

```text
rho (du/dt|_mesh + ((u - w) . grad) u) - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.transient_navier_stokes import solve_transient_navier_stokes
from galerkin.fsi import fluid_boundary_force_history
```

## Inputs

| Argument | Meaning |
|---|---|
| `mesh_displacement` | `None` (a fixed mesh, the default) or the displacement of the mesh nodes from `mesh.nodes` in m: a `(S+1, N, 2)` array, or a callback `(X, Y, t) -> (..., 2)` of the reference node coordinates. Node k sits at `X_k + d_k(t)`; the P2 midpoints stay on the straight edges. |

The other arguments are those of [`solve_transient_navier_stokes`](transient_navier_stokes.md). Boundary values,
loads and a callable initial velocity are evaluated on the moved mesh, at the positions of their instant. A
displacement that inverts or collapses a triangle at any instant raises `ValueError` and names the triangle and
the time index.

## Results

`TransientNavierStokesResult` gains two fields, `None` on a fixed mesh:

| Field | Meaning |
|---|---|
| `node_coordinates` | `(S+1, N, 2)` m, the node positions at every instant |
| `mesh_velocity` | `(S+1, N, 2)` m/s, the mesh velocity the scheme used at every instant (zero at `time[0]`) |

Velocity and pressure live on the mesh of their instant.

`fluid_boundary_force_history(result, tags, *, mass_density, dynamic_viscosity)` returns the `(S, 2)` forces in
N/m that the fluid exerts on boundary `tags` at `time[1:]`. Each force comes from the discrete momentum residual of
its step, tested with w = e on the tags' degrees of freedom: the steady terms on that step's mesh, with the
convecting velocity u − w, plus the scheme's inertia. This is the method of the steady
[`fluid_boundary_force`](fsi.md), extended to time steps. It works on fixed and moving meshes alike. The residual has no
body-force term, so for a flow driven by `body_force_density` the forces leave out the body force's share.

## Solver

The form is non-conservative: the time derivative is that of the nodal values, which move with the mesh, so
du/dt|_mesh = ∂u/∂t + (w · grad) u.

- Time steps: backward Euler for the first step, then BDF2 of the nodal values. The mass matrix is that of the new
  configuration.
- The mesh velocity is the same difference of the node positions:
  - `w^1 = (x^1 - x^0) / dt`;
  - `w^{n+1} = (3 x^{n+1} - 4 x^n + x^{n-1}) / (2 dt)`.
- So w is consistent with the positions. BDF2 then reproduces the area change of every triangle exactly when the
  motion is linear in time (the geometric conservation law, check A1).
- Every matrix is assembled on the configuration of the new time level.
- Newton's method per step converges with the same settings as the fixed-mesh solver.

## Validation

The checks were registered before any product code. Their bounds are fixed: they are not adjusted to the results.

The mesh moves by `d = amplitude · g(t) · (b(X, Y), sin(2πX) sin(πY))`, with `b = sin(πX) sin(πY)(1 + X/2)` on the
unit square, or scaled to the box. It is zero on the boundary. Its gradient has rank 2, so every element's area
changes nonlinearly. A motion along one fixed direction would change the areas linearly and pass A1 trivially.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| A1(a), area identity (3 \|K\|^{n+1} − 4 \|K\|^n + \|K\|^{n−1})/(2 dt) = ∫ div w on the BDF2 steps, motion linear in time (8 × 8, dt = 1/20) | ≤ 1e-12 max\|K\| per second | 4.2e-16 (the backward-Euler first step: 3.2e-5, recorded) | met |
| A1(b), the same residual for g = sin(2πt), dt = 1/20, 1/40, 1/80 | order ≥ 1.8 | 4.14e-4, 1.04e-4, 2.56e-5; order 2.02 | met |
| A2, uniform flow (1, 0.5) on a moving 2 × 1 channel mesh, 20 steps | velocity and pressure range ≤ 1e-10 | 2.4e-15 and 2.9e-14 | met |
| A3, a flow exact in space (u quadratic and divergence free, p linear) on a moving mesh, dt = 1/10, 1/20, 1/40 | errors fall; order ≥ 1.8 | 2.05e-2, 4.03e-3, 7.79e-4; order 2.37 | met |
| N2, two moving-mesh runs; the fixed-mesh solver's own tests | bit-identical; unchanged | as registered | met |

A2 cannot see the mesh velocity: for a uniform flow `(u - w) · grad u = 0` whatever w is. It checks that the time
derivative and its mass matrices fit together. A3 is the check of the mesh velocity and the configuration.

In A3 every integrand is a polynomial of degree at most 5 on a straight-sided triangle, and the engine's 6 × 6
Gauss–Duffy rule is exact to degree 10. The discrete solution in space is then the exact one, and A3 measures the
time error alone.

**Input refusals (I).** The following are refused with messages that name the argument (met): a
`mesh_displacement` of the wrong shape, a non-finite one, a motion that inverts a triangle (the triangle and the
time index are named), and text. The registered refusal of a motion that moves a node of a prescribed-velocity
boundary "without a matching boundary velocity" is **registered, not met**. It is not implemented: a mesh may slide
along a no-slip wall, so the mesh and fluid velocities may legitimately differ there. A correct rule would compare
the normal components only, and is left for the coupling stage.

Fault injections on the final sources:
- Mesh velocity by first-order differences: caught by A1(b), order 1.00. A3 does not catch it: its order is 1.81.
- Mesh velocity set to zero while the mesh moves: A3 fails, since its errors do not fall. Its error at the finest Δt is
  27 times the correct one, below the 100 times registered as the size test, so it is recorded as not caught by that
  test.
- Matrices assembled on the old configuration: caught by A3, order 0.98 and 28 times the error.
- The conservative time derivative without its div w term: caught by A2 (velocity error 0.23).
- Backward Euler in place of BDF2: caught by A3 (order 0.96), and CFD3 on B1 sheds no vortices by 8 s.

**CFD3.** This is the Turek–Hron flow past the rigid body at mean inflow 2 m/s (Re 200), started with the smooth
inflow ramp of Turek et al. (2010, eq. (11)). It was run on the fixed meshes B1 and B2 of the
[FSI1 study](fsi.md#validation): Δt = 0.005, to 12 s. The forces come from `fluid_boundary_force_history`.

- Drag and lift are measured over the last full lift period. The 8 s window was not yet developed (the lift amplitude
  still changed between periods), so the registered 12 s window was used.
- Compared with the published values of Turek and Hron (2006) at Δt = 0.005, B2 met all five registered bounds:
  drag mean, drag amplitude, lift amplitude, frequency, and lift mean relative to the lift amplitude. B3 was not
  evaluated (cost).
- The errors in drag mean and lift amplitude fall from B1 to B2.
- On B1, halving Δt to 0.0025 after the developed state changes the drag mean and the lift amplitude by less than 1 %.
- Our values on B2 (12 s): drag 439.26 ± 5.53 N/m, lift −10.33 ± 436.49 N/m, frequency 4.414 Hz.
- The reference values and our errors against them are kept with the study records, not printed here.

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

- The non-conservative form preserves a uniform flow by construction. Mass and momentum are conserved on a moving
  mesh only to the accuracy of the time steps.
- The P2 midpoints follow the straight edges. A moving curved boundary is represented by straight-sided triangles.
- The flow is the non-conservative ALE form. Whether a deforming mesh costs it kinetic energy beyond the time error
  is not established. An earlier version of this page said it does not conserve ½∫ρ|u|² div w and that this was
  part of the transient coupling's energy defect. That was withdrawn on 2026-12-22: the fluid's own balance in that
  coupling does not show such a term ([transient coupling](fsi.md#transient-coupling)).
