# 2D RANS with the Spalart–Allmaras model

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rans.md)

[Documentation home](../../README.md)

`galerkin.rans.solve_rans_spalart_allmaras_2d` solves the steady, incompressible Reynolds-averaged Navier–Stokes
equations in 2D, per metre of depth. The eddy viscosity comes from the Spalart–Allmaras one-equation model. This is
the first stage of turbulence modelling in galerkin: one model, planar, steady, fully turbulent, with no document
type.

```python
from galerkin.rans import solve_rans_spalart_allmaras_2d, wall_distance
```

## Equations

For the velocity u, the pressure p and the Spalart–Allmaras working variable ν̃, with ν = μ/ρ:

- momentum: ρ (u·∇)u − ∇·(2 (μ + μ_t) ε(u)) + ∇p = f;
- continuity: ∇·u = 0;
- model: u·∇ν̃ = P − D + (1/σ) [∇·((ν + ν̃ f_n) ∇ν̃) + c_b2 |∇ν̃|²] + s.

μ_t = ρ ν̃ f_v1 for ν̃ ≥ 0 and 0 otherwise. The model is the standard one of Spalart and Allmaras (*La Recherche
Aérospatiale* 1, 1994), without the trip and f_t2 terms ("noft2"). It is combined with the negative-ν̃ branch and the
S̃ limiting of Allmaras, Johnson and Spalart (ICCFD7-1902, 2012) ("SA-neg").

- ν̃ ≥ 0:
  - χ = ν̃/ν, f_v1 = χ³/(χ³ + c_v1³), f_v2 = 1 − χ/(1 + χ f_v1), S = |ω|, S̄ = ν̃ f_v2/(κ² d²);
  - S̃ = S + S̄ when S̄ ≥ −c_v2 S, otherwise S + S (c_v2² S + c_v3 S̄)/((c_v3 − 2 c_v2) S − S̄);
  - P = c_b1 S̃ ν̃, D = c_w1 f_w (ν̃/d)²;
  - r = min(ν̃/(S̃ κ² d²), 10), g = r + c_w2 (r⁶ − r), f_w = g [(1 + c_w3⁶)/(g⁶ + c_w3⁶)]^(1/6);
  - f_n = 1.
- ν̃ < 0: P = c_b1 (1 − c_t3) S ν̃, D = −c_w1 (ν̃/d)², f_n = (c_n1 + χ³)/(c_n1 − χ³).
- Constants (`galerkin.rans.CONSTANTS`):
  - c_b1 = 0.1355, σ = 2/3, c_b2 = 0.622, κ = 0.41;
  - c_w1 = c_b1/κ² + (1 + c_b2)/σ, c_w2 = 0.3, c_w3 = 2, c_v1 = 7.1;
  - c_v2 = 0.7, c_v3 = 0.9, c_t3 = 1.2, c_n1 = 16.

d is the wall distance: the exact Euclidean distance to the union of the wall edges, which are straight segments.
`wall_distance(mesh, wall_tags, points)` evaluates it.

## Discretization and solution

- **Elements:** Taylor–Hood on straight-sided triangles: P2 velocity, P1 pressure, and P2 ν̃. Element integrals use
  the 12-point degree-6 rule.
- **Stabilization:** SUPG on the momentum and ν̃ equations. The strong residuals include the P2 second derivatives,
  so the method is consistent. With h_u the element length along u and h_min the smallest altitude:
  - momentum: τ_m = [(2|u|/h_u)² + (4 ν_eff/h_min²)²]^(−1/2);
  - ν̃ equation: τ_s = [(2|u|/h_u)² + (4 ν_s/h_min²)² + s²]^(−1/2), with s = |∂(D − P)/∂ν̃| the reaction rate of the
    source.
- **Nonlinear solution:** Newton's method on the coupled system with pseudo-transient continuation.
  - The element Jacobians are the exact derivatives of the element residuals, by complex-step differentiation.
  - A local pseudo time step adds the mass of the velocity and ν̃ equations. It is the CFL number over the sum of the
    element's rates: |u|/h, ν_eff/h_min², the velocity gradient and the production.
  - The CFL number follows switched evolution relaxation on the residual norm. A step that raises the norm more than
    tenfold is undone with a smaller CFL number.
  - Without `initial_velocity`, the start is the Stokes flow with the boundary velocities.
- **Stopping:** when the normalized residual of the flow and of the ν̃ equations is at most 1e-8. Otherwise
  `RansConvergenceError` is raised; its `history` holds the residual of every step.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.mesh.Mesh` in metres |
| `mass_density`, `dynamic_viscosity` | constants > 0 |
| `wall_tags` | `boundary_edges` tags: no-slip, ν̃ = 0, and the source of the wall distance |
| `prescribed_velocity` | `{tag: value}`: a 2-vector, a callable `(x, y) -> (..., 2)`, or a pair whose `None` component is free (a symmetry line) |
| `prescribed_spalart_allmaras_working_variable` | `{tag: value or callable}`, ≥ 0 (for example 3ν at an inflow) |
| `body_force_density`, `spalart_allmaras_source` | verification sources |
| `wall_distance` | a callable replacing the computed distance (verification) |
| `initial_velocity`, `initial_spalart_allmaras_working_variable` | the starting state (constant or callable) |
| `characteristic_velocity` | U_ref for the skin-friction coefficient |
| `max_steps` | at most this many pseudo-time steps (default 400) |

Other boundaries are natural: the do-nothing traction and zero ν̃ flux.

## Results

`RansSpalartAllmarasResult`:

- at the P2 degrees of freedom: `velocity`, `spalart_allmaras_working_variable`, `eddy_viscosity` (Pa s) and
  `wall_distance`;
- `pressure` at the nodes;
- per wall tag at the edge midpoints (`wall_points`): `wall_shear_stress` (the shear the fluid exerts on the wall,
  along the edge as listed) and `skin_friction_coefficient`;
- `residual_history` and `iteration_count`.

`evaluate(points)` interpolates velocity, pressure and ν̃ at points.

## Validation

The criteria were registered before the results. The stabilization was changed once, before any judged flat-plate
run (amendment 1): the registered τ used h = sqrt(2 area) in the viscous bound of both equations and no reaction term.
With it the flat plate did not converge on any mesh: the velocity next to the wall oscillated between −12 and 15 and
ν̃ grew to ±5e2 and beyond. The amended τ is the one given in [Discretization and solution](#discretization-and-solution).
The verification rows were run with both forms and both are listed; the verdicts use the amended form.

Manufactured solutions on the unit square (ν = 0.01, ρ = 1, d = y + 0.1 given as `wall_distance`; meshes n = 8, 16,
32; L2 orders on the last pair):

| Check | Registered | Registered τ (first run) | Amended τ | Verdict |
|---|---|---|---|---|
| V1a, ν̃ = ν (19 + cos πx sin(πy + 0.3)) > 0, limiter and cap of r inactive | u, v, ν̃ ≥ 2.7; p ≥ 1.8; errors fall | u 2.59, v 2.59, ν̃ 3.11, p 2.55 | u 2.96, v 3.02, ν̃ 3.37, p 2.65 | met (amended τ); registered τ: u, v not met |
| V1b, ν̃ = ν (1.5 − 3 sin πx sin πy), changes sign inside | u, v, ν̃ ≥ 1.8; p ≥ 1.5 | u 2.80, v 2.57, ν̃ 2.90, p 3.99 | u 2.90, v 2.63, ν̃ 3.06, p 4.36 | met |
| V2, wall distance to an L-shaped wall and an inclined wall | the exact distance to 2e-13 | — (τ-independent) | equal to 2e-13 | met |
| N2, two runs of V1a at n = 16 | bit-identical | — | bit-identical | met |
| I, input refusals (unknown or no wall tag, ν̃ < 0 on a boundary, ρ or μ ≤ 0, text quantities, negative or non-finite distance) | refused with the argument named | — | refused | met |

Fault injections, each caught by the fast tests: c_b1 = 0.1 and κ = 0.40 (the constants and V1a/V1b); f_v1 omitted
from μ_t, the c_b2 term dropped and μ_t left out of the momentum equation (V1a and V1b); f_n = 1 on the negative
branch (V1b); the wall distance measured to the wall nodes instead of the segments (V2). SUPG without its viscous
part, an inconsistent stabilization, is caught by V1a (orders u 1.50, v 1.60, ν̃ 1.97, p 1.75).

Tests: `tests/galerkin/test_rans_spalart_allmaras.py` and `tests/galerkin/test_rans_spalart_allmaras_negative.py`.

## Limits

- First stage: planar, steady, incompressible, fully turbulent (no trip, no transition), and SA-noft2 only. There is
  no wall function, no compressibility and no rotation or curvature correction, and no simcase document type.
- Each Newton step factors the coupled system directly, so the cost grows quickly with the mesh.
