# Steady 2D fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi.md)

[Documentation home](../../README.md)

`galerkin.fsi` couples a steady incompressible flow with a large-deformation elastic solid in 2D, per metre of
depth. The solid is a plane-strain St. Venant–Kirchhoff material. This is the first stage of fluid–structure
interaction in galerkin: steady problems only, one conforming mesh with a fluid and a solid region, no document
type.

```python
from galerkin.fsi import solve_fsi_steady_2d, solve_st_venant_kirchhoff_2d, fluid_boundary_force, region_submesh
```

## Equations

- Fluid, on the deformed fluid domain: ρ (u·∇)u − ∇·(2μ ε(u)) + ∇p = 0, ∇·u = 0 (`galerkin.navier_stokes`).
- Solid, in its reference configuration (total Lagrangian): −Div P + b = 0 with P = F S,
  S = λ tr(E) I + 2μ_s E, E = ½(FᵀF − I), F = I + ∇u; plane strain; λ = Eν/((1 + ν)(1 − 2ν)),
  μ_s = E/(2(1 + ν)).
- Interface: the fluid velocity is zero (steady), the interface moves with the solid, and the traction of the fluid
  acts on the solid.

## Discretization and solution

- **Elements:** P2 displacement for the solid, Taylor–Hood P2/P1 for the fluid, straight-sided triangles of one mesh;
  the two regions share their interface nodes.
- **Solid:** Newton's method with the exact element tangent (complex-step differentiation of the element residual).
  The loads can be applied in increments; an increment that fails is halved.
- **Coupling:** a partitioned Dirichlet–Neumann iteration with Aitken relaxation.
  1. The interface displacement moves the fluid mesh. A Laplace problem extends it into the fluid region, with the
     element stiffness scaled by 1/area so that small cells near the interface move almost rigidly. Every other
     fluid boundary stays fixed.
  2. The flow is solved on the moved mesh, with no-slip on the interface.
  3. The fluid force on the interface is the discrete momentum residual at its degrees of freedom (consistent nodal
     forces). It is applied to the solid as nodal loads.
  4. The solid is solved, and the interface displacement is relaxed. The iteration stops when its change is at most
     `relative_tolerance` (1e-8) of its size.
- **Outflow:** a fluid boundary without data is stress free in the symmetric-gradient form,
  (−p I + 2μ ε(u)) n = 0, because the engine's viscous term is 2μ ε(u):ε(v).
- **Forces:** `fluid_boundary_force` integrates the same residual over boundary tags (for drag and lift).

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.mesh.Mesh` with the regions `fluid_region` and `solid_region` (default "fluid" and "solid") |
| `mass_density`, `dynamic_viscosity` | the fluid's constants > 0 |
| `prescribed_velocity` | `{tag: value}` for the fluid, as in `galerkin.navier_stokes`; the interface is no-slip |
| `youngs_modulus`, `poisson_ratio` | the solid's constants: E > 0, ν in (−1, 0.5) |
| `prescribed_displacement` | `{tag: (u_x, u_y) or callable}` for the solid (at least one tag) |
| `relative_tolerance`, `iteration_limit` | the coupling's stopping rule (1e-8, 50) |
| `mesh_stiffness` | "area" (1/area, the default) or "uniform" |

`solve_st_venant_kirchhoff_2d` takes the solid arguments plus `body_force_density` (N/m³ per reference volume),
`force_per_depth` (N/m at the P2 degrees of freedom), `initial_displacement` and `load_steps`. `region_submesh(mesh,
region)` extracts one region with its boundary tags and an "interface" tag.

## Results

`SteadyFsi2DResult` holds the flow on the deformed fluid mesh (a `NavierStokesResult`), the solid
(`StVenantKirchhoff2DResult`, with `evaluate(points)` at reference points), the maps from submesh to mesh nodes, the
interface force and the coupling history.

## Validation

The criteria were registered before the results. The references are the Turek–Hron benchmark (Turek and Hron,
LNCSE 53, Springer 2006) as published by its authors. The mesh family B1 < B2 < B3 meshes the channel 2.5 × 0.41
around the cylinder (radius 0.05 at (0.2, 0.2)) and the bar (0.35 × 0.02). B1 is a quality Delaunay mesh with 1867
triangles; B2 (7468) and B3 (29872) refine it uniformly, with the cylinder nodes on the circle. Fluid triangles with
all three vertices on a velocity boundary are split at their centroid.

Code verification (fast tests):

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| V1, manufactured displacement on the unit square (E = 1, ν = 0.3), n = 8, 16, 32 | L2 errors fall; order ≥ 2.7 | errors 5.70e-5, 7.17e-6, 8.93e-7; order 3.01 | met |
| V2, rigid rotation by 90° | stress ≤ 1e-12 E | 1.3e-14 E | met |
| V3, the CSM1 bar at 1e-4 of its load against linear plane strain | u_y(A) within 1e-3 | SVK / linear − 1 = −1.7e-9 | met |
| I, N2 | input refusals; two FSI1 runs on B1 bit-identical | as registered | met |

V1 applies its load in 8 increments. In a single increment at n = 16 the Newton iteration settles on another
discrete equilibrium (L2 error 1.84e-5 instead of 7.17e-6); this was found after registration.

FSI1 (ρ_s = ρ_f = 1000 kg/m³, ν_s = 0.4, μ_s = 0.5e6 Pa, ν_f = 1e-3 m²/s, mean inflow 0.2 m/s). Reference:
Turek, Hron, Razzaq, Wobker and Schäfer, LNCSE 73 (2010), Table 2, method 3 at its finest mesh: u_x(A) = 2.2705e-5,
u_y(A) = 8.2088e-4, drag 14.2943, lift 0.76375.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| F1, FSI1 on B3 | u_y within 3 %, u_x within 5 %, drag within 1.0 %, lift within 5 % | u_x 2.2695e-5 (−0.04 %), u_y 8.1641e-4 (−0.54 %), drag 14.2927 (−0.01 %), lift 0.76467 (+0.12 %) | met |
| G1, FSI1 on B1, B2, B3 | the errors of u_y and drag fall | u_y −1.21, −0.86, −0.54 %; drag −0.085, −0.031, −0.011 % | met |
| M1, FSI1 on B2 with stiffness 1 instead of 1/area | u_y and drag change ≤ 0.5 % | u_y +0.11 %, drag below 1e-4 % | met |
| N1, every coupled solve converges within 50 iterations | change ≤ 1e-8 | 11, 11 and 45 iterations | met |

On B3 the coupling reaches 1e-6 in 8 iterations but then falls slowly, near 1e-7, until iteration 45. The likely
cause is the tolerance of the fluid's Newton iteration, which bounds how well the interface force is known; this is
not verified.

The sub-benchmarks CFD1 and CFD2 (flow past the rigid bar) and CSM1 and CSM2 (the bar under gravity, no flow)
were also run on B1–B3 and compared with the published values of Turek and Hron (2006); all four met their
registered bounds on B3. Their reference values and errors are not printed here.

Fault injections on the final sources: linear strain in place of Green–Lagrange (caught by V1 and V2),
λ and μ exchanged (V1, V3), plane stress in place of plane strain (V1, V3), the fluid force with its sign reversed
(the coupling stops after 50 iterations without converging), the mesh left unmoved (FSI1 u_y +87 %), the viscous
traction left out of the force (FSI1 u_x 1.2e-6 against 2.27e-5) and gravity reversed (the CSM tip displacement
changes sign).

Tests: `tests/galerkin/test_fsi_solid.py` (V1–V3, I, N2) and the slow `tests/galerkin/test_fsi_turek_hron.py` (F1,
G1, M1, N1; about 13 min on one thread).

## Limits

- Steady problems only: there is no mesh velocity and no time stepping. The oscillating benchmarks FSI2 and FSI3,
  CSM3 and CFD3 are a later stage.
- The interface edges are straight in the fluid and P2 in the solid; their midpoints can differ by the curvature of
  the deformed interface over one edge.
- The coupling is partitioned; strongly added-mass-dominated problems (light solids in dense fluids) may converge
  slowly or not at all.
- St. Venant–Kirchhoff equilibria need not be unique at large strain, and a full load applied from rest can reach
  a different one; use `load_steps` there.
- FSI1's end displacement converges slowly: the u_y error is −1.21, −0.86 and −0.54 % on B1, B2 and B3, an observed
  order of about 0.5 to 0.7 per halving, not second order. A likely cause, not verified, is the re-entrant corners
  where the bar meets the cylinder and at the bar's end.
- The coupling on B3 needs 45 of its 50 iterations, with a plateau near 1e-7; a finer mesh may not converge within
  the default `iteration_limit`. A tighter fluid tolerance or a quasi-Newton coupling are possible later remedies.
- Each fluid and solid step factors its system directly, so the cost grows quickly with the mesh.
