# Steady 2D fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi.md)

[Documentation home](../../README.md)

`galerkin.fsi` couples a steady incompressible flow with a large-deformation elastic solid in 2D, per metre of
depth. The solid is a plane-strain St. Venant–Kirchhoff material. The coupling is steady: one conforming mesh with a
fluid and a solid region, and no document type.

```python
from galerkin.fsi import solve_fsi_steady_2d, solve_st_venant_kirchhoff_2d, fluid_boundary_force, region_submesh
from galerkin.fsi import solve_st_venant_kirchhoff_dynamic_2d, fluid_boundary_force_history
```

The module also holds the solid's dynamics (`solve_st_venant_kirchhoff_dynamic_2d`, see
[Solid dynamics](#solid-dynamics)) and the force history of a transient flow (`fluid_boundary_force_history`, see
[the moving-mesh flow](ale_navier_stokes.md)). They are the pieces that transient fluid–structure interaction will
use; that coupling itself is a later stage.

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
  The loads can be applied in increments; an increment that fails is halved. The iteration stops at the larger of
  1e-10 of the load's norm and 16 eps times the norm of (λ + 2μ) ∫ |∇N| dA, the size at which the internal forces
  round at strains of order one. It stops at the second level only after a Newton step, so a load or a prescribed
  displacement below it still moves the solid. The strain is formed from the displacement gradient H = F − I as
  ½(H + Hᵀ + HᵀH), which keeps strains below eps.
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
| S (2026-12-23), a cantilever under its own weight, b L/E = 1e-7, 1e-5 and 1e-3, L from 1e-9 to 1e5 m | u/L equal within 1e-10 | 6.5e-12 | met |
| Z (2026-12-23, after an independent review), a steel cantilever under its own weight or with a moved end, in one and in three increments, at 1e-6 to 1e-24 of the load | not registered (written with the fix): u per load within 1e-6 of the answer at 1e-3 of the load; exactly zero with nothing applied | 8.8e-8; zero | met |

Before Z, a load below the rounding floor was accepted without a Newton step and the displacement came back as zero:
the self-weight of a steel cantilever of 3 µm or less, for example. The change from Z moves the results of the other
tests by at most 5.9e-12 relative and coupled FSI1 results by 1.4e-13. Single solid solves inside that coupling move
by up to 1.0e-10, the size of their stopping rule.

Before S, the floor of the Newton iteration was 1e-13 E times the area, a force instead of a force per depth. Parts of
1 mm and below did not converge at the two smaller loads, and parts of 1 km and above stopped early, up to 2.0e-6 off.
The FSI1 results below are the same with either floor to the digits given (u_y(A) on B3 changes by 7e-13 relative).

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

## Solid dynamics

`solve_st_venant_kirchhoff_dynamic_2d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
prescribed_displacement, body_force_density=None, initial_displacement=None, initial_velocity=None)` adds inertia
to the solid, ρ u'' − Div P = b, in the total Lagrangian form on P2 triangles.

- **Time integration.** Newmark's average-acceleration rule (β = 1/4, γ = 1/2) on a uniform `time` grid
  ([to rounding](transient_eddy_current.md#time-grid)). It is second order and adds no numerical
  damping, but it does not conserve energy exactly for a nonlinear material (check E1).
- **Newton per step.** The tangent is the stage-1 tangent plus 4/Δt² times the mass. Each step starts from
  u + Δt v. Starting from u + Δt v + Δt² a / 2 instead would be an explicit step, unstable for the stiff modes that a
  point load or a large step excites. A step stops at the larger of two levels:
  - 1e-10 of the largest force magnitude at a degree of freedom;
  - the rounding level of the residual, 1e3 eps times the magnitudes at which it rounds. These are the operands of
    the inertia term and (λ + 2μ) ∫ |∇N|, the scale at which a Green–Lagrange strain of order one rounds. A step
    stops at this level only after a Newton solve. Before 2026-12-23 it could stop without one, and a solid under a
    very small load (1e-6 of its weight for a 1 m steel cantilever) stayed at rest.
- **Prescribed displacements.** A callable `(X, Y, t)` is allowed. Its velocity and acceleration are taken by central
  differences of step Δt/100, so it is also evaluated up to Δt/50 before the first instant and after the last. Make it
  defined and constant before the first instant: a jump or an undefined value there gives a wrong start velocity
  and acceleration. A ramp with zero slope at the start then starts at rest, up to the stencil's error of about
  Δt/100 times its acceleration. `body_force_density` may also depend on t.
- **Result.** `StVenantKirchhoffDynamic2DResult` holds:
  - `time`;
  - `displacement` and `velocity` (S+1, N + E, 2);
  - `kinetic_energy` and `strain_energy` (S+1,), in J/m;
  - `newton_iterations` (S,);
  - `evaluate(points)`, which gives (S+1, M, 2) histories at reference points.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| E1, the Turek–Hron bar released from its static deflection under g = 2 and left free, B2, Δt = 0.005, 9.1 s (about 10 periods) | max over t of \|E(t) − E(0)\|/E(0) ≤ 1e-3 | 4.4e-5 | met |
| E2, a motion exact in space on the unit square (P2 holds it), Δt = 1/20, 1/40, 1/80 | errors fall; order ≥ 1.8 | 2.37e-3, 5.89e-4, 1.47e-4; order 2.01 | met |
| E3, the bar under 1e-4 of its gravity load, B2, Δt = 0.005, 10 s | period of u_y(A) within 0.5 % of the first linear eigenfrequency (the solid's tangent at u = 0 and its mass) | 1.0740 Hz against 1.0721 Hz (+0.17 %) | met |
| I | input refusals naming the argument | as registered | met |

**CSM3.** The bar alone was run on the solid parts of B1–B3: gravity g = 2 from rest in its undeformed state,
Δt = 0.005, 10 s. It was compared over the last full period of u_y(A) with the published values of Turek and Hron
(2006) for Δt = 0.005.

- On B3, the means and amplitudes of u_x(A) and u_y(A) met their bounds (2 % for u_y, 3 % for u_x).
- The frequency (bound 0.5 %) is **registered, not met**. Our frequency over the last period on B3 is 1.0911 Hz.
- Over the run's periods the period varies from 0.899 to 0.917 s. The start from rest excites higher modes besides
  the first, so a frequency taken from one period carries that spread. The same spread appears in the
  small-amplitude run of E3, whose motion is linear. The mean frequency over all periods of the B3 run is 1.0960 Hz
  (recorded, not judged).
- The published table's blocks of time steps are not labelled. The verdict uses the block read as Δt = 0.005. Read as
  either of the other two blocks, the frequency would meet its bound for one and miss it for the other; the other
  verdicts would not change.
- The reference values and our errors against them are kept with the study records, not printed here.

Fault injections on the final sources:
- Newmark γ = 0.6 (numerical damping): caught by E1 (drift 0.20) and by the CSM3 amplitude, 10 % low on B2.
- The density left out of one component of the mass: caught by E3 (21.5 Hz against 1.07 Hz), and the CSM3 run
  diverges.

## Limits

- `solve_st_venant_kirchhoff_2d` refuses a mesh with a separate part of which no edge is held: it could be anywhere. A part
  that meets the rest only at a point is held only by a load that pulls straight on that point; when the solve does not converge, the error names such a part.
  A load that pushes straight on the point is solved too, although that equilibrium is unstable: the part would topple. Nothing says so.
  The dynamic solver takes both; such a part then moves freely.
- The coupling is steady only. The solid has dynamics and the flow can run on a moving mesh
  ([moving-mesh flow](ale_navier_stokes.md)), but the transient coupling, with the oscillating benchmarks FSI2 and
  FSI3, is a later stage.
- Newmark's average-acceleration rule does not conserve energy exactly for St. Venant–Kirchhoff (E1 measures the
  drift). The dynamic solver has no line search and no step control.
- CSM3 on B3 runs at Δt = 0.005, 0.01 and 0.02. With Newton started from the explicit guess u + Δt v + Δt² a/2,
  an earlier version diverged at the two larger steps.
- A frequency taken from one period of a motion started from rest carries the spread of the higher modes (CSM3
  above).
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
