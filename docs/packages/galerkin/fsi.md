# 2D fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi.md)

[Documentation home](../../README.md)

`galerkin.fsi` couples an incompressible flow with a large-deformation elastic solid in 2D, per metre of depth. The
solid is a plane-strain St. Venant–Kirchhoff material. The coupling is steady (`solve_fsi_steady_2d`) or transient
(`solve_transient_fsi_2d`, see [Transient coupling](#transient-coupling)), on one conforming mesh with a fluid and a
solid region. As a document: [fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`)](../simcase/fsi2d.md).

```python
from galerkin.fsi import solve_fsi_steady_2d, solve_st_venant_kirchhoff_2d, fluid_boundary_force, region_submesh
from galerkin.fsi import solve_st_venant_kirchhoff_dynamic_2d, fluid_boundary_force_history, solve_transient_fsi_2d
```

The module also holds the solid's dynamics (`solve_st_venant_kirchhoff_dynamic_2d`, see
[Solid dynamics](#solid-dynamics)) and the force history of a transient flow (`fluid_boundary_force_history`, see
[the moving-mesh flow](ale_navier_stokes.md)). The transient coupling steps both of them.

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
- **Solid:** Newton's method with the exact element tangent in closed form.
  The loads can be applied in increments; an increment that fails is halved.
  The iteration stops at the larger of 1e-10 of the load's norm and 16 eps times the norm of (λ + 2μ) ∫ |∇N| dA, the size at which the internal forces
  round at strains of order one. It stops at the second level only after a Newton step, so a load or a prescribed
  displacement below it still moves the solid. The strain is formed from the displacement gradient H = F − I as
  ½(H + Hᵀ + HᵀH), which keeps strains below eps.
- **Coupling:** a partitioned Dirichlet–Neumann iteration with Aitken relaxation.
  1. The interface displacement moves the fluid mesh. A Laplace problem extends it into the fluid region, with the
     element stiffness scaled by 1/area so that small cells near the interface move almost rigidly. Every other
     fluid boundary stays fixed.
  2. The flow is solved on the moved mesh, with no-slip on the interface.
  3. The fluid force on the interface is the discrete momentum residual at its degrees of freedom (consistent nodal
     forces). It is applied to the solid as nodal loads. At an interface node that also lies on another fluid
     boundary (an end of the interface) the residual is the reaction of the whole boundary around the node, so that
     boundary's share is taken out: on a boundary with a prescribed velocity, the integral of its discrete traction
     σ_h n = (−p_h I + μ(∇u_h + ∇u_hᵀ)) n against the node's P2 basis function over its edges; on a boundary without
     data, zero (its traction). At the other interface nodes the load is the residual unchanged. An earlier version
     handed the whole residual to the solid: where the solid let an end node move, the neighbouring wall's or
     inflow's reaction loaded it too (gate A below).
  4. The solid is solved, and the interface displacement is relaxed. The iteration stops when its change is at most
     `relative_tolerance` (1e-8) of its size.
- **Outflow:** a fluid boundary without data is stress free in the symmetric-gradient form,
  (−p I + 2μ ε(u)) n = 0, because the engine's viscous term is 2μ ε(u):ε(v).
- **Forces:** `fluid_boundary_force` integrates the same residual over boundary tags (for drag and lift). Given the
  flow's own `prescribed_velocity` and `traction` as keywords (the interface of a coupled flow as a tag with the
  value (0, 0)), it takes the other faces' share out at the nodes the tags share with them, as the coupling does for
  its interface force: F = −Σ(R − N − B), with N the consistent load of a traction face not in the tags and B the
  integral of σ_h n φ over the prescribed-velocity faces not in the tags. Without them it sums the residual as
  before, bit for bit, and the residual at a shared node then holds the neighbouring face's reaction as well (on the
  plug channel of `tests/galerkin/test_fsi_edges.py`, F_x 7 N/m on the plug's top against the exact 6 N/m).

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.mesh.Mesh` with the regions `fluid_region` and `solid_region` (default "fluid" and "solid") |
| `mass_density`, `dynamic_viscosity` | the fluid's constants > 0 |
| `prescribed_velocity` | `{tag: value}` for the fluid, as in `galerkin.navier_stokes`; the interface is no-slip, set by the coupling, and an entry named "interface" is refused |
| `youngs_modulus`, `poisson_ratio` | the solid's constants: E > 0, ν in (−1, 0.5) |
| `prescribed_displacement` | `{tag: (u_x, u_y) or callable}` for the solid (at least one tag) |
| `relative_tolerance`, `iteration_limit` | the coupling's stopping rule (1e-8, 50) |
| `mesh_stiffness` | "area" (1/area, the default) or "uniform" |

`solve_st_venant_kirchhoff_2d` takes the solid arguments plus `body_force_density` (N/m³ per reference volume),
`force_per_depth` (N/m at the P2 degrees of freedom), `initial_displacement` and `load_steps`. `region_submesh(mesh,
region)` extracts one region with its boundary tags and an "interface" tag. The tag name "interface" is reserved: a
mesh that already has a boundary tag of that name is refused, where an earlier version overwrote it.
Both solvers take a mesh of exactly two regions; triangles of any other region are refused by name.
A fluid or solid iteration that fails in the steady solver raises `FsiConvergenceError` (fluid) with the coupling
iteration and the fluid's error chained, or `SolidConvergenceError` (solid).
Both refuse a fluid whose every boundary tag carries a prescribed velocity: with the solid closing the rest, the
pressure level would be set by a gauge alone. Leave one boundary without data (stress free).

## Results

`SteadyFsi2DResult` holds the flow on the deformed fluid mesh (a `NavierStokesResult`), the solid
(`StVenantKirchhoff2DResult`, with `evaluate(points)` at reference points), the maps from submesh to mesh nodes, the
interface force and the coupling history. It also holds `interface_work_ratio` (near 0 where the
loads on a solid's two sides almost cancel), `solid_recovery_share`, `fluid_recovery_share` and
`fluid_inertia_ratio`: how much the strain of the solid and of the flow jumps between cells, and how far inertia outweighs
viscosity. `solve_fsi_steady_2d` warns from them (`FsiMeshWarning`, with `part` "solid" or "fluid") when the mesh looks too
coarse. [The mesh check](../simcase/fsi2d.md#the-mesh-check) gives the limits, what they caught and what they missed.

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
| A, a plug: a solid plug (1, 2) × (−1, 0) in the floor of a channel (0, 3) × (0, 1) with the exact Poiseuille flow (inflow and outflow prescribed, μ = 1, mean 1 m/s), its top (the interface) flush with the floor so that its end nodes lie on the floor, its sides free | the interface force of the steady coupling and of a transient step for the exact flow equals the consistent load of the exact traction (6μ, −p(x)) at every interface degree of freedom within 1e-10 of the largest | 2.6e-15 (steady), 1.2e-15 (transient step) (before the fix: nodal error 0.25; the plug took 1.17 times its shear load and 1.33 times its \|pressure\| load at 2 cells per metre, 1.08 and 1.17 at 4, 1.06 and 1.11 at 6) | met |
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

Tests: `tests/galerkin/test_fsi_solid.py` (V1–V3, I, N2), `tests/galerkin/test_fsi_edges.py` (A; 2 s) and the slow `tests/galerkin/test_fsi_turek_hron.py` (F1,
G1, M1, N1; about 13 min on one thread).

## Solid dynamics

`solve_st_venant_kirchhoff_dynamic_2d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
prescribed_displacement, body_force_density=None, initial_displacement=None, initial_velocity=None,
spectral_radius=None)` adds inertia
to the solid, ρ u'' − Div P = b, in the total Lagrangian form on P2 triangles.

- **Time integration.** Newmark's average-acceleration rule (β = 1/4, γ = 1/2) on a uniform `time` grid
  ([to rounding](transient_eddy_current.md#time-grid)). It is second order and adds no numerical
  damping, but it does not conserve energy exactly for a nonlinear material (check E1).
- **Newton per step.** The tangent is the stage-1 tangent plus 4/Δt² times the mass. Each step starts from
  u + Δt v. Starting from u + Δt v + Δt² a / 2 instead would be an explicit step, unstable for the stiff modes that a
  point load or a large step excites. A step stops at the larger of two levels:
  - 1e-10 of the largest force magnitude at a degree of freedom;
  - the rounding level of the residual, 1e3 eps times the magnitudes at which it rounds. These are the operands of
    the inertia term and (λ + 2μ) ∫ |∇N|, the scale at which a Green–Lagrange strain of order one rounds.
  The rounding level applies only after one Newton update. A load whose residual at the start guess is already below it
  is still solved; an earlier version accepted the start guess there, and a light load left the solid at rest.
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

### Generalized-α

`spectral_radius=None` (the default) is the Newmark step above. A number ρ∞ ∈ [0, 1] selects generalized-α
(Chung and Hulbert 1993):
- α_m = (2ρ∞ − 1)/(ρ∞ + 1), α_f = ρ∞/(ρ∞ + 1), γ = ½ − α_m + α_f and β = ¼(1 − α_m + α_f)².
- Each step solves M a_(n+1−α_m) + f_int(u_(n+1−α_f)) = (1 − α_f) f^(n+1) + α_f fⁿ. The Newton tangent is
  (1 − α_f) K + (1 − α_m)/(βΔt²) M, with the same stopping rule.
- Prescribed degrees of freedom enter the inertia term with their acceleration at t_(n+1−α_f).
- It is second order. A mode with ωΔt → ∞ is multiplied by about −ρ∞ per step, so the step-to-step oscillation
  that a wrong start acceleration or a stiff mode leaves behind is damped.
- ρ∞ = 1 damps nothing. It is not the same arithmetic as `None`: the internal forces are taken at the mid level.
- The transient coupling takes the same argument. The fluid's force there is mixed between the two levels like any
  external force.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| D0, `spectral_radius=None` | the arrays without the argument, bit for bit | equal | met |
| D1, E2 at Δt = 1/20, 1/40, 1/80 | order ≥ 1.8 at ρ∞ = 1, 0.8, 0.5, 0 | 2.006, 2.006, 2.002, 1.860 | met |
| D2, the highest mode of a clamped bar (linear amplitude), started from rest with a wrong acceleration, ωΔt = 1000 | over 20 steps, consecutive ratios of the modal acceleration within ±0.03 of −ρ∞ at ρ∞ = 0.8 and 0.5 | from −2.24 to 1.00 (ρ∞ = 0.8) and from −1.25 to 1.00 (ρ∞ = 0.5) | **not met** |

D2 misses because generalized-α places all three roots of a stiff mode near −ρ∞. At ωΔt = 1000 they are
−0.808 ± 0.014i and −0.785 for ρ∞ = 0.8. The start's components along them nearly cancel, so the consecutive ratios
of the scheme's own exact recurrence range from −2.24 to 1.00 over these 20 steps, the same as measured.
- The solid's modal acceleration follows that exact recurrence to 1.4e-5 (ρ∞ = 0.8) and 2.4e-6 (ρ∞ = 0.5).
- The spectral radius of the exact recurrence at this ωΔt is 0.808 and 0.508, within the band.
- Newmark's ratio stays at −1.000 to −0.9997, with no damping.
- At ωΔt = 20 the exact spectral radius is 0.89 (ρ∞ = 0.8) and 0.61 (ρ∞ = 0.5): far from ρ∞, through the finite
  ωΔt alone. The solid follows the recurrence there to 4e-9.

Post hoc check, in place of the band: the solid follows the exact recurrence to 1e-4 at ρ∞ = 0.8 and 0.5 and
ωΔt = 1000 and 20, and the exact spectral radius at ωΔt = 1000 is within ±0.03 of ρ∞. **Met.**
- What a user means by damping, the decay of the mode per step over 50 steps (not asserted): 0.838 at ρ∞ = 0.8 and
  ωΔt = 1000, equal to the exact recurrence's; Newmark 0.9996.
- At ρ∞ = 0.5 the mode reaches the solid's stopping level, about 3e-6 of its start, within 50 steps. From there the
  measured decay stalls (0.77 against the exact 0.54), and over 200 steps it stalls for both ρ∞.

## Transient coupling

`solve_transient_fsi_2d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus,
poisson_ratio, solid_mass_density, prescribed_displacement, time, body_force_density=None, initial_velocity=None,
initial_displacement=None, initial_solid_velocity=None, fluid_region="fluid", solid_region="solid",
coupling="iqn-ils", relative_tolerance=1e-6, iteration_limit=100, reuse_steps=8, mesh_stiffness="area",
restarts=2, spectral_radius=None, consistent_start=False)` advances the fluid and the solid together on a uniform `time` grid.

**Fields.**
- The fluid is the moving-mesh flow of [the ALE page](ale_navier_stokes.md): the non-conservative form,
  backward Euler in the first step and BDF2 after, with matrices assembled on the new mesh.
- The solid is the Newmark step of [Solid dynamics](#solid-dynamics).
- Both keep their history between steps.

**Coupling.** Each time step is a partitioned Dirichlet–Neumann iteration on the displacement d of the interface
nodes:
1. The fluid mesh follows d by the Laplace extension of the steady coupling (`mesh_stiffness`).
2. The fluid's velocity on the interface is the mesh velocity there, the scheme's difference of the interface
   positions. Interface nodes that do not move get exactly zero.
3. The fluid's force on the interface is its step residual, including the scheme's inertia. It loads the solid. At
   an end node of the interface on a boundary with a prescribed velocity, that boundary's share, the integral of
   its discrete traction on the new mesh, is taken out as in the steady coupling, so the reaction that holds a
   moving wall or inflow node does not go to the solid; the inertia, a volume term, stays with the interface. On the
   plate cavity the force at the plate's two end nodes on the left wall is then within 0.4–0.5 % of minus the integral
   of the interface traction there (the residual's volume terms; the residual alone was 51 % off), and the force over
   the other interface nodes equals the flow's own wall force to 1e-11 (`tests/galerkin/test_fsi_transient_inputs.py`).
4. The solid's new interface displacement closes the loop.

The prediction is d + Δt v in the first step and d + Δt(3vⁿ − vⁿ⁻¹)/2 after, from the solid's velocity.

**`coupling`.**
- `"iqn-ils"` (default) is interface quasi-Newton with an inverse least-squares Jacobian.
  - Columns are kept from the last `reuse_steps` steps, at most as many as interface unknowns, newest first.
  - A column whose R diagonal is below 1e-3 of the largest is dropped, oldest first.
  - Relaxation 0.1 is used where there are no columns.
- `"aitken"` is Aitken relaxation from 0.5 in every step.

A step stops when the change of d is at most `relative_tolerance` of its size.

**Restarts.** An attempt restarts the step from the prediction, with no columns and relaxation 0.1, when either:
- the interface residual grows more than tenfold between two iterates;
- a fluid or solid trial fails: a Newton failure, or a moved fluid mesh that inverts a triangle.

At most `restarts` restarts are made per step. `coupling_restarts` gives the count of every step. When nothing
restarts, the result is the same, bit for bit, as with `restarts=0`.

**Errors.** `FsiConvergenceError` names the step, the time, the cause, the last change and the restarts when:
- an attempt takes more than `iteration_limit` iterations;
- a failure remains after the last restart;
- a trial fails at the prediction itself.

The fluid's or the solid's own error is chained to it; neither escapes on its own.

**Refusals.** A fluid region whose boundary tags all carry a prescribed velocity is refused. With the deforming
solid closing the rest, an incompressible fluid there has no solution when the interface moves. Leave one boundary
without data (stress free).

**Start.**
- The fluid starts from `initial_velocity` on the mesh that the initial interface displacement gives.
- By default (`consistent_start=False`) the solid's initial acceleration is in equilibrium with its own loads
  only, with no fluid force at the first instant (see [Limits](#limits)).
- `consistent_start=True` solves the coupled accelerations at the first instant instead.
  - The fluid's acceleration problem on the start mesh: ρM a_f + Bᵀp = load − (A + C(u₀ − w₀))u₀, B a_f = 0,
    with a_f equal to the solid's acceleration on the interface and to the rate of the prescribed velocity
    elsewhere.
  - The solid's acceleration is in balance with its loads and that fluid force.
  - It is iterated by IQN-ILS on the interface acceleration, to `relative_tolerance`.
  - With generalized-α, the start's fluid force also enters the first step's mixed forces.
  - From rest it gives zero, like the default.
  - It needs the interface at rest at the first instant. On a mesh moving at time[0], the fluid's start acceleration
    satisfies B a_f = −(dB/dt) u₀, a term that is not formed. A nonzero `initial_solid_velocity` on the interface is
    refused (ValueError).

**Recommended settings for time-dependent runs.** Pass `consistent_start=True` and `spectral_radius=0.8`. The
defaults stay `False` and `None`, so that earlier results are reproduced bit for bit. In the validation cases below,
S and M are met only with both settings:
- S (FSI1 started from rest, 60 steps of Δt 0.5 s): the end state is within 1e-4 of the steady coupling (u_x −2.2e-7,
  u_y +5.9e-7, drag 6.7e-10, lift −2.8e-6, relative). With Newmark's rule (the default) the bar does not settle.
- M (added-mass ratio about 100, Δt 0.004): the frequency is within 0.43 % of the closed form, at 7.5 coupling
  iterations a step. With the default start the coupling fails.

**Result.** `TransientFsi2DResult` holds:
- `flow`: a transient flow result with the node coordinates and mesh velocity of every instant;
- `solid`: a `StVenantKirchhoffDynamic2DResult`;
- the node maps of both regions;
- `coupling_iterations`, `coupling_histories` and `coupling_restarts` per step;
- per instant, per metre of depth: `fluid_kinetic_energy` (J/m), `viscous_dissipation` (W/m),
  `outflow_kinetic_flux` (W/m, ∫ ½ρ|u|² (u − w)·n over the boundaries without a prescribed velocity, w the mesh
  velocity), `inflow_kinetic_flux` (W/m, the same over the boundaries with a prescribed velocity: negative where the
  flow enters), the interface powers on both sides, `interface_power_solid` and
  `interface_power_fluid` (W/m), and `load_power` (W/m), the power of the given loads (below);
- `energy_excess`, the largest energy excess of the run (below).

### The energy check

After every step a run computes the excess

  (E(t) + ∫ 2μ ε:ε + ∫ outflow and inflow kinetic flux − ∫ `load_power` − E(0)) / max(E(0), ∫|`load_power`|),

E the solid's kinetic and strain and the fluid's kinetic energy, all per metre of depth, the integrals by the
trapezoid rule. `load_power` is the reaction of the fluid where a velocity is prescribed (the step's momentum
residual with its inertia, over every fluid degree of freedom but the interface's) times that velocity, plus the
solid's body force and the reactions of its prescribed displacements times its velocity. The kinetic energy the flow
carries through a boundary with a prescribed velocity is not in it, so the balance adds `inflow_kinetic_flux`.
Against E(0) the run warns
(`EnergyBalanceWarning`, "W-FSI-ENERGY") at the first step where the excess passes 1e-2; against the loads' work (a
run driven from rest) when it has stayed above 2e-2 for 5 steps in a row. The check, its rules and its constants
are those of the [3D engine](fsi3d_transient.md#the-energy-check); `galerkin.fsi.EnergyBalanceWarning` is the same
class. The warning names the likely cause for the options in use:

- **A consistent start from a shape that is not in the solid's discrete equilibrium** (a shape written by a
  formula). The start force, the fluid's inertia on the start's unresolved stiff modes, works in the solid's first
  trapezoid step, and the fluid's first step (backward Euler) does not return it. On a plate 1 m long and 0.1 m
  thick (6 × 1 cells, ρ_s 10, E 1e4) under a fluid layer 0.5 m high, held at both ends, from
  w = 1e-4 sin²(πx), Δt 0.02: E(1)/E(0) is 1.529 (Newmark) and 1.524 (ρ∞ 0.8); the start force's part is 1.002 of
  the jump. It shrinks about as Δt² (0.153 at Δt 0.01, 0.041 at 0.005) and grows with refinement (1.85 on 12 cells,
  2.00 on 24). From the plate's discrete static shape it is 1.000 with every option.
- **The generalized-α first step overshoots** on the modes it does not resolve, by about ωΔt in velocity: the
  solid alone from the same formula shape gains 1.04 in its first step and at most 1.12 (ρ∞ 0.8; 2.87 at
  ρ∞ 0.5), and the dry 2D solid started in one eigenmode matches the scheme's one-degree-of-freedom closed form
  to 6e-8 (E(1)/E(0) 1.456 at ωΔt 70, ρ∞ 0.8). This also comes with the default start.
- **Later in a run, the untied transfer's midpoint work.** Two cases need opposite remedies, and the warning tells
  them apart by the transfer's share, ∫(P_s − P_f) over the reference energy, against that share 5 steps before. At
  1.1 times or more the transfer's mode grows below a critical time step, and the text names a larger step. At 0.95
  times or less in a driven run the work does not grow: it is the step's own error at a coarse step, and the text
  names half the step. In between it names neither and says to compare two runs with different steps. See
  [Limits](#limits). The bounds 1.1 and 0.95 were chosen after the runs (post hoc), from two runs and the share's
  series of one more; that run is counted among the 14 it was judged on. A case is named only when the share raises
  the excess and is at least half of it (`TRANSFER_FLOOR` 0.5, also chosen after the runs: the warned runs whose case
  was right had 0.80 to 7.2 of their excess, a 3D inflow plate at a coarse step −0.001, where the trend alone named
  a larger step); otherwise the text names no direction.

In a steady through-flow over a plate that hardly moves (E 1e9, largest displacement 1.4e-9 m; inflow
0.3 sin(π(y − 0.1)/0.5), μ 0.01, 4 s), the balance closes over the second half: the loads' work equals the
dissipation plus the net kinetic flux (outflow and inflow) to −6.5e-4 of it, the same at Δt 0.05 and 0.025.

The remedies the warning names were checked on every warned run of the plate: a start from the discrete static shape
(the excess at most 5.6e-4) and, for the overshoot alone, Newmark (`spectral_radius=None`, 2e-5). Two changes of the
fluid's first step were tried and only move the gain, they do not remove it: a trapezoid first step (the gain moves to
the first BDF2 step, 2.54 times) and BDF2 from a ghost level (3.0 times). The warned runs' readouts are off with them:
the end amplitude of the plate's mid-span by +24 % and its frequency by −1.9 % at Δt 0.02 against Δt 0.005. So the
recommended settings (`consistent_start=True`, `spectral_radius=0.8`) need a start in discrete equilibrium: from
rest, or a static shape of this discretization (`solve_st_venant_kirchhoff_2d` on the same mesh and loads).

The check can say nothing in a driven run's first 5 steps, and in a long driven run a gain that is large for the
solid but below 2 % of all the work done passes in silence. **A driven run can warn in the first steps of its inflow's rise
although it is accurate.** The reference there, the loads' work so far, is still near zero, and the excess a ratio of
two small numbers; it can stay above 2e-2 for 5 steps however fine the time step. Measured on a heavy plate (E 1e4,
ρ_s 100) under an inflow of 0.01 m/s ramped over 0.04 s: at Δt 0.000625 and 0.0003125 the run warns at step 5
(t 3.1 and 1.6 ms, excess 0.068 and 0.092 there) and stays within 1 % of the converged deflection to its end, where
the excess is 0.001–0.002; a smooth (cosine) ramp of 0.08 s warns at steps 8 and 7 and is within 0.03 %. The warning
names the step it fired at: if that step lies in the rise and the excess later in the run, computed from the
result's arrays by the formula above, is small, the warning came from the start (`energy_excess` is the largest
value over the run, so it keeps the early one). Counting the 5 steps only
after the excess had once come down was tried and did not separate these runs from ones that need the warning (a
smooth ramp comes down at step 2 and rises again), so the rule is unchanged. A failing step's `FsiConvergenceError` adds the balance
reached before it. No number of a run changes with the check: the arrays of the plate cavity E (both starts) and of
the block channel M are the same bit for bit as before it; M, whose energy grows, warns (excess 0.061).

### Validation

The cases are in `tests/galerkin/fsi_transient_cases.py`:
- **E/T:** a plate (0.4 × 0.05, ρ_s = 10, E = 2e3, ν = 0.3) clamped in a unit cavity of fluid (ρ = 1, μ = 0.01),
  open on its right side. It is released from a static tip deflection of 0.03, to 0.5 s.
- **M:** an elastic block (ρ_s = 1, E = 1e3) at the end of a fluid column of length 10 (ρ = 1, μ = 0.047). It is
  released from a uniform face pressure p and compared with the closed form of the oscillating channel flow: added
  mass ρHL/(1 − tanh β/β), with β = (H/2)(iω/ν)^{1/2}. The added-mass ratio is about 100.
- **S:** FSI1 on B1.

The safeguard was added after the registered runs. Both rows are given.

| Check | Registered | Registered method | With restarts |
|---|---|---|---|
| E, size | max over t of \|δ\|/E(0) ≤ 2e-2 at Δt = 0.01, with δ the total energy, dissipation and outflow flux minus E(0) | 2.44e-3 | the same, bit for bit (no restart) |
| E, order | δ falls with order ≥ 1.5 over Δt = 0.01, 0.005, 0.0025 | **not met**: 2.44e-3, 2.30e-3, 2.55e-3 | **not met**, the same |
| T | order ≥ 1.7 of the tip u_y at 0.5 s over Δt down to 0.00125 | **not decidable**: the Δt = 0.00125 run fails at t = 0.344 s (solid Newton) | **not decidable**: the same, after 2 restarts |
| M | frequency within 2 % of Re ω at p = 1, Δt = 0.004 | **not met**: the coupling fails at t = 0.252 s | **not met**: fails at t = 0.172 s |
| M′ | IQN-ILS converges at every step, and needs fewer iterations than Aitken | **not met**; Aitken fails at t = 0.012 s | **not met**; Aitken fails at t = 0.008 s |
| S | FSI1 from rest with a ramped inflow, Δt = 0.5, to 30 s, equals the steady result to 1e-4 | **not met**: u_x(A) +2.0e-3, u_y(A) −2.9e-4, drag −1.6e-6, lift +1.8e-3 | — |
| N | refusals naming the argument; reruns bit-identical | met | met |

S misses because Newmark's average-acceleration rule has no numerical damping: started from rest, the bar keeps
oscillating about the steady state (u_y(A) still changes by 5e-4 over the last step).

The registered sensitivity runs of M: at Δt = 0.002 the coupling fails at t = 0.042 s; on the mesh refined once
(2304 fluid triangles) the run completes, 5.7746 Hz against 5.8207 Hz (−0.79 %), 21.5 iterations per step.

Checks added after the runs (post hoc):
- **M at p = 0.7**, a smaller load (largest strain 0.89e-3): 5.8036 Hz against 5.8240 Hz, −0.35 %.
- **M at p = 1 with `relative_tolerance=1e-9`:** 5.8036 Hz against 5.8230 Hz, −0.33 %, 27.5 iterations per step.
- So the coupled frequency agrees with the closed form. The registered failures are of the coupling at its default
  tolerance: an iterate loads the solid beyond what its Newton step converges from.
- With restarts, M fails earlier (0.172 s) than without (0.252 s): a restart drops the reused columns, and neither
  path survives the alternating start acceleration of [Limits](#limits).
- **S from the steady state.** Started from the steady FSI1 state, with zero solid acceleration, 10 steps of 0.5 s
  stay within 1.1e-9 of it.

**The energy defect of E.** It does not fall with Δt (2.44e-3, 2.30e-3, 2.55e-3 of E(0) at Δt = 0.01, 0.005,
0.0025), and its cause at small Δt is not established.
- **The fluid's own balance.** Over the stored states, kinetic-energy change plus dissipation plus outflow flux plus
  the interface work the fluid receives comes to −0.51e-3, −1.14e-3 and −4.85e-3 of E(0) at the three Δt.
- That has neither the sign nor the trend of a floor from the moving mesh (½∫ρ|u|² div w, about +0.77e-3).
- **Withdrawn (2026-12-22):** an earlier version of this page attributed about one third of the defect to that
  term. The attribution is withdrawn. The measured defects and the verdicts do not change.
- The two sides' interface work differ by 1.6e-3 at Δt = 0.01, and that difference does not fall with Δt.

At smaller Δt the interface difference grows (6.0e-3 at Δt = 0.0025) beyond the whole defect, so the terms cancel
there and the smaller defect is not a sign of accuracy. The solid's acceleration alternates from step to step in
these runs (see [Limits](#limits)), and the fluid's interface velocity, a difference of the positions, does not
follow it.

FSI3 (Turek and Hron) was run on B1 from the developed flow at t = 12 s, Δt = 0.002, 1.5 s, to a developed
oscillation:
- every step converged, 4.4 iterations on average and 76 at most;
- u_y(A) = 2.04e-3 ± 32.5e-3 at 5.44 Hz;
- drag 448 ± 24, lift −9 ± 152.

These are our own values on the coarsest mesh. The benchmark comparison is kept with the study records.

Fault injections on the final sources. The registered detectors T, M and M′ do not hold, so each fault was judged
by E's defect at Δt = 0.01 (bound 2e-2), S from the steady state and M at p = 0.7:

| Fault | Effect | Caught |
|---|---|---|
| interface fluid velocity zero | the fluid feels no motion; M at p = 0.7 gives 70.6 Hz | yes (M) |
| fluid history restarted every step | E defect 2.2e-2 | yes (E) |
| solid acceleration re-initialised every step | E defect 0.63 | yes (E) |
| interface force without its inertia term | E defect 1.2e-2; M −0.31 % | **no** |
| IQN-ILS columns not reused | iterations 4.98 against 3.42 per step (E) | recorded |
| interface mesh velocity by backward Euler | E defect 1.2e-2 | **no** (T, its detector, is not evaluated) |
| force sign reversed | E fails at t = 0.04 s; S drifts by 11 | yes (E, S) |

The added mass of M is carried by the pressure of the solved fluid column. The inertia term of the residual at the
interface involves only the cells next to it, which is why leaving it out is not seen.

## The time-step check

`check_time_step_2d(mesh, result, arguments=kwargs)` checks the time step of a run of `solve_transient_fsi_2d(mesh,
**kwargs)`: it solves the case once more with every other instant (twice the step; an odd number of steps leaves the
last instant out of both) and compares the largest displacement of the solid's interface vertices over the run
(`interface_peak_2d`). It returns a `TimeStepCheck` (`galerkin._fsi_time_step`) with the relative change, a
recommended step and the (code, text) pairs a caller reports: `W-FSI-TIME-STEP` above a change of 4 %,
`W-FSI-TIME-STEP-UNCHECKED` for a sudden inflow start (when the caller says so with `sudden_inflow=True`) or a
coarse run that fails or grows, and `I-FSI-TIME-STEP-RINGING` when the solid's first period without fluid
(`solid_first_period_2d`: the lowest eigenvalue of its P2 stiffness at rest and consistent mass, its held tags fixed)
has fewer than 4 steps. When it warns, `others` holds, for information only, the relative changes of the RMS of the
largest interface displacement over the last 10 % of the steps and of the largest interface force. The run's arrays
are not touched, the coarse run's warnings are dropped and its arrays are not
kept. It reads only the largest deflection. The `fsi.transient2d` documents run it by default
([the document page](../simcase/fsi2d.md#the-time-step-check)); the engine does not call it. On the clamped plate of
the tests, `solid_first_period_2d` is the Euler–Bernoulli beam's period (plane strain) within 0.5 %.

## Limits

- **Started inside a flowing fluid, a wrong start energy can be hidden.** When the fluid starts flowing and the start
  shape is not in discrete equilibrium (a shape written by a formula), the start energy E(0) is mostly the fluid's,
  so the excess over it stays small while the solid gains: the plate of the energy check from w = 1e-4 sin²(πx) with
  `consistent_start=True` in a through-flow, Δt 0.02, gains 1.53–1.57 times its own energy in the first step and its
  largest deflection is 22–24 % off the same start at Δt 0.0025, yet the run is silent from 0.07 m/s up (ρ∞ 0.8; it
  warns at 0.03 and 0.05 m/s). Two checks of the first steps against the solid's own energy were tried and do not
  separate wrong starts from correct ones: the solid-side balance warns on correct default starts (up to 0.026), and
  the same with the fluid's first-step work warns on a correct row at Δt 0.0025 (0.115) while missing wrong ones at
  Δt 0.005 (0.060). Start such a run from rest or from a static shape of the same discretization.

- `solve_st_venant_kirchhoff_2d` refuses a mesh with a separate part of which no edge is held: it could be anywhere. A part that meets the rest only at a point is held only by a load that pulls straight on that point; when the solve does not converge, the error names such a part.
  A load that pushes straight on the point is solved too, although that equilibrium is unstable: the part would topple. Nothing says so.
  The dynamic solver takes
  both; such a part then moves freely.
- By default the transient coupling uses Newmark's average-acceleration rule, which has no numerical damping. A
  transient started from rest then does not settle to a steady state. With `spectral_radius=0.8` and
  `consistent_start=True` it does (S above); `solve_fsi_steady_2d` gives the steady state directly.
- **Refining the time step can make the result worse.** On E with the recommended settings, the energy defect is
  about 1.4e-3 of the start energy at Δt 0.01, 0.005 and 0.0025. At Δt 0.00125 the energy grows from t ≈ 0.34 s, although no work
  enters from outside. By t = 0.5 s the energy held plus that dissipated is about 290 times the start energy; the
  energy held, mostly in the solid, is about 270 times.
  The tip's time order is therefore not met (0.65). The cause is the transfer at the interface edge midpoints. The
  fluid's interface edges are straight, so the fluid sees only the motion of the solid's interface vertices, while
  the solid's P2 edge midpoints receive the fluid's midpoint force. The work of that force on the bowing of an edge
  enters the solid with no counterpart in the fluid. Below a critical Δt that high-frequency mode grows; numerical
  damping on either side (ρ∞ = 0, or backward Euler in the fluid) only moves the critical step. In a diagnostic run,
  sending each midpoint force half to each end vertex removed the growth down to Δt 0.000625. That is the transpose
  of the velocity interpolation, an energy-consistent transfer, and it is being validated as the fix. Until it lands,
  check the energy balance of a run (`interface_power_solid` against `interface_power_fluid`) when you refine Δt.
- A run now warns once the energy excess passes 1e-2 ([the energy check](#the-energy-check)). On the plate of the
  energy check, from its static shape with Newmark and the default start, the energy rose 0.4 % in 0.3 s at Δt 0.005
  (no warning) and grew without bound at Δt 0.0025.
- **A run with an inflow.** Until the balance counted the kinetic energy carried through the inlet
  (`inflow_kinetic_flux`), a correct run with an inflow warned. On the plate of the energy check made stiff (E 1e7,
  ρ_s 1000) with an inflow from rest (a half sine of peak 1 m/s across the fluid layer, ramped over 0.2 s, μ 0.01, a
  lid at rest, x = 1 open, ρ∞ 0.8, to 2 s) the excess was 0.63, 0.65 and 0.66 at Δt 0.02, 0.01 and 0.005, the
  inflow's kinetic energy; now it is 3.6e-5, 3.4e-4 and 5.7e-4. From 0.01 to 1 m/s, with a flat inlet and with an
  inflow that reverses from t = 0.25 s, the excess is at most 7.4e-4 and none of 18 such runs warns; the
  document example started at 0.5 m/s (E 200 kPa, 3 s) is silent at Δt 0.05 and 0.025. Silent is not the same as
  converged: on that stiff plate the largest mid-span deflection at Δt 0.02 is 12 % below Δt 0.005's, and 2.8 % at
  0.01 (the largest force is within 0.8 %). That time-step error is not checked.
- **A run driven from rest can warn for the interface transfer at a coarse step.** The plate of the energy check
  (E 1e4) with an inflow of peak 0.01 m/s ramped over 0.04 s, to t = 0.4 s, ρ∞ 0.8: at Δt 0.02 the excess over the
  loads' work is 4.9e-2 (the inflow term moves it by 3e-4) and the run warns at step 10, the transfer's share
  falling to 0.74 of what it was 5 steps before; the text names half the step. The largest mid-span deflection
  against Δt 0.0025 is −42 % at Δt 0.05, −37 % at 0.04, −24 % at 0.02, −8.7 % at 0.01 and −1.9 % at 0.005: halving
  the step removes the warning and brings the answer closer, and the larger step the text named before made it worse
  and silent. With a fluid ten times denser the same run grows below a critical step instead: at Δt 0.005 it warns at
  step 74 (the share 1.22 times), the largest pressure force on the plate is 4.05 against 0.38 at Δt 0.01, and the
  text names a larger step; at Δt 0.0025 it fails. The rule was set on two runs and judged on 14 others (other
  plates, densities, starts and steps): 13 named the case that its neighbouring steps showed, and one (a growth at
  1.08 times) named neither; no run was told the wrong way.
- **Time order.** The fluid's first step is backward Euler. On E, a plate released from a deflected start, the tip at
  t = 0.5 s converges at order about 1: −6.0287, −5.9082 and −5.8469e-3 at Δt 0.01, 0.005 and 0.0025 (ρ∞ 0.8,
  consistent start). For a start that is not at rest the backward-Euler first step is one first-order source; it has
  not been isolated from the others.
- **A solid that slides along a prescribed fluid boundary is refused.** When an interface node on a no-slip wall moves
  along it, the wall and the interface give the fluid two velocities there. The run stops at that step with a
  ValueError naming the boundary. Hold the solid's displacement where it meets that boundary, or end the interface
  away from it.
- The solid's initial acceleration balances its own loads only: there is no fluid force at the first instant. Every
  run that starts loaded or moving starts with a wrong acceleration, and Newmark's rule carries that error on as an
  undamped step-to-step alternation. In M (added-mass ratio about 100) the face acceleration starts at 283 m/s²,
  about 3000 times the 0.1 m/s² of the impulsively started fluid column (H p/(m_s/3 + ρHL)), and then flips sign every step. A start from a steady coupled state is
  kicked off it. `consistent_start=True` removes the wrong start, but it does not remove the alternation: in M the coupled run still
alternates from step to step, and its amplitude rises over the first steps: the face acceleration goes 0.13, 0.25,
−0.38, 0.82, −0.96, 1.39, … m/s² at p = 1. Over a longer run this is a slowly decaying beat, not a growing mode:
Newmark's rule has spectral radius 1.
- The transient coupling's energy defect is about 2e-3 of the start energy on E and does not fall with Δt (see
  [Transient coupling](#transient-coupling)).
- Light, thin structures in a dense fluid (a large added-mass ratio) are the hard case. At a ratio of about 100,
  with the default start, the transient coupling fails at the default tolerance (M), and `restarts` does not cure
  it. Things that converged in the cases tried:
  - `consistent_start=True`: M at Δt = 0.004, within 0.5 %;
  - a tighter `relative_tolerance` (1e-9);
  - a smaller load.
- A smaller Δt (0.002) does not help M. With restarts, the safeguard's tenfold-growth trigger ends the run at its
  first or second step, an iterate that the plain iteration recovers from. Without restarts
  (`consistent_start=True`, `restarts=0`), the run reaches t = 0.296 s, and then the solid's Newton iteration
  fails as the step-to-step alternation grows. With `spectral_radius=0.8` as well, the run without restarts
  completes, within 0.1 % of the closed form. An earlier version of this page counted that failure as the
  coupling's added-mass limit; that was withdrawn on 2026-12-22. Start such a problem from rest, or with a small
  initial load, where possible.
- Use `coupling="iqn-ils"` (the default). Aitken relaxation needs about twice as many iterations on E (6.8 against
  3.4 per step) and the same result, and fails within three steps at an added-mass ratio of about 100 (M′). It is
  kept for comparison and for weakly coupled problems.
- FSI3 has been run only on B1, the coarsest mesh, for 1.5 s of developed oscillation; FSI2 has not been run.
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
