# 3D transient fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi3d_transient.md)

[Documentation home](../../README.md)

`galerkin.fsi3d_transient` couples the transient incompressible flow of
[`galerkin.transient_navier_stokes3d`](transient_navier_stokes3d.md), on a mesh that moves with the solid, with a
dynamic St. Venant–Kirchhoff solid on straight-sided P2 tetrahedra, on one conforming tetrahedral mesh with a fluid
and a solid region, in SI units. It is the 3D counterpart of the transient coupling of [2D FSI](fsi.md), with the
same time integration and coupling, and it reuses the region handling, the interface and the mesh motion of
[steady 3D FSI](fsi3d.md). `solve_st_venant_kirchhoff_dynamic_3d` is the dynamic solid alone. There is no document
type.

```python
import numpy as np
from galerkin.fsi3d_transient import solve_transient_fsi_3d

# mesh: a Mesh3D with regions "fluid" and "solid" (for example meshine.extrude and galerkin.from_mesher);
# here an elastic block x < 0 clamped at its back pushes a fluid column in a duct with slip walls
slip = {"y0": (None, 0.0, None), "y1": (None, 0.0, None), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
result = solve_transient_fsi_3d(
    mesh, mass_density=1.0, dynamic_viscosity=0.047, prescribed_velocity=slip,      # the outlet has no data
    youngs_modulus=1e3, poisson_ratio=0.3, solid_mass_density=1.0,
    prescribed_displacement={"back": (0.0, 0.0, 0.0), **slip}, time=0.004 * np.arange(131),
    initial_displacement=u0, spectral_radius=0.8, consistent_start=True)
face = np.asarray(result.solid_displacement)[:, nodes_on_face, 0].mean(axis=1)
```

## Equations

- Fluid, on the moving fluid domain (arbitrary Lagrangian–Eulerian, non-conservative form): ρ ∂u/∂t|_X +
  ρ ((u − w)·∇)u − ∇·(2μ ε(u)) + ∇p = 0, ∇·u = 0, with w the mesh velocity.
- Solid, total Lagrangian: ρ_s ü − Div P = 0 with P = F S, St. Venant–Kirchhoff S = λ tr(E) I + 2μ_s E and the
  Green–Lagrange strain formed from the displacement gradient H as E = ½(H + Hᵀ + HᵀH).
- Interface: the fluid velocity equals the velocity of the moving interface, the interface moves with the solid,
  and the fluid's traction acts on the solid.

## Discretization and solution

- **Elements.** Taylor–Hood P2/P1 for the fluid on the P2 lift of the moved fluid vertices (straight edges); P2
  displacement for the solid on the straight-sided `QuadraticMesh3D` of its region.
- **Fluid step.** BDF2, with backward Euler in the first step, of the nodal values on the moved mesh; the history is
  kept between steps. Every matrix is assembled on the new configuration. The mesh velocity of a vertex is the same
  scheme's difference of its positions (backward Euler in the first step), written with differences so that a
  vertex that does not move has exactly zero velocity; a midpoint takes the mean of its end vertices. The
  convecting velocity is u − w. Each step is solved by Newton's method with the exact Jacobian to a normalized
  residual of 1e-10 in at most 10 solves, each a sparse LU with two refinement steps; at most 300,000 flow unknowns.
- **Solid step.** Newmark's average acceleration (`spectral_radius=None`) or generalized-α (Chung and Hulbert 1993)
  with ρ∞ = `spectral_radius`: α_m = (2ρ∞ − 1)/(ρ∞ + 1), α_f = ρ∞/(ρ∞ + 1), γ = ½ − α_m + α_f,
  β = ¼(1 − α_m + α_f)². The external force, the fluid's included, is mixed at n+1−α_f. Newton's method with the
  exact tangent, the consistent P2 mass, and the stopping rule of the 2D solid (a largest free residual of 1e-10 of
  the force magnitudes, or of 1e3 ε times the magnitudes at which it rounds). The held displacement components are
  constant in time.
- **Interface force.** The step's discrete momentum residual, with its inertia (the BDF difference of the nodal
  velocities on the new mass matrix) and the convecting velocity u − w, at the fluid's interface P2 nodes. At an
  interface node that also lies on a face with a prescribed velocity the share of that face (the integral of its
  discrete traction in the components it holds) is left out, as in [steady 3D FSI](fsi3d.md); a traction's load is
  left out with the rest of the load.
- **Transfer.** The fluid's interface follows the linear interpolation of the solid's interface vertices (its P2
  mesh is the lift of the moved vertices), and each fluid interface P2 force loads the solid's P2 node at the same
  place (the default, as in 2D and steady 3D). `straight_interface=True` ties every solid interface edge midpoint to
  its chord, u_m = (u_a + u_b)/2 in all three components: the solid is solved in the reduced coordinates x = P q + c
  (the mass, the tangent and the loads reduced by the same P, the fluid's force through Pᵀ), and the start state is
  projected onto the tie. With the tie the solid's interface moves exactly as the fluid's.
- **Mesh motion.** The extension of steady 3D FSI (a P1 Laplace problem per component, element stiffness 1/volume
  by default or uniform), from the reference mesh in every iteration; a component left free on a slip plane is free
  in the extension too.
- **Coupling.** A partitioned Dirichlet–Neumann iteration on the displacement d of the solid's interface vertices,
  as in `solve_transient_fsi_2d`:
  1. the prediction is d + Δt v in the first step and d + Δt (3vⁿ − vⁿ⁻¹)/2 after, from the solid velocity;
  2. d moves the fluid mesh, the fluid step runs with the interface velocity equal to the mesh velocity, its
     interface force loads the solid, and the solid step gives the new interface displacement;
  3. IQN-ILS (columns of this step and of the last `reuse_steps` steps, at most as many as unknowns, QR-filtered at
     1e-3, relaxation 0.1 without columns) or Aitken (from 0.5) updates d;
  4. a step stops when the change of d is at most `relative_tolerance` (1e-6) of its size, or 1e-14 of the fluid's
     extent; after `iteration_limit` (100) updates in one attempt `FsiConvergenceError` is raised.
- **Restarts.** An attempt restarts from the prediction, with no columns and the relaxation 0.1, when the interface
  residual grows more than tenfold between two iterates, when a fluid or solid trial fails, or when the moved fluid
  mesh inverts a tetrahedron; at most `restarts` (2) times per step. A failure after the last restart, or one at the
  prediction itself, raises `FsiConvergenceError` naming the step, the time and the cause. When nothing restarts the
  result is the same, bit for bit, as with `restarts=0`. See [The restart trigger](#the-restart-trigger) for where
  this rule fails.
- **Start.** `consistent_start=False` starts the solid from the acceleration in equilibrium with its own loads (no
  fluid force at time[0]). `consistent_start=True` solves the coupled accelerations at time[0]: the fluid's
  acceleration on the start mesh, equal to the interpolated interface acceleration on the interface, and its force
  on the solid are iterated by IQN-ILS with the solid's acceleration to `relative_tolerance`; for generalized-α the
  start's fluid force becomes the solid's force of the previous level. It needs the interface at rest at time[0].

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.Mesh3D` with exactly the regions `fluid_region` and `solid_region` ("fluid", "solid"), every exterior face tagged |
| `mass_density`, `dynamic_viscosity` | the fluid's constants > 0 |
| `prescribed_velocity` | `{tag: value}` on the fluid's exterior face tags: a 3-vector with `None` for a free component, or a callable `(points, t)`; at least one fluid tag must leave its normal velocity free |
| `traction` | `{tag: value}` on fluid faces: the traction σn in Pa, a 3-vector or a callable `(points, t)` |
| `youngs_modulus`, `poisson_ratio`, `solid_mass_density` | the St. Venant–Kirchhoff solid's constants |
| `prescribed_displacement` | `{tag: (u_x, u_y, u_z)}` in m on the solid's exterior face tags, `None` for a free component; constant in time |
| `time` | (S+1,) uniform instants in s |
| `initial_velocity` | the fluid's (N_f + E_f, 3) array at its P2 nodes (zero by default) |
| `initial_displacement`, `initial_solid_velocity` | the solid's (N_s + E_s, 3) arrays at the P2 nodes of the solid region's `QuadraticMesh3D` (the numbering of `galerkin.fsi3d.region_submesh_3d`; zero by default); the fluid mesh starts at the extension of the initial interface displacement |
| `coupling` | "iqn-ils" (default) or "aitken" |
| `relative_tolerance`, `iteration_limit`, `reuse_steps`, `restarts` | 1e-6, 100, 8, 2 |
| `mesh_stiffness` | "volume" (default) or "uniform" |
| `spectral_radius` | None (Newmark) or ρ∞ in [0, 1] (generalized-α) |
| `consistent_start`, `straight_interface` | False, False |
| `factorization_reuse` | None (default), "step" or "carried"; see [Factorization reuse](#factorization-reuse) |
| `restart_trigger` | "step-growth" (default) or "secant-growth"; see [The restart trigger](#the-restart-trigger) |

Refused (ValueError): what `solve_fsi_steady_3d` refuses (no shared interface, a third region, a tag named
"interface", an enclosed fluid, tags of the wrong region), a time grid that is not uniform, more than 300,000 flow
unknowns, `consistent_start=True` with a moving interface at time[0], an initial displacement whose extension
inverts a fluid tetrahedron, and an interface node on a face with a prescribed velocity that moves against that
face's velocity. A step that fails raises `FsiConvergenceError`; an inverted moved tetrahedron is named. A moved fluid
tetrahedron below 0.3 of its reference volume warns at the end (`UserWarning`); the tie warns when a wetted solid
face has an aspect ratio (longest over shortest edge) above 2, as in 2D.

`solve_st_venant_kirchhoff_dynamic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
prescribed_displacement, initial_displacement=None, initial_velocity=None, force=None, spectral_radius=None)` steps
the solid alone on a `QuadraticMesh3D` with constant nodal forces.

## Results

`TransientFsi3DResult` holds, at every instant: `time`; the fluid's `node_coordinates` and `mesh_velocity` (vertices)
and `fluid_velocity` (P2 nodes), with `pressure[k]` at time[k+1]; the solid's `solid_displacement` and
`solid_velocity`; the `fluid_mesh`, `fluid_edges`, `solid_mesh` and the node maps; the solid's and the fluid's
interface P2 nodes (`interface_nodes`, `fluid_interface_nodes`) and the fluid's `interface_force` of every step; the
`coupling_iterations`, `coupling_histories` and `coupling_restarts` of every step and the consistent start's
`start_iterations`; the energies `solid_kinetic_energy`, `solid_strain_energy`, `fluid_kinetic_energy` (J) and the
powers `viscous_dissipation` (∫ 2μ ε:ε), `outflow_kinetic_flux` (∫ ½ρ|u|² u·n over the faces without a prescribed
velocity), `interface_power_solid` (the interface force times the solid velocity) and `interface_power_fluid` (the
same force times the fluid's mesh velocity there) (W); and the `smallest_volume_ratio`. The two interface powers
part when the solid's interface midpoints move off their chords (see [Limits](#limits)).
`StVenantKirchhoffDynamic3DResult` holds the displacement, velocity, kinetic and strain energy and the quadratic
energy ½vᵀMv + ½uᵀK₀u.

## Validation

The cases, thresholds and predictions were registered before any coupled 3D transient run; no threshold was changed
afterwards. A gate that fails is marked in bold with its number, and its test records the number and does not assert
the bound. Unit gates (in the default test run, `tests/galerkin/test_fsi3d_transient.py`):

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| U-dyn, frequency: a P2 cantilever 1 × 0.1 × 0.1 m (10 × 2 × 2 Kuhn cells, clamped) released from its first mode at a largest strain of 1e-6, Newmark at 200 steps a period | within 1e-3 of `solve_structural_modes_3d` on the same mesh and mass | 8.2e-5 | met |
| U-dyn, energy: the same run, 100 steps | the quadratic energy ½vᵀMv + ½uᵀK₀u constant to 1e-8 | 5.7e-8; the St. Venant–Kirchhoff energy W + ½vᵀMv is constant to 9.1e-12 | **registered, not met** (5.7e-8): the quadratic energy is not an invariant of the nonlinear solid; its variation is of the order of the strain |
| U-ga: generalized-α, ρ∞ = 0.8, 20 steps a period, 3 periods | the amplitude ratio per period from the maxima within 2 % of the scheme's closed-form spectral radius | 0.999800 against 0.999869 (7e-5) | met; read as the loss per period the maxima give 2.0e-4 against 1.31e-4, within the parabola's amplitude error; the step root fitted to the modal signal (post hoc) gives 1.29805e-4 against 1.29804e-4 |
| U-gcl: a uniform flow (1, 0.5, 0.25) on a 2 × 2 × 2 Kuhn cube with an open outlet, its interior moved by 0.05 sin(2πt) a(x), 20 BDF2 steps | uniform to 1e-12 | 6.0e-15 | met |
| U-tie: F·(Pv) = (PᵀF)·v for random fields; PᵀKP symmetric; PᵀMP positive definite | 1e-12; 1e-13; > 0 | 2.4e-17; 3.2e-17; smallest eigenvalue 1.5e-4 | met |
| U-tie: an elastic block in uniaxial strain under a uniform pressure, through the tie | within 1e-6 of the closed form of St. Venant–Kirchhoff | 7.5e-12 | met |
| U-M3q: the plug column below, Δt 0.004, 6 steps, tied and untied | the face displacement of every step equals the one-degree-of-freedom reduction of the scheme within 1e-4 of d(0) | untied 3.51e-4, tied 2.89e-4 | **registered, not met** (3.51e-4, 2.89e-4): the reduction lumps the block's mass at its face; a P2 rod with its distributed mass in the same scheme differs from it by 2.8e-4 (3.1e-4 as the rod is refined), and the tied run equals that rod to about 1e-5. The untied run adds an alternating midpoint mode of about 1e-4 (see [Limits](#limits)) |
| R6-s: a solid whose four sides are free next to no-slip walls and zero-velocity inlets, the fluid at rest under an outlet pressure p = 0.01 Pa, the load of the first coupling iterate | the consistent load of p on the face within 1e-10 p·A at every node and component | 5.4e-17 p·A (total −1.0 p·A) | met |
| N, refusals: a consistent start with a moving interface, a non-uniform time grid, an enclosed fluid, a third region, a tag "interface", an inverted tetrahedron in a moved mesh | each refused with a named error (the inversion as `FsiConvergenceError` naming the step and the tetrahedron) | as registered | met |
| N, determinism: two runs of U-M3q; U-M3q with restarts 2 and 0 | bit-identical; bit-identical when no restart fires | bit-identical; bit-identical (untied, no restart) | met |

**The plug column.** An elastic block (ρ_s 1, E 1e3, ν 0.3, thickness 0.1 m) on rollers, clamped at its back,
pushes a fluid column (ρ_f 1, length 10 m) in a 1 × 1 m duct with slip walls and a traction-free outlet. The
continuum solution is one-dimensional and undamped: (kl) tan(kl) = ρ_s l/(ρ_f L), f = 5.82967548 Hz. The block is
released from its static state under a uniform pressure of 0.01 Pa with `consistent_start=True` and ρ∞ = 0.8. The
coupled gates on it (frequency against the closed form and against the reduced scheme, time order, energy, mesh
independence, one-dimensionality, tied against untied, iterations), on the plate cavity of 2D FSI extruded one layer
(energy and the 2D comparison) and on the steady duct of [steady 3D FSI](fsi3d.md) reached from rest are registered
with their thresholds; their results are added here when they are made.

## The restart trigger

The restart rule is the 2D one: an attempt restarts when the interface residual grows more than tenfold between two
iterates. In the added-mass cases this fires on iterates that the unrestarted IQN-ILS iteration recovers from: in 2D,
the block of the oscillating channel at Δt 0.002 with ρ∞ 0.8 fails at step 2 (a 14.2-fold growth) after its 2
restarts, and at Δt 0.001 at step 1 (12.7-fold), although with `restarts=0` both complete. Those growths come after
the residual has fallen by about three orders of magnitude, so they are still far below its first value. A rule
that restarts only on a growth above 100 times the attempt's first residual, or on two growths in a row above a
floor, was tried on the 2D cases and not adopted: it restarted or failed at steps that the unrestarted iteration
converges, at Δt 0.002 and with Aitken. So the 3D coupling keeps the 2D rule, and with it these limits:

- the plug column at Δt 0.002 and below is expected to fail through the trigger in its first steps, as in 2D;
- at Δt 0.004 the tied plug column restarts once in its first 6 steps (U-M3q, step 2) and converges;
- `restarts=0` turns the safeguard off; a run that completes then has no protection against an overshoot that the
  restarts would have caught (an injected overshoot of 3 or 30 times the update in 2D).

Why the restarts cannot help there: an attempt without IQN-ILS columns (the first one of a step without kept columns,
and every restart) makes its first update by the fixed relaxation 0.1, and on an interface map of slope J that changes
the residual by about |1 + 0.1 (J − 1)|. With a heavy fluid against a light solid J is large and negative (about −134
to −310 on the plug column at Δt 0.002 and 0.001), so that factor exceeds 10, and a restart repeats the same update
bit for bit. A failure by growth names the slope, estimated from the attempt's first two iterates.
`restart_trigger="secant-growth"` restarts on a tenfold growth only when the residual is also above the attempt's
first one, and not at the iterate after a relaxed first update; it is an option, not yet validated, and the default
stays "step-growth".

## Factorization reuse

The fluid's linear solves dominate a step, and every Newton solve of every coupling iteration factorizes a new
matrix. `factorization_reuse` keeps a sparse LU between them:

- "step": one factorization per time step, made at the first fluid solve of the step and reused by its later Newton
  solves in every coupling iteration;
- "carried": the factorization is also carried across steps, and refreshed when a Newton iteration reduces the
  fluid's normalized residual by less than a factor 0.1, after a solve that needed more than 5 refinement solves,
  and at every restart.

Only the linear solve uses the kept LU. Each solve is refined against the current matrix until its residual is at
most 1e-12 of the magnitudes of its terms (the system is the one for the new iterate, as without reuse); after 20
refinement solves that do not reach it the solve factorizes anew. The fluid's Newton stopping test is unchanged: the
nonlinear residual is evaluated afresh at every iterate. So a run with reuse differs from one without only by the
refined solves' rounding, at the coupling tolerance's scale at most; with `factorization_reuse=None` nothing changes.
On the six-step plug column the face displacement differs by 4.4e-12 ("step") and 2.8e-12 ("carried") of its size,
with the same coupling iterations in every step, and the steps factorize 6 and 2 times.

## Cost

Measured on one thread (Linux, OMP_NUM_THREADS=1, one process): the six-step plug column (611 flow unknowns, 2 to
15 coupling iterations a step) takes about 5 s; `tests/galerkin/test_fsi3d_transient.py` takes about 46 s. The
cost of a step is that of its coupling iterations, each one fluid step (one sparse LU per Newton solve) and one
solid step; the fluid dominates.

## Limits

- **The default (untied) transfer feeds a midpoint mode.** The fluid sees only the solid's interface vertices,
  while the solid's P2 interface midpoints receive the fluid's midpoint forces; the work of those forces on the
  bowing of an edge enters the solid with no counterpart in the fluid. In 2D this makes the coupled energy grow on
  the plate cavity below a critical Δt (0.00125 with the recommended settings), and on the plug column at Δt 0.004
  the untied run shows an alternating vertex–midpoint mode of about 1e-4 of the face displacement that the tied run
  does not. With the default (untied) transfer the coupled energy is expected to grow at Δt 0.00125 on the plate
  cavity; the tied option or a larger step avoids it. Check the two interface powers (`interface_power_solid`
  against `interface_power_fluid`) when you refine Δt.
- **The tie stiffens a coarse wetted solid.** In 2D a plate with every edge wetted was 22 % stiffer under the tie;
  on square cells the cost was 0.6 % at four elements through the thickness. It warns above an aspect ratio of 2 of
  a wetted solid face.
- See [The restart trigger](#the-restart-trigger) for the added-mass cases at small steps.
- The quadratic energy ½vᵀMv + ½uᵀK₀u varies by about the strain over a period (U-dyn); judge the energy of a run
  by the St. Venant–Kirchhoff energy, which the result reports.
- The consistent start needs the interface at rest at time[0]. The solid's held displacements are constant in time;
  the fluid has no body force; one fluid and one solid region; "direct" flow solves only (up to 300,000 unknowns),
  every Newton solve a new factorization.
- The fluid's interface edges are straight, the solid's are P2; without the tie their midpoints can differ by the
  bowing of an edge.
- The coupling is partitioned and the added-mass ratio sets how many iterations a step needs; a strongly added-mass
  dominated case at a small step may need the restarts off (see above) or fail.
