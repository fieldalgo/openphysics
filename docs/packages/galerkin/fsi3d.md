# 3D steady fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi3d.md)

[Documentation home](../../README.md)

`galerkin.fsi3d` couples the steady incompressible flow of [`galerkin.navier_stokes3d`](navier_stokes3d.md) with a
large-deformation solid of [`galerkin.hyperelasticity3d`](hyperelasticity3d.md) (St. Venant–Kirchhoff by default)
on one conforming tetrahedral mesh with a fluid and a solid region, in SI units. It is the 3D counterpart of the
steady coupling of [2D FSI](fsi.md). There is no document type.

```python
import galerkin
from meshine import extrude
from galerkin.fsi3d import solve_fsi_steady_3d, fluid_boundary_force_3d

mesh = galerkin.from_mesher(extrude(footprint, [0.0, 0.05]))     # a fluid and a solid region, tags z0 and z1
result = solve_fsi_steady_3d(
    mesh, mass_density=1000.0, dynamic_viscosity=1.0,
    prescribed_velocity={"inflow": inflow, "wall": (0.0, 0.0, 0.0), "cylinder": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},
    youngs_modulus=1.4e6, poisson_ratio=0.4,
    prescribed_displacement={"cylinder": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)})
drag, lift, _ = fluid_boundary_force_3d(result.flow, ("cylinder", "interface"), mass_density=1000.0,
                                        dynamic_viscosity=1.0)
```

## Equations

- Fluid, on the deformed fluid domain: ρ (u·∇)u − ∇·(2μ ε(u)) + ∇p = 0, ∇·u = 0.
- Solid, in its reference configuration (total Lagrangian): −Div P = 0 with P = F S. The default law is
  St. Venant–Kirchhoff, S = λ tr(E) I + 2μ_s E, with the Green–Lagrange strain formed from the displacement gradient
  H = F − I as E = ½(H + Hᵀ + HᵀH). Any model of `solve_hyperelastic_3d` can be passed as `model`.
- Interface: the fluid velocity is zero (the state is steady), the interface moves with the solid, and the fluid's
  traction acts on the solid.

## Discretization and solution

- **Elements.** Taylor–Hood P2/P1 for the fluid, on the P2 lift of the moved fluid vertices; P2 displacement for the
  solid on the straight-sided `QuadraticMesh3D` of its region. The two regions share their interface vertices.
- **Coupling.** A partitioned Dirichlet–Neumann fixed point on the displacement d of the solid's interface vertices.
  1. d moves the fluid mesh. A P1 Laplace problem per component extends it into the fluid, with the element stiffness
     scaled by 1/volume (`mesh_stiffness="volume"`, the default) or uniform. The motion is zero on every other fluid
     face, except in the components that a prescribed velocity leaves free there: on a slip plane such as
     `(None, None, 0.0)` the mesh slides in the plane and only its normal component is held.
  2. The flow is solved on the moved mesh, with no-slip on the interface, starting from the previous iteration's
     velocity.
  3. The fluid's force on the interface is the discrete momentum residual at its interface P2 nodes (vertices and
     edge midpoints; consistent nodal forces).
  4. **The transfer is T and its transpose Tᵀ.** The fluid's interface position is the linear interpolation T of the
     solid's interface vertex values: an edge midpoint takes the mean of its two end vertices, because the fluid's
     P2 mesh is the lift of its moved vertices. The solid's load is Tᵀ of the fluid's force: the force at an
     interface vertex goes to that vertex, and the force at an edge midpoint goes half to each end vertex. The
     solid's own interface edge midpoints take no fluid load. This is the energy-consistent transfer for T, not an
     approximation of it: for every vertex field v, the work of the fluid's forces on T v equals the work of the
     solid's loads on v, and the total force is handed over exactly. The loads enter `solve_hyperelastic_3d` as
     `force={vertex: (f_x, f_y, f_z)}`.
  5. The solid is solved in one load step to the relative residual 1e-10 (`SOLID_TOLERANCE`).
  6. IQN-ILS (interface quasi-Newton with an inverse least-squares Jacobian, QR-filtered columns; the default) or
     Aitken relaxation updates d, both starting with the relaxation 0.5. The iteration stops when the change of d
     is at most `relative_tolerance` (1e-8) of its size. After `iteration_limit` (50) updates `FsiConvergenceError`
     is raised with the change history and no result.
- **Forces.** `fluid_boundary_force_3d(result, tags, *, mass_density, dynamic_viscosity)` sums the same residual over
  the P2 nodes of face tags of a `NavierStokes3DResult` (minus the residual: the force of the fluid on the wall).
  The residual has no body-force term.
- **Outflow.** A fluid face without data is traction free in the symmetric-gradient form, (−p I + 2μ ε(u)) n = 0.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.Mesh3D` with exactly the regions `fluid_region` and `solid_region` (default "fluid" and "solid"), every exterior face tagged; build a slab with `meshine.extrude` and `galerkin.from_mesher` |
| `mass_density`, `dynamic_viscosity` | the fluid's constants > 0 |
| `prescribed_velocity` | `{tag: value}` on the fluid's exterior face tags, as in `solve_navier_stokes_3d` (a 3-vector with `None` for a free component, or a callable of the points); at least one fluid tag must be left without data |
| `youngs_modulus`, `poisson_ratio`, `model` | the solid's material; `model=None` is `StVenantKirchhoff()` |
| `prescribed_displacement` | `{tag: (u_x, u_y, u_z)}` in m on the solid's exterior face tags, `None` for a free component; it holds every P2 node of those faces |
| `coupling` | "iqn-ils" (default) or "aitken" |
| `relative_tolerance`, `iteration_limit` | the coupling's stopping rule (1e-8, 50) |
| `mesh_stiffness` | "volume" (1/volume, the default) or "uniform" |
| `solver`, `schur_complement` | the flow's linear solver, as in `solve_navier_stokes_3d`: "direct" (default) or "gmres" |

Refused: a moved fluid mesh that inverts a tetrahedron (`FsiConvergenceError` naming it); fluid and solid regions
that share no interface (ValueError); a third region (ValueError naming it); a tag named "interface" in the mesh or
in `prescribed_velocity` (it is reserved for the shared faces); a fluid enclosed by prescribed velocities, every
fluid tag holding data (ValueError); tags that are not exterior faces of the right region. A flow or solid solve
that fails raises `FsiConvergenceError` with that error chained. A "direct" request above 150,000 flow unknowns
warns (`ResourceWarning`) with its estimated memory, the measured 9.2 GiB at 115,700 unknowns scaled with the square
of the unknowns.

`region_submesh_3d(mesh, region)` extracts one region with its tags and an "interface" tag (wound out of the region).

## Results

`SteadyFsi3DResult` holds `flow` (the `NavierStokes3DResult` on the deformed fluid mesh), `solid` (the
`NeoHookean3DResult` of `solve_hyperelastic_3d`, whatever the model) on `solid_mesh`, the reference `fluid_mesh`,
the maps from region to mesh nodes, `interface_vertices` with their loads `interface_force` (N), the fluid's
interface P2 nodes with their forces (`fluid_interface_nodes`, `fluid_interface_force`, N) and the
`coupling_history`.

## Validation

The cases, gates and predictions were registered on 2026-12-23 before any coupled 3D run, with two amendments
before the first run; no threshold was changed afterwards. A gate that fails is marked in bold in the verdict
column, with its number. Unit gates of the pieces:

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| T, the transfer: random fluid interface forces F and solid vertex fields v on a small duct, and the converged S and B L1 states | Σ F·(T v) = Σ (TᵀF)·v within 1e-12 relative | ≤ 3.3e-16 | met |
| the extension of an affine motion held on the boundary, on a Kuhn grid with its interior nodes moved at random (volumes 0.26 to 1 of the largest) | reproduced within 1e-12 | uniform stiffness 3.8e-16; default 1/volume stiffness 2.5e-2 | uniform stiffness: met (3.8e-16); default 1/volume stiffness: 2.5e-2, **registered, not met** |
| U, the St. Venant–Kirchhoff model and the vertex load | see [3D hyperelasticity](hyperelasticity3d.md#st-venantkirchhoff-model-and-vertex-loads) | | met |

The 1/volume stiffness does not reproduce an affine motion on unequal element volumes, a property of the operator:
a node's equation sums the element gradients of its hat function unweighted by volume, which do not cancel there
(on a plain Kuhn grid, whose volumes are equal, it reproduces one to 1.5e-16). It stays the default because it keeps
the small cells near the interface well shaped (mesh quality); the coupling needs a smooth motion that keeps the
tetrahedra positive, not an affine one. The uniform stiffness reproduces an affine motion on any mesh.

**S, the slab reproduces 2D FSI1.** The 2D FSI1 mesh B1 of the 2D tests (1867 triangles) is extruded one layer of
0.05 m by `meshine.extrude` and converted by `galerkin.from_mesher`: 5601 tetrahedra, 36,319 flow unknowns,
"direct". The fluid has slip (u_z = 0) on its front and back, the solid u_z = 0 on its front and back (plane
strain), the forces are divided by the depth, and u(A) is the mean of the front and back vertices at A. The
comparison is `solve_fsi_steady_2d` on the same footprint. On prisms split into three tetrahedra the z-independent
2D solution does not solve the 3D discrete equations, so the agreement is to discretization error, shown under
refinement on B2 (7468 triangles, about 140k unknowns, "gmres").

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| S-a, B1: u_x(A), u_y(A), drag, lift against 2D | each within 1 % | u_x +0.46 %, u_y −1.81 %, drag −0.008 %, lift −0.12 % | u_x, drag, lift met; u_y **registered, not met** (1.81 %; cause: the flow's load on the bar, whose lift is 0.85 % lower on the slab) |
| S-b, the 3D–2D difference at B2 against B1, each quantity | smaller at B2 | no B2 state | **not decidable**: the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4) |
| S-c, max \|u_z\| / max \|u\| of the fluid | ≤ 1e-2 at B1 and B2, smaller at B2 | B1 1.55e-3; no B2 state | B1 met; B2 part **not decidable**: the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4) |
| F1, the sum of the solid's loads against the fluid's interface force | ≤ 1e-13 per component, relative to the total | 8.6e-16 | met |
| F2, the solid's internal force on its free interface components against the applied load; the support reactions against the total load | ≤ 1e-9 of the load norm | 2.8e-13; 4.2e-14 | met |
| F3, the flow solver's normalized residual at the coupled state | ≤ 1e-10 | 8.3e-13 | met |
| F4, the residual forces of every prescribed row against ∫ρ(u·∇)u dx | ≤ 1e-8 of the drag | 9.1e-12 | met |

B1 values: u_x(A) 2.2812e-5 (2D 2.2707e-5), u_y(A) 7.9624e-4 (2D 8.1092e-4), drag 14.2811 (14.2822), lift 0.76513
(0.76603) N/m, in 6 coupling iterations (the 2D Aitken coupling takes 11). The predicted u_y within 0.5 % was not
met. Three measurements made after the run, none of them a gate, locate the difference: the slab's solid alone
under a uniform load differs from 2D by 0.03 % in u_y(A); the Tᵀ transfer applied to the converged 2D state moves
u_y(A) by 0.06 %; around the rigid body the slab's lift on the bar is 0.85 % below the 2D lift. The difference is
in the flow's load on the bar on the split prisms, a discretization error. Against the published Turek–Hron values
(u_x 2.2705e-5, u_y 8.2088e-4, drag 14.2943, lift 0.76375, reported, no gate) the B1 slab is +0.47 %, −3.0 %,
−0.09 % and +0.18 %.

At B2 (140,696 flow unknowns) the registered linear solver, "gmres" (fixed in advance because "direct" took 49 min
and 9.2 GiB at 115,700 unknowns in the 3D Navier–Stokes record), does not converge: in the first flow solve of the
first coupling iteration GMRES reaches its 1000 iterations at a relative residual of 1.4e-8 against the inexact
Newton target 6.7e-11, after 21 minutes. The slab's cells are stretched: the depth 0.05 m against edges of about
1 mm near the body gives an edge ratio of 43.6 (20.6 on B1), and `solve_navier_stokes_3d` does not validate "gmres"
above 4. "direct" there is estimated at about 14 GiB, beyond the registered 4 GB. So S-b and the B2 part of S-c are
not decidable as registered; the 2D reference at B2 (u_x 2.26923e-5, u_y 8.13825e-4, drag 14.28984, lift 0.764612)
was computed. A second registration, made after the B1 results, asked for the B2 footprint extruded into enough
layers that every tetrahedron's edge ratio is at most 4, within 4 GB. A check of the mesh alone, before any solve,
shows that no number of equal layers reaches it: the footprint's edges range from 1.1 mm to 54 mm, so a layer
thickness suits only part of it; the smallest edge ratio, 7.25, comes with layers of about 7.6 mm, and 6 or 7 layers
(edge ratio 7.8, 7.7) give 600,000 to 700,000 flow unknowns. It was not run. `solve_fsi_steady_3d` now warns before
the first solve when "gmres" meets an edge ratio above 4.

**B, Richter's plate in a duct.** Th. Richter, CMAME 223–224 (2012) 28–42: the duct (0, 1.5) × (0, 0.4) × (−0.4, 0.4)
m and the plate (0.4, 0.5) × (0, 0.2) × (−0.2, 0.2) clamped to the floor; the half z ≤ 0 is computed with symmetry
(u_z = 0) on z = 0. ρ_f = 1000 kg/m³, ν_f = 1e-3 m²/s; St. Venant–Kirchhoff with μ_s = 5e5 Pa, ν_s = 0.4. The inflow is
bi-parabolic, peak · y(0.4 − y)(0.4² − z²)/(0.2² · 0.4²). The printed peak 0.3 m/s contradicts the printed mean; an
independent verification study (Cardiff et al., not peer reviewed) reproduces the reference values only with a
peak of 0.2 m/s, and its extrapolation gives u_x(A) = 5.998e-5 m at A = (0.45, 0.15, −0.15) and a drag of
1.3325 N on the half plate. The mesh is structured hexahedra split into six tetrahedra, spacing 0.05 m for x in
[0.3, 0.7], y ≤ 0.3 and z ≥ −0.3 and 0.1 m elsewhere (L1, 28,549 flow unknowns, "direct"), and half that (L2,
200,550, "gmres"); fluid tetrahedra with all four vertices on a no-slip or inflow boundary are split at their
centroid.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| B, L2 against 5.998e-5 m and 1.3325 N | \|error\| ≤ 5 % for u_x(A) and the drag | u_x(A) 5.8763e-5 m (−2.03 %), drag 1.33565 N (+0.24 %) | met |
| B, L1 to L2 | the absolute error falls for both | L1: u_x −3.58 %, drag +2.27 %; L2: −2.03 %, +0.24 % | met |
| B-inflow, L1 | peak 0.2: drag within 10 % of 1.3325 N; peak 0.3: more than 40 % off | +2.27 %; +86.8 % | met |
| F1, F2, F3, F4 at L1 | as for S | 2.3e-17; 2.0e-14, 3.2e-15; 3.1e-12; 2.3e-11 | met |
| R, L1, E × 1e4 and × 1e6 | max \|d\| E agrees within 1 % | 1.2e-8 | met |
| R, L1, E × 1e6 against `solve_navier_stokes_3d` around the undeformed plate | the interface force within 1e-5 relative | 2.1e-10 | met |

L1 values: u_x(A) 5.7832e-5 m and drag 1.36275 N in 4 coupling iterations; against Richter's printed 5.92e-5 to
5.95e-5 m and 1.327 to 1.33 N (reported, no gate) u_x is 2.3 to 2.8 % below and the drag 2.5 to 2.7 % above. At the
printed peak 0.3 m/s the drag is 2.4897 N, 1.83 times that at 0.2 m/s; the verification study reports a factor of
about 1.8. The claim is written as: B agrees at the corrected peak reported by the verification study.
At L2 both converge in 4 coupling iterations; as predicted, the drag lies above the reference and u_x below it,
as in Richter's own Q1 sequence. Against his printed values, L2's u_x is 0.7 to 1.2 % below and its drag 0.4 to
0.7 % above. F1 to F4 at L2 are 1.2e-15, 3.8e-14 and 1.6e-14, 9.9e-13 and 1.3e-12; T 2.4e-17.

**B-soft, a soft plate.** B has u_x of 6e-5 m on a plate 0.1 m thick, so it is in effect one-way coupled: it does
not test the mesh motion, large deformation or the solid's nonlinearity. B-soft is the same plate with μ_s / 100
(5e3 Pa, ν_s 0.4), peak 0.2 m/s, on L1 ("direct") and L2 ("gmres"); there is no published reference.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| B-soft, self-convergence | \|Q(L2) − Q(L1)\| / \|Q(L2)\| ≤ 5 % for u_x(A) and the drag | u_x(A) 5.6940e-3 m (L1), 5.7750e-3 m (L2): 1.40 %; drag 1.36167 N, 1.33420 N: 2.06 % | met |
| B-soft, the fixed point: one more fluid solve on the converged mesh and one more solid solve with its load | change of the interface displacement ≤ 10 × the coupling tolerance (1e-7) | 3.5e-10 (L1), 1.9e-10 (L2) | met |

Reported: both levels converge in 6 coupling iterations (predicted fewer than 20); the plate's largest
displacement is 9.4 % (L1) and 9.5 % (L2) of its thickness, its largest Green–Lagrange strain 2.0 % and 2.7 %; the
predicted u_x of about 6e-3 m within 3 % between the levels holds (5.8e-3 m, 1.4 %). F1 to F4 hold at both levels
(at L1 F4 is 3.2e-9, at L2 1.1e-12). B-soft moves the mesh by about a tenth of the plate's thickness and is solved
by the same coupling with no change of settings.

**Fault injections**, each patched in and run once (the faults of U are listed on the
[hyperelasticity page](hyperelasticity3d.md#st-venantkirchhoff-model-and-vertex-loads)):

| Fault | Run | Registered to be caught by | Outcome |
|---|---|---|---|
| the mesh not moved | S at B1 | S-a, lift beyond 1 % | caught: lift 44.8 % off (u_y +84 %) |
| the force sign flipped | S at B1 | S-a, u_y of the wrong sign | caught (by a convergence failure): no coupled state; the coupling oscillates and the moved mesh inverts a tetrahedron in iteration 31 (FsiConvergenceError). The prediction, a u_y of the wrong sign, was wrong |
| the viscous force left out of the interface force | S at B1 | S-a, drag | caught: drag 47.0 % off (and F4 3.5) |
| the solid's sides free (plane stress) | S at B1 | S-a, u_y by about 1 − ν² | caught: u_y +4.5 % against 2D (+6.4 % against the correct slab), less than the plane-stress 19 %: the bar is 2.5 times wider than thick |
| the half-domain force doubled | B L1 | B, drag about 2 × | caught: 2.7255 N, +105 % |

Tests: `tests/galerkin/test_fsi3d.py` (T, the extension, the residual, F1 on a small duct, the refusals; 25 s),
`tests/galerkin/test_hyperelastic_svk3d.py` (U; 1 s), and the slow `tests/galerkin/test_fsi3d_slab.py` (S-a and
S-c at B1, F, T; 3 min) and `tests/galerkin/test_fsi3d_plate.py` (B-inflow, F and R at L1; 18 min). B at L2, B-soft
and S at B2 are runs of the study, not tests.

## Cost

Measured on one thread (Linux, OPENBLAS/OMP_NUM_THREADS=1, four processes on four cores):

| Run | Flow unknowns, solver | Coupling iterations | Wall time | Peak memory (RSS) | Registered limit |
|---|---|---|---|---|---|
| S, B1 | 36,319, direct | 6 | 3.2 min | 0.62 GB | 15 min, 2 GB: met |
| S, B2 | 140,696, gmres | failed in iteration 0 | 21 min | 2.1 GB | 45 min, 4 GB: run did not complete |
| B, L1 | 28,549, direct | 4 | 3.7 min | 0.73 GB | 15 min, 2 GB: met |
| B, L2 | 200,550, gmres | 4 | 38.5 min | 3.88 GB | 3 h, 6 GB: met |
| B-soft, L1 | 28,549, direct | 6 | 7.9 min | 0.74 GB | none registered |
| B-soft, L2 | 200,550, gmres | 6 | 63.5 min | 3.95 GB | 3 h, 6 GB: met |

## Limits

- **The half-domain drag is half of the full plate's drag.** B computes z ≤ 0 with symmetry on z = 0; the force on
  the computed half plate, 1.3325 N in the reference, is half of the force on the whole plate.
- **B is in effect one-way coupled.** Its displacement (6e-5 m on a plate 0.1 m thick, strain 2e-4) is too small to
  test the mesh motion, large deformation or the nonlinearity of St. Venant–Kirchhoff; B-soft covers those, with
  no published reference (self-convergence only).
- S-a for u_y(A) is registered and not met at B1 (−1.81 % against 1 %; the flow's load on the bar). S-b, which was to
  show that difference fall on B2, is not decidable: the iterative solve stalls on the B2 slab (edge ratio 43.6; the
  engine is validated to 4), and "direct" would need about 14 GiB. Equal layers cannot bring a footprint whose edges
  range by a factor of 47 to an edge ratio of 4 (the best is 7.25). A thin slab with a graded footprint needs
  "direct".
- The cost is that of one flow solve per coupling iteration (each started from the previous velocity) plus one solid
  Newton solve; see [Cost](#cost). "direct" is limited by memory: above 150,000 flow unknowns the solver warns with
  the estimate; use "gmres" there.
- The fluid's interface edges are straight (the P2 lift of the moved vertices), while the solid's are P2: their
  midpoints can differ by the curvature of the deformed interface over one edge. The solid's interface midpoints
  take no fluid load (Tᵀ); the load converges with the mesh like the interpolation it is the transpose of.
- The default 1/volume mesh stiffness does not reproduce an affine motion on unequal element volumes (2.5e-2 on a
  perturbed grid; registered, not met, see Validation); `mesh_stiffness="uniform"` does.
- Steady states only; no transient 3D coupling, no added-mass treatment, no body force on the fluid, one fluid and
  one solid region. St. Venant–Kirchhoff loses stability in strong compression.
- The coupling is partitioned; a strongly added-mass-dominated problem may converge slowly or not at all.
