# 3D steady fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi3d.md)

[Documentation home](../../README.md)

`galerkin.fsi3d` couples the steady incompressible flow of [`galerkin.navier_stokes3d`](navier_stokes3d.md) with a
large-deformation solid of [`galerkin.hyperelasticity3d`](hyperelasticity3d.md) (St. Venant–Kirchhoff by default)
on one conforming tetrahedral mesh with a fluid and a solid region, in SI units. It is the 3D counterpart of the
steady coupling of [2D FSI](fsi.md). Documents run it as [`fsi.steady3d`](../simcase/fsi3d.md).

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
     `(None, None, 0.0)` the mesh slides in the plane and only its normal component is held. A free component that
     is not tangent to the face stays held: on an outflow `(None, 0.0, 0.0)` normal to x the mesh keeps its x.
  2. The flow is solved on the moved mesh, with no-slip on the interface, starting from the previous iteration's
     velocity.
  3. The fluid's force on the interface is the discrete momentum residual at its interface P2 nodes (vertices and
     edge midpoints; consistent nodal forces). At an interface node that also lies on another fluid face (an edge
     node of the interface) the residual is the reaction of the whole boundary around the node, so the other face's
     share is taken out: the load of its traction on a traction face, zero on a face without data, and on a face with
     a prescribed velocity, in the components it holds, the integral of its discrete traction
     σ_h n = (−p_h I + μ(∇u_h + ∇u_hᵀ)) n against the node's P2 basis function over that face (zero in a free
     component, its natural traction). At the other interface nodes the load is the residual unchanged. The integral
     is exact where the discrete stress is (a fluid at rest under a pressure, Couette and Poiseuille flow), so those
     loads stay exact at the edge nodes too (gates A and Q). An earlier version handed the whole residual to the
     solid: where the solid let an interface edge node move, the neighbouring face's reaction over-loaded it (the plug
     of gate A took 1 + 2/(3n) times its pressure load at n cells per metre, and its edges sank up to 1.62 times too
     far).
  4. **The transfer.** The fluid's interface position is the linear interpolation T of the solid's interface vertex
     values: an edge midpoint takes the mean of its two end vertices, because the fluid's P2 mesh is the lift of its
     moved vertices. Each fluid interface P2 force loads the solid's P2 node at the same place, vertex to vertex and
     edge midpoint to edge midpoint, as in the 2D coupling; the total force is handed over exactly. The loads enter
     `solve_hyperelastic_3d` as `force={node: (f_x, f_y, f_z)}`. An earlier version handed each midpoint force half
     to each end vertex (Tᵀ). That keeps the total force, but the quadratic solid does not keep its interface
     midpoints on the chords, so a pressure reached it as point loads at its vertices, where the consistent load of
     a uniform pressure is zero; the solid dented and the coupling read the dents back (gates P and C below).
  5. The solid is solved in one load step to the relative residual 1e-10 (`SOLID_TOLERANCE`).
  6. IQN-ILS (interface quasi-Newton with an inverse least-squares Jacobian, QR-filtered columns; the default) or
     Aitken relaxation updates d, both starting with the relaxation 0.5. The iteration stops when the change of d
     is at most `relative_tolerance` (1e-8) of its size. After `iteration_limit` (50) updates `FsiConvergenceError`
     is raised with the change history and no result.
- **Forces.** `fluid_boundary_force_3d(result, tags, *, mass_density, dynamic_viscosity)` sums the same residual over
  the P2 nodes of face tags of a `NavierStokes3DResult` (minus the residual: the force of the fluid on the wall).
  The residual has no body-force or traction term, and at the nodes the tags share with other faces it holds their
  share as well; the coupling leaves the other faces' share out of the interface force (step 3). Given the flow's
  `prescribed_velocity` and `traction` (keywords; the interface of a coupled flow as a no-slip tag), the function
  leaves the other faces' share out in the same way, F = −Σ (R − N − B) over the tags' nodes, with N the traction
  load of faces not in the tags and B the discrete traction of prescribed-velocity faces not in the tags; the
  interface's force is then the sum of `fluid_interface_force` (`tests/galerkin/test_fsi3d.py`).
- **Load steps.** With `load_steps=n` the inflow and the tractions are ramped in n equal steps; each step is coupled
  to the tolerance from the state of the step before.
- **Outflow.** A fluid face without data is traction free in the symmetric-gradient form, (−p I + 2μ ε(u)) n = 0.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.Mesh3D` with exactly the regions `fluid_region` and `solid_region` (default "fluid" and "solid"), every exterior face tagged; build a slab with `meshine.extrude` and `galerkin.from_mesher` |
| `mass_density`, `dynamic_viscosity` | the fluid's constants > 0 |
| `prescribed_velocity` | `{tag: value}` on the fluid's exterior face tags, as in `solve_navier_stokes_3d` (a 3-vector with `None` for a free component, or a callable of the points); at least one fluid tag must leave its normal velocity free |
| `traction` | `{tag: value}` on fluid faces: the traction σn in Pa, as in `solve_navier_stokes_3d` |
| `youngs_modulus`, `poisson_ratio`, `model` | the solid's material; `model=None` is `StVenantKirchhoff()` |
| `prescribed_displacement` | `{tag: (u_x, u_y, u_z)}` in m on the solid's exterior face tags, `None` for a free component; it holds every P2 node of those faces |
| `coupling` | "iqn-ils" (default) or "aitken" |
| `relative_tolerance`, `iteration_limit` | the coupling's stopping rule (1e-8, 50) |
| `mesh_stiffness` | "volume" (1/volume, the default) or "uniform" |
| `solver`, `schur_complement` | the flow's linear solver, as in `solve_navier_stokes_3d`: "direct" (default) or "gmres" |
| `load_steps` | the number of equal steps of the ramp of the inflow and the tractions (1) |
| `on_iteration` | None, or a callable given a read-only mapping after every coupling iteration (`load_step`, `load_steps`, `iteration`, `change`, `converged`; at a converged load step also `interface_displacement`, `flow` and `solid`), for progress records; it changes no computed number (checked bit for bit) |

Refused: a moved fluid mesh that inverts a tetrahedron (`FsiConvergenceError` naming it); fluid and solid regions
that share no interface (ValueError); a third region (ValueError naming it); a tag named "interface" in the mesh or
in `prescribed_velocity` (it is reserved for the shared faces); a fluid enclosed by prescribed velocities, every
fluid tag holding its normal velocity (ValueError; a face with no data, a traction or a free normal component, such
as `(None, 0.0, 0.0)` on a face normal to x, keeps the fluid open); tags that are not exterior faces of the right
region. A flow or solid solve
that fails raises `FsiConvergenceError` with that error chained. A "direct" request above 150,000 flow unknowns
warns (`ResourceWarning`) with its estimated memory, the measured 9.2 GiB at 115,700 unknowns scaled with the square
of the unknowns. "gmres" on a fluid mesh whose edge ratio exceeds 4 warns before the first solve, and a converged
moved fluid tetrahedron below 0.3 of its reference volume warns (`UserWarning`, `SQUEEZE_WARNING`).

`region_submesh_3d(mesh, region)` extracts one region with its tags and an "interface" tag (wound out of the region).
`momentum_residual_3d(flow, *, mass_density, dynamic_viscosity)` gives the momentum residual at the P2 nodes and
∫ρ(u·∇)u dx by the same quadrature (the pieces of the momentum balance F4), `traction_load_3d(flow, traction)` the
consistent load of a traction, `edge_ratio_3d(mesh)` the largest edge ratio of a tetrahedron, the measure of the
"gmres" warning (`EDGE_RATIO_LIMIT`, 4), and `thin_cell_ratio_3d(mesh)` the largest cell length over cell
thickness, the measure of the thin-solid warning (`THIN_CELL_RATIO`, 4.5).

## Results

`SteadyFsi3DResult` holds `flow` (the `NavierStokes3DResult` on the deformed fluid mesh), `solid` (the
`NeoHookean3DResult` of `solve_hyperelastic_3d`, whatever the model) on `solid_mesh`, the reference `fluid_mesh`,
the maps from region to mesh nodes, the fluid's interface P2 nodes with their forces (`fluid_interface_nodes`,
`fluid_interface_force`, N), the solid's nodes at the same places with the loads handed to them (`interface_nodes`,
`interface_force`, N), the `coupling_history` of the last load step, the `load_step_histories` and the
`smallest_volume_ratio` of the moved fluid mesh.

## Validation

The cases, gates and predictions were registered on 2026-12-23 before any coupled 3D run, with two amendments
before the first run; no threshold was changed afterwards. A third amendment, after an independent review, replaced
the Tᵀ transfer by the node-to-node transfer, withdrew the gate T (the work identity of Tᵀ), added the gates P and
C, and had every coupled gate rerun; the tables give the numbers of the rerun, with the earlier ones where they
moved. A gate that fails is marked in bold in the verdict column, with its number. Unit gates of the pieces:

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| the transfer: each fluid interface P2 node and the solid node it loads (small duct, S, B) | the same place | 0 m apart | met |
| P, pressure on a cube: a unit P2 solid cube (2³ Kuhn cells) on rollers under a fluid box at rest whose top carries the traction (0, 0, −p), against the closed form a (λ + 2μ)(a² − 1)/2 = −p, ν 0.3 and 0.49 | every interface vertex's u_z within 1e-6 | 7.5e-12; 6.3e-11 (with Tᵀ: 1.21 and 10.9, mean u_z 1.81 and 8.69 times the exact) | met |
| C, a compliant layer: a channel 1 × 0.1 m over a solid layer 0.1 m thick (28 × 6 cells, clamped base and ends), extruded one layer of 0.05 m, against `solve_fsi_steady_2d` on the same section | interface u_y at x = 0.5 m and largest \|u_y\| within 2 %, mean inflow pressure within 1 % | 0.05 %, 0.25 %; 0.02 % (with Tᵀ: 65 %, 66 %; 0.11 %) | met |
| the extension of an affine motion held on the boundary, on a Kuhn grid with its interior nodes moved at random (volumes 0.26 to 1 of the largest) | reproduced within 1e-12 | uniform stiffness 3.8e-16; default 1/volume stiffness 2.5e-2 | uniform stiffness: met (3.8e-16); default 1/volume stiffness: 2.5e-2, **registered, not met** |
| U, the St. Venant–Kirchhoff model and the nodal load | see [3D hyperelasticity](hyperelasticity3d.md#st-venantkirchhoff-model-and-nodal-loads) | | met |
| inputs: `(None, 0, 0)` on an outflow normal to x is open; `load_steps` 1 and 3 on P give the same state | accepted; within 1e-6 | accepted; 2.3e-16 | met |
| A, a plug: a solid plug (1, 2) × (−1, 0) × (1, 2) in the floor of a fluid box (0, 3) × (0, 1) × (0, 3) at rest with the traction (0, −p, 0) on its top; the plug's top, the interface, is flush with the floor, so its edge nodes lie on the floor's wall; plug sides on rollers, base u_y = 0; n = 2, 4, 6 cells per metre | load p·A within 1e-10 and every interface vertex's u_y within 1e-6 of the closed form, at p = 10 Pa, at 1e5 Pa (large displacement) and with every length × 1e-3 | load 1 to 1e-15, u_y 7.5e-12 (n = 2, 4, 6); 1.0e-13 at 1e5 Pa; 7.5e-12 at 1e-3 (before the fix: load 1.333, 1.167, 1.111; mean u_y 1.44, 1.22, 1.14 and edge u_y up to 1.62, 1.40, 1.30 times the exact) | met |
| Q, Couette and Poiseuille: the exact flow u = U y/H + G y(H − y) in a duct over a solid floor (prescribed inflow, moving lid, slip sides, the exact traction on the outflow) | every interface nodal force within 1e-10 of the largest exact consistent nodal load | 7.2e-15, at the 40 edge nodes 5.1e-15 (before the fix: 0.53 at the edge nodes, 7.2e-15 at the others) | met |
| the outflow's mesh with `(None, 0, 0)` (gate C's section, soft layer E = 1e3 Pa) | the outflow vertices keep x | kept (before: moved by up to 1.8e-5 m for a solid motion of 8.2e-4 m; the velocity changed by 6.3e-5 of its largest value, the inflow pressure by 5e-6) | met |

**B, a compliant layer with roller ends against 1D lubrication.** Gate C's section (channel 1 m × 0.1 m over a layer
0.1 m thick, E = 1e4 Pa, ν 0.3, ρ = μ = 1, mean inflow 0.01 m/s, parabolic inflow, open outflow, no-slip top; ny 4 in
the fluid and 2 in the solid), extruded one layer, with the layer's ends on rollers (u_x = 0, u_z = 0 on the front and
back) instead of clamped and its base clamped. Reference: 1D lubrication with the wall moved by the confined
compression of the layer, dp/dx = −12 μ q / h(x)³, h = H + p t/(λ + 2μ), p(L) = 0, u_y = −p t/(λ + 2μ). Registered
with the edge-node load, before its runs: the largest interface |u_y| within 1.5 % of lubrication (the value at
x = 0). The parabolic inflow is negative below the floor, where the inflow's edge node moves with the layer, so every
first run failed in coupling iteration 1; the inflow profile was clipped to zero below the floor (max(profile, 0)).
Max |u_y| over lubrication, before and after the edge-node load:

| nx | before | after | verdict |
|---|---|---|---|
| 28 | 0.977 | 0.985 | met |
| 56 | 0.975 | 0.984 | **registered, not met** (1.63 %) |
| 112 | 0.975 | 0.983 | **registered, not met** (1.67 %) |

- u_y at x = 0.5 m is 0.992 of lubrication at every nx, before and after.
- With clamped ends (as gate C) the results are unchanged to every digit by the edge-node load: the edge nodes are
  held there.
- An independent check reported 1.81, 1.46 and 1.24 before the fix; these numbers were not reproduced, and the
  differences of setup are not known.
- The likely cause of the remaining 1.6 % is the 1D model's end: a roller end is not a symmetry plane for the flow.
  This was not determined.

Every benchmark below bends a plate or a bar. A bending load acts through its resultant and its moment, which Tᵀ
keeps, while a pressure that squeezes a body acts through its distribution over each face; that is why S, B and
B-soft did not show the fault of Tᵀ, and P and C do.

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
| S-a, B1: u_x(A), u_y(A), drag, lift against 2D | each within 1 % | u_x +0.14 %, u_y −1.84 %, drag −0.007 %, lift −0.11 % (with Tᵀ: +0.46 %, −1.81 %, −0.008 %, −0.12 %) | u_x, drag, lift met; u_y **registered, not met** (1.84 %; cause: the flow's load on the bar, whose lift is 0.85 % lower on the slab) |
| S-b, the 3D–2D difference at B2 against B1, each quantity | smaller at B2 | no B2 state | **not decidable**: the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4) |
| S-c, max \|u_z\| / max \|u\| of the fluid | ≤ 1e-2 at B1 and B2, smaller at B2 | B1 1.55e-3; no B2 state | B1 met; B2 part **not decidable**: the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4) |
| F1, the sum of the solid's loads against the fluid's interface force | ≤ 1e-13 per component, relative to the total | 0 (the same numbers) | met |
| F2, the solid's internal force on its free interface components against the applied load; the support reactions against the total load | ≤ 1e-9 of the load norm | 4.8e-13; 6.0e-14 | met |
| F3, the flow solver's normalized residual at the coupled state | ≤ 1e-10 | 8.4e-13 | met |
| F4, the residual forces of every prescribed row against ∫ρ(u·∇)u dx | ≤ 1e-8 of the drag | 9.2e-12 | met |

B1 values: u_x(A) 2.2739e-5 (2D 2.2707e-5), u_y(A) 7.9598e-4 (2D 8.1092e-4), drag 14.2812 (14.2822), lift 0.76522
(0.76603) N/m, in 6 coupling iterations (the 2D Aitken coupling takes 11). The predicted u_y within 0.5 % was not
met. The miss is not caused by the transfer: it was −1.81 % with Tᵀ and is −1.84 % with the node-to-node transfer.
Measurements made after the run, none of them a gate, locate it: the slab's solid alone under a uniform load
differs from 2D by 0.03 % in u_y(A); around the rigid body the slab's lift on the bar is 0.85 % below the 2D lift.
A later post hoc measurement separates the two sides at two levels each. The solid alone, loaded with the 2D interface
force, differs from 2D by +0.042 % at B1 and +0.011 % at B2. The flow around the bar held at the 2D shape gives a bar
lift −1.29 % below 2D at B1 and −0.38 % with the near-body cell size halved. So the miss is the fluid mesh's
discretization error, and it falls with refinement.
The difference is in the flow's load on the bar on the split prisms, a discretization error. Against the published
Turek–Hron values (u_x 2.2705e-5, u_y 8.2088e-4, drag 14.2943, lift 0.76375, reported, no gate) the B1 slab is
+0.15 %, −3.0 %, −0.09 % and +0.19 %.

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
| B, L2 against 5.998e-5 m and 1.3325 N | \|error\| ≤ 5 % for u_x(A) and the drag | u_x(A) 5.8788e-5 m (−1.99 %), drag 1.33564 N (+0.24 %) (with Tᵀ: −2.03 %, +0.24 %) | met |
| B, L1 to L2 | the absolute error falls for both | L1: u_x −3.71 %, drag +2.27 %; L2: −1.99 %, +0.24 % (with Tᵀ: −3.58 %, −2.03 % for u_x) | met |
| B-inflow, L1 | peak 0.2: drag within 10 % of 1.3325 N; peak 0.3: more than 40 % off | +2.27 %; +86.8 % | met |
| F1, F2, F3, F4 at L1 | as for S | 0; 3.1e-14, 3.4e-15; 3.2e-12; 2.2e-11 | met |
| R, L1, E × 1e4 and × 1e6 | max \|d\| E agrees within 1 % | 1.3e-8 | met |
| R, L1, E × 1e6 against `solve_navier_stokes_3d` around the undeformed plate | the interface force within 1e-5 relative | 2.0e-10 | met |

L1 values: u_x(A) 5.7754e-5 m and drag 1.36275 N in 4 coupling iterations; against Richter's printed 5.92e-5 to
5.95e-5 m and 1.327 to 1.33 N (reported, no gate) u_x is 2.4 to 2.9 % below and the drag 2.5 to 2.7 % above. At the
printed peak 0.3 m/s the drag is 2.4897 N, 1.83 times that at 0.2 m/s; the verification study reports a factor of
about 1.8. The claim is written as: B agrees at the corrected peak reported by the verification study. B hardly moves with
the transfer (u_x by 0.1 % at L1 and 0.04 % at L2, the drag by less than 1e-5): a plate in bending is carried by the
resultant and the moment of its load.
At L2 both converge in 4 coupling iterations; as predicted, the drag lies above the reference and u_x below it,
as in Richter's own Q1 sequence. Against his printed values, L2's u_x is 0.7 to 1.2 % below and its drag 0.4 to
0.7 % above. F1 to F4 at L2 are 0, 6.8e-14 and 1.8e-14, 7.9e-13 and 3.5e-13.

**B-soft, a soft plate.** B has u_x of 6e-5 m on a plate 0.1 m thick, so it is in effect one-way coupled: it does
not test the mesh motion, large deformation or the solid's nonlinearity. B-soft is the same plate with μ_s / 100
(5e3 Pa, ν_s 0.4), peak 0.2 m/s, on L1 ("direct") and L2 ("gmres"); there is no published reference.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| B-soft, self-convergence | \|Q(L2) − Q(L1)\| / \|Q(L2)\| ≤ 5 % for u_x(A) and the drag | u_x(A) 5.6867e-3 m (L1), 5.7772e-3 m (L2): 1.57 % (1.40 % with Tᵀ); drag 1.36177 N, 1.33411 N: 2.07 % | met |
| B-soft, the fixed point: one more fluid solve on the converged mesh and one more solid solve with its load | change of the interface displacement ≤ 10 × the coupling tolerance (1e-7) | 2.5e-10 (L1), 1.5e-10 (L2) | met |

Reported: both levels converge in 6 coupling iterations (predicted fewer than 20); the plate's largest
displacement is 9.2 % (L1) and 9.4 % (L2) of its thickness, its largest Green–Lagrange strain 2.1 % and 2.7 %; the
predicted u_x of about 6e-3 m within 3 % between the levels holds (5.8e-3 m, 1.6 %). F1 to F4 hold at both levels
(at L1 F4 is 2.5e-9, at L2 2.7e-13). B-soft moves the mesh by about a tenth of the plate's thickness and is solved
by the same coupling with no change of settings.

**Fault injections**, each patched in and run once (the faults of U are listed on the
[hyperelasticity page](hyperelasticity3d.md#st-venantkirchhoff-model-and-nodal-loads)):

| Fault | Run | Registered to be caught by | Outcome |
|---|---|---|---|
| the mesh not moved | S at B1 | S-a, lift beyond 1 % | caught: lift 44.8 % off (u_y +84 %), as with Tᵀ |
| the force sign flipped | S at B1 | S-a, u_y of the wrong sign | caught (by a convergence failure): no coupled state: the coupling does not converge in 50 iterations (last change 1.9e-2; FsiConvergenceError; with Tᵀ the moved mesh inverted a tetrahedron in iteration 31). The prediction, a u_y of the wrong sign, was wrong |
| the viscous force left out of the interface force | S at B1 | S-a, drag | caught: drag 47.0 % off (and F4 3.5), as with Tᵀ |
| the solid's sides free (plane stress) | S at B1 | S-a, u_y by about 1 − ν² | caught: u_y +4.8 % against 2D (+6.8 % against the correct slab; with Tᵀ +4.5 % and +6.4 %), less than the plane-stress 19 %: the bar is 2.5 times wider than thick |
| the half-domain force doubled | B L1 | B, drag about 2 × | caught: 2.7255 N, +105 % |
| the Tᵀ transfer of the earlier version (amendment 3) | P and C | P, C beyond 10 % | caught: P 1.21 (ν 0.3) and 10.9 (ν 0.49); C 65 % |

Tests: `tests/galerkin/test_fsi3d.py` (the transfer, P, C, the extension, the residual, F1 on a small duct, the
inputs, refusals and warnings; 45 s), `tests/galerkin/test_fsi3d_edges.py` (A and Q; 13 s), `tests/galerkin/test_hyperelastic_svk3d.py` (U; 2 s), and the slow
`tests/galerkin/test_fsi3d_slab.py` (S-a and S-c at B1, F; 4 min) and `tests/galerkin/test_fsi3d_plate.py`
(B-inflow, F and R at L1; 17 min). B at L2 and B-soft are runs of the study, not tests.

## Cost

Measured on one thread (Linux, OPENBLAS/OMP_NUM_THREADS=1, three or four processes on four cores), in the rerun of
amendment 3:

| Run | Flow unknowns, solver | Coupling iterations | Wall time | Peak memory (RSS) | Registered limit |
|---|---|---|---|---|---|
| S, B1 | 36,319, direct | 6 | 3.8 min | 0.60 GB | 15 min, 2 GB: met |
| S, B2 | 140,696, gmres | failed in iteration 0 | 21 min | 2.1 GB | 45 min, 4 GB: run did not complete |
| B, L1 | 28,549, direct | 4 | 4.5 min | 0.72 GB | 15 min, 2 GB: met |
| B, L2 | 200,550, gmres | 4 | 48.6 min | 3.86 GB | 3 h, 6 GB: met |
| B-soft, L1 | 28,549, direct | 6 | 5.7 min | 0.78 GB | none registered |
| B-soft, L2 | 200,550, gmres | 6 | 76.1 min | 4.01 GB | 3 h, 6 GB: met |

## Limits

- **The half-domain drag is half of the full plate's drag.** B computes z ≤ 0 with symmetry on z = 0; the force on
  the computed half plate, 1.3325 N in the reference, is half of the force on the whole plate.
- **B is in effect one-way coupled.** Its displacement (6e-5 m on a plate 0.1 m thick, strain 2e-4) is too small to
  test the mesh motion, large deformation or the nonlinearity of St. Venant–Kirchhoff; B-soft covers those, with
  no published reference (self-convergence only).
- S-a for u_y(A) is registered and not met at B1 (−1.84 % against 1 %). It is the fluid mesh's discretization error:
  halving the near-body cell size reduces the bar lift difference from −1.29 % to −0.38 % (post hoc). S-b, which was to
  show that difference fall on B2, is not decidable: the iterative solve stalls on the B2 slab (edge ratio 43.6; the
  engine is validated to 4), and "direct" would need about 14 GiB. Equal layers cannot bring a footprint whose edges
  range by a factor of 47 to an edge ratio of 4 (the best is 7.25). A thin slab with a graded footprint needs
  "direct".
- The cost is that of one flow solve per coupling iteration (each started from the previous velocity) plus one solid
  Newton solve; see [Cost](#cost). "direct" is limited by memory: above 150,000 flow unknowns the solver warns with
  the estimate; use "gmres" there.
- The fluid's interface edges are straight (the P2 lift of the moved vertices), while the solid's are P2: their
  midpoints can differ by the curvature of the deformed interface over one edge. The fluid sees only the solid's
  interface vertices.
- **A solid thin compared with its cells locks in bending.** One layer of P2 tetrahedra in a clamped square plate
  (L = 1 m, n × n × 1 Kuhn cells, a uniform pressure in the linear range), centre deflection over Kirchhoff's
  0.00126 q L⁴/D:

  | cells n | 4 | 8 | 12 | 16 | 24 |
  |---|---|---|---|---|---|
  | t/L = 0.05 (cell length over thickness 5.1, 2.6, 1.8, 1.5, 1.4) | 0.61 | 0.95 | 1.00 | 1.01 | 1.02 |
  | t/L = 0.02 (12.5, 6.3, 4.2, 3.2, 2.2) | 0.27 | 0.81 | 0.93 | 0.97 | 0.99 |
  | t/L = 0.005 (50, 25, 16.7, 12.5, 8.4) | 0.03 | 0.35 | 0.70 | 0.86 | 0.96 |

  `solve_fsi_steady_3d` warns (UserWarning) when a solid tetrahedron is more than `THIN_CELL_RATIO` = 4.5 times as
  long as it is thick (the square root of the ratio of the middle to the smallest principal second moment of its
  vertices; about h/t for the cells of a plate, about 1 for a cell long in one direction only, as in a slab one
  layer deep). Every case of the table at or below 4.5 reached at least 0.93 of Kirchhoff; the cases above it range
  from 0.03 to 0.96, so the warning can also fire on a solid that does not bend. Refine along the plate or put more
  cells across its thickness.
- An interface edge node on a face with a prescribed velocity moves with the solid unless the solid holds it, and
  the face's velocity is evaluated where the node has moved: it must be zero there (the no-slip interface). A
  profile that is not zero below a floor the solid presses down is refused with a ValueError that names the face
  and the remedy (hold the edge, or a profile that is zero where the interface can meet the face).
- A fluid face that lies on the solid's boundary but shares no nodes with it is not part of the interface; it warns
  (UserWarning) with its tag and what it gets (zero traction without data), and the solid's side of it is not
  loaded. Merge the duplicate nodes.
- A solid that leaves the fluid's slip plane (a solid side free where the fluid has slip) is not detected; give the
  solid the same constraint there.
- Squeezed fluid cells are only reported: a converged moved tetrahedron below 0.3 of its reference volume warns,
  nothing more.
- There is no stability check of the steady state: the coupling finds a fixed point, not whether it is stable.
- The only continuation is `load_steps` (a ramp of the inflow and the tractions); there is no path following
  through limit points.
- The default 1/volume mesh stiffness does not reproduce an affine motion on unequal element volumes (2.5e-2 on a
  perturbed grid; registered, not met, see Validation); `mesh_stiffness="uniform"` does.
- Steady states only; no transient 3D coupling, no added-mass treatment, no body force on the fluid, one fluid and
  one solid region. St. Venant–Kirchhoff loses stability in strong compression.
- The coupling is partitioned; a strongly added-mass-dominated problem may converge slowly or not at all.
