# Steady 3D flow documents (`flow.stokes3d`, `flow.navier_stokes3d`)

[한국어](../../locales/ko/pages/packages/simcase/flow3d.md)

`flow.stokes3d` solves steady creeping (Stokes) flow of an incompressible viscous fluid in one version 1
component of dimension `3d`. The solve is galerkin's [`solve_stokes_3d`](../galerkin/stokes3d.md) on
Taylor–Hood tetrahedra, quadratic (P2) velocity and linear (P1) pressure, by sparse LU. Inertia is absent:
the model holds for Reynolds numbers well below 1. `flow.navier_stokes3d` adds inertia (below). If the material gives a `mass_density`, a run of
`flow.stokes3d` warns with `W-CREEPING-INERTIA` where the inertia would change the pressure drop or the flow rate; see
[what creeping flow leaves out](flow2d.md#inertia-that-creeping-flow-leaves-out), also for what is not judged.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Creeping flow in a square duct (3D)",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 6},
    "background": {"material": null},
    "features": [{"name": "fluid", "type": "layers", "z0": 0,
                  "layers": [{"name": "fluid", "thickness": 6, "material": "water"}]}]}}},
  "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s"}},
  "physics": {"flow": {
    "type": "flow.stokes3d",
    "prescribed_velocity": {
      "z0": ["0 m/s", "0 m/s", "1 mm/s"],
      "left": ["0 m/s", "0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s", "0 m/s"],
      "bottom": ["0 m/s", "0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s", "0 m/s"]},
    "traction": {"z1": ["0 Pa", "0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.25 mm"}
}
```

This is `examples/simcase/flow_duct_stokes3d.json`.

## Navier–Stokes (`flow.navier_stokes3d`)

`flow.navier_stokes3d` takes the same documents with `"type": "flow.navier_stokes3d"` and a `mass_density`
(kg/m³, > 0) for every fluid material, and solves steady flow with inertia with galerkin's
[`solve_navier_stokes_3d`](../galerkin/navier_stokes3d.md): Picard steps from the Stokes flow, then Newton
steps to a normalized residual of 1e-10, every linear system by sparse LU. The summary adds
`newton_residuals` (every step) and `iteration_count`; a flow the Stokes start already solves takes no step.
An iteration that does not converge is refused, `E-DOMAIN` at the physics entry, with its steps: lower the
velocity or the density, or raise the viscosity. A document cannot continue from a lower Reynolds number.
In a straight duct above a Reynolds number of 2300 the refusal also [says so](#reynolds-number-of-a-straight-duct).
`examples/simcase/flow_duct_navier_stokes3d.json` is the entry flow into the same duct, 8 mm long, at
Re = ρUa/μ = 10.

## Input

- Geometry: one version 1 component of dimension `3d`, meshed on the route of `thermal.steady3d`: a lone
  `layers` feature of slab layers takes the meshine.extrude route (its sides are `left`, `right`, `bottom`,
  `top`, `z0` and `z1`), any other component the meshloom route. `mesh.element_size` is required. The fluid
  fills every meshed region.
- Materials: `dynamic_viscosity` (Pa s, > 0) for every meshed region's material, and `mass_density`
  (kg/m³, > 0) for `flow.navier_stokes3d`.
- `prescribed_velocity` `{boundary: [ux, uy, uz]}`, at least one; a wall is `[0, 0, 0]` m/s. Every
  component is prescribed: a slip (free) component is not taken by a document.
- `traction` `{boundary: [tx, ty, tz]}`: the stress σn on the boundary, n pointing out of the fluid. A
  pressure outlet at gauge pressure p is the traction −p n written out.
- `body_force_density` `[fx, fy, fz]` N/m³, constant (gravity is ρg written out).
- A boundary name is what the 3D mechanics types take: an extrude side, a face tag, a selection or a builder
  part. A name in both `prescribed_velocity` and `traction`, or two names sharing a mesh face, is refused.
- Every exterior face no name covers is stress-free (traction 0): fluid may cross it. Each such boundary is
  reported as `I-DEFAULT-BOUNDARY`.
- The study is `{"type": "single"}`; `results.plots` is false.

## Shared edges: the order of `prescribed_velocity` decides

A point two `prescribed_velocity` names both hold (the edge where an inlet meets a wall) takes the value of
the name written first in the document; galerkin refuses a point with two values. The later name is handed
to galerkin as a function that returns the earlier value at those points. The summary counts, per name, the
points it took from each earlier name (`corner_points_taken_from`).

**Write the walls first.** Write an inlet before them only if the walls are parallel to its velocity and it has so few
elements that the run warns about its flow rate. The shipped ducts write the inlet first, which is harmless there:
their walls are parallel to the flow, so the walls' edges slide along themselves, and both orders give the same developed flow.

**The inlet carries the flow you prescribe in either order.** With the walls first, the inlet's edge is at rest, and that alone
would lose 20.8, 16.7, 10.4 and 8.3 % of a 1 × 1 mm duct's flow at 0.5, 0.333, 0.25 and 0.167 mm. The velocity normal to the inlet
is therefore multiplied, at all of the inlet's own points, by the one factor that restores its flow (1.26, 1.20, 1.12 and
1.09 there); the fields show it. An inlet written first, and a boundary that moves along itself, are not changed at all.

The summary's `prescribed_flow` gives, for each name whose velocity has a net flow, the `requested` and the `actual` outward
flow rate, the `velocity_factor` and the number of `corrected_points`. A factor that would exceed 1.5, as with one element
across the inlet, is not applied: the values stay as written and the run adds the warning `W-PRESCRIBED-FLOW`, as for any
difference above 1 %. Refine the mesh near the walls, or, if they
are parallel to the inlet's velocity, write the inlet first.

**An inlet written first can leak through the walls**, because their edge points then move with it. Fluid crosses every wall
that is not parallel to the inlet's velocity: with (1, 0.5, 1) mm/s into a square duct at 0.5 mm, 4.2 and 8.3 % of the inlet's
flow in through some walls and out through others. A round pipe leaks too, because its mesh wall is made of flat facets
that are not all parallel to the axis: 2.7, 0.65 and 0.29 % at 0.5, 0.25 and 0.167 mm in a 1 mm pipe. A leak through a name
without a prescribed flow that exceeds 1 % of the largest prescribed flow rate adds `W-PRESCRIBED-FLOW` at that name; a
smaller one shows only in its flow rate. With the walls first nothing crosses them.

## Corner tetrahedra are split

Taylor–Hood loses its inf-sup stability on a tetrahedron whose four vertices all carry a prescribed
velocity, and galerkin refuses it; such tetrahedra appear where prescribed boundaries meet. This kind splits
each at its centroid into four before the solve: no face is split (the mesh stays conforming), the new node is
interior, the region is kept. The summary gives the count (`split_corner_tetrahedra`); the result's mesh is the
split mesh. The split is deterministic.

## Refused

- A `2d` or `axisymmetric` component (those take `flow.stokes2d` and `flow.navier_stokes2d`).
- `element_order` and `initial_velocity`: the document solves Taylor–Hood from the Stokes flow. `supports` and
  `gauge_pressure`, the mechanics keys, are refused by name. For `solver`, `relative_tolerance` and
  `schur_complement`, see [Solver choice](#solver-choice).
- A mesh above the chosen solver's bound (3 unknowns per P2 node and 1 per vertex): `E-MESH-COUNT` at
  `mesh.element_size`, before the solve.
- galerkin's own refusals after meshing (a nonzero net flux with every face prescribed), `E-CONTRACT` at the
  physics entry, in its words.

## Solver choice

The physics entry takes `"solver"`:

- `"direct"`, the default: sparse LU, as before.
- The type's iterative solver: `"minres-amg"` for `flow.stokes3d` (MINRES with an AMG velocity block), and `"gmres"`
  for `flow.navier_stokes3d` and `flow.transient_navier_stokes3d` (GMRES in each Newton step).

### Requirements and options

- **PyAMG:** the iterative solvers need it, through `pip install "galerkin[amg]"`. Without it, the document is
  refused before meshing with `E-DEPENDENCY-MISSING` at `physics.<name>.solver`, naming that command.
- **`relative_tolerance`:** for `"minres-amg"` only, at most `max(1e-10, 1e-6 / r)`. Here r is the largest
  viscosity of the fluid regions over the smallest: 1e-6 for one material, and only the default 1e-10 or tighter
  from r = 1e4. A looser value is `E-DOMAIN` at `physics.<name>.relative_tolerance`, naming r and the limit.
- **`schur_complement`:** for `"gmres"` only, passed to galerkin.
- Another type's solver, plain `"minres"`, an unknown name, or one of these keys with `"direct"` is refused by
  name.
- **No convergence:** an iterative solve that does not converge is `E-DOMAIN` at `physics.<name>.solver`, in
  galerkin's words, and names `"direct"` as the next step. Nothing falls back to direct.
- **Results:** the summary gives `linear_iterations`, the count of each linear solve, and for Stokes also
  `linear_relative_residual`. They are reported, not part of the result's meaning.

**Which to choose.** Take the iterative path from about 6,000 tetrahedra, and direct below. It is faster from
about 2,000 (Stokes) or 3,000 (Navier–Stokes) tetrahedra, and both faster and smaller from about 6,000. The engines'
iterative solvers are validated up to Re 100.

### Size bounds

| Solver | Bound (unknowns) | Measured memory |
|---|---|---|
| `"direct"` | 300,000 (galerkin's limit) | — |
| `"minres-amg"` | 1,071,949 (galerkin's limit) | about 4.9 KiB per unknown |
| `"gmres"`, steady | 580,000 (11 GiB at the measured rate) | about 19.6 KiB per unknown |
| `"gmres"`, transient | 470,799 (galerkin's limit) | about 22.3 KiB per unknown |

- The rates were measured on a 15 GiB, 4-vCPU Xeon at 2.1 GHz with one BLAS thread. The bounds scale with a
  machine's memory.
- Where the machine's memory can be read, an iterative run whose estimate is more than three quarters of it is
  refused. The estimate and the memory it was compared with are printed before the solve and kept in the summary.
- A run above a bound is `E-MESH-COUNT` at `mesh.element_size`. The message names the bound, the estimate and the
  machine.

### Warnings

- **`W-DIRECT-SOLVE-COST`:** a direct solve from 60,000 unknowns gets this warning, with an estimate of its time and
  memory and the exact line `"solver": "…"` to add. On a mesh with cells stretched beyond 4:1
  the warning gives no iterative advice, since the iterative solvers are not validated there.
  At 73,834 unknowns of a cube the laws, fitted on the machine above, give 193 s for Stokes and 988 s for Navier–Stokes, with a time exponent of 2.45. The
  last measured Stokes pair gives 2.67, so estimates above about 95,000 unknowns are low. A body with a smaller cross-section costs
  less; the estimate reads it from the mesh: it counts the nodes in layers from one end to the other, and a layer weighs by its size, so a long thin tube on a room does not
  hide the room.
- **How good the estimate is.** On seven new Stokes shapes, rooms with long tubes, two rooms joined by a tube, a flat room, a folded channel and a box, it was 0.51 to 6.2 times
  the measured time and 0.8 to 2.7 times the memory; on two rooms with Navier–Stokes 5.9 and 1.9 times. The registered bounds, 0.5 to 4 and 0.7 to 2.2, were not met: the
  upper one of the time on four of the seven and of the memory on six. The law is that of a cube on an extruded mesh. A meshloom mesh costs less at the same number of
  unknowns, 2.9 times less in a cube, and all the shapes above the bounds have one. The law of the cube alone, used until 2026-12-25, was 1.2 to 78 times the time on the seven.
- **`W-ITERATIVE-STRETCHED-CELLS`:** with an iterative solver, a mesh in which some tetrahedron's longest edge is
  more than 4 times its shortest gets this warning. Thin layers on the extrude route are the usual case. The
  measure and the limit are galerkin's (`galerkin.navier_stokes3d.cell_stretch`, `STRETCH_LIMIT`). The iterative
  solvers are not validated on such cells and may stop without converging; use `"direct"`.
- **`W-ITERATIVE-VISCOSITY-CONTRAST`:** with an iterative solver, regions whose viscosities differ by 1e6 or more get
  this warning at `physics.<name>.solver`. `"minres-amg"` is right there, but many separate regions can stop it at its iteration limit, and it then refuses
  ([what was measured](../galerkin/stokes3d.md#minres-across-a-viscosity-contrast)); `"gmres"` stops without converging. Use `"direct"`. The threshold was registered at 1e7 and moved to 1e6 when V1a came back
  2.1e-4 off (post hoc, 2026-12-23); since 2027-01-02 V1a is met.

### Times and memory

Measured at this release's base on the machine above, the probes' duct (1 × 1 × 8 mm) and cube (1 mm). Each cell
gives the solve time in seconds and the peak memory in GiB.

| Shape, tets | Unknowns | Stokes direct | `"minres-amg"` | NS direct | `"gmres"` |
|---|---|---|---|---|---|
| duct, 6,144 | 29,628 | 2.7, 0.47 | 2.3, 0.23 | 44, 0.88 | 25, 0.69 |
| cube, 15,744 | 73,834 | 193, 4.28 | 6.7, 0.40 | 988, 4.70 | 115, 1.50 |
| duct, 21,024 | 101,426 | 57, 2.52 | 12, 0.47 | 461, 3.87 | 114, 1.89 |
| duct, 49,152 | 220,340 | above 30 min | 36, 1.05 | above 30 min | 436, 4.24 |
| cube, 123,624 | 546,512 | above the limit | 97, 2.54 | above the limit | 1,630, 10.2 |

- The iterative counts depend on galerkin's preconditioner and may change with it.
- The shipped `flow_duct_navier_stokes3d_gmres.json` is the Navier–Stokes duct with `"solver": "gmres"`.

### Verification of the solver choice (2026-12-23)

The criteria were registered before the code, in `tests/simcase/test_flow3d_iterative.py` and
`tests/simcase/test_flow3d_solver_keys.py`. Each difference is relative to the largest magnitude of its quantity.

| Gate | Bound | Measured |
|---|---|---|
| A1: `"minres-amg"` against direct, duct 6,144 tets and cube 2,964 tets; velocity, pressure, every flow rate, every wall shear stress, dissipation | each ≤ 1e-7 | ≤ 3.3e-9 |
| A2: `"gmres"` against direct, the same two meshes (slow) | each ≤ 1e-8 | ≤ 9.8e-10 |
| A2b: `"gmres"` against direct at Re about 100, the duct (slow) | each ≤ 1e-8 | ≤ 1.6e-12; GMRES took one Newton step more (6 against 5) |
| A3: transient `"gmres"` against direct, the duct start-up example, 4 steps; velocity and pressure at every instant, every flow rate and wall force history | each ≤ 1e-8 | ≤ 1.1e-10 |
| C, R: the cost warning at its threshold; the tolerance, dependency and size refusals; no fall-back to direct | as stated | pass |
| W: the stretched-cell warning on a layer ten times thinner than the element size, silent on the duct and with direct | as stated | pass |
| G: each iterative path twice in a process and in a fresh process | identical bytes | pass |
| D0: documents without `solver` | identical bytes to before | pass |
| V1a (R7): two equal layers of a 3 × 2 × 1 mm box (19,881 unknowns), viscosity ratio r, `"minres-amg"` at the largest tolerance the rule allows, against direct | each ≤ 1e-4 | r = 1e2: 9.2e-7; r = 1e4: 9.2e-8; r = 1e6: 5.5e-7 (until 2027-01-02 1.0e-5, 3.1e-6 and 2.1e-4, the last above the bound) |
| V1b (R7): a tolerance above the rule | `E-DOMAIN` at `relative_tolerance`, no solve | pass |
| V2 (R7, threshold post hoc 1e6): the contrast warning at r = 1e6, both solvers; silent at r = 1e5 | as stated | pass |
| V3 (R7): a 0.25 mm cube 1e4 times more viscous in the duct, `"minres-amg"` at the default tolerance | each ≤ 1e-4 | 4.1e-10 in 440 iterations (until 2027-01-02 refused after 5,000) |
| V4 (R7): `"gmres"` on the layers at r = 1e2, 1e4, 1e6 (slow) | reported | r = 1e2: 3.7e-8; r = 1e4 and 1e6: refused, GMRES stalls at 1,000 iterations; no wrong field returned |

## Mesh once, solve on it (Python)

`simcase.solve_flow3d(doc, mesh)` solves on a kept mesh: `simcase.build_thermal3d_mesh(doc)`'s result (the route the
kind meshes on) or its `mesh3d_to_arrays` arrays read back with `mesh3d_from_arrays`. It tags the boundary names,
splits the corner tetrahedra and checks the size bound as `run` does, and its result equals `run`'s arrays bit for bit
(`tests/simcase/test_flow3d_exports.py`). `simcase.check_flow3d(doc, mesh)` does the same up to the solve and returns
the solve mesh's `tetrahedra` (after the split), `split_corner_tetrahedra`, `velocity_nodes`, `pressure_nodes` and
`unknowns`; nothing is solved. Both refuse a mesh of another route and one of another body than the component's
([what is compared](thermal_steady3d.md#what-is-compared-with-the-document)).

Studio's 3D view runs both kinds through these two functions, on at most 10,000 tetrahedra after the split, with an
estimate of the solve's memory and time; a larger document runs here, with Python or the command line
([Studio: steady flow](studio_3d.md#steady-flow-stokes-and-navierstokes)).

## Results

`flow.stokes3d-result-v1` or `flow.navier_stokes3d-result-v1`, field layout `flow3d-taylor-hood-p2p1-v1`:
`node_coordinates` (N, 3), `tetrahedra` (M, 4), `tetrahedron_regions` (M,), `edges` (E, 2), `velocity`
(N + E, 3) m/s at the vertices then the edge midpoints, `pressure` (N,) Pa at the vertices, `pressure_error_estimate` (N,) Pa, its estimated error
([error of the pressure](../galerkin/stokes.md#error-of-the-pressure); saved only with the warning). The summary gives its largest value, with the warning
`W-PRESSURE-UNCERTAIN` when that is too large,
the outward volumetric flow rate through each named boundary (m³/s), the viscous dissipation (W), the range of
the wall shear stress magnitude on each prescribed-velocity boundary, the pressure range and its gauge (zero
mean when every face carries a prescribed velocity, otherwise set by the traction boundaries), the corner
counts, the requested and actual flow rates (`prescribed_flow`), and for Navier–Stokes the residuals and the step count. `save` writes `summary.json`, `model.json`,
`log.txt` and `fields.npz`, into a fresh directory only.

### Reynolds number of a straight duct

When one fluid fills one straight round or rectangular duct, the summary gives `duct_flow` and the log a line:

| Key | Meaning |
|---|---|
| `shape` | `pipe` or `rectangular duct` |
| `hydraulic_diameter` | the diameter of the drawn circle, or 2 a b / (a + b) |
| `mean_speed` | the solved flow rate over the area of an end in the mesh |
| `reynolds_number` | ρ v D_h / μ |
| `laminar_limit` | 2300 |

**Above 2300 the run warns with `W-LAMINAR-LIMIT`**, as [`flow.navier_stokes2d`](flow2d.md#reynolds-number-of-a-pipe-or-channel) does: the real
flow is usually turbulent there, and no kind here has a turbulence model. Nothing is refused, and the solution is the same with or without the
warning. `simcase validate` already warns for a lone `layers` slab with a uniform velocity at an end; the sides of other shapes are known only
in the mesh. A Navier–Stokes flow that does not converge is refused, and if the duct's prescribed velocity is above 2300, the refusal
adds the Reynolds number. A duct driven by a traction has no speed before the solve, so its refusal does not.

The duct is read from the mesh: two parallel plane ends that fluid can cross, and walls at [0, 0, 0] on everything between them. **No number is given, and
no warning, for any other shape:**

- a half or quarter model with a symmetry plane (its open side is no wall);
- a bend, a branch, a taper, a step, an obstacle in the duct, an annulus, several ducts, an oblique end;
- a polygon other than a rectangle, an end that is partly closed, a moving wall;
- two different fluids, and `flow.stokes3d` without a `mass_density` in its material, which it otherwise does not read;
- flow around a body.

The length is not judged. In a duct a few diameters long the core can stay laminar above 2300, and the warning still comes. In a longer pipe
`flow.navier_stokes3d` often does not converge there, and the refusal is what tells you: of the pipes two and three diameters long that were tried at
2350, none converged, while square ducts three diameters long did up to 3000.

A 3D tracing document that solves its flow with one of these kinds does not pass the warning on.

### Pressure loss

The run prints `pressure loss from 'z0' to 'z1': 0.179 Pa`, and the summary gives

- `mean_pressure`: the mean of the pressure over the area of each named boundary that fluid crosses. A wall that leaks less than 1e-3 of the largest flow rate is
  not one of them;
- `pressure_loss`: `{where it enters: {where it leaves: Pa}}`, the difference of two such means, **without the part of `body_force_density`**: f · Δx between the
  centres of the two faces, the pressure of the fluid at rest. A duct of water that rises 4 mm has 39.4 Pa more at its foot, of which 39.2 Pa are the weight and 0.12 Pa
  the loss; the run prints all three.

When there is none though fluid moves, the run says why: a boundary without a name that fluid crosses, or one name for an entrance and an exit. When at least 1 % of the flow
of a face comes back the other way, as behind a step close to the outlet, it says that too, and through how much of the face.

It is the difference of static pressures, without ρ v²/2, between the whole faces, so the entrance is in it. **Compare runs by it, not by the largest pressure.**
Where a uniform inlet meets the walls the pressure has no limit (`I-CORNER-MAXIMA`), and the mean over the face still grows slowly with every refinement. In a square
duct five widths long, halving the elements changed the loss by 1.7 % (333 to 167 µm) and 4.1 % (250 to 125 µm), and the largest pressure by 49 and 44 %.
For the loss of a long duct read the slope of the pressure away from the ends.

With a given stress at both ends the loss is not quite the difference of the two, because the flow changes its profile there. In a duct of 200 × 50 µm under 100 Pa it was
98.4 Pa at a length of 400 µm and 99.4 Pa at 1000 µm. The registered 1 % was not met at 400 µm. It is not the mesh: with elements of half the size it is 98.6 Pa, while
the loss between two sections away from the ends, at 100 and 300 µm, agrees with the series for a rectangular duct within 0.2 % and then 0.01 %.
**In a short duct look at the loss between sections.** A plane gives the mean over its cut through the body, in Python:

```python
result = run(Document.load("duct.json"))
p1, p2 = (result.section_mean_pressure(point=(0, 0, z), normal=(0, 0, 1)) for z in (100e-6, 300e-6))     # Pa; z in m
```

It is the solved pressure, with the part of a body force in it. A force along the duct changes the `pressure_loss` by less than 1e-6 of it. The same was registered for
an oblique force and is not met: across a stress-free end the pressure is uniform where the weight is not, so the flow changes there, and the loss of a 1 × 1 × 2 mm duct is
3.2 % off (1.4 % on a finer mesh); between two sections inside it is 0.3 % and 0.01 %.

## Verification (2026-12-16)

`tests/simcase/test_flow3d.py`, criteria registered before the implementation:

- The shipped ducts run through `run` equal a direct galerkin call on the mesh `run` solved on, bit for bit
  (SHA-256), for both types.
- Closed forms the elements hold exactly and in which convection vanishes, for both types: Couette flow with
  end tractions, a hydrostatic box with a stress-free top, rigid translation with every face prescribed: within
  1e-9 of their scales (1e-10 for the translation velocity).
- Developed flow in the square duct (side a, plug inlet U, stress-free outlet) against the series solution
  Q = k a⁴ G/μ, k = 0.0351443: the least-squares pressure slope over 2 mm ≤ z ≤ 4 mm. Relative error 1.32e-3 at h = 0.25 mm (registered ≤ 2e-2); the outlet carries the inlet flow to 1e-9. The registered finer level, h = 0.125 mm (165,700 unknowns, slow tier), gives 1.03e-4 (registered ≤ 1e-2 and below the coarser level), the outlet to 1e-9. A document's sparse LU did not fit in 16 GiB there, so the test solves this level with galerkin's `minres-amg` at a relative tolerance of 1e-10 (0.9 GiB); at h = 0.25 mm the two solvers give the same pressure slope to 5e-12.
- The Navier–Stokes duct at Re 10 against the same reference over 3 mm ≤ z ≤ 6 mm. Relative error 1.32e-3 at h = 0.25 mm (registered ≤ 2e-2), 4 nonlinear steps. The developed
  region is convection-free, so this checks the developed limit; the inertial entry flow is checked only
  through the direct galerkin call.
- The inlet flow (2026-12-23, registered before the implementation): the solved flow is v A within 1e-12 for a duct and a
  round pipe, three element sizes, both types, whichever name is first (met). The developed gradient of the two orders in
  the duct differs by 1.8e-7 at h = 0.25 mm (registered ≤ 1e-3), 1.32e-3 above the series solution. A lid, a rigid
  translation and an inlet written first are bit for bit what they were; the corrected solve equals a direct galerkin call
  with values the test builds itself, bit for bit.
- Refusals by code and path, the engine not called; save.

## Limits

- A passage that the mesh blocks, or that has fewer than 1.5 cells across or fewer than 4 free velocity nodes in a
  section, is reported as `W-CELLS-ACROSS` at `mesh.element_size`, with its place. With one cell across, this page's duct (`element_size` 1 mm) has a pressure
  drop 12.5 % too high, and 1.6 % with two. `flow.transient_navier_stokes3d` and `thermal.conjugate3d` report it too. The
  steady kinds also report an inlet whose every node belongs to boundaries named before it, which brings no fluid at
  all: a triangular duct with one cell across and its walls named first. The corner where an inlet with a prescribed
  velocity meets two walls is not reported: a 12 mm square duct on the `layers` route, 36 mm long at 2.9 to 3.1 mm
  elements, was reported there with 1 free velocity node until 2027-01-01. No report does not mean an accurate result. See
  [what is counted and missed](../galerkin/stokes3d.md#limits).
- Steady, laminar, incompressible, Newtonian; constant boundary data and body force. Only a straight round or rectangular duct is
  [warned about above Re 2300](#reynolds-number-of-a-straight-duct).
- A round pipe is a polygon in the mesh, and its resistance rises by twice the section it loses: +22 % at a radius of one
  element, +4.5 % at two, +1.9 % at three. `W-CURVED-VOLUME` reports a pipe that loses over 1 % of its section, with an
  element size that is small enough.
- With `"direct"`, memory grows quickly with size (the duct at h = 0.125 mm, 165,700 unknowns, needed more than
  11 GiB). The iterative solvers are not validated above Re 100, nor on cells stretched beyond 4:1. Across
  viscosity contrasts `"minres-amg"` refuses when many separate regions need more than 5,000 iterations, and `"gmres"` stops on
  ratios from 1e4.
- No slip (free) velocity components, no outflow stabilization (a stress-free outlet with backflow is solved
  as written), no continuation in Reynolds number.
