# 3D fluid–structure documents (`fsi.steady3d`)

[한국어](../../locales/ko/pages/packages/simcase/fsi3d.md)

`fsi.steady3d` solves the steady interaction of an incompressible viscous fluid with a hyperelastic solid in one
version 1 component of dimension `3d`. The solve is galerkin's
[`solve_fsi_steady_3d`](../galerkin/fsi3d.md):
- the fluid is Navier–Stokes on Taylor–Hood P2–P1 tetrahedra, on a fluid mesh that follows the solid;
- the solid is a P2 hyperelastic body in its reference configuration, with the law the document names;
- the two are coupled by a partitioned Dirichlet–Neumann iteration (IQN-ILS by default, or Aitken).

It is the 3D counterpart of the steady type of the [2D fluid–structure documents](fsi2d.md). There is no 3D
transient type.

```json
{
  "openphysics": "0.3",
  "name": "Elastic plate clamped to the floor of a duct, half domain",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": 0, "xmax": 1.5, "ymin": 0, "ymax": 0.4, "zmin": -0.4, "zmax": 0},
    "background": {"material": "oil"},
    "features": [{"name": "plate", "type": "box", "xmin": 0.4, "xmax": 0.5, "ymin": 0, "ymax": 0.2,
                  "zmin": -0.2, "zmax": 0, "material": "rubber", "element_size": "0.1 m"}]}}},
  "materials": {"oil": {"mass_density": "1000 kg/m^3", "dynamic_viscosity": "1 Pa s"},
                "rubber": {"youngs_modulus": "1.4 MPa", "poisson_ratio": 0.4}},
  "physics": {"fsi": {"type": "fsi.steady3d", "solid_regions": ["plate"],
    "model": {"type": "st_venant_kirchhoff"},
    "prescribed_velocity": {"y0": ["0 m/s", "0 m/s", "0 m/s"], "y1": ["0 m/s", "0 m/s", "0 m/s"],
                            "z0": ["0 m/s", "0 m/s", "0 m/s"], "x0": ["0.0889 m/s", "0 m/s", "0 m/s"]},
    "prescribed_displacement": {"y0": ["0 m", "0 m", "0 m"]},
    "symmetry": ["z1"],
    "displacement_probes": {"A": ["0.45 m", "0.15 m", "-0.15 m"]},
    "force_boundaries": {"plate": ["interface"]}}},
  "mesh": {"element_size": "0.2 m"}
}
```

This is `examples/simcase/fsi3d_plate_steady.json` (about 20 s on one thread). It is Richter's plate in a duct at
the mean of the benchmark's inflow, on a coarse mesh. `examples/simcase/fsi3d_layer_pressure.json` presses a soft
block through a fluid layer (about 1 s).

## Input

- **Geometry:** one version 1 component of dimension `3d`, meshed as [`thermal.steady3d`](thermal_steady3d.md)
  meshes it. A lone `layers` feature takes the `meshine.extrude` route (tags `left`, `right`, `bottom`, `top`,
  `z0`, `z1`). Boxes and extrudes take the meshloom route (tags `x0` to `z1`, `void`, selections). A component
  with cylinders or spheres (the builder and curved routes) is refused in this release. `mesh.element_size` is
  required. The summary gives `mesh_route`.
- **`solid_regions`:** a list of region names. On the meshloom route a box's region is its name; on the extrude
  route a layer's region is its `region` key, or its material. Every other material region is fluid. One material
  per role.
- **Materials:**
  - the fluid: `mass_density` (kg/m³) and `dynamic_viscosity` (Pa s), as numbers. A `physmat:` fluid is refused:
    physmat's fluid records are temperature tables and the engine takes constants;
  - the solid: `youngs_modulus` and `poisson_ratio`, as numbers or a `physmat:` thermal and mechanical record.
- **`model` is required.** There is no default, because the engine (St. Venant–Kirchhoff) and
  [`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md) (Neo-Hookean) default to different laws. The
  values are `{"type": "st_venant_kirchhoff"}`, `{"type": "neo_hookean"}`,
  `{"type": "mooney_rivlin", "c01_fraction": r}` and `{"type": "ogden", "terms": [...]}`. The last two follow the
  rules of `mechanics.hyperelasticity3d`. St. Venant–Kirchhoff loses stability in strong compression.
- **The fluid's boundaries:**
  - `prescribed_velocity {name: value}`: either `[x, y, z]`, or a component object `{"x": ..., "z": ...}` that
    holds the components it names and leaves the others free. All values are constants;
  - `traction {name: [x, y, z]}`: σn in Pa, with n pointing out of the fluid;
  - every other fluid face is stress free, and is reported as `I-DEFAULT-BOUNDARY`;
  - the interface is a no-slip wall that moves with the solid.
- **The solid's boundaries:** `prescribed_displacement {name: value}`, in the same two forms. A clamp is
  `[0, 0, 0]`.
- **`symmetry [names]`:** an axis-aligned plane cut through both media. It holds the normal velocity of the fluid
  and the normal displacement of the solid on it.
- **One name, two sides:** a name acts on its own side's faces only. In the example, `y0` is the fluid's floor
  (`prescribed_velocity`) and the plate's clamp (`prescribed_displacement`). The summary gives the faces each key
  received (`boundary_faces_used`).
- **Where names meet:** at a P2 point that two fully prescribed velocity names share, a zero value wins over a
  nonzero one, whichever name is written first: the inlet's edges on the walls are no-slip, and the order of the
  names does not change the run. Two different nonzero velocities at shared points are refused. The summary counts
  the points a name gave up (`corner_points_taken_from`). Two displacement names with different values at a node
  are refused at the later name.
- **`displacement_probes {name: [x, y, z]}`** are points of the solid's reference configuration.
  **`force_boundaries {name: [tags]}`** takes face tags, names that carry a condition, and `interface`.
- **The study** is `{"type": "single"}`, and `results.plots` must be false.

### Solver settings

The keys are the engine's. An absent key keeps the engine's default, and the summary's `engine_options` records
what was used.

| Key | Values | Default |
|---|---|---|
| `coupling` | `"iqn-ils"`, `"aitken"` | `"iqn-ils"` |
| `relative_tolerance` | (0, 1) | 1e-8 |
| `iteration_limit` | ≥ 1 | 50 |
| `mesh_stiffness` | `"volume"`, `"uniform"` | `"volume"` |
| `solver` | `"direct"`, `"gmres"` | `"direct"` |
| `schur_complement` | `"lsc"`, `"pressure_mass"`, with `"gmres"` only | the engine's |
| `load_steps` | 1 to 50 | 1 |

## Size and cost

Before the solve the kind prints the flow unknowns (3 per fluid P2 node plus 1 per fluid vertex), the solid
unknowns, the fluid's largest edge ratio, and an estimate of the memory and the time:
- **memory with `"direct"`:** the engine's sparse-LU estimate (9.2 GiB at 115,700 unknowns, scaled with the
  square), at least 0.5 GiB;
- **memory with `"gmres"`:** 0.5 GiB plus 19 kB per flow unknown;
- **time:** 7 coupled evaluations per load step (6 coupling iterations, the most measured, plus the first), each
  45 s × (n / 30,000)² with `"direct"` and 10 min × (n / 200,000)^1.2 with `"gmres"`.

These come from the engine's measured runs (one thread):

| Run | Flow unknowns, solver | Wall time, peak memory | Estimate |
|---|---|---|---|
| B L1 | 28,549, direct | 4.5 min, 0.72 GB | 4.8 min, 0.6 GB |
| S B1 | 36,319, direct | 3.8 min, 0.60 GB | 7.7 min, 0.97 GB |
| B L2 | 200,550, gmres | 48.6 min, 3.86 GB | 70 min, 4.3 GB |
| B-soft L2 | 200,550, gmres | 76.1 min, 4.01 GB | 70 min, 4.3 GB |
| K2 below (a document) | 25,503, direct | 1.9 min, 0.58 GB | 3.8 min, 0.54 GB |

**The limits the document enforces.** These are refused after meshing and before the solve, as `E-MESH-COUNT` at
`mesh.element_size`, with the estimates in the message. No document key raises them.
- `"direct"` with a memory estimate above 8 GiB (about 107,900 flow unknowns). The B2 slab of the engine study,
  estimated at 13.6 GiB, is refused.
- `"gmres"` above 400,000 flow unknowns.
- A solid above 76,000 unknowns, the factored bound of `mechanics_nonlinear3d` at order 2.

Two estimates are reported, not refused:
- a `"direct"` estimate above 2 GiB is `W-FSI3D-DIRECT-MEMORY`;
- a time estimate above 30 min is `I-FSI3D-LONG-RUN`.

The saved fields are also estimated: above 2 GiB the run is refused (`E-DOMAIN`), a cap the memory limits keep out
of reach. The summary's `estimate` holds the estimates beside the measured solve time and peak memory.

## Outputs

- **`displacement_probes`:** the P2 displacement at each point (m). The kind evaluates it from the ten shape
  functions of the reference tetrahedron that holds the point.
- **`force_boundaries`:** the force (N, three components) the fluid exerts on the union of the tags, by
  `fluid_boundary_force_3d` with the engine's definition of its interface force: at the nodes the tags share with
  other faces, those faces' share is taken out (a traction's load; on a face with a prescribed velocity, the
  interface's included, its discrete traction). The force on `interface` is the sum of `fluid_interface_force`. On a
  symmetry cut the force is that of the computed half.
- **`interface_balance`,** the engine study's F1–F4 at the coupled state:
  - F1: the solid's loads against the fluid's interface force;
  - F2: the solid's residual at its free components, and its reactions against its load;
  - F3: the flow's last normalized residual;
  - F4: the momentum residual of every prescribed row against ∫ρ(u·∇)u dx, with the load of each traction face
    added at its free rows (at a row it shares with a wall the residual holds that load already).

  F1 and F4 are relative to the sum of the magnitudes of the fluid's nodal interface forces, F2's reaction part to
  that of the solid's applied loads, not to a net force, which is zero where the loads cancel (a fluid pressing two
  bodies apart). A value above 1e-10 (F1), 1e-7 (F2), 1e-8 (F3) or 1e-6 (F4) is `W-FSI3D-BALANCE`.
- **The rest of the summary:**
  - `coupling_iterations` and `load_step_histories` (every load step), `coupling_last_change`;
  - `viscous_dissipation`, `pressure_range`, `smallest_volume_ratio` of the moved fluid mesh;
  - `largest_displacement`, `largest_green_lagrange_strain`, `strain_energy`, `interface_force`;
  - `stability: "not checked"`.
- **Fields (`fields.npz`):**
  - fluid: `velocity` (P2: vertices, then edge midpoints) and `pressure` (vertices) on the moved mesh, `position`
    of its P2 nodes, and the reference `fluid_node_coordinates`, `fluid_tetrahedra` and `fluid_edges`;
  - solid: `displacement` on the reference P2 mesh (`solid_node_coordinates`, `solid_tetrahedra` (T, 10)) and
    `volume_ratio` per tetrahedron;
  - each side's parent-node map, and the interface nodes and forces of both sides (N).
- **Diagnostics carried through from the engine:**
  - `W-FSI3D-STRETCHED-CELLS`: `"gmres"` on fluid cells with an edge ratio above 4. The solver may stall;
  - `W-FSI3D-SQUEEZED-CELLS`: a moved fluid tetrahedron below 0.3 of its reference volume;
  - the engine's `"direct"` memory warning;
  - any other engine warning, as `W-FSI3D-ENGINE` in the engine's words.

  A refusal of a failed solve repeats the warnings of its run. Every `W-FSI3D-` warning is a diagnostic of the
  document, so `simcase run --strict` exits 3 on it (the results are written) unless `physics.<name>.accept` names
  the code with a reason, `{"W-FSI3D-SQUEEZED-CELLS": "..."}`, which acknowledges it.
- **`I-FSI3D-NO-STABILITY-CHECK`** (info) is in every result. The coupling finds a steady fixed point; whether it
  is a stable state is not checked.
- **`W-FSI3D-THIN-SOLID`**, before the solve, at `solid_regions`: a solid tetrahedron flatter than the engine's
  threshold (`THIN_CELL_RATIO`, 4.5), by the engine's measure (`thin_cell_ratio_3d`, about cell length over
  thickness). Such P2 tetrahedra lock in bending: one layer of them in a clamped plate reached 0.80 of the plate's
  deflection at 6.3 and 0.03 at 50. The engine's own warning on the same solid adds no second diagnostic. The
  summary's `mesh` gives the measure (`thin_cell_ratio`) and the regions one tetrahedron across
  (`thin_solid_regions`), which alone do not warn.

## Progress files

`simcase.fsi3d.run(document, progress=folder)` writes, while it runs:
- `status.json`: `running`, `solved`, or `failed` with the refusal's code, path and message;
- `coupling.jsonl`: one line per coupling iteration, flushed to disk;
- `load_step_<k>.npz`: the state of each converged load step.

A run that stops leaves these, and no result. The result's `save` into the parent of that folder removes it once
the result is written. `simcase run doc.json -o out` writes `out/progress/`. `simcase.run(doc, on_event=...)` sends
one `coupling_iteration` event per iteration. No restart is offered: the engine takes no starting state.

## Refused

Before meshing:
- a `2d` component;
- the builder and curved routes;
- a selection or boundary tag named `interface`, and `interface` as a condition name;
- `solid_regions` missing, empty, unknown, repeated, or covering every region;
- two fluid or two solid materials;
- a `physmat:` fluid, a missing property or one out of range;
- no `model`, or a `model` with a wrong type, key or value;
- an unknown boundary, or a value that is not three constants or a component object;
- a name in both `prescribed_velocity` and `traction`, or in `symmetry` and another key;
- no `prescribed_displacement` and no `symmetry`;
- `schur_complement` with `"direct"`; `load_steps` outside 1 to 50; `relative_tolerance` outside (0, 1);
- the keys refused by name: `body_force_density`, `gauge_pressure`, `supports`, `initial_velocity`,
  `initial_displacement`, `fluid_region`, `solid_region`, `element_order`, `spectral_radius`, `consistent_start`,
  `save_every`, `solid_traction`, `time`, and material keys on the physics entry;
- a transient study; `results.plots`.

After meshing, before the solve:
- no interface face;
- a fluid that the solid regions separate into parts (the 3D flow solver solves one connected fluid; each chamber
  needs a document of its own);
- a name with no face on its key's side, and a `force_boundaries` name with no fluid face (`E-SELECTION-UNKNOWN`);
- two different nonzero prescribed velocities at shared P2 points;
- a symmetry name that is not one axis-aligned plane;
- a solid part whose rigid motions are not all held;
- a fluid part that is enclosed (every face holds its normal velocity);
- a fluid slip plane whose solid faces leave the normal displacement free. The engine page lists this as not
  detected, so the kind refuses it;
- a nonzero prescribed velocity at an interface vertex the solid does not clamp;
- two displacement values at one node;
- a probe outside the solid;
- the size limits above.

A coupling that does not converge, an inverted moved tetrahedron, or a flow or solid failure is `E-DOMAIN` at the
physics entry, in the engine's words. Nothing is written but the progress files.

## Validation

The gates were registered before the code on 2026-12-23, with one amendment the same day. The tests are in
`tests/simcase/test_fsi3d.py`. K2, the plate's K1 and the `"gmres"` K1 case are slow, and so are the full forms of
K9 (the plate meshed at 114,111 flow unknowns), L1 (a) and L2 (the 4 m duct) and L6 (b) (the 2 m duct); the default
run has a small form of each of these four, with the same check on a smaller mesh or a patched limit.

| Gate | Criterion | Measured |
|---|---|---|
| K1: the examples, a Mooney–Rivlin layer, the plate with `"gmres"`, `load_steps` 2 and Aitken, and the layer (a fluid at rest) with `"gmres"`, against hand-written engine calls on the test's own mesh; the last also against K3 (a)'s closed form (2.1e-13; it was refused as E-DOMAIN before the 3D flow solver measured continuity with the momentum's velocity scale) | every engine array and history identical bytes | identical; the probe by the test's own P2 evaluation within 1e-12 |
| K2: Richter's plate in the half duct (CMAME 2012) as a document of L1 size (25,503 flow unknowns), the bi-parabolic inflow (peak 0.2 m/s) handed to the engine | u_x(A) and the drag on the half plate each within 5 % of the engine's own L1 result (5.7754e-5 m, 1.36275 N) | u_x(A) 5.9126e-5 m (+2.38 %), drag 1.35682 N (−0.44 %; −0.39 % when the force summed the residual, before the later check L1), in 4 coupling iterations |
| K3 (a): a soft block under a fluid layer pressed by a traction, as a document (extrude route), against F = diag(1, 1, a), a (λ + 2μ)(a² − 1)/2 = −p | every interface vertex's u_z within 1e-6 at ν 0.3 and 0.49 | 4.4e-14 and 1.1e-13 |
| K3 (b): F1–F4 on the examples and on K2 | F1 ≤ 1e-13, F2 ≤ 1e-9, F3 ≤ 1e-10, F4 ≤ 1e-8; the convective integral equal to the test's own within 1e-12 | K2: 0, 1.4e-14, 1.0e-11, 2.0e-11; met on both examples |
| K4: every refusal, the engine replaced by a stub that fails | the code and path | pass |
| K5: the layer example in mm, MPa and g/cm³ against SI | identical bytes | pass |
| K6: thirteen faults injected in the kind | each fails a gate | each caught (one only after K1 compared the probe with an independent evaluation; see the study) |
| K7: each carried diagnostic present exactly when its condition holds; the stability notice once in every result | | pass |
| K8: `y0` and `z1` of the plate on both sides | each side's faces only; the clamp and the floor zero, u_z zero on `z1` for both media, to 1e-15 | pass |
| K9: the size limits refused before the solve; the estimates within a factor 3 of the measured cost on runs over 60 s | | refused; K2's time estimate 1.98 times the solve, its memory 0.92 of the peak |
| K10: a failed run's status and history and no result; a saved run removes its progress; a killed run (load_steps 3, killed after step 2) leaves its lines and two checkpoints | | pass |
| K11: the probe evaluator on a quadratic field | within 1e-12 | pass |
| G: twice in a process and in a fresh process | identical bytes | pass |

**K2 is not reachable from a document as a whole.** The benchmark's inflow is bi-parabolic, and a document's
prescribed velocity is constant over a face. The test therefore builds the mesh, the arguments and the outputs with
the kind and hands the engine the bi-parabola on `x0`. The shipped plate example uses the constant mean of the
bi-parabola, 0.0889 m/s.

### Later checks

Registered on 2026-12-23 after an independent check of the first version, before the fixes they test. Each test
failed before its fix; the value it gave then is in brackets.

| Check | Criterion | Measured | Verdict |
|---|---|---|---|
| L1 (a): a square duct (0, 4) × (0, 1) × (0, 1) m over a stiff floor, 700 Pa on the inlet, the outlet open, the lid and sides no-slip, 0.5 m cells | `force_boundaries` of `interface` equals the sum of `fluid_interface_force` within 1e-12 | 0 (before: 119.59 N against 153.66 N in x; 145.52 against 168.73 N at 0.25 m) | met |
| L1 (b): the same duct at 0.5 and 0.25 m cells | each wall's x force within 1 % of p A / 4 = 175 N | 0.5 m: floor 153.66 N (−12.2 %), lid 175.46 N (+0.26 %), sides 167.43 and 167.30 N (−4.3 %); 0.25 m: 168.73 (−3.6 %), 174.25 (−0.43 %), 172.20 and 171.83 N (−1.6 %, −1.8 %) | **registered, not met** (floor and sides) |
| L1, post hoc: a channel of width 0.5 m with symmetry sides, otherwise the same, 0.5 m cells | floor and lid together carry p A less ∫ρ(u·∇)u dx, within 1e-3 of p A | 2.0e-7 (before: 287.0 N of 345.4 N) | met |
| L3: a fluid layer at rest between two blocks pressed apart by p = 1000 Pa on the fluid's sides (net interface force zero) | F1 ≤ 1e-10, F2 ≤ 1e-9, F4 ≤ 1e-8, no `W-FSI3D-BALANCE`; interface u_z within 1e-6 of the confined compression | F2 3.5e-16, F4 7.3e-17; u_z 4.5e-14 (before, scaled by the net force: F2 3.91, F4 0.809 and the warning) | met |
| L5: the layer example with its block 0.05 m thick under 0.5 m cells (measure 8.45) | `W-FSI3D-THIN-SOLID` before the solve, with the measure; the layer (2.65) and plate (3.55) examples do not warn | as registered (before: the info `I-FSI3D-THIN-SOLID` "bending is represented" on the thin block and on the plate example, and the engine's warning as `W-FSI3D-ENGINE` in a run) | met |
| L4: `simcase run --strict` on the layer example with `W-FSI3D-BALANCE` (F1 raised by a patch) and with `W-FSI3D-SQUEEZED-CELLS` (the engine's threshold patched above the smallest volume ratio) | exit 3; the layer example itself and an accepted warning exit 0 | as registered (before: exit 0 with either warning) | met |
| L6 (a): two fluid chambers separated by a solid wall layer | refused before the solve with the reason, at `solid_regions` | E-CONTRACT, "the fluid falls into 2 separate parts" (before: the flow solver's bare "the mesh must be connected" from the engine) | met |
| L6 (b): the plate example with the inlet written before the walls | the same bytes as the example (walls first) | identical (before: F_x +21.8 %, u_x(A) +20.3 %; with the engine before its edge-node fix, F_x +21.8 % as well) | met |
| L6 (c): a `force_boundaries` name with no fluid face (the layer's base) | refused before the solve | E-SELECTION-UNKNOWN at its path (before: the force was null) | met |
| L2: the duct of L1 at 0.5 m cells | F4 ≤ 1e-8 and no `W-FSI3D-BALANCE` | 1.0e-15 (before: 0.167, the traction load at the inlet's edges counted twice) | met |

The duct's walls meet along its four edges. There each wall's force leaves out the other wall's discrete traction,
and the two shares do not add up to the residual there: the four walls carry 663.8 N of the 697.8 N that p A less
the momentum flux leaves at 0.5 m cells, and 687.0 N of 696.1 N at 0.25 m. The gap falls with the cells (34 N, then
9.1 N). In the channel, whose sides are symmetry planes, no walls meet, and the balance closes (2.0e-7).

### Coupling iterations against the solid's stiffness

Post hoc (measured after the gates, not a gate): the plate example with the solid's Young's modulus over two decades,
the default coupling (IQN-ILS, relative tolerance 1e-8) and `"direct"`. The count is the coupling iterations of the
load step, the first evaluation included. The added-mass number is M = (ρ_f / ρ_s)(L / t), with L = √(wetted area)
and t = 2 V / wetted area of the half plate (0.12 m², 0.004 m³: L 0.346 m, t 0.0667 m), taken with ρ_s = ρ_f.

| E (Pa) | coupling iterations | last change | u_x(A) (m) | largest \|d\| (m) | M |
|---|---|---|---|---|---|
| 1.4e5 | 4 | 2.1e-9 | 4.479e-4 | 7.66e-4 | 5.2 |
| 4.43e5 | 4 | 6.8e-11 | 1.417e-4 | 2.42e-4 | 5.2 |
| 1.4e6 (the example) | 4 | 7.7e-11 | 4.482e-5 | 7.66e-5 | 5.2 |
| 4.43e6 | 3 | 5.8e-9 | 1.418e-5 | 2.42e-5 | 5.2 |
| 1.4e7 | 3 | 5.8e-10 | 4.482e-6 | 7.66e-6 | 5.2 |

The steady coupling does not depend on the solid's density. M is the same in every row for that reason: it names
the density ratio that a transient coupling of this plate would meet, not a property of these steady runs. Here the
displacement scales as 1/E (the linear range), and the count stays at 3 to 4 over the two decades.

## Limits

- One fluid and one solid material. Constant properties. Steady states only.
- Constant boundary values: a profile such as a parabolic inflow cannot be written.
- The stability of the steady state is not checked.
- The engine's limits apply ([galerkin.fsi3d](../galerkin/fsi3d.md)):
  - no added-mass treatment;
  - the default 1/volume mesh stiffness does not reproduce an affine motion on unequal volumes;
  - the B2 slab of the engine study has no coupled state.
