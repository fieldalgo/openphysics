# 3D view in Studio (experimental)

**English** | [한국어](../../locales/ko/pages/packages/simcase/studio_3d.md)

[Documentation home](../../README.md)

Status: **experimental.** The 3D view shows a `3d` component of a version 1
geometry document ([contract](geometry_document.md)) on the
[geometry lab](geometry_lab.md) page at `/geometry-lab`. It is read-only and takes
what the stage 5 engine takes: boxes and the slab layers of `layers` features
(`simcase.geometry_engine3d`), and cylinders and spheres in meshloom's builder shapes, drawn
from a display shape ([Cylinders and spheres](#cylinders-and-spheres)); it can mesh them ([Mesh](#mesh)) and solve 3D steady heat on
them on the server ([Run](#run)). The model
workspace does not show it yet. Its page, its controls and its HTTP answers may change
in any release.

## Use

Start Studio and open the geometry lab:

```sh
python -m simcase.studio            # then open http://127.0.0.1:8765/geometry-lab
```

Choose **Via in a layer stack (3D example)** under **Start from**, or open a
document whose shown component is `3d`. A document with a 2D component shows that
one first, as before; choose the `3d` one under **Component**. The card document
(`simcase/studio/static/model3d-via-stack.json`, in µm) is a 10 × 10 domain with
three slab layers (substrate 0–2, oxide 2–3 and top silicon 3–4, one `layers`
feature `stack`) and a copper box `via` with x and y in [4, 6] through the oxide
(z in [2, 3]).

The same view is the Model page of the workspace's 3D model, which edits a document
and makes selections from picked faces: see [3D models](workspace.md#3d-models-experimental).

The same view is the Model page of the workspace's 3D model, which edits a document
and makes selections from picked faces: see [3D models](workspace.md#3d-models-experimental).

| Action | Pointer | Keyboard (focus on the view) |
|---|---|---|
| Rotate | drag | arrow keys (15° per press) |
| Pan | Shift-drag or right-drag | Shift + arrow keys |
| Zoom | wheel | `+` and `−` |
| Fit the whole domain | **Fit** | `F` |
| Axis views +X, −X, +Y, −Y, +Z, −Z | buttons | `1` to `6` |
| Isometric view | **Iso** | `0` or `I` |
| Pick a face | click | the **Faces** list: Tab to an entry, Enter |

- **Names** shows the picked face: its plane, exact area, the regions on its two
  sides, its tag and every provenance name it carries, sorted (for example
  `stack.oxide.top`, `stack.top.bottom`, `via.z1`).
- **Faces** lists every face of the complex with its names; it is the keyboard way
  to every face, including the interior ones.
- **Regions** has a box per region to hide or show it. A face is drawn when a
  non-void region on one of its sides is shown.
- **Section** keeps the part with x, y or z at most the slider's value, and the
  server draws the exact outline of the cut faces in red. Picking ignores the
  removed part.
- Refusals are the engine's own words; a feature the stage 5 engine does not take
  yet is named (`E-3D-COMBINATION`, for example `cylinder 'pin' is not taken yet in
  a 3d component; boxes and slab layers are`).

The 3D view draws no mesh edges: it shows the exact geometry. The mesh is drawn
in its own view under **Mesh**.

## Mesh

**Mesh** makes the tetrahedral mesh of the shown `3d` component with
`simcase.build_mesh3d` (meshloom), in a child process of the server, and shows the
mesh's surface. It runs no physics and changes no file.

- **Estimate first.** Whenever the 3D view shows a component, the page asks for the
  `I-MESH-ESTIMATE` estimate (`simcase.estimate_mesh3d`, which meshes nothing) and shows
  it as, for example, "Estimate 48,000 tetrahedra · about 30 s": T = 6.3 ∫ dV / s³ with s the
  element size, smaller in thin layers and gaps
  ([the estimate](geometry_engine3d.md#use)),
  rounded to two significant figures, and the expected time at 0.6 ms per tetrahedron
  (the slow end of the engine's 0.4–0.6 ms). Above `mesh.element_count_limit`, **Mesh** is
  disabled and the page shows the refusal in the estimate's words (`E-MESH-ESTIMATE`); the
  server refuses such a request before it starts any process. A mesh that turns out larger than
  the limit after meshing ends the job with `E-MESH-COUNT` in the engine's words (the count, the
  limit and the estimate) and keeps nothing; a 3D heat run whose mesh step ends so shows the same.
- **Progress.** While the job runs, the page shows the steps Studio knows,
  "Forming geometry → Meshing (expected about N s) → Checking the mesh → Ready", and the
  elapsed time as m:ss. Once the elapsed time passes twice the estimate it adds "taking
  longer than the estimate". There is no percentage: meshloom reports none.
- **Cancel meshing** terminates the child process; the page says "Meshing cancelled;
  nothing kept." Cancel is the one name for this action ("Stop run" stays the name for
  runs). meshloom cannot be interrupted and, on some thin inputs, does not return for
  minutes (for example two boxes inside the background, face to face 6e-8 of the domain
  diagonal apart); the child process is what makes such a job end.
- **One job at a time.** A server meshes one 3D model at a time; a second request is
  answered 429 "Studio is already meshing one 3D model; wait for it or cancel it."
- **Reuse.** The server keeps up to four meshes for the life of the server process, each
  under its component name and the SHA-256 of the canonical `geometry` and `mesh` blocks
  (keys sorted, no spaces, numbers as written). **Mesh** on an unchanged block answers the
  kept mesh at once; a later Run reuses it when the component and key match. Two documents
  that share a component name, such as two tabs of card 1 with different `t_ox`, keep a mesh
  each. Over four, the least recently used mesh is dropped; making a mesh, **Mesh** answering
  a kept one and Run taking one each count as a use. When the document changes, the mesh view is dimmed until the next mesh.
- **The mesh view** draws the mesh's exterior and interface triangles coloured by
  region, with mesh edges, beside the 3D view's controls: the same keys, camera, hidden
  regions and section. A pick on it selects the same face, by the same face id, and the
  **Names** panel lists the same names (the mesh's `provenance_faces`). Its stats are
  nodes, tetrahedra, regions and the minimum and median shape quality q = 3 r_in/R_circ
  (1 for the regular tetrahedron), the measure meshloom's validation grades
  ([meshloom](../meshloom/overview.md)); meshloom's own `stats` carry no per-tetrahedron
  quality, so Studio computes q from the mesh.
- **The route** is the `thermal.steady3d` kind's (`simcase.build_thermal3d_mesh`): a component
  holding only one slab `layers` feature (E1) is meshed by `meshine.extrude`, everything else by
  `simcase.build_mesh3d`. On the extrude route the estimate is that route's count, exact for
  footprints up to 10,000 triangles and a lower bound above them; then the limit check can happen
  in the child, after the footprint mesh and before the extrusion, with the estimate's words
  ([estimate](geometry_engine3d.md)). The estimate answer adds `route` and `count`.

## Run

`POST /api/model3d/run` solves a `thermal.steady3d` document
([3D steady heat](thermal_steady3d.md)) or a `thermal.transient3d` document
([3D transient heat](thermal_transient3d.md); [Time dependent](#time-dependent)) or a `joule.steady3d`
document ([Electric currents](#electric-currents-steady-joule-heating)) on the server and
answers its values, its surface map, cuts and probes. The tetrahedra and the solution never leave
the server.

- **Refused before any process**, in the reader's or the estimate's words: a document that is not
  one `thermal.steady3d` entry, a document the kind's reader refuses (with its code), and a mesh
  estimate above `mesh.element_count_limit`.
- **By kind.** The run, the check's `run` part and the mesh child look the document's kind up in one
  table (`simcase.studio.run_kinds.RUN_KINDS`): its record format, mesher and solver, and whether
  its solve runs in a child process. The table holds `thermal.steady3d`, `thermal.transient3d` and
  `joule.steady3d`.
  A document whose one physics entry is of another kind is refused before anything starts, by the
  check and by Run (400, `E-CONTRACT`): *Studio's 3D run does not take thermal.transient2d documents
  yet; it takes joule.steady3d, thermal.steady3d, thermal.transient3d.* A mesh-only document meshes with the
  `thermal.steady3d` mesher, as before.
- **Two steps.** `mesh`: when the component's kept mesh has the same reuse key it is taken at once
  (`reused: true`, no process); otherwise it is the [Mesh](#mesh) job itself, in its child process
  and kept for the component afterwards as **Mesh** keeps it. `solve`: `simcase.solve_thermal3d` on
  a server thread, on the kept mesh read back with `simcase.mesh3d_from_arrays`
  ([on an existing mesh](thermal_steady3d.md#on-an-existing-mesh)), so the result is
  `simcase.run`'s, bit for bit. The status has C's fields: `step` of `steps` `mesh`, `solve`,
  `done`, the elapsed and expected times, `longer_than_estimate`, `route`.
- **One run at a time**, and one mesh child per server: a run that needs a mesh is refused while a mesh
  job runs (429, "Studio is already running one 3D heat model; wait for it or cancel it.", or the mesh
  job's words). A run whose mesh is kept needs no child and solves beside a running mesh job, except
  a time-dependent run: its solve child takes the one child slot, so it is refused while a mesh job
  runs (the mesh job's words), and no mesh job starts while it solves.
- **Cancel** in the mesh step ends the child as **Cancel meshing** does. A steady run's solve cannot
  be interrupted: Cancel in the solve step marks the run cancelled ("Run cancelled; nothing kept.")
  and its result is discarded when the solve returns.
- **A connected group of regions with no fixed temperature** is refused naming its regions, from
  galerkin's own check (connected components of the tetrahedra's edges): "Fixed temperature is
  missing on the connected group of regions 'B': each connected group of regions needs one
  (galerkin: each connected component of the mesh needs a Dirichlet node)". A fixed temperature on
  an interior face is refused by the reader ("Fixed temperature needs an outer face; …").

Answers (`/api/model3d/runs/{run}/…`; positions are float32 from the view's `origin_m`, lengths in
requests in the component's unit, as for sections):

| Route | Answer |
|---|---|
| `values` | `heat_rate_by_selection` (W per `prescribed_temperature` name: the sum of `reaction_heat_rate` over its nodes, a node fixed by two names under the first), `total_source`, `balance_residual` (outward minus source, W) and `relative_balance_residual`, `temperature_min` and `temperature_max` with node, position and region, the mesh stats, route and reuse key, and `document_sha256` (of the canonical document) |
| `extremes` | `{run, temperature_min: {node, regions}, temperature_max: {node, regions}}`: the distinct regions of the tetrahedra sharing each extreme node, in the mesh's region order, from the mesh the server holds (an HTTP view; `values`, the exports and the record are unchanged); a run the server does not hold is refused like the other run routes (404, *no such 3D heat run*) |
| `surface` | the mesh answer's faces, regions, positions, triangles and face ids, and `temperature` (float32) at its nodes |
| `cut {axis, at}` | the exact P1 slice by the plane: each tetrahedron's nodes on the plane and its edge crossings, T interpolated on the crossed edge; a face in the plane taken once; triangles facing +axis |
| `probe {point}` | T of the P1 interpolant in the tetrahedron that holds the point, the region and the barycentric coordinates; outside the meshed regions a refusal |
| `export/cut.csv?axis=&at=` | `x_m,y_m,z_m,temperature_K` (float64, `repr`) after `# cut plane: z = 1.2345 mm (0.0012345 m)`, `# run: …`, `# document_sha256: …` |
| `export/surface.csv` | the surface nodes, `x_m,y_m,z_m,temperature_K,face` (the provenance names of the node's first triangle's face), with the same header lines |
| `export/run.json` | `{values, document}` |
| `record?maps=kept` | the run record `thermal-steady3d-run-v1`: `document`, `document_sha256`, `values`, `mesh`, `maps` (`kept` with `surface`, or `not kept` with its counts, as the [multiphysics runs' maps](workspace.md)) |

A steady run's answers take no `time` and refuse one (400, *time: a steady run has no study times*).

### Time dependent

**Study 1 · Time dependent** writes one `thermal.transient3d` document
([3D transient heat](thermal_transient3d.md)); **Steady** writes `thermal.steady3d`. Switching is
one edit and one Undo step. Switching to Steady removes the keys the steady reader refuses
(`initial_temperature`, `heat_source_window`, `inward_heat_flux`, `convection` and the study),
with *Time settings removed; Undo restores them.* Earlier runs keep their own documents, and
**Use this run's inputs** brings one back.

- **Tree.** Under Heat transfer (3D): **Heat capacity** (from Materials, J/(m³ K); marked while a
  material has none), **Initial temperature**, and each heat source's window (*always on*, or *on
  0–2 ms*). Study 1 reads *Time dependent 0–20 ms · 40 steps*.
- **Times.** A range (from, to, steps) or a list, written as `study.time`
  `{"unit": "s", "values": […]}`. At most 200 times (the engine's cap), increasing.
- **Studio's guards**, checked before the engine's reader, by the page and by the run route in the
  same words:
  - *The study has 201 times; the 3D transient run takes at most 200 times.*
  - *Study times must increase; 2 ms comes after 3 ms.*
  - *Heat capacity of Cu is 5e9 J/(m³ K); Studio takes 1e3 to 1e8.*
  - *Initial temperature 0.5 K is outside 1 to 2000 K.*

  Times are shown in the study's display unit: the largest of s, ms, µs and ns in which its last
  time is at least 1.
- **The engine's refusals in Studio's words**, mapped by code and path:
  - *Heat capacity is missing for SiO2 (Materials).* (`E-PROPERTY-MISSING`)
  - *Heat source 1 turns off at 1.5 ms, which is not a study time; add it to the times.*
  - The initial-temperature refusal keeps the engine's words: *Initial temperature 300 K differs
    from Fixed temperature 301 K on z1; at t = 0 they must agree.*
  - Other refusals keep the engine's words.
- **One window for all heat sources.** The window is set on a heat source node, and every heat
  source shares it, because the engine takes one `heat_source_window`. Windows that differ are
  refused before the run starts: *Heat sources 1 and 2 have different on times; the 3D transient
  run takes one window for all heat sources.*
- **Size.** Study times × mesh nodes is at most 20,000,000 values per run (about 160 MB in
  float64). Over that, the run is refused with *200 times × 105,633 nodes is over the 20,000,000
  values a run keeps; use fewer times or a coarser mesh.* (400, `E-CONTRACT`). The node count
  exists only once there is a mesh:
  - With the component's mesh kept, the refusal comes before any process.
  - Otherwise the mesh step runs, and the refusal ends the run after the mesh child and before any
    solve child.
- **The solve runs in a spawn child**, as the mesh does, so **Cancel run** ends it; galerkin's solve
  has no step callback. It holds the server's one child slot: no mesh job starts while it runs
  (429). The child reads the kept mesh back with `simcase.mesh3d_from_arrays`, solves with
  `simcase.solve_transient_thermal3d` and writes the time, the temperature history (S × N), the
  stored heat and the engine summary under fixed names into a temporary directory. The parent reads
  them back and removes the directory, and only then reports the run done. A steady run keeps its
  thread, unchanged.
- **Answers at a study time.** `surface?time=i`, `cut {axis, at, time}`, `probe {point, time}`,
  `extremes?time=i` and `export/cut.csv` and `export/surface.csv` with `&time=i` take the index of
  a study time. A missing or out-of-range index answers 400: *time: the index of a study time, 0 to
  4*. There is no interpolated time. `probe {point, time: "all"}` answers the series T(t), and
  `export/probe.csv?point=x,y,z` writes it as `time_s,temperature_K` after `# probe over time:
  (100, 100, 600) um`, `# run`, `# document_sha256`, `# point_m: …` and `# region: …`. Where all four
  corners of the probe's tetrahedron hold the same temperature, the probe answers that temperature
  exactly (the initial time's sample is the initial temperature).
- **Values** carry the engine summary's keys unchanged (`time`, `minimum_temperature`,
  `maximum_temperature` and their `_location` per time, `stored_heat`, `generated_heat_rate`,
  `heat_storage_rate`, `outward_heat_rate_by_boundary`, `heat_rate_imbalance`, …). Its wall-clock
  `timing` is left out. Studio adds `run`, `component`, `document_sha256`, and its mesh keys in
  `mesh`.
- **Record** `thermal-transient3d-run-v1`: F3's top-level keys (`result`, `run`, `document`,
  `document_sha256`, `values`, `mesh`, `maps`, then `surface` or `counts`), plus `frames`: the
  sorted time indices whose surface maps are kept. These are the first and the last time and those
  `record?frames=2,7` asks for, at most 12. `surface.temperature` is frames × surface nodes,
  float32. A values-only record has `frames: []`.
- **Held runs.** Finished time-dependent runs held in server memory are capped at 512 MiB in total
  (`heat3d_transient.HELD_BYTES`); the oldest go first and the newest is always kept. A dropped
  run's answers ask for a recompute: *Recompute this run to show t = 0.5 ms.*
- **Results.** A time slider over the exact study times, the surface map at that time, and one
  colour range over the whole run (or *This time*). The values table at that time, graphs of T
  max(t) and of the heat rate per boundary, and **Probe over time** with its graph and CSV. A run
  opened from a file shows its kept frames; the others read *Recompute this run to show t = 0.1
  ms.* Compare pairs runs of one kind: it offers steady runs only.
- **Session.** A model whose document or a run is time-dependent is saved as model3d session
  version 2 ([F2](workspace.md)). Otherwise it is saved as version 1, byte for byte as before.
  Studio before T1 refuses version 2 in its own words (*newer than this Studio reads*). The
  project envelope (F1) is unchanged.

### Electric currents (steady Joule heating)

**Add Electric currents** on the Heat transfer (3D) page turns a steady heat model into one
`joule.steady3d` document ([steady Joule heating on a 3D component](joule_steady3d.md)). Its heat
sources go, with *Heat sources removed; a Joule run is heated by its current only. Undo restores
them.* **Remove Electric currents** goes back to `thermal.steady3d`, with *Electric settings removed;
Undo restores them.* Each is one edit and one Undo step. A Joule model is steady:
- Time dependent is refused with *Time-dependent Joule heating comes later; remove Electric
  currents first.*
- Adding Electric currents to a time-dependent model is refused with *Time-dependent Joule heating
  comes later; set Study 1 to Steady first.*

- **Tree.**
  - Electric currents (3D): **Electrical conductivity** (from Materials, S/m, constant), the
    **Fixed potential n** and **Ground n** rows and **Insulating** every other outer face.
  - **Multiphysics**: **Electromagnetic heating**, Electric currents → Heat transfer (J·E, per
    tetrahedron).
  - A fixed potential of 0 V is a ground. The rows are numbered in document order within each
    group, and the run route names them the same way.
- **Refusals in the draft's words, with the tree's marks.**
  - The reader's refusals come from the check, before anything starts. They carry their path, which
    marks the row:
    - *Fixed potential needs an outer face; via.z1 is inside.*
    - *Electrical conductivity is missing for SiO2; an insulator needs a small positive value.*
  - Refusals that need the mesh end the run after the mesh step and mark their rows from the failed
    run:
    - *Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch.* The engine
      names the keys; Studio says them with the tree's labels.
    - *The connected group of regions 'via' has no fixed potential.*
- **The solve** is `simcase.solve_joule3d` on a server thread, as steady heat solves, so Cancel
  discards the result. The mesh is `build_joule3d_mesh`'s, which is `build_thermal3d_mesh`'s, so a
  heat run and a Joule run of one geometry share the kept mesh.
- **Values** list the engine's balance keys unchanged: `inward_current` per terminal (positive into
  the model), `potential_difference` and `resistance` with two terminals, `joule_power`,
  `inward_electric_power` (the supplied power), `electric_power_imbalance`, the heat rates and
  `reaction_heat_rate_by_boundary`. Then come the steady heat keys of the run record:
  `heat_rate_by_selection`, `total_source` (the Joule heat), `balance_residual`,
  `temperature_min` and `temperature_max`, and `mesh`.
- **Record** `joule-steady3d-run-v1`: the steady record's keys, and its surface also keeps
  `electric_potential` (float32 per surface node) and `current_density_magnitude` (float32 per
  surface triangle, the value of its tetrahedron on the side whose region colours the triangle).
  The Joule heat density is not in the record. A run the server holds answers it
  (`surface?field=joule_power_density`); a run opened from a file reads *Recompute this run to
  show its Joule heat density.*
- **Fields.** `surface`, `cut` and the CSV exports take `field`:
  - `temperature` (the default), `electric_potential`, `current_density_magnitude` or
    `joule_power_density`.
  - A heat run refuses any other field (400, *field: a heat run has temperature only*).
  - A cut of T or V is the exact P1 slice. A cut of |J| or the Joule heat density is constant on
    each cut triangle, taking the value of the tetrahedron it lies in.
  - `cut.csv?field=` writes point rows for T and V, and triangle-centroid rows for |J| and the Joule
    heat density, in metres.
  - The probe of a Joule run answers T, V, the current density vector and |J| of its tetrahedron.
- **Results.** A Quantity selector (Temperature, Electric potential, |J|, Joule heat density) for
  the surface and the cut. The values table lists the currents by terminal, ΔV, R, the Joule and
  supplied power and the balance, then the heat rows.
- **Compare** lists every run. A pair of two study types is refused with *Compare takes two runs of
  one study type; Run 2 is time dependent, Run 1 is steady.*, and a pair of two kinds with *Compare
  takes two runs of one kind; Run 2 is Joule heating, Run 1 is heat transfer.* Two time-dependent
  runs read *Compare of two time-dependent runs comes later.* A Joule pair adds the currents per
  terminal, R and the Joule power to the heat rows.
- **Session.** A Joule document or record is saved as model3d session version 2, as a
  time-dependent one is. Steady heat stays version 1, byte for byte. Studio writes the physics
  entry as `physics.heat`, and reads a Joule document's electric settings from its one physics entry
  whatever its name. So a hand-written document with `physics.joule`, as the engine's own tests write
  it, opens with its fixed potentials and grounds shown.

### Solid mechanics (thermal stress)

A `mechanics.thermoelastic3d` document ([steady heat, then thermal stress, on a 3D component](mechanics_thermoelastic3d.md))
runs through the same route: one physics entry, which Studio writes as `physics.heat`, holding the
heat keys, `supports` and `stress_free_temperature`.

- **Refusals in Studio's words.** The reader's refusals come from the check, before anything
  starts, and carry their path:
  - *Thermal expansion coefficient is missing for Cu.* Likewise *Young's modulus*, *Poisson ratio*
    and *Thermal conductivity is missing for Cu.*
  - *Poisson ratio must be between −1 and 0.5.*
  - Every other refusal reads in the engine's words.
- **Supports that leave the body free.** *Supports leave Component 1 free to move or turn; fix one
  face, or add rollers on three faces.* The engine's check needs the mesh. Once the component's mesh
  is kept under the document's reuse key, the check route answers it on every edit, with no
  process (`simcase.check_thermoelastic3d_supports`). Otherwise Run refuses it after the mesh step
  and before the solve. No heat or elastic solve runs either way.
- **The solve** is `simcase.solve_thermoelastic3d` on a server thread, as steady heat solves, so
  Cancel discards the result. The mesh is `build_thermal3d_mesh`'s, so steady, time-dependent, Joule
  and stress runs of one geometry share the kept mesh.
- **Values** list the steady heat keys of the run record (`heat_rate_by_selection`,
  `total_source`, `balance_residual`, `relative_balance_residual`, `temperature_min`,
  `temperature_max`, `mesh`), then:
  - `maximum_displacement`: value (m), node, `position_m` and region;
  - `maximum_von_mises_stress_by_region`: per region, value (Pa), tetrahedron and its centroid;
  - `reaction_force_by_support`: per support key as written, `[x, y, z]` in N.
- **Record** `mechanics-thermoelastic3d-run-v1`: the steady record's keys. Its surface also keeps
  `displacement` (float32, surface nodes × 3) and `von_mises_stress` (float32 per surface triangle,
  the value of its tetrahedron), with `displacement_max`, `von_mises_stress_min` and
  `von_mises_stress_max` as `{value, unit}`. The stress components are not in the record. A run the
  server holds answers them; a run opened from a file reads *Recompute this run to show* the field.
- **Fields.** `surface`, `cut` and the CSV exports take `field`:
  - per node (P1): `temperature` (the default), `displacement` (the vector), `displacement_magnitude`,
    `displacement_x`, `displacement_y`, `displacement_z`;
  - per tetrahedron (constant in each): `von_mises_stress`, `stress_xx`, `stress_yy`, `stress_zz`,
    `stress_xy`, `stress_yz`, `stress_xz`.
  - A heat run's answers to `field` are unchanged.
  - The probe of a stress run answers T, u, |u|, the six stress components and the von Mises
    stress of its tetrahedron.

## Cylinders and spheres

A `3d` component whose cylinders or spheres are in one of meshloom's builder shapes (C4 a via
through a slab, C5 a sphere in a box, C1 a sphere, C11 concentric spheres;
[builder shapes](geometry_engine3d.md#cylinders-and-spheres-in-builder-shapes-slice-3)) has no
exact complex. The view draws it from `simcase.display_shapes3d`
([display shape](geometry_engine3d.md#display-shape)): faces whose name sets are the mesh's
provenance names, so picking gives the mesh's names, drawn by a display rule of their own
(planar faces exact; cylinder rings and the discs and annuli at its ends as the inscribed
n-gon, n = min(256, max(48, ⌈2πr/ℓ⌉)); spheres as an icosahedral geodesic grid, f =
min(64, max(8, ⌈1.05 r/ℓ⌉)); ℓ = domain diagonal / 200). **Names** adds "Shape drawn for display;
the mesh follows it to within its size" on a curved face; curved faces are shaded by their
vertex normals.

- The display, section and check answers branch on the parsed model's feature types: a component
  holding a cylinder or a sphere goes through `display_shapes3d`; every other one keeps the
  complex's answers unchanged. A cylinder or sphere no builder takes is refused in the builder's
  words, as before.
- The display answer keeps every field. Each face gains `shape` (`plane`, `cylinder`, `sphere`) and
  `segments` (n or f, 0 for a rectangle); a curved face has `axis` and `at` null; the answer gains
  `display_note`. Sections are exact: a cylinder cut by z gives its n-gon, cut by x or y two lines
  at ±√(r² − d²); a sphere cut at d < r a circle of ρ = √(r² − d²).
- The check (`check_view_shapes`) answers the features' coverage from exact volumes (a via is
  `full`; in C11 each sphere but the innermost is `partial`, "covered in part by" the inner ones),
  the regions with exact volumes, no selections, slice 3's estimate under `mesh`
  (route `builder`), and `run` as for boxes and layers (below): on card 2, `{"ok": true}`; a fixed
  temperature on `via.side` gives *Fixed temperature needs an outer face; via.side is inside*
  (E-CONTRACT).
- **Mesh** and **Run** take these components: the mesh job's child maps each boundary or interface
  triangle of the builder's mesh to the display face whose name set equals the set of provenance
  names that hold that triangle (`route: "builder"`).

The card `model3d-via-slab-3d.json` (`/model3d-assets/`) is stage 5's E2: a slab
[−1, 1]² × [0, 1] m with k_s = 1 W/(m·K), a via r = 0.3 m at (0, 0) with k_v = 100 W/(m·K),
T = 300 K on z0 and 301 K on z1, the sides insulated, `mesh.element_size` 0.1 m. The expected
heat rate is Q = ΔT/L · (k_v πr² + k_s (A − πr²)) = 31.99159 W.

## What it sends and answers

- `POST /api/model3d/display` takes `{"doc": <document>, "component": <name or
  null>}` (without a name, the first `3d` component). `GET /api/model3d/display`
  answers the card document. The answer is `{"ok": true, ...}` or `{"ok": false,
  "refused": <message>}`; requests are read as on the other lab routes
  ([geometry lab](geometry_lab.md#what-it-sends-and-answers)).
- The display tessellation is built on the server from the exact complex, not
  from the mesh. Every face of the complex is an axis-aligned polygon (with holes);
  it is split exactly, in pm integers, into rectangles over the grid of its own
  vertex coordinates, and each rectangle into two triangles. Every triangle lies
  on its face's plane, inside its polygon, and carries its face's id.
- Arrays are little-endian base64: `positions` (float32, metres from the domain
  centre `origin_m`, each from its exact pm value), `indices` (uint32, three per
  triangle), `triangle_faces` (uint32, the face id of each triangle), and the face
  outlines `edges` (float32 segment end points) with `edge_faces`.
- `faces` gives per face: `id`, `axis` and `at` (its plane, in the component's
  length unit), `names` (the sorted provenance), the regions on its `minus` and
  `plus` sides, `exterior`, `tag`, the exact `area`, and its triangle range.
  `regions` gives name, material, `void`, exact `volume` and faces; `selections`
  and `tags` follow the engine; `summary` is a text listing.
- `POST /api/model3d/section` takes the same envelope plus `"axis"` (`x`, `y` or
  `z`) and `"at"` (a number in the component's length unit, rounded once to pm).
  It answers the segments where the plane meets the closed faces (`segments`,
  float32, two end points each, same frame; `segment_faces`), the faces cut and
  the regions met. A plane outside the domain is refused by name.
- The answer is deterministic (W15): nothing unordered reaches it. Each face also
  lists under `alone` the names that select that face and no other.
- `POST /api/model3d/check` is the 3D builder's check (same envelope). It answers
  `{"ok": true, ...}` with:
  - `features`: per feature its `index`, `id`, `type`, its `volume` inside the
    domain and the volume its own cells keep (`owned`), both in the component's
    length unit cubed, and its `coverage`; a box also has its evaluated `size` (x, y, z in the
    component's length unit, its parameters and expressions evaluated) and a layers feature its
    `layers`, each layer's evaluated `[z0, z1]` from the bottom in the same unit. The coverage is `full`, `partial`
    ("covered in part by N (id)"), `none` ("covered by N (id); adds no region") or `outside`
    ("outside the domain; adds no region"). N lists the later features (numbered
    from 1) whose box overlaps it and that keep volume themselves. All of this is
    computed exactly from the complex, in pm.
  - `parameters`: SI value, unit, the written value, and `used_by`, the fields of
    the component that name the parameter.
  - `regions`, `selections`, and the display answer under `display`.
  - `mesh`: the estimate of meshing the component, `{"ok": true, "estimate": ..., "key": ...}`
    in the words of `/api/model3d/mesh/estimate` (`simcase.estimate_mesh3d`, the mesh job's
    reuse key), or the refusal that blocks meshing in the form below: E-MESH-ESTIMATE above the
    element count limit, a below-tolerance E-CONTRACT, or two values that round to one
    coordinate (E-3D-COMBINATION at `features[i]`). An E-MESH-ESTIMATE refusal also carries
    Studio's advice: `tetrahedra`, `limit`, `suggested_size` (the smallest size the limit takes)
    and `suggested_minute` (the smallest whose estimated time is at most 60 s), each with its
    estimate (`suggested_tetrahedra`, `suggested_seconds`, `minute_tetrahedra`, `minute_seconds`;
    the engine's estimate, not a measured time). The shape is formed either way, so the
    answer stays `"ok": true`; on the card it adds about 7 ms to the check's 8 ms.
  - `domain`: the component's domain in its length unit, with parameters and expressions evaluated
    (numbers), for the workspace's Domain row, size guards and Add feature's defaults.
  - `run`: whether Run would take the document, read as `POST /api/model3d/run` reads it before it
    starts anything (one `thermal.steady3d` physics entry, then the kind's reader): `{"ok": true}` or
    `{"ok": false, "refused": <the reader's words>, "code"}`, for example *Fixed temperature needs an
    outer face; via.z1 is inside* (`E-CONTRACT`). It starts no run, mesh job or process (about 10 ms
    on the card). A connected group of regions without a fixed temperature is found only on the
    mesh, so that refusal comes from a run.
- A refusal while forming is `{"ok": false, "refused": <the engine's message as written>,
  "code", "path", "feature_index"}`. The index is the `features[i]` the path names,
  or null, and the builder marks that feature.
- `POST /api/model3d/selection` takes the envelope plus `"face"` (a face id) and
  `"name"`, and answers the document with `selections[name] = {"boundary":
  <name>}`, where `<name>` is the first of the face's sorted names that selects it
  alone ("Use for → New selection"). A face that no single name selects, a name
  already taken and a feature id are refused by name.

The mesh job:

- `POST /api/model3d/mesh/estimate` takes the display envelope and answers
  `{"ok": true, "estimate": {"code": "I-MESH-ESTIMATE", "message", "component",
  "tetrahedra", "limit", "seconds"}, "key"}` or `{"ok": false, "refused", "code"}`.
- `POST /api/model3d/mesh` takes the same envelope. It answers the estimate's refusal
  with 400, a running job with 429, and otherwise `{"job", "status", "reused",
  "estimate", "key"}`: `status` is `"done"` with `reused: true` when the kept mesh's key
  matches, else `"running"`.
- `GET /api/model3d/jobs/{job}` answers `status` (`running`, `done`, `error` or
  `cancelled`), `step` (`forming`, `meshing`, `checking`, `ready`), `elapsed_s`,
  `expected_s`, `longer_than_estimate`, `error` and `has_result`.
  `POST /api/model3d/jobs/{job}/cancel` terminates the child (terminate, then kill after
  1 s) and removes its directory. `GET /api/model3d/jobs/{job}/result` answers the mesh
  (409 until the job is done). Job ids are made by the server (`m3d-` and 12 hex digits);
  any other id is 404.
- The child is started with `multiprocessing`'s `spawn` context on every platform. It
  writes the mesh as NumPy arrays under fixed names into a temporary directory the
  server made (`tempfile.mkdtemp`); the server reads them back and removes the directory
  before it reports the job done, after a cancel or a failure, and when the server exits.
  No path comes from a request.
- The mesh answer has the display answer's frame, `faces` (with the mesh's triangle
  range per face), `regions`, `selections` and `tags`, and in place of the display
  triangles the mesh's surface only: `positions` (float32), `indices`, `triangle_faces`
  (the complex face id), `triangle_regions` (int32 index into `region_names`: the plus
  side's region, else the minus side's), `edge_indices` (uint32 pairs) with `edge_faces`,
  and `stats`. The tetrahedra stay on the server.

The page loads three.js 0.186.1 from Studio itself
([browser-served files](../../third-party.md#browser-served-files)) and the view's
own modules from `/model3d-assets/`; the page policy stays `script-src 'self'`.

### Camera

The first camera is the isometric one, and picking (W3) is checked against it:

- the frame is metres from the domain centre, and R is half the domain diagonal;
- an orthographic camera looks at the target from target + 4 R e, with
  e = (1, 1, 1)/√3 and up +z; its axes are z = e, x = normalize(up × z),
  y = z × x (three.js `lookAt`);
- **Fit** frames a sphere of radius 1.1 R: for a W × H canvas with W ≥ H, half
  height 1.1 R and half width 1.1 R W/H, otherwise half width 1.1 R and half
  height 1.1 R H/W (divided by the zoom);
- a canvas point (px, py) in CSS pixels is at ndc (2 px/W − 1, 1 − 2 py/H);
- the axis views look along ±x, ±y (up +z) and ±z (up +y).

Picking is a CPU ray cast against the display triangles (float32), nearest hit on
a shown face, on the kept side of the section.

## Checks

Pre-registered (fixed before measuring; never loosened):

| Check | What | Threshold | Measured | Where |
|---|---|---|---|---|
| W1 | every display triangle carries an exact surface's provenance, on E1, the card and 50 seeded G1 sets: (a) face id missing or name set different from the face's; (b) vertex off the face's plane or outside its polygon, or centroid not inside (exact, on pm values before float32) | (a) 0; (b) 0 | 0; 0 (52 documents, 1458 faces, 3066 triangles) | `tests/simcase/test_studio_model3d.py` |
| W2 | per face, area of its float32 triangles against the exact face area | ≤ 1e-6 relative | 9.5e-8 worst (G1 seed 0, face 7) | same |
| W3 | picking at 40 fixed points, 1440 × 900 window, isometric camera, card: face id and first name, against an independent ray cast on the exact complex written before the view (`tests/simcase/model3d_pick_oracle.py`, `studio_model3d_pick_points.json`; 26 raster points within 3 px of an edge excluded) | 40/40 | 40/40 | `tools/studio_browser/model3d_view_browser.mjs` |
| W12 | first view at 1440 × 900 and 390 × 844: no console error, no CSP violation, canvas visible and not empty, no horizontal scroll at 390, faces list reachable by Tab; screenshots kept | all hold | all hold (faces list after 17 Tabs; 18 since the **Mesh** button, rerun 2026-11-27) | same |
| W13 | keyboard only: rotate, an axis view, select `via.z1` from the faces list, with no pointer event | complete | complete, 0 pointer events | same |
| W15 | SHA-256 of the display answer over 3 fresh server processes | identical | identical | `tests/simcase/test_studio_model3d.py` |
| W8 | Cancel: a mesh job estimated ≥ 60 s (the card at 0.28 µm: about 69 s), cancelled 3 s after it starts, on a real server process | the child process has exited 2 s after Cancel; no result is kept; server RSS within 50 MB of before | all hold | all hold, 3 of 3 runs (RSS +0.2 MB; no file left) | `tests/simcase/test_studio_mesh3d_job.py`, CI job `studio-mesh3d-w8` (main pushes and manual dispatch) |
| W9 | Estimate: the card at 0.5×, 0.99× and 1.5× the limit | `I-MESH-ESTIMATE` answered before meshing; the 1.5× document refused before a process starts | 3/3 | 3/3 | `tests/simcase/test_studio_mesh3d_job.py` |
| W12 (mesh view) | first mesh view of the card at 1440 × 900 and 390 × 844: no console error, no CSP violation, mesh canvas visible and not empty, no horizontal scroll at 390, faces list reachable by Tab; screenshots kept | all hold | all hold (faces list after 5 Tabs) | `tools/studio_browser/model3d_mesh_browser.mjs` |
| W6-E1 | E1 (three slab layers, the extrude route) through `POST /api/model3d/run` against `meshine.extrude` + `galerkin.solve_steady_heat_3d` called directly: SHA-256 of nodes, tetrahedra, temperature and reaction heat rate | identical | identical | `tests/simcase/test_studio_heat3d_run.py` |
| W6-card | the `layer-stack-3d` card (meshloom route, a via source) through the route against `build_mesh3d` + `solve_steady_heat_3d` called directly: the same SHA-256 | identical | identical | same |
| W7 | E1 through the route against `refsol.thermal3d.layered_slab` (exact for P1): max nodal \|T_h − T\|; relative error of the top heat rate (`heat_rate_by_selection.z1`) | ≤ 1e-10; ≤ 1e-9 | 1.4e-12 K; 2.5e-11 | same |
| W17 | the cut of E1 against an exact P1 slice computed in rational arithmetic (`fractions.Fraction`): same points, max \|T − T_exact\|; six planes (z on the 1 mm interface, z = 1.2345 mm, x = 3.3, y = 7.1, the faces x = 0 and z = 2.5 mm), extrude and meshloom routes, and `cut.csv` through the route at z = 1.2345 mm | ≤ 1e-12 K | 2.8e-14 K worst (0 on node planes) | `tests/simcase/test_studio_heat3d_slice.py`, `test_studio_heat3d_run.py` |
| W8-run | Cancel during a run's mesh step: the heat card at 11 µm (estimate about 69 s), cancelled 3 s after the run starts, on a real server process | the child has exited 2 s after Cancel; the run is cancelled and keeps nothing; no file left | all hold | `tests/simcase/test_studio_heat3d_run.py`, CI job `studio-mesh3d-w8` |
| TH1 | E1 (extrude) and card 1 (meshloom) as `thermal.transient3d` through `POST /api/model3d/run`, against `build_thermal3d_mesh` and galerkin's `solve_transient_heat_3d` called directly with the inputs written out; and the route's record against the record written directly (run ids excluded) | SHA-256 of nodes, tetrahedra, T (S × N) and stored heat identical; records equal | identical 2/2; equal 2/2 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH2 | card 1, every face insulated, Q = 4 K/s × C per region on 0.25–1 s, times 0, 0.25, 0.75, 1, 1.5, 2 s, through the route | max \|T − T_exact\| ≤ 1e-10 K; stored-heat increments ≤ 1e-9 relative | 6.764e-12 K; holds | same |
| TH4 | card 1 at 40 µm, source always on, 200 times geometric to 10 s, against the `thermal.steady3d` route on the same kept mesh | max \|T(10 s) − T_steady\| ≤ 1e-6 K | 8.868e-12 K | same |
| TH5 | energy ledger per interval from the route's values: card 1 with flux, convection and a window; the TH3 bar (112 intervals) | ≤ 1e-9 relative, every interval | 8.862e-13; 5.454e-12 | same |
| TH6 | the cut (z = 550 µm, x = 123.4 µm) and the probe (6 points) at frames 2 and 5 against the rational P1 slice (W17's method) and the P1 interpolant; the probe series | ≤ 1e-12 K; first sample equals the initial temperature exactly | 2.841e-14 K, 3.477e-14 K; probe 5.124e-14 K; exact | same |
| TH7 | Cancel 3 s into a solve measured at 211 s (the TH3 bar at h = 2.1 mm, 105,633 nodes, 150 times), on a real server process | the solve child has exited 2 s after Cancel; nothing kept; RSS within 50 MB | all hold (RSS +7.0 MB, no file left) | `tests/simcase/test_studio_heat3d_transient_cancel.py`, CI job `studio-mesh3d-w8` |
| TH8 | the refusals in Studio's words: initial ≠ fixed, a window end that is not a study time, a missing heat capacity, times that do not increase, and the size of a kept mesh (200 times × 105,633 nodes) | words as written; no process started | 5 / 5 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH9 | the time slider of a run in 6 states: first, last, middle, after Save and Open, after Recompute, after an edit | the values rows equal `/values` (or the record's values) at that index; greyed when stale or not kept | 6 / 6 | `tools/studio_browser/model3d_transient_browser.mjs` |
| PX1 | Mesh, then a steady and a transient run of one geometry | mesh child processes after the first: 0 | 0 (solve children: steady 0, transient 1) | `tests/simcase/test_studio_heat3d_transient.py` |
| PX3 | the steady record of both cards and the version 1 session of the run fixture, against main 1749b6ed | bytes identical; a steady-only model is written as version 1 | identical (records 2/2, sessions 3/3) | `tests/simcase/studio_model3d_transient.cjs` (the comparison once, in the pull request) |
| PX4 | version 2 sessions with each new record: Save and Open; a Studio before T1 opening one | digests equal; refused in its own words, tab unchanged | equal; *This model3d session is version 2, newer than this Studio reads (version 1). Open it in a newer Studio.*, unchanged | same, and the browser script |
| PX5 | card 1 at 40 µm with 200 times | run time, RSS and record size recorded; tab JS heap ≤ 300 MB | 6.57 s, 1,551 nodes, server RSS 119 → 131 MB (solve child peak 163 MB), record 213,765 bytes, 2.74 MB held; heap 8.1 MB | the browser script |
| PX6 | W12 (1440 × 900 and 390 × 844) and W13 (keyboard only) for the Study, Heat capacity and run pages | as W12 and W13 | all hold; 0 pointer events | same |
| JH1 | card 2 as `joule.steady3d` (1 V between z0 and z1) through `POST /api/model3d/run`, against galerkin's `solve_steady_electric_3d` + `solve_steady_heat_3d` called directly; and the route's record against the record written directly | SHA-256 of V, J·E, T and the reactions identical; records equal | identical; equal | `tests/simcase/test_studio_joule3d.py` |
| JH2 | three layers σ = 1, 0.01, 0.5 S/m, 1 V across z0–z1, extrude route, through the route | V ≤ 1e-10 V against piecewise linear; I ≤ 1e-9 relative | 2.887e-15 V; 9.194e-16 | same |
| JH3 | card 2 (σ_v = 100, σ_s = 1 S/m, 1 V): (a) against the steady heat run with k = σ and ΔT = 1 K on the same kept mesh; (b) the parallel formula | (a) ≤ 1e-10 relative; (b) e_I ≤ 1e-2 at h = 0.1 | (a) V 2.842e-14, I against Q 0; (b) 7.506e-3 | same |
| JH4 | the powered bar (2 V, σ = 10, k = 2, z0 300 K, z1 convecting at h = 20) at h = 0.02, 0.01, 0.005 m through the route | I and P ≤ 1e-9 relative; T rise ≤ 2 % at the finest, decreasing | holds; 2.000e-3, 5.930e-4, 1.819e-4 (the engine's numbers: the route is bit-identical) | same |
| JH5 | power balance from the route's values: Σ V_k I_k, the Joule power, the generated and the outward heat | ≤ 1e-9 relative | ≤ 1.541e-13 (bars), 6.042e-15 (card 2) | same |
| JH6 | the four refusals in the draft's words with their tree marks: a missing conductivity and an inner face from the check (with their path), shared nodes and a group without a fixed potential after the run | words as written; marks; 4 / 4 | 4 / 4 (PR and browser) | same, `tools/studio_browser/model3d_joule_browser.mjs` |
| PX1 (J1) | Mesh, then a steady heat run and a Joule run of one geometry | mesh child processes after the first: 0 | 0 | `tests/simcase/test_studio_joule3d.py` |
| PX6 (J1) | W12 (1440 × 900 and 390 × 844) for the Electric currents and conductivity pages and the Joule run page with each quantity; W13 keyboard only | as W12 and W13 | all hold; 0 pointer events | the browser script |
| PX7 | Compare of a Joule pair and of a mixed pair | cells equal the pair helper on `/values`; the mixed-pair words | equal (Joule power, R, current); *Compare takes two runs of one kind; Run 3 is heat transfer, Run 2 is Joule heating.* | same |
| TS1 (S1) | card 1 (`layer-stack-3d`, 40 µm, 6774 tetrahedra) with Solid mechanics (E, ν, α per material, z0 fixed, stress free at 300 K) through `POST /api/model3d/run`, against `simcase.solve_thermoelastic3d` on the route's kept mesh and against `simcase.run`; the route's record against the record written directly; also the 3D view card (`via-stack`, 1132 tetrahedra) | SHA-256 of u, σ and the reactions identical; records equal | identical (3f0bb4f8…; 5a5c8afd…); equal | `tests/simcase/test_studio_stress3d.py` |
| TS2 (S1) | one material, uniform 350 K, stress free at 300 K, rollers on three faces, on the extrude, meshloom and builder routes, through the route | \|u − αΔT(x − x₀)\| ≤ 1e-10 relative; \|σ\| ≤ 1e-6 EαΔT | ≤ 2.0e-15; ≤ 7.4e-15 | same |
| TS3 (S1) | the engine's powered bar at 50, 25 and 12.5 mm through the route | at the finest size σ ≤ 15 %, u ≤ 5 %, end forces ≤ 3 %, each strictly decreasing; tetrahedra ≥ 4× per halving; u, σ and reactions equal the engine's | 6.198 %, 0.1801 %, 0.1944 %, decreasing; 48, 384, 3072; equal | same |
| TS4 (S1) | the engine's four support sets that free a motion, by the check route on a kept mesh and by the run route; a missing material constant and ν = 0.5, −1, 0.7, −1.5 | refused in Studio's words, no solver call; 4/4 | 4/4 (*Supports leave Component 1 free to move or turn; fix one face, or add rollers on three faces.*); 6/6; 0 solver calls | same |
| PX1 (S1) | Mesh, then steady, time-dependent, Joule and stress runs of one geometry | mesh child processes after the first: 0 | 0 | same |
| W1(a) shapes | C1, C4, C5, C11 and the E2 card: every boundary or interface triangle of the mesh has a display face id, and the face's name set equals an independent table from slice 3's tag tables applied to meshloom's own builder mesh at the same h | 0 mismatches | 0 (720, 1614, 1662, 1220 and 5658 triangles) | `tests/simcase/test_studio_model3d_shapes_mesh.py` |
| W1(b) shapes | the same five: on every planar display face, `vertices[:, axis] == coord` exactly, in pm before float32 | 0 off-plane vertices | 0 (8, 6, 0, 0 and 8 planar faces) | `tests/simcase/test_geometry_display3d.py` |
| W2 shapes | display areas against the exact areas, s(x) = sin x / x: rectangles relative; disc (A − A_h)/A ≤ 1 − s(2π/n); annulus 0 ≤ A_h − A ≤ πr²(1 − s(2π/n)); cylinder side (A − A_h)/A ≤ 1 − s(π/n); sphere 0 ≤ (A − A_h)/A ≤ max_f (ρ_f/R)² (each + 1e-12) | rectangles ≤ 1e-6; the bounds | rectangles 0; disc 4.14e-4, annulus 3.15e-5 of A, side 1.04e-4 (n = 126, at their bounds); spheres 1.18e-4 to 4.56e-4 against 2.24e-4 to 8.63e-4 | same |
| W18 | the E2 card through `POST /api/model3d/run` at h = 0.1: e_Q = \|Q_h − Q\|/Q, Q_h the reaction on z1; and Q_h, nodal T and reaction against `build_mesh3d` + `galerkin.solve_steady_heat_3d` called directly, by SHA-256 | ≤ 1e-2; identical | 7.51e-3 (Q_h = 31.75147 W, Q = 31.99159 W; 23,427 tetrahedra); identical | `tests/simcase/test_studio_model3d_shapes_mesh.py` |
| W14 (run) | time and size of the surface map and of a z cut, server side | recorded | below | `tests/simcase/test_studio_heat3d_run.py` (the largest with `OPENPHYSICS_STUDIO_W14=1`) |
| W14 | performance at the card at about 48,000 tetrahedra and at 150,000 surface triangles: mesh answer time, mesh view frame time (median of 120 frames), tab JS heap | recorded; gate in Chromium with hardware GL: heap ≤ 300 MB, median frame ≤ 33 ms | recorded below; gate **not run** (software GL only) | same |

W14, recorded on 2026-11-27 in headless Chromium 158 on Linux (Xeon at 2.1 GHz, 4 CPUs, no GPU: the
renderer was ANGLE on SwiftShader, so the hardware-GL gate was not run and is not
claimed). The 150,000-triangle case is a mesh answer made by the script from the card's
display triangles (each split into four until the count is reached) and served to the
page in place of the server's, so that it measures the view at that size:

| Case | Mesh answer | Click to mesh drawn | Median frame (120) | JS heap + array stores |
|---|---|---|---|---|
| card, 0.375 µm: 47,047 tetrahedra, 12,411 surface triangles | 10 ms, 0.73 MB | 11.5 s (meshing included) | 53 ms | 10.1 MB |
| 150,002 surface triangles | 197 ms, 8.9 MB | 1.0 s | 392 ms | 41.1 MB |

W14 (run), recorded on 2026-11-28 on Linux (Xeon at 2.1 GHz, 4 CPUs), through the TestClient:

| Case | Run (mesh and solve) | Surface map | Cut at z = 505 µm |
|---|---|---|---|
| heat card, 40 µm: 6,774 tetrahedra | 2.1 s | 3 ms, 0.10 MB | 24 ms, 0.05 MB |
| heat card, 6.4 µm (estimate 586,395, the largest under the limit): 468,472 tetrahedra | 126 s | 13 ms, 1.77 MB | 123 ms, 0.30 MB |

The run's tests also check the refusals before any process (not the kind, the reader's refusal,
the estimate limit), the 429s, the reuse of a kept mesh without a process (also after **Mesh** of
E1), the unanchored group named by its regions, the probe against the exact slab (1e-10 K) and
outside, the values, the exports' headers and the record; `tests/simcase/test_studio_heat3d_process.py`
(platform-install, Linux, macOS and Windows) cancels a run in its mesh step without HTTP.

The kept meshes' own checks (`tests/simcase/test_studio_mesh3d_kept.py`, without HTTP; registered
before the change): MC8, two documents of card 1 with `t_ox` 10 µm and 5 µm (both `stack3d`) meshed
one after the other, then Run of each starts 0 mesh child processes (on the earlier name-only key, Run
of the first started 1); MC9, of five meshes under two component names, the least recently used is
dropped and **Mesh** of the other four starts 0 child processes, of the dropped one 1; MC10, the
result of a dropped mesh's job answers 410.

The job's own tests also check the 429 answer, that a cancelled job keeps nothing (no
mesh, no directory, a 409 result), that the reuse key changes with the geometry or mesh
block and not with other blocks or key order, that a job in meshloom's non-return (the
thin-strip document) is still meshing long past twice its estimate and ends within 2 s of
Cancel, that a server that exits mid-job leaves no child and no directory, and the mesh
answer (every face meshed on its own plane, faces and names as the display answer's). The
platform-install workflow runs the process-level ones (`tests/simcase/test_studio_mesh3d_process.py`, without an HTTP client) on Linux, macOS and Windows.

Also tested: section outlines lie on their plane and have the exact cut length of
each face (four planes of the card, one along an edge of the via's hole);
refusals carry the engine's words; the asset route serves only its files; the pure
helpers (`tests/simcase/studio_model3d.cjs`: camera contract, controls, picking,
visibility).

The browser checks are local (Playwright with a Chromium it can launch, not in
CI); run them against a running Studio:

```sh
python -m simcase.studio --no-browser --port 8765 &
node tools/studio_browser/model3d_view_browser.mjs http://127.0.0.1:8765 out-dir
node tools/studio_browser/model3d_mesh_browser.mjs http://127.0.0.1:8765 out-dir-mesh
node tools/studio_browser/model3d_transient_browser.mjs http://127.0.0.1:8765 out-dir-transient [http://127.0.0.1:8766]
node tools/studio_browser/model3d_joule_browser.mjs http://127.0.0.1:8765 out-dir-joule
```

## Limits

- A 3D model is not kept for recovery; save the project or session to keep it. Reloading the tab
  loses unsaved 3D work. A tab opened with **Open in a new tab** (`/workspace?card=…&fresh=1`)
  offers no browser recovery and writes none, so the recovery records of the tab it came from stay
  as they are.
- Boxes and slab layers only, as stage 5 slice 1; read-only (no feature editing in
  3D).
- The mesh is meshloom's (experimental) and its quality is meshloom's. The estimate is
  the engine's T; the actual count differs (the card: 20,160 estimated, 23,652 made).
  The steps are the ones Studio knows; inside meshloom there is no progress to show.
- The kept meshes live in the server's memory and end with it; the model workspace does
  not show the mesh yet.
- A steady run's solve cannot be interrupted; Cancel during it discards the result when it returns.
  A time-dependent run's solve is a child process that Cancel ends. The server holds the mesh, the
  solution and its answers in memory for the last ten successful runs, and time-dependent ones within
  512 MiB in total.
- Time-dependent runs (T1): at most 200 study times and 20,000,000 temperature values per run; one
  source window for all heat sources; no time between study times; Compare takes steady runs only.
  The held-byte cap of 512 MiB was set from PX5: a card run holds 2.74 MB, and a run at the value
  cap holds about 170 MB, so the cap keeps all ten finished card runs or the three newest runs at
  the value cap. The Study sequence line follows the study; the card's status line still reads
  *3D steady heat*.
- Components in meshloom's builder shapes (cylinders, spheres) are drawn from a display shape, not
  an exact complex: the drawn rings and spheres are within the display rule's bounds (W2) of the
  exact surfaces, and the mesh follows them to within its own size. A selection cannot be made
  from a curved-shape face yet ("Use for → New selection" is refused in the engine's words; the
  builder route takes no selections or boundary tags); boundary names work in physics fields
  (for example `prescribed_temperature` on `z0`, `z1` or `via.bottom`).
- A component holding one `layers` feature (E1) is meshed through
  `meshine.extrude` (by Mesh and Run alike), and `evaluate3d` refuses it; the view takes its complex from
  the public `simcase.display_complex3d`, which builds for it the complex the
  meshloom route would build.
- Each request evaluates the whole component on the server; the CPU pick visits
  every shown triangle (fine for the few hundred of these documents).
- A section removes one side and draws the outline; cut regions are not capped.
- The canvases are 720 × 504 CSS px from a 1300 px wide window, otherwise the column
  width at 10:7. The browser checks ran in headless Chromium on Linux only, with software
  GL; the mesh view's frame time with hardware GL is not measured here.
