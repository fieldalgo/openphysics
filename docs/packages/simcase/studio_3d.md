# 3D view in Studio (experimental)

**English** | [한국어](../../locales/ko/pages/packages/simcase/studio_3d.md)

[Documentation home](../../README.md)

Status: **experimental.** The 3D view shows a `3d` component of a version 1
geometry document ([contract](geometry_document.md)) on the
[geometry lab](geometry_lab.md) page at `/geometry-lab`. It is read-only and takes
what the stage 5 engine takes: boxes and the slab layers of `layers` features
(`simcase.geometry_engine3d`), and cylinders and spheres in meshloom's builder shapes, drawn
from a display shape ([Cylinders and spheres](#cylinders-and-spheres)), and rect, trapezoid and polygon
extrudes, which its check, display and section take ([What it sends and answers](#what-it-sends-and-answers)); it can mesh them ([Mesh](#mesh)) and solve 3D steady heat on
them on the server ([Run](#run)). The [workspace builder](workspace.md) can add and edit these features. Its page, its controls and its HTTP answers may change
in any release.

## Use

The 3D cards of the model workspace are walked through step by step in the
[3D tutorial](studio_3d_tutorial.md); this page covers the geometry lab.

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
| Zoom | wheel once the view is engaged (click or Tab into it), or Ctrl/Cmd + wheel | `+` and `−` |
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
  a 3d component; boxes, slab layers and rect, trapezoid and polygon extrudes are, …`).

The 3D view draws no mesh edges: it shows the exact geometry. The mesh is drawn
in its own view under **Mesh**.

## Mesh

**Mesh** makes the tetrahedral mesh of the shown `3d` component with
`simcase.build_mesh3d` (meshloom), in a child process of the server, and shows the
mesh's surface. It runs no physics and changes no file.

- **Estimate first.** Whenever the 3D view shows a component, the page asks for the
  `I-MESH-ESTIMATE` estimate (`simcase.estimate_mesh3d`, which meshes nothing) and shows
  it as, for example, "Estimate 48,000 tetrahedra · about 15 s": T = 6.3 ∫ dV / s³ with s the
  element size, smaller in thin layers and gaps
  ([the estimate](geometry_engine3d.md#use)),
  rounded to two significant figures, and the estimated time, 2 s plus 0.26 ms per estimated
  tetrahedron, rounded up in the same formatter as Studio 3D (an estimate, not a bound:
  [meshing time](geometry_engine3d.md#meshing-time)). Above `mesh.element_count_limit`, **Mesh** is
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
  runs). meshloom cannot be interrupted; the child process is what makes a job end. Two
  boxes inside the background, face to face 6e-8 of the domain diagonal apart, used to mesh
  for minutes and now end at once with meshloom's "thin gap" message. A gap whose estimate
  stays under the cap can still mesh for minutes (two boxes whose faces meet over a
  0.2 µm patch, 6e-8 apart: [meshing time](geometry_engine3d.md#meshing-time) has its
  recorded runs); Cancel ends such a job (the meshloom overview's
  limits say which gaps it checks).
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
  its solve runs in a child process. The table holds `thermal.steady3d`, `thermal.transient3d`,
  `joule.steady3d` and `mechanics.thermoelastic3d`, then `mechanics.elasticity3d`, `mechanics.modes3d`
  the [nonlinear solid kinds](#contact-plasticity-and-large-deformation), the
  [electromagnetic and acoustic kinds](#electromagnetic-and-acoustic-kinds),
  [conjugate heat](#conjugate-heat), the
  [moisture kinds](#moisture-swelling-and-orthotropic-materials) and
  [spinning components](#spinning-components), and
  [natural frequencies under load](#natural-frequencies-under-load).
  A document whose one physics entry is of another kind is refused before anything starts, by the
  check and by Run (400, `E-CONTRACT`): *Studio's 3D run does not take thermal.transient2d documents
  yet; it takes acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d.* A `type` that is not a string is shown as JSON
  (cut to 40 characters): *Studio's 3D run takes a physics type written as a name in quotes; this
  entry's type is 5. It takes acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d.* A mesh-only document meshes with the
  `thermal.steady3d` mesher, as before.
- **Two steps.** `mesh`: when the component's kept mesh has the same reuse key it is taken at once
  (`reused: true`, no process); otherwise it is the [Mesh](#mesh) job itself, in its child process
  and kept for the component afterwards as **Mesh** keeps it. `solve`: `simcase.solve_thermal3d` on
  a server thread, on the kept mesh read back with `simcase.mesh3d_from_arrays`
  ([on an existing mesh](thermal_steady3d.md#on-an-existing-mesh)), so the result is
  `simcase.run`'s, bit for bit. The status has the mesh job's fields: `step` of `steps` `mesh`, `solve`,
  `done`, the elapsed and expected times, `longer_than_estimate` (in the mesh step only: the expected
  time is the mesh estimate), `route`.
- **One run at a time**, and one mesh child per server: a run that needs a mesh is refused while a mesh
  job runs (429, "Studio is already running one 3D heat model; wait for it or cancel it.", or the mesh
  job's words). A run whose mesh is kept needs no child and solves beside a running mesh job, except
  a time-dependent run: its solve child takes the one child slot, so it is refused while a mesh job
  runs (the mesh job's words), and no mesh job starts while it solves.
- **A run or a mesh that is going holds the page.** A file, a card or another 3D document does not open before it has
  ended: the page asks to wait or to cancel it. When the server has not answered for about 15 s, or does not answer a
  Cancel within 5 s, the page says so and another model can be opened; what was going may be lost. An answer that comes
  late is still taken. On the Library the words have a way back to the page with Cancel, and a reload asks first.
- **Answers belong to the document they were asked for.** When another document is opened during such a silence, the start of a mesh or
  a run is cancelled as soon as the server names it, and a late section, cut, probe or field is dropped. A second press of
  **Mesh** or **Run** before that starts nothing.
- **Warnings before a run.** The messages list what the reader warns of in the document, such as a Young's modulus far
  outside the usual range, for every kind that Run takes, until the document accepts it.
- **Values as they are written.** A field takes every unit the document reader takes for its value (25 degC, 2 GHz,
  0.4 W/(cm K)) and writes it with that unit. The lengths of the geometry take m, mm, um and nm. Applying a form in which
  nothing was changed is no edit.
- **Accepted values.** A value written `{"value": …, "accept": {…}}` is shown and edited as the value alone. The model
  that is sent and saved keeps the reason while the value is the accepted one: another value loses it, and Undo brings
  both back. In a list the reason goes with its item when items are moved or removed. When equal items make it impossible to
  tell which one, it is dropped and the messages say so.
- **Cancel** in the mesh step ends the child as **Cancel meshing** does. A steady run's solve cannot
  be interrupted: Cancel in the solve step marks the run cancelled ("Run cancelled; nothing kept.")
  and its result is discarded when the solve returns.
- **A connected group of regions with no fixed temperature** is refused naming its regions: "Fixed
  temperature is missing on the connected group of regions 'B': each connected group of regions needs
  one (galerkin: each connected component of the mesh needs a Dirichlet node)". Since 2026-12-07 the
  kind finds it before the solve (`simcase.thermal3d.check_anchors`, shared with `joule.steady3d` and
  the thermal-stress kind), and its refusal carries each body's region names
  (`unanchored_regions`); a galerkin refusal that still reaches Studio is read back by
  `heat3d_runs._unanchored` from the tetrahedra's connected components, as before. A fixed temperature on
  an interior face is refused by the reader ("Fixed temperature needs an outer face; …").

Answers (`/api/model3d/runs/{run}/…`; positions are float32 from the view's `origin_m`, lengths in
requests in the component's unit, as for sections):

| Route | Answer |
|---|---|
| `values` | `heat_rate_by_selection` (W per `prescribed_temperature` name, the run's `heat_rates_by_boundary()`: [names that share an edge are split](thermal_steady3d.md#heat-rate-per-fixed-temperature-name)), `heat_rate_rule` (`"boundary-flux"`; a run saved before it has none, and its names that shared an edge counted the edge under the first), `total_source`, `balance_residual` (outward minus source, W) and `relative_balance_residual`, `temperature_min` and `temperature_max` with node, position and region, the mesh stats, route and reuse key, and `document_sha256` (of the canonical document); a `thermal.steady3d` run adds `outward_convective_heat_rate`, `outward_radiative_heat_rate` and `outward_natural_convective_heat_rate` (W, the summary's totals), each only when the document gives `convection`, `radiation` or `natural_convection` |
| `extremes` | `{run, temperature_min: {node, regions}, temperature_max: {node, regions}}`: the distinct regions of the tetrahedra sharing each extreme node, in the mesh's region order, from the mesh the server holds (an HTTP view; `values`, the exports and the record are unchanged); a run the server does not hold is refused like the other run routes (404, *no such 3D heat run*) |
| `surface` | the mesh answer's faces, regions, positions, triangles and face ids, and `temperature` (float32) at its nodes |
| `cut {axis, at}` | the exact P1 slice by the plane: each tetrahedron's nodes on the plane and its edge crossings, T interpolated on the crossed edge; a face in the plane taken once; triangles facing +axis |
| `probe {point}` | T of the P1 interpolant in the tetrahedron that holds the point, the region and the barycentric coordinates; outside the meshed regions a refusal |
| `export/cut.csv?axis=&at=` | `x_m,y_m,z_m,temperature_K` (float64, `repr`) after `# cut plane: z = 1.2345 mm (0.0012345 m)`, `# run: …`, `# document_sha256: …` |
| `export/surface.csv` | the surface nodes, `x_m,y_m,z_m,temperature_K,face` (the provenance names of the node's first triangle's face), with the same header lines |
| `export/run.json` | `{values, document}` |
| `record?maps=kept` | the run record `thermal-steady3d-run-v1`: `document`, `document_sha256`, `values`, `mesh`, `maps` (`kept` with `surface`, or `not kept` with its counts, as the [multiphysics runs' maps](workspace.md)) |

The numbers `cut`, `probe`, `export/cut.csv`, `export/probe.csv` and the section (`POST /api/model3d/section`) read (`at`,
each coordinate of `point`) are read from
their text before anything is computed: a decimal with ASCII digits, at most 64 characters, with a
power of ten from −300 to 300 (counted from the leading significant digit, so `1e300` and
`0.001e303` are read and `1e301` is not). A number outside that answers 400 "at: the number is out
of range (at most 64 characters, with a power of ten from -300 to 300)" (or "point: …"), so every
number read is a finite length in metres in any length unit.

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
  A document's own times may be in any unit from fs to h; **Set times** leaves them as they are when
  the form is unchanged. Times that are not equal steps stand in the list; a range typed beside them takes their place.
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
- **Energy balance line.** At a step the values table reads *Energy balance residual: <imbalance> W (<key>
  of <D> W, the largest gross heat rate of the run)*: `heat_rate_imbalance`, then
  `relative_conservation_residual` over `largest_gross_heat_rate`
  ([the definition](thermal_transient3d.md#results)). A note under the table says what *gross* means
  and that the residual checks the run's balance at the scale of its largest flows, not each step's
  own accuracy. A record written before the engine reported `largest_gross_heat_rate` keeps its words:
  *(… of the summed heat rates)*.
- **Kept frames** are float32 of the solve's float64 nodal temperature at their index, exactly, so
  within 2⁻²⁴ of each value; the record's `frames` are strictly increasing.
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
    - *Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).*
  - Refusals that need the mesh end the run after the mesh step and mark their rows from the failed
    run:
    - *Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch.* The engine
      names the keys; Studio says them with the tree's labels.
    - *The connected group of regions via has no fixed potential.*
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
- **Supports that leave the body free.** The engine's sentence, with the component named as the tree
  names it: *Supports leave Component 1 free to move or turn in 3 independent ways (translation along
  x and y; rotation about z); fix one face, or add rollers on three faces, normal to x, y and z.* The number is how
  many independent motions the supports leave free, and the brackets name them; a separate body is named by its regions ("…, a separate body of Component 1,
  …"). The engine's check needs the mesh. Once the component's mesh
  is kept under the document's reuse key, the check route answers it on every edit, with no
  process (`simcase.check_thermoelastic3d_supports`). Otherwise Run refuses it after the mesh step
  and before the solve. No heat or elastic solve runs either way.
- **The solve** is `simcase.solve_thermoelastic3d` on a server thread, as steady heat solves, so
  Cancel discards the result. The mesh is `build_thermal3d_mesh`'s, so steady, time-dependent, Joule
  and stress runs of one geometry share the kept mesh.
- **Size.** Studio has no stress limit of its own. The one limit is the engine's bound on
  displacement unknowns (3 × nodes, 1,500,000;
  [Limitations](mechanics_thermoelastic3d.md#limitations)), refused after the mesh step and before any
  solve, in the engine's words: *mesh.element_size: 500,001 nodes × 3 = 1,500,003 displacement
  unknowns; the limit is 1,500,000. Use a larger mesh.element_size; the elastic solve's memory and
  time grow quickly with size and depend on shape.* Above 100,000 unknowns the engine solves by
  iteration alone and refuses, in its words and under the same code, a model the iteration does not
  solve. Card 1 at 10 µm (78,516 unknowns) runs as before. Card 1 at 8 µm (144,828 unknowns), which
  the bound of 100,000 refused until 2026-12-08, runs by iteration alone: 26.1 s through the route,
  the server process peaking at 1,964 MiB (an arm64 laptop, macOS, one BLAS thread, `ru_maxrss`,
  the mesh child not counted; not measured on the Linux machine of the tables here). Card 1 at
  6 µm is refused by `mesh.element_count_limit` before meshing.
  A Studio limit in tetrahedra was registered (PX5: the largest stress point that keeps within the
  time and memory of the largest steady point) and dropped after measuring, because the rule's
  premise changed. Its first points imported another checkout's older engine: stress at 10 µm
  56.75 s, 1,937 MiB; at 8 µm 269.87 s, 5,495 MiB; steady at 6 µm (570,226 tetrahedra) 129.42 s,
  3,266.5 MiB. Measured again on the engine this page describes (one fresh process per point, one
  BLAS thread, 2026-12-04 10:53–10:57 UTC): stress at 10 µm (129,462 tetrahedra) 11.20 s, 899.7 MiB;
  at 8 µm (246,398) 39.44 s, 1,616.9 MiB; steady at 6 µm 7.88 s, 711.6 MiB. The steady solve became
  16 times faster and the stress solve 5 times, so even 10 µm would fail that rule while its absolute
  cost is small; the engine's bound of that day (100,000 unknowns, since 2026-12-08 the bound on
  what may be factored) fell between 10 µm and 8 µm as the registered limit did.
  **Absolute caps.** What a run just under the factored bound of 100,000 unknowns costs through this route (the server process,
  its mesh child and the record) was registered on 2026-12-06 before any time or memory was read:
  each case must peak at 4,096 MiB or less and finish within 1,800 s, the two lines that set the
  engine's bound. The cases are card 1 at 9.5 µm (the smallest of 10, 9.5, 9 and 8.5 µm within the
  bound; 9 µm has 105,336 unknowns) and the bound's compact cube on the meshloom route at 0.32 mm and
  on the extrude route at 0.37 mm, each as Studio runs it and with the iteration off (the
  factorisation a refused iteration falls back to). Peak memory is the larger of the process's VmHWM
  and its children's largest RSS; time runs from the POST to `done`. The main-only job
  `studio-stress3d-caps` decides them (`tests/simcase/test_studio_stress3d_caps.py`). Measured on
  2026-12-06 (4 cores, 15 GiB, one BLAS thread, one fresh process per case), all six hold:

  | case | size | unknowns | tetrahedra | as Studio runs it | iteration off |
  |---|---|---|---|---|---|
  | card 1 | 9.5 µm | 90,300 | 149,859 | 42.43 s, 1,103.7 MiB | 118.37 s, 3,071.4 MiB |
  | cube, meshloom | 0.32 mm | 90,204 | 153,006 | 39.70 s, 1,149.6 MiB | 185.49 s, 3,490.4 MiB |
  | cube, extrude | 0.37 mm | 94,743 | 172,032 | 13.08 s, 1,226.7 MiB | 277.13 s, 3,958.1 MiB |

  The cube on the extrude route with the iteration off is the closest, at 97 % of the memory line:
  80 MiB above the engine's own run of that point ([Limitations](mechanics_thermoelastic3d.md#limitations)),
  the server's and the record's share. The mesh child peaked at 209–335 MiB. A model of another
  shape under the bound can need more; these caps say what these cases cost, not that every model
  fits.
- **Values** list the steady heat keys of the run record (`heat_rate_by_selection`,
  `heat_rate_rule`, `total_source`, `balance_residual`, `relative_balance_residual`, `temperature_min`,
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

### Structure and natural frequencies

A `mechanics.elasticity3d` document ([linear elasticity on a 3D component](mechanics_elasticity3d.md))
and a `mechanics.modes3d` document ([natural frequencies of a supported 3D component](mechanics_modes3d.md))
run through the same route, on the same kept mesh as the heat kinds. Neither has a temperature:
Studio writes its one physics entry as `physics.solid`.

- **Structure (`mechanics.elasticity3d`).** `supports` (Fixed or Roller), `traction`,
  `gauge_pressure` and `body_force_density`. The values are the largest displacement, the largest
  von Mises stress per region, the reaction force per support, the strain energy and the force
  imbalance. The fields are those of the thermal stress run without `temperature`;
  `displacement_magnitude` is the default. The record (`mechanics-elasticity3d-run-v1`) keeps `u` per
  surface node and the von Mises stress per surface triangle, with their ranges.
- **Natural frequencies (`mechanics.modes3d`).** `supports` and `mode_count` (1 to 100); no loads. A document at
  `element_order` 2 runs too; the views, the probe and the record then show its modes at the vertices.
  [Components held one by one](mechanics_modes3d.md#holding-single-components) in an opened document are listed
  in the tree as *Held components*, solved and kept; Studio does not add or edit them. The
  values list each mode's frequency (Hz) and relative residual, the close pairs and the total mass. A
  field answer (`surface`, `cut`, `probe`, the CSV exports) is of one mode: `mode`, 1 to the mode
  count, mode 1 when none is named. The fields are `mode_shape` (the vector), `mode_shape_magnitude`
  (the default), `mode_shape_x`, `mode_shape_y` and `mode_shape_z`. A mode shape is mass-normalised
  (φᵀMφ = 1): its unit is *relative*, never metres. `frequencies.csv` has one row per mode
  (`mode,frequency_Hz,relative_residual`). The record (`mechanics-modes3d-run-v1`) keeps every mode's
  shape at the surface nodes (`mode_shapes`, modes × nodes × 3, float32) and each mode's largest
  magnitude.
- **Identity with the engine.** The route's `u`, `σ` and reactions, and its frequencies, shapes and
  residuals, equal `simcase.run` on the same document bit for bit.
- **Refusals.** *Young's modulus*, *Poisson ratio* or *Mass density is missing for Cu.*; *Poisson
  ratio must be between −1 and 0.5.*; supports that leave the body free, in the thermal stress run's
  words; the engine's own words for every other key (a mode count out of range, a load on a natural
  frequency search, a prescribed displacement); the engine's size bound after the mesh step and
  before the solve. A field query refuses `mode` outside 1 to the mode count (*mode: 1 to 6*),
  `mode` on any other kind, a study time, and `extremes` (no temperature).

#### On the screen

The heat page (Heat transfer (3D)) has **Add Structure** and **Add Natural frequencies**. Either one
replaces the model's physics entry at `physics.solid`; the geometry and the materials stay as they
are, and the dropped settings are named in a notice that Undo answers (*Heat transfer settings
removed; Undo restores them.*). The page of either kind switches to the other (the supports carry
over, loads do not) or removes it.

A physics switch that the model's materials rule out is refused before the document changes, in words
that name the material and the property to change first (`workspace-model3d-switches.mjs`; English and
Korean). **Study 1 · Time dependent**, **Add Electric currents**, **Add Solid mechanics**, the switches of
this section, the nonlinear kinds, Explicit dynamics and the Other physics menu refuse a model whose regions
name a physmat library material (`"physmat:copper_vs_temperature"`): those readers take only local
properties (`slot_table.json`: every kind but `thermal.steady3d`; `em.driven3d` reads `"physmat:vacuum"`
only), and the refusal names each library material and where the geometry uses it. **Add Acoustic pressure**
and **Add Acoustic modes** refuse a model of solids: each material that gives `youngs_modulus` or `poisson_ratio` (but a porous
absorber's frame) is named with that property, and a fluid gives `mass_density` and `speed_of_sound`
instead. A switch on other materials is as before. A limit: the check reads every material a feature, a layer or
the background names, so a solid feature that later features cover entirely (it meshes no cell) still refuses the
switch; give it a fluid material, or delete it. Checks: `studio_model3d_library_switch.cjs`,
`studio_model3d_fluid_switch.cjs`.

- **Tree.** *Structure (3D)* or *Natural frequencies (3D)*, with *Elastic material* (E and ν, and ρ
  for frequencies, from the materials), *Mode count*, *Fixed n* and *Roller n*, *Traction n*,
  *Gauge pressure n*, *Body force* and *Free*. A material without a property is named on its row.
- **Structure run.** The deformed surface at a named scale, coloured by |u|, u_x, u_y, u_z, the von
  Mises stress or a stress component (a held run answers the components). The values: largest
  displacement, largest von Mises stress per region, reaction force per support, strain energy,
  force imbalance. Probe: u and the tetrahedron's stress.
- **Natural frequency run.** A mode selector, the frequency table (Hz, the relative residual, close
  pairs noted) and the mass. The chosen mode's shape is drawn on the deformed surface, its largest
  magnitude as 5 % of the domain diagonal, coloured by |φ|, φ_x, φ_y or φ_z in *relative* units.
  Exports: *Frequencies (CSV)* and the shown mode's shape (CSV) from the record, and the server's
  surface CSV of a held run.
- **Projects.** Both kinds are version 2 sessions; a Studio before them refuses the file in its own
  words. Compare takes a structure pair (displacement, von Mises stress, reactions, strain energy)
  or a natural frequency pair (frequency by mode index, mass), and refuses a mixed pair.
- **Words.** The two kinds' screen words are in English and Korean tables with the same keys; the
  screen shows the English ones.

#### On hexahedra

For Structure and Natural frequencies, Mesh 1 has **Element type**: *Tetrahedra, 4 nodes* (the default), *Hexahedra, 8 nodes*
or *Hexahedra, 27 nodes*. The choice writes [`mesh.element_type` and `element_order`](mechanics_elasticity3d.md#hexahedra) in one edit, and
going back to tetrahedra removes both. Nothing is chosen for you.

- **When.** A plate, a strip or a cantilever: hexahedra bend correctly with one cell through the thickness, where four-node
  tetrahedra are far too stiff. A plate 20 × 10 × 0.5 mm clamped on one side at 1 mm gives its first frequency as 1,045 Hz on
  hexahedra and 2,281 Hz on tetrahedra; thin-plate theory gives 1,045 Hz.
- **Shapes.** Boxes, slab layers and rectangular extrudes, and one element size. Anything else is refused in Mesh 1 with the
  feature's name before a mesh is made, and is never meshed with tetrahedra instead; Messages says to choose Tetrahedra under Element type. The count shown is exact.
- **Stress** is the value at the corners of each cell, on the surface, in the cut, at the probe and in the values. The values
  give the largest mean of a cell beside it: a mean leaves out the bending inside a cell. Neighbouring cells are not averaged, so the colour can jump between them.
- **Probe.** The cell's own shape functions. The surface and the cut draw each cell as 6 or 48 tetrahedra, linear in each; on
  that plate the drawn displacement differs from the cell's by up to 0.1 % (8 nodes) and 0.03 % (27) of the largest.
- **Records.** `mechanics-elasticity3d-hexahedra-run-v1` and `mechanics-modes3d-hexahedra-run-v1`. A Studio that does not know
  hexahedra refuses them by name. Compare takes a run on hexahedra with one on tetrahedra; its von Mises rows then set a corner
  value against a tetrahedron's.
- **Not here.** Thermal stress and every other kind on hexahedra, sizes of single features, and a check of the supports before
  Run: Run answers those before it solves.

### Contact, plasticity and large deformation

A `mechanics.contact3d`, `mechanics.plasticity3d` or `mechanics.hyperelasticity3d` document
([contact](mechanics_contact3d.md), [plasticity](mechanics_plasticity3d.md) and
[large deformation](mechanics_hyperelasticity3d.md) on a 3D component) runs through the same route, on the same
kept mesh as the other kinds. None has a temperature: Studio writes its one physics entry as
`physics.solid`. Each takes Structure's `supports` and `traction` (contact and plasticity also
`gauge_pressure`), `body_force_density` and a `prescribed_displacement` ({boundary: {x?, y?, z?}}).

- **Contact (`mechanics.contact3d`).** `contact` pairs: a slave boundary against a master boundary of
  another body, or against a rigid plane or sphere. One solve at the given loads, so a field query
  refuses `step`. Fields: Structure's, and per node `contact_pressure` (Pa, the default) and `gap` (m):
  the engine's values at every pair's slave multiplier nodes (a node two pairs share takes the larger
  pressure and the smaller gap) and 0 at every other node. Values: Structure's, then per pair its
  slave, master, contact force, contact area, largest pressure and active and multiplier node counts;
  the bodies, the force imbalance, the active-set iterations and the complementarity residual.
- **Plasticity (`mechanics.plasticity3d`).** `load_factors` (required) and each material's
  `yield_stress`, `isotropic_hardening_modulus` and `kinematic_hardening_modulus` (taken as 0 when
  absent, and listed under `hardening_taken_as_zero`). Fields: Structure's,
  `equivalent_plastic_strain` (the default) and `plastic_strain_xx` … `_xz`, per tetrahedron and
  dimensionless (unit `1`). Values: Structure's, the largest equivalent plastic strain, the yielded
  tetrahedra, the load factors as given, and one row per converged load factor (`steps`: its factor,
  Newton updates, largest equivalent plastic strain and reaction force per support). A document with another `model`
  or with `load_cases` opens, but its run is refused by name: Studio has no form for either.
- **Large deformation (`mechanics.hyperelasticity3d`).** `load_steps` or `load_factors`. The stress is
  the Cauchy stress. Fields: Structure's, `stretch` (the largest principal stretch √λmax(FᵀF), the
  default) and `volume_ratio` (J = det F), per tetrahedron and dimensionless. Values: Structure's, the
  strain energy, the smallest and largest volume ratio and stretch, and one row per converged load
  factor (`steps`: its factor, Newton updates and strain energy).
- **Load steps.** A plasticity or large-deformation answer (`surface`, `cut`, `probe`, the CSV
  exports) is of one converged load factor: `step`, 1 to the number of converged factors, the last
  when none is named. The surface answer names `step`, `steps` and `load_factor`; a CSV export names
  the step in a `# load step:` line. The displacement fields (and the equivalent plastic strain) are
  kept at every step; any other field only at the end of the path, and is refused at another step
  (*field: stress_xx is kept at the end of the load path only; ask for step 4*). A query refuses
  `step` outside the range (*step: 1 to 4*), `step` on any kind without load steps (*step: a
  mechanics.contact3d run has no load steps*), and `mode` on these three kinds.
- **Held load paths.** The finished runs of the kinds with a history per load factor (plasticity, large
  deformation, frictional contact) are capped at 512 MiB held in server memory together
  (`heat3d_runs.HELD_STEP_BYTES`), counting every array of each result. The oldest go first and the
  newest is always kept. A run that goes is answered like one past the newest 10: the page keeps its
  record (the last step, the tables) and offers Recompute for another step, a cut, a probe or an export.
- **Records.** `mechanics-contact3d-run-v1`, `mechanics-plasticity3d-run-v1` and
  `mechanics-hyperelasticity3d-run-v1` keep, at the end of the path, `u` per surface node and the von
  Mises stress per surface triangle, as Structure's, and the kind's own field: `contact_pressure` per
  surface node, `equivalent_plastic_strain` or `stretch` per surface triangle, each with its
  `_min`/`_max`. Another step or field is answered by a run the server holds.
- **Element order 2.** The node arrays of a ten-node result hold the corner nodes first: the surface,
  cut and probe answer the corner values, linear in each tetrahedron, as for Structure.
- **Identity with the engine.** The route's arrays equal `simcase.solve_<kind>` on the route's kept
  mesh and `simcase.run` on the same document within 10⁻⁹ of each array's largest entry (bit for bit
  in one process), and the CLI's `fields.npz` within the same bound.
- **Refusals.** *Yield stress is missing for steel.*, and Structure's words for Young's modulus, the
  Poisson ratio and loose supports; the engine's own words and path for every other key (a contact
  `element_order` 2 or load path, a pressure on a large deformation, a plasticity document without
  `load_factors`, a pair with two masters). A path past the limit load ends the run in the engine's
  words, with its path (`physics.<name>.load_factors`); no result is kept.

#### Friction and material models

- **Friction (`mechanics.contact3d`).** A `friction_coefficient` on the physics entry, or on a pair (which then
  overrides the entry's for that pair), makes the contact Coulomb frictional along `load_factors` (`[1]` when
  absent). Such a document takes its own run kind: the record `mechanics-contact3d-friction-run-v1` and a load
  path, so every answer is of one load factor (`step`, the last when absent). The engine keeps every field at every
  step. New per-node fields: `contact_state` (0 open, 1 stick, 2 slip), `tangential_traction` (|t_t|, Pa) and `slip`
  (|s|, m), placed like the contact pressure. The values add, per pair, the coefficient, the stick and slip node
  counts, the stick area and the largest tangential traction, and one row per load factor (Newton iterations,
  complementarity residual, and per pair the contact force and the stick and slip counts). The record keeps the
  contact state beside the contact pressure. A frictionless document is answered and recorded as before.
- **Large sliding (`mechanics.contact3d`).** A document with `sliding: "large"`, frictionless or not, takes the same
  run kind and record along its `load_path` rows ([large sliding](mechanics_contact3d.md#large-sliding)). A
  frictionless row has state 1 at its active nodes and 0 elsewhere, and no tangential traction or slip. The step
  table adds, per row, each pair's contact force and the rigid surface's translation; its node column is the active
  count when the run is frictionless. The editor does not write `sliding` or `load_path`: open such a document with
  **File › Open** (the example `sliding_block_on_plane.json`).
- **Material model (`mechanics.hyperelasticity3d`).** `model` chooses Neo-Hookean (absent, the default),
  Mooney–Rivlin (`c01_fraction`, 0 to 1) or Ogden (`terms`: 1 to 6 terms of `weight` and `exponent`, weight ×
  exponent > 0). The values add the document's `model`.
- **Identity.** For the friction example, the same with a pair coefficient, and a Mooney–Rivlin and an Ogden model,
  the route equals `simcase.run` and the CLI on the same document within 10⁻⁹ of each array's largest entry (bit for
  bit in one process). The refusals of these keys are the engine's words and path.

#### On the screen (contact, plasticity, large deformation)

The heat page also has **Add Contact**, **Add Plasticity** and **Add Large deformation**. Each
replaces the model's physics entry at `physics.solid` with a notice that Undo answers, as Structure
does; Contact starts with no pair, Plasticity with the load factors `[1]`, Large deformation with
10 load steps.

- **Tree.** *Contact (3D)*, *Plasticity (3D)* or *Large deformation (3D)*, with the material
  (*Elastic material*, or *Elastic-plastic material* with σy and the hardening moduli), *Fixed n* and
  *Roller n*, *Prescribed displacement n*, and *Contact pair* rows or the *Load factors* or *Load
  steps* row. A row the check refuses is marked.
- **Setup.** A support or a prescribed displacement (x, y and z, each optional, as lengths) on a
  boundary name; a contact pair against a master boundary or a rigid plane (point, normal and its
  displacement); the load factors as a list ("0.25, 0.5, 1"; Large deformation: increasing from
  above 0 to 1) or the load steps (1 to 200); each material's yield stress and hardening moduli. A
  value outside the form is refused in named words before the document changes.
- **Run.** The deformed surface at a named scale, coloured by the kind's own field (the default),
  |u|, its components, the von Mises stress or a stress component. Plasticity and Large deformation
  have a **Load step** menu and a table of the steps (load factor, Newton updates, and the largest
  equivalent plastic strain or the strain energy). A field kept at the end of the path only shows
  |u| at an earlier step, with a note. The colour bar names a dimensionless quantity *1
  (dimensionless)*. The values: Structure's rows, and the pairs' contact force, area, largest
  pressure and active nodes, the yielded tetrahedra, or the stretch, volume ratio and strain energy.
  The probe answers at the shown step.
- **Projects.** The three kinds are version 2 sessions; a Studio before them refuses the file in its
  own words. Compare takes a pair of one kind and refuses a mixed pair.
- **Words.** The three kinds' screen words are in English and Korean tables with the same keys; the
  screen shows the English ones.

#### On the screen (friction and material models)

- **Contact.** The Contact page has a *Friction coefficient* field (μ of every pair; empty: frictionless), the
  pair form an optional μ of its own, and, once a coefficient is set, the *Load factors* field. The tree shows a
  *Friction coefficient* row, each pair's μ and the load factors. A frictional run has a **Load step** menu and a
  table of the steps (load factor, Newton iterations, stick / slip nodes per pair), and colours the surface by the
  contact pressure, the contact state, |t_t|, |s|, the gap, |u|, its components or the stress.
- **Large deformation.** A *Material model* menu (Neo-Hookean, Mooney–Rivlin, Ogden) with the C01 fraction or the
  Ogden terms ("1:1.3, 0.0019:5, -0.0159:-2"), and a *Material model* tree row. The values name the model.
- **Load factors.** Every load factor field writes a tagged array (`{"values": [...]}`), as the shipped examples
  do.
- **Projects.** A frictional record is a version 2 session; the Studio of the previous release refuses the file in
  its own words. A model document needs no new record: that Studio reads it.

#### Large-strain plasticity and the load-path curve

`mechanics.finite_strain_plasticity3d` ([its page](mechanics_finite_plasticity3d.md)) runs here as the fourth
nonlinear solid kind: **Add Large-strain plasticity** writes it at `physics.solid` with the load factors `[1]`.

- **Tree and setup.** *Large-strain plasticity (3D)* with the material (σy and the isotropic hardening modulus; this
  kind has no kinematic hardening, and its row is not offered), supports, prescribed displacements, the load
  factors, *Element order* (1 or 2; absent, 2), *Mean dilatation* (absent, on), *Curved cavity faces* when the
  component has a spherical cavity, and at order 1 the acknowledgement of `W-P1-LOCKING`. A traction is nominal
  (Pa per reference area), and the setup says so.
- **Run.** The route solves with `simcase.solve_finite_strain_plasticity3d` on the kept mesh (the record
  `mechanics-finite-strain-plasticity3d-run-v1`). u, the equivalent plastic strain and det F are kept at every
  converged load factor. The Cauchy stress (von Mises and its components), the first Piola–Kirchhoff stress, F and
  Cp⁻¹ are kept at the last one only, and the page says how many fields that is. Before the run the setup shows
  the estimated tetrahedra and the load factors; the run's mesh line gives the nodes (the unknowns are 3 × the
  nodes). While it runs, the page says that Cancel marks it cancelled at once and that the solve finishes in the
  background. The bar example takes 4 s and the cavity example about 20 s at one thread.
- **The curve.** A force–displacement graph from the kind's own table (the rows of `force_displacement.csv`): x
  and y are menus over its columns. The default is the first prescribed name with a nonzero value and its
  first such component (a name prescribed to zero everywhere is a support); without one, the load factor
  against the support reaction of largest magnitude at the last factor. Each dot is a converged load factor;
  a click on it shows that step (the step menu, the marked table row, the marker and the 3D view follow).
  **Force–displacement (CSV)** downloads the same bytes `simcase.run` writes.
- **A path that stops.** The run ends as *stopped* (a status of its own, never *done*): the banner gives the
  load factor reached, the target and the kind's words (`E-PATH-STOPPED`). The run row reads *Run n · Stopped at
  load factor x of y*. The curve, the tables, the exports and the 3D view are the converged part; the exports
  say so (`# stopped at load factor …`, `"complete": false`). A project keeps a stopped run stopped, and
  Compare refuses it (*Compare takes complete runs; run n stopped at load factor x.*). A stop before the first
  converged factor keeps nothing and is an ordinary error.
- **The P1 warning.** At element order 1, `W-P1-LOCKING` is shown on the run page and at the tree's *Element
  order* row, acknowledged with its reason when `accept` gives one.
- **The other nonlinear kinds.** Plasticity draws the same curve from its step rows: the reaction per support
  per factor against the load factor, or against a prescribed name's value × factor (on a prescribed face the
  mean node displacement, exactly). Frictional contact does the same, its steps now carrying the reaction by
  name. Large deformation keeps no reaction per factor; its graph is the strain energy against the load factor.
  Frictionless contact is one solve and has none.

Checks (registered before the implementation; `tests/simcase/test_studio_finite_plasticity3d.py`, 34 tests; the
page functions run under node): the route's arrays equal `simcase.run`'s bit for bit (the bar at order 2 and 1,
the cavity block, the stopping bar's converged part); the record equals the one built from the direct result;
the curve equals the table; every step's surface (u, ep, det F) equals the history rows within 1e-6; the fields
kept at the end are refused at an earlier step; every shown number equals the engine's rounded as the page
rounds; every reader of a run's status knows every status; the CSV equals `simcase.run`'s byte for byte; the
warning, the stale mark, sessions, the words in both languages, the page's edits and six refusals; sixteen
injected faults are caught. `tools/studio_browser/model3d_finite_plasticity_browser.mjs` checks the curve, a dot
click, a field kept at the end, the stopped banner and the warning at 1440 × 900 and 390 × 844.

B1's last item, a check of the page in Korean, is **registered, not met**: the 3D model page shows the English
word table for every kind (the Korean table is kept key for key, and L3 checks it), so there was no Korean page
to check.

One item went beyond the registration, as written: before a run the setup shows
the estimated tetrahedra and the load factors, and the unknowns come with the run, since the mesh estimate
gives tetrahedra only.

### Electromagnetic and acoustic kinds

The 3D run also takes `em.driven3d`, `em.induction_heating3d`, `acoustics.pressure3d` and `acoustics.modes3d`. Each
meshes as `thermal.steady3d` (Mesh 1 is shared and reused) and is solved by its public `simcase` function on the
kept mesh: `solve_em_driven3d`, `solve_induction_heating3d` or `solve_acoustics3d`. Complex values follow
exp(−iωt).

- **Menus.** A driven guide answers the field driven at one port, a pressure run one frequency and a modes run one
  mode: `mode` names the entry (1 to N, in the document's order; 1 when absent). An index outside 1..N is refused
  in words: *port: 1 to N*, *frequency: 1 to N*, *mode: 1 to N*. An induction run has no menu and refuses `mode`.
- **Driven guide.** The values: the frequency, the element order, the ports, the TE10 scattering matrix
  S[q, d] (the power wave leaving port q for unit incident power at port d) as re, im, |S|, 20 log10 |S| dB and the phase
  in degrees; per driven port its lost power fraction 1 − Σ_q |S[q, d]|² (a column of S); and the largest
  reciprocity residual |S[q, d] − S[d, q]|. The fields, per tetrahedron (the solver's field at its centroid): |E|
  (√Σ|E_i|², V/m, the default) and the phase of E_x, E_y and E_z in degrees. A phase has no value (grey) where its
  modulus is below 10⁻⁶ of the port's largest |E|. A document with `results.save_fields` false has its S matrix and
  no field. Exports: `scattering.csv` beside the surface and cut CSVs.
- **Induction heating.** The values: the frequency, the induced power, the generated and outward heat rates, per
  coil R, L and the reactance ωL, the induced power per region, the heat rate per fixed-temperature boundary and
  the temperature range. The fields: the temperature per node (the default), and |B| (√(|Re B|² + |Im B|²), T),
  the loss density (W/m³) and the heat flux magnitude (W/m²) per tetrahedron.
- **Acoustic pressure.** The values: per frequency the largest |p|, where it is and its level. The fields per node:
  |p| (Pa, the default), arg p (degrees; no value where |p| is below 10⁻⁶ of the frequency's largest) and the
  sound pressure level SPL = 20 log10(|p| / (√2 · 20 µPa)) dB (|p| is the amplitude, so the level is re 20 µPa
  rms; a node with |p| = 0 has no level).
- **Acoustic modes.** The values: each mode's natural frequency. The field: each mode's pressure shape (Pa, as
  simcase scales it: the largest nodal |p| is 1 Pa and the first node with |p| ≥ 0.1 Pa is positive).
- **Records.** `em-driven3d-run-v1` keeps, per driven port, |E| and the three phases per surface triangle
  (`port_fields`); `em-induction-heating3d-run-v1` the temperature per surface node and |B|, the loss density and
  the heat flux magnitude per surface triangle; `acoustics-pressure3d-run-v1` every frequency's |p|, arg p and SPL
  per surface node (`frequency_fields`); `acoustics-modes3d-run-v1` every mode's shape per surface node
  (`mode_pressures`). So a run opened from a file draws every entry and field.
- **Identity with the engine.** The route's arrays equal `simcase.solve_<kind>` on the route's kept mesh and
  `simcase.run` on the same document within 10⁻¹² of each array's largest entry (bit for bit in one process), and
  the CLI's `fields.npz` within the same bound.
- **Refusals.** The engine's own words, code and path: a permeability or a gain material of a guide, a face both a
  port and absorbing, a square port (after meshing), a coil through the conductor, an `element_order` on
  induction heating, a frequency of 0, a driven key on a modes document, a mode count over the bound.

A name that starts with "=", "@", a tab or a carriage return is refused (`E-NAME-FORMULA`), because a spreadsheet reads such a cell as a formula; the CSV holds every name exactly as written. A name may start with "+" or "-" (`+x`, `-x face`), and a spreadsheet may read that as a formula too: import the name column as text.

#### On the screen (electromagnetic and acoustic kinds)

The heat page also has **Add Driven guide**, **Add Induction heating**, **Add Acoustic pressure** and **Add
Acoustic modes**. Each replaces the model's physics entry with a notice that Undo answers (at `physics.guide`,
`physics.heat`, `physics.acoustics` or `physics.modes`).

- **Tree.** The kind, its frequency or mode count, its ports, absorbing faces and element order, its coils, flux
  walls and conditions (fixed temperature, inward heat flux, convection, prescribed pressure, outward normal
  velocity, specific acoustic impedance), and its materials. A row the check refuses is marked.
- **Setup.** The frequency (one value; Acoustic pressure takes a list, written as `{"unit", "values"}`), the ports
  in order, the absorbing faces, the element order (1 or 2), εr per material (a number or re + im i, Im ≥ 0), a
  coil's centre, radii, z range, turns and current, σ, μr and k per material, c and ρ per material, and a
  condition on a boundary name. A value outside the form is refused in named words before the document changes
  (Im εr < 0, an inner radius at or above the outer one, turns that are not a whole number, a negative σ, c or ρ,
  a mode count outside 1 to 100, a nonzero pressure on Acoustic modes).
- **Run.** A **Port**, **Frequency** or **Mode** menu, a **Colour by** menu of the kind's fields with a note under
  a phase or a level, the values table (and the S matrix for a driven guide). The colour bar spans the finite
  values; a value-less entry is drawn grey. The probe answers at the shown entry.
- **Projects.** The four records are version 2 sessions; the Studio of the previous release refuses such a file in
  its own words, because it does not run these kinds. Compare takes a pair of one kind.
- **Words.** The four kinds' screen words are in English and Korean tables with the same keys; the screen shows the
  English ones.

### Magnetic and piezoelectric kinds

The 3D run also takes `em.magnetostatics3d`, `em.eddy_current3d`, `piezoelectric.modes3d` and
`piezoelectric.harmonic3d`. Each meshes as `thermal.steady3d` (Mesh 1 is shared and reused) and is solved by its
public `simcase` function on the kept mesh: `solve_magnetic3d` (both magnetic types), `solve_piezoelectric_modes3d`
or `solve_piezoelectric_harmonic3d`. Complex values follow exp(−iωt). The keys and the engine's limits are those of
[3D magnetostatics and eddy currents](em_magnetic3d.md), [piezoelectric modes](piezoelectric_modes3d.md) and the
[piezoelectric harmonic response](piezoelectric_harmonic3d.md).

- **Menus.** A piezoelectric modes run answers one mode (the resonance's index), a response run one frequency:
  `mode` names the entry (1 to N; 1 when absent). An index outside 1..N is refused as *mode: 1 to N* or
  *frequency: 1 to N*. The magnetic kinds have no menu and refuse `mode`.
- **Magnetostatics.** The values: per port its current and flux linkage, the magnetic energy, the coenergy and the
  Newton iterations and residual (a nonlinear document), the inductance matrix (a linear document). The fields per
  tetrahedron: |B| (T, the default), B_x, B_y, B_z, |H| (A/m, from each material's law), μr (the secant |B| / (μ0 |H|)
  in a B-H material) and |J| of the source (A/m²).
- **Eddy currents.** The values: the frequency, the impedance matrix Z = R − iωL (re, im, |Z|, phase), R and L, the
  induced power and the power per region. The fields per tetrahedron: |B| = √(|Re B|² + |Im B|²) (T, the default),
  |J| = √Σ|J_i|² (A/m²) and the Joule power density ½ Re(J · E*) (W/m³).
- **Piezoelectric modes.** The values per mode: the resonance f_r (terminal shorted), the antiresonance f_a
  (terminal open), k² from the pair, the pairing status, the MAC and the relative residual. The fields: each mode's
  mass-normalised displacement shape (relative) at the corner nodes, drawn on the deformed surface as a natural
  frequency is: its magnitude (the default) and its x, y and z components.
- **Piezoelectric response.** The values per frequency: the largest |u| and, with one driven electrode, the
  admittance Y = −iωQ/V and the impedance 1/Y (re, im, |·|, phase in degrees). The fields per corner node at each
  frequency: |u| = √Σ|u_i|² (m, the default), |φ| (V) and arg φ (degrees; no value where |φ| is below 10⁻⁶ of the
  frequency's largest). The response is coloured on the undeformed surface.
- **Records.** `em-magnetostatics3d-run-v1` and `em-eddy-current3d-run-v1` keep every field per surface triangle;
  `piezoelectric-modes3d-run-v1` every mode's shape per surface node (`mode_shapes`, as a natural frequency run);
  `piezoelectric-harmonic3d-run-v1` every frequency's |u|, |φ| and arg φ per surface node (`frequency_fields`). So a
  run opened from a file draws every entry and field.
- **Identity with the engine.** The route's arrays have the SHA-256 of `simcase.solve_<kind>` on the route's kept
  mesh and of `simcase.run` on the same document (bit for bit in one process), and the CLI saves the same arrays.
- **Refusals.** The engine's own words, code and path: a `bh_model` on an eddy-current material, two ports with a
  nonlinear material, a terminal off the flux walls and a coil through a conductor (both after meshing), a material
  without mass density, a mode count above the free components, 0 Hz on a body left free, a key the type does not
  take.

Checks: `tests/simcase/test_studio_magnetic_piezo3d.py` (identity, closed forms through the route: a linear iron rod,
a coaxial line at DC, a saturating Fröhlich rod, a rod in a solenoid at one skin depth, the thickness mode and its
admittance; menus, derived fields, refusals), `test_studio_magnetic_piezo3d_fixtures.py` (four record fixtures on
stored meshes) and `studio_model3d_magnetic_piezo.cjs` (the screen).

#### On the screen (magnetic and piezoelectric kinds)

The heat page also has **Add Magnetostatics**, **Add Eddy currents**, **Add Piezoelectric modes** and **Add
Piezoelectric response**. Each replaces the model's physics entry with a notice that Undo answers (at
`physics.field` or `physics.piezo`); an opened document keeps its own entry name.

- **Tree.** The kind and its port count or drive, the frequency or mode count, the conductors (region, terminals,
  current), coils and flux walls; the element order, the supports, the ground, terminal and floating electrodes or
  each electrode's voltage; the materials. A row the check refuses is marked.
- **Setup.** Magnetic: a coil as for induction heating, a conductor (its region, two distinct terminal boundaries
  and a positive current), the flux walls, μr, B_r (x, y, z in T) and a Fröhlich B-H curve (μi > 1, B_s > 0) per
  material (a table curve is shown and kept as written), σ for eddy currents. Piezoelectric: a support (fixed or
  roller) on a boundary, the ground electrodes, the terminal electrode, the floating electrodes, each electrode's
  voltage (V), the mode count (1 to 100), the frequencies (a list; 0 Hz allowed), the element order and ρ per
  material; the tensors are shown and kept as written. A value outside the form is refused in named words before the
  document changes (a conductor without two distinct terminals, μr that is not a positive number, a negative σ or
  B_s, a frequency that is not positive for eddy currents or negative for the response, an electrode listed twice or
  given two roles, a mode count outside 1 to 100, an element order other than 1 or 2, a negative ρ).
- **Run.** A **Mode** or **Frequency** menu for the piezoelectric kinds, a **Colour by** menu of the kind's fields
  (a note under a relative shape or a phase), the values table. The probe answers at the shown entry.
- **Projects.** The four records are version 2 sessions; the Studio of the previous release refuses such a file in
  its own words, because it does not run these kinds. Compare takes a pair of one kind.
- **Words.** These kinds' screen words join the English and Korean tables of the electromagnetic and acoustic kinds
  (the same keys); the screen shows the English ones.

### Narrow ducts and topology optimization

The 3D run also takes `mechanics.topology3d`, and an `acoustics.pressure3d` document may give `narrow_ducts`. Both
mesh as `thermal.steady3d` (Mesh 1 is shared and reused) and are solved by their public `simcase` function on the
kept mesh: `solve_acoustics3d` and `solve_topology3d`. The keys and the engine's limits are those of
[3D acoustic pressure and modes](acoustics3d.md#narrow-tubes-and-slits) and
[3D topology optimization](mechanics_topology3d.md).

- **Narrow ducts.** A region named in `narrow_ducts` is a gas in a narrow tube (`circle`, `radius`) or slit
  (`slit`, `gap`) at an ambient temperature; its material also gives η, κ and c_p. The values add, per region, the
  cross-section, its size and per frequency the effective density ρ_eff and bulk modulus K_eff (re, im, |·|, phase in
  degrees). A document without `narrow_ducts` saves the record it saved before, without the key.
- **Topology optimization.** The values: the initial and final compliance, the compliance and volume fraction per
  update, the final volume fraction, the last relative update, the number of updates and why the loop stopped
  (`converged` or `iteration_limit`), the largest |u|. The fields: the filtered density ρ (the default) and the
  design density per tetrahedron ("1"), |u| per corner node (m). A note under ρ says that 0 is void and 1 is solid
  and to judge convergence on the compliance as well. The kind has no menu and refuses `mode`.
- **Records.** `mechanics-topology3d-run-v1` keeps the three fields (each tetrahedron field per surface triangle,
  |u| per surface node), so a run opened from a file draws every field.
- **Identity with the engine.** The route's arrays have the SHA-256 of `simcase.solve_<kind>` on the route's kept
  mesh and of `simcase.run` on the same document (bit for bit in one process).
- **Refusals.** The engine's own words, code and path: an unknown narrow region, the size key of the other
  cross-section, a gas property missing, a roller support, a second material, a document without a load.

`em.transient_eddy2d` is a document kind for the command line and the API only; the Studio does not run it.

Checks: `tests/simcase/test_studio_round12_engines.py` (identity, the record without narrow ducts, the surface
fields against numpy, the menu refusal and the probe), `test_studio_round12_engines_fixtures.py` (two record
fixtures on stored meshes) and `studio_model3d_round12.cjs` (the screen).

#### On the screen (narrow ducts and topology optimization)

The heat page also has **Add Topology optimization**; it replaces the model's physics entry with a notice that Undo
answers. An Acoustic pressure entry has an **Add narrow duct** form.

- **Tree.** Under Acoustic pressure, the narrow ducts (region, cross-section, size, temperature) and, with any, the
  material note c, ρ, η, κ, c_p. Under Topology optimization: the supports, tractions, body force density, volume
  fraction, filter radius and the optimizer's settings. A row the check refuses is marked.
- **Setup.** A narrow duct: its region, slit or circle, the gap or radius and the ambient temperature; η, κ and c_p
  per material. Topology optimization: a fixed support (a roller is refused in words), a traction (x, y, z in Pa) per
  boundary, the body force density, the volume fraction, the filter radius, p, the minimum stiffness ratio, the move
  limit, the relative tolerance and the iteration limit; E and ν are shown. A value outside the form is refused in
  named words before the document changes (a volume fraction outside (0, 1), a filter radius that is not positive,
  p below 1, an iteration limit outside 0 to 1000, a size or temperature that is not positive).
- **Run.** A **Colour by** menu of the kind's fields and the values table; the probe answers at the point.
- **Projects.** The record is a version 2 session; the Studio of the previous release refuses such a file in its own
  words, because it does not run this kind. Compare takes a pair of one kind.
- **Words.** These kinds' screen words join the English and Korean tables (the same keys); the screen shows the
  English ones.

### Conjugate heat

The 3D run also takes `thermal.conjugate3d` ([conjugate heat transfer](conjugate_heat.md)). It meshes as
`thermal.steady3d` (Mesh 1 is shared and reused) and is solved by `simcase.solve_conjugate_heat3d` on the kept
mesh; `simcase.check_conjugate_heat3d` checks the boundary names, the flow's corner and size bounds and the
temperature unknowns on that mesh before Run.

- **The page shows and runs it; it edits none of its keys.** The tree lists the flow model, each prescribed
  velocity and traction, the heat conditions, the sources, the element order with the stabilization, and the
  materials (a document without a prescribed velocity or a fixed temperature is marked). Selecting a row shows its
  value as the file writes it and a note to write the keys in the file; the page adds no conjugate heat entry. The
  physics can be removed (Undo restores it).
- **Values.** Per region the largest and mean temperature, the mixing-cup temperature per outflow boundary, the
  heat each solid gives the fluid, the pressure drop, the relative energy balance, the largest cell Péclet number
  and the warnings.
- **Fields.** The temperature (K, the default) and the flow speed |u| (m/s, zero in the solids) per corner node.
  The kind has no menu and refuses `mode`; the probe answers both fields.
- **Records.** `thermal-conjugate3d-run-v1` keeps the temperature per surface node, as a heat record does, and the
  flow speed per surface node, so a run opened from a file draws both. Compare takes a pair of this kind (the
  largest temperature per region and the pressure drop).
- **Identity with the engine.** The route's arrays have the SHA-256 of `simcase.solve_conjugate_heat3d` on the
  route's kept mesh and of `simcase.run` on the same document.

`thermal.conjugate2d` runs on the 2D physics page ([workspace](workspace.md)).

Checks: `tests/simcase/test_studio_conjugate3d.py` (identity and the record, the surface fields against numpy, the
menu refusal and the probe) and the screen's kind and session tests (`studio_model3d_session_kinds.cjs` and the
other model3d session tests).

### Steady flow (Stokes and Navier–Stokes)

The 3D run also takes `flow.stokes3d` and `flow.navier_stokes3d`. They mesh as `thermal.steady3d` (Mesh 1 is shared
and reused); the solve runs in a child process that **Cancel** ends, through `simcase.solve_flow3d` on the kept mesh.
The keys and the engine's limits are those of [3D steady flow](flow3d.md).

- **Bound and estimate.** After meshing, `simcase.check_flow3d` counts the tetrahedra after the corner split and
  galerkin's unknowns. Studio solves at most **10,000 tetrahedra**; a larger mesh is refused before the solve
  (`E-MESH-COUNT` at `mesh.element_size`) with the count and an element size that fits (the first of up to 8 candidates, each meshed and counted as the run
  would, whose mesh is within the bound; none is named when none is found or the geometry has several components),
  and the words say that
  the Python API (`simcase.run`, `simcase.solve_flow3d`) and the command line have no such bound: the document runs
  there as it is, up to the engine's own limit of 300,000 unknowns. The bound and the estimate's coefficients are one
  table per solver (`flow3d_runs.LIMITS`; today galerkin's sparse LU only). A document whose `solver` is
  `"gmres"` or `"minres-amg"` is refused before it is meshed, at `physics.<e>.solver`: it runs with Python or the command line.
- **The estimate.** Below the bound the run shows, before the solve, an estimate fitted to runs on one machine and
  labelled as such: memory up to 115 MB + 0.19 MB (Stokes) or 0.21 MB (Navier–Stokes) per tetrahedron (a compact
  block's), and a time range from a slender duct to a compact block, a × (tetrahedra / 1000)^b with a from 0.061 to
  0.31 and b = 2.6 (Stokes), a from 0.16 to 0.49 and b = 3.15 (Navier–Stokes; more Newton steps take longer, which
  the words say). Measured alone: compact blocks of 9,216 tetrahedra 78–98 s and 1.8 GB (Stokes), 446–530 s and
  2.0 GB (Navier–Stokes, five Newton steps); the shipped ducts 11.2 s (4,608, Stokes) and 49.3 s (6,144,
  Navier–Stokes). Near the bound a Navier–Stokes run reads "about 3–9 min". The range covers the solve; meshing comes
  on top (the shipped Stokes duct took 17.3 s through the route against a range of 3–17 s).
- **A long solve asks once.** When the estimate's slow end is above 2 minutes, Run meshes, keeps the mesh and stops
  with the estimate ("Waiting for you to confirm the solve"); **Solve** runs it on the kept mesh, **Not now** leaves
  it. An edit in between asks for a new Run. The shipped Navier–Stokes duct asks (about 49 s–2 min). While a run
  solves, the progress line gives the elapsed time and the estimate; galerkin reports no Newton step until the solve
  ends, so the steps and residuals come with the result. **Cancel** ends the solve process, and its memory with it.
- **Values.** Per boundary name its outward flow rate and the force on the fluid through it, the integral of σn over
  its triangles (σ = −pI + μ(∇u + ∇uᵀ), n out of the fluid, a 6-point rule on each triangle from its tetrahedron's
  P2 velocity and P1 pressure). The forces are approximate at a given mesh. For Stokes the force balance (the sum
  of the forces and the body force) is shown with its size against the largest force; for Navier–Stokes no balance is
  computed, because the momentum flux through the boundaries would have to be added. Also the mass balance (the sum
  of the flow rates against the largest inflow), the pressure range and gauge, the viscous dissipation, the corner
  tetrahedra split and, for Navier–Stokes, the Newton steps and the last residual.
- **Fields.** |u| (the default), u_x, u_y, u_z (m/s) and p (Pa) at the nodes; the record keeps the five per surface
  node (`flow-stokes3d-run-v1`, `flow-navier-stokes3d-run-v1`). The probe gives the P2 velocity and the P1 pressure
  at the point.
- **Cut.** A section x, y or z = const is cut through every tetrahedron. The velocity fields on it are the P2 field
  of each point's tetrahedron (a point on a face two tetrahedra share takes the lower index; the field is continuous
  there); the pressure is the exact P1 slice. Arrows draw the in-plane velocity on a regular grid (24 bases across
  the cut's larger extent), each base inside a cut triangle (on an edge two triangles share, the lower tetrahedron
  index), scaled so the longest is 0.9 of the grid spacing; the legend names their number and the longest in-plane
  speed. A plane through a layer of mesh nodes takes each face lying in it once.
- **Identity with the engine.** Every result array of the solve child has the SHA-256 of `simcase.solve_flow3d` on
  the route's kept mesh and of `simcase.run` on the same document.

Checks: `tests/simcase/test_studio_flow3d.py` (identity, 3D Couette through the route, the cut against galerkin's
own P2 basis, the arrows' bases, a plane on a node layer, the bound, Cancel, peak memory against the estimate,
time, the record fixture), `studio_model3d_flow3d.cjs` (the screen) and `tools/studio_browser/model3d_flow3d_browser.mjs`
(a local browser check).

Measured on the development machine (Linux x86_64, one OpenBLAS thread): the shipped Stokes duct (4,608
tetrahedra) 15.9 s and 617 MB through the route, the shipped Navier–Stokes duct (6,144) 64.1 s and 905 MB; the
compact block (9,216) 94.6 s and 1,824 MB (Stokes), 575 s and 2,028 MB (Navier–Stokes).

The boundary forces are the direct integral of the stress, which carries the discretization error of the stress
(and, where an inlet meets a no-slip wall, its singular shear). Registered, not met (2026-12-22): the force balance
of the shipped Stokes duct within 1e-8 of the largest force (measured 1.5e-3 at 0.25 mm); on 3D Couette flow the
forces are the closed forms within 2.3e-15 and balance to 3.1e-15.

#### On the screen (steady flow)

The heat page also has **Add Stokes flow** and **Add Navier–Stokes flow**; each replaces the model's physics entry
with a notice that Undo answers.

- **Tree.** The velocities in the document's order (the first one notes that it holds at edges it shares with a
  later one), the tractions, the body force density and the fluid values (η and, for Navier–Stokes, ρ). Without a
  velocity the kind's row says so and is marked; a row the check refuses is marked.
- **Setup.** The type (switching keeps the conditions), a velocity (x, y, z in m/s or mm/s; a wall is 0, 0, 0) or a
  traction (x, y, z in Pa, kPa or MPa) per boundary, the body force density (N/m³ or kN/m³), the dynamic viscosity
  (Pa s) and, for Navier–Stokes, the mass density. A boundary takes a velocity or a traction, not both; a value
  outside its form is refused in named words before the document changes.
- **Run.** While it solves, the progress line gives the elapsed time and the estimate; a long solve asks once first. A **Colour by** menu of the five fields, the
  values table and the cut with its arrows; the probe answers at the point.
- **Projects.** The record is a version 2 session; the Studio of the previous release refuses such a file in its own
  words. Compare takes a pair of one kind (flow rates, dissipation, largest pressure).
- **Words.** The screen words join the English and Korean tables (the same keys); the screen shows the English ones.

### Moving conductors

The 3D run also takes `em.moving_conductor3d` ([moving conductors](em_moving_conductor3d.md)). It meshes with
`simcase.build_moving_conductor3d_mesh` (the `thermal.steady3d` mesh: Mesh 1 is shared and reused) and is solved by
`simcase.solve_moving_conductor3d` on the kept mesh, in a separate process that Cancel ends.

- **The page shows and runs it; it edits none of its keys.** The tree lists each motion entry (its region and its
  velocity, or its angular velocity and axis), the coils or the applied flux density, and the flux walls. Selecting
  a row shows its value as the file writes it and a note to write the keys in the file; the page adds no
  moving-conductor entry. The physics can be removed (Undo restores it).
- **Its bodies through feature edits.** A motion names its body by region: a feature, a layer, or a layers
  feature's material region. Renaming that feature or layer renames the motion's region with it. Deleting it,
  making it void or giving it a material without `electrical_conductivity` above 0 is refused before the document
  changes, in words that name the motion, the material and the property (the page edits no motion key: change the
  region in the file first). Check: `studio_model3d_moving_edits.cjs`.
- **Bound and estimate.** Before the solve the run counts the kept mesh's edges. Studio solves at most 170,000
  edges, the largest mesh measured within the server's memory (171,022 edges at 5.75 GiB, one thread). A larger
  mesh is refused with `E-MESH-COUNT` at `mesh.element_size`, in words that give the count; `simcase.run` and the
  command line have no such bound. Below it the run shows an estimate of its time and memory, fitted to five runs on
  one machine and labelled as such, and asks once when the slow end is above 2 minutes.
- **Values.** Per moving body its Lorentz force with its note (J × B, not the total force when μr ≠ 1), its torque,
  its loss and the scope of those numbers (the meshed bodies); the conductor loss; the engine's motion numbers
  (formulation, largest element Péclet number, skin-layer cells, flux-wall exits, walls' image); the sources, the
  flux walls, the regions and the edges. Each warning is listed with its code, the engine's text, its English and
  Korean sentence and its acknowledgement (a reason the document's `accept` gives); the screen shows it as a row of
  the value table, whatever its code, with "(acknowledged: <reason>)" when the document accepts it.
- **Fields.** Per tetrahedron: |B| (T, the default), |J| (A/m²), the Joule power density (W/m³), the conductor speed
  |v| (m/s, zero at rest) and the magnetic Péclet number (1, its colour bar reads "(dimensionless)" at each end).
  The kind has no menu. The probe answers all five and the Lorentz force density J × B (N/m³, the force per volume
  on the conductor at the point, whose integral over a body is its Lorentz force), and its line reads
  |B|, |J|, J × B and |J × B|, the Joule power density, |v| and the Péclet number.
- **Records.** `em-moving-conductor3d-run-v1` keeps the five fields per surface triangle with their ranges. Compare
  takes a pair of this kind (the conductor loss and each body's loss).
- **Identity with the engine.** The route's arrays have the SHA-256 of `simcase.solve_moving_conductor3d` on the
  route's kept mesh and of `simcase.run` on the same document.
- **Refusals.** The kind's refusals reach the page in its words, code and path: an unknown key, coils with an
  applied field or a region whose material is missing at once, before any mesh; a translation across the body's
  faces, a sliding contact or a Péclet number above 1 without `accept_peclet` at the solve.

Checks: `tests/simcase/test_studio_moving_conductor3d.py` (identity, values, fields, record, bound, Cancel,
refusals, warnings), `tests/simcase/test_studio_moving_conductor3d_fixtures.py` (the sphere and plate records on
stored meshes) and `tests/simcase/studio_model3d_moving_conductor.cjs` (the session, the drawn fields, the value
rows, the words, no setter).

### Explicit dynamics

The 3D run also takes `mechanics.explicit_dynamics3d`. It meshes as `thermal.steady3d` (Mesh 1 is shared and reused);
the solve runs in a child process that **Cancel** ends, through
`simcase.solve_explicit_dynamics3d` on the kept mesh. The keys, the engine's checks and its
limits are those of [3D explicit dynamics](mechanics_explicit3d.md).

- **Cost before the run.** The cost is the kind's own estimate, `explicit_dynamics3d_cost`: the stable step, the
  step (and whether the engine's contact step cap set it), the predicted steps and element-steps, and a time at the kind's stated rate. When the server keeps the
  component's mesh, the check's run part gives it, and the Study page shows it before Run; otherwise Run gives it
  after the mesh step and before the solve child starts. The kind's refusals come first, in its words (a fixed step
  above the estimate, `maximum_element_steps`, the stored outputs, a contact node that starts inside its surface).
  Then Studio's bound: Studio runs at most **200,000,000 element-steps** (Studio's choice; about 5 min at the kind's
  rate). A larger run is refused before any solve child (`E-EXPLICIT-COST` at `study.time`) with its count, an end
  time and an element size that would fit, and that the document runs as it is with Python (`simcase.run`) or the
  command line up to its own `maximum_element_steps`.
- **Output times.** Every answer is of one output time: `time` is its index, 0 to S − 1, the last when it is not
  given; any other value is refused as "time: the index of an output time, 0 to S − 1". An output that lies between
  two steps (linear in time) says so (`interpolated`), on the surface, the cut, the probe and in a CSV's header.
- **Fields.** |u| (the default), u_x, u_y, u_z (m), |v|, v_x, v_y, v_z (m/s) and, with contact, the contact force
  magnitude per node (N). The surface is drawn deformed at scale 1 unless another scale is chosen, and any other
  scale is named on the picture. The kind has no stress field, and the page says so.
- **Histories.** Every output time, from the kind's `history.csv`: the energies (K, W, W_ext, D, E_c, D_f, W_s),
  the energy balance error with its scale and ratio, and with contact the total contact force and the smallest gap.
  The contact-force graph notes that the sampled force on unstructured faces chatters at the penalty frequency. The
  values give the change of the body's linear momentum over the run, the impulse of every force on it. That is the
  contact's impulse only when no support, prescribed motion, load or damping acts. When the document has any of
  them, the values name them.
- **Run maxima.** The largest |u| and |v|, the energy check and the contact peaks come from the kind's summary and
  histories, which keep every output time, never from the instants a record keeps.
- **Record.** `mechanics-explicit-dynamics3d-run-v1` gives `time` (`{values, unit}`, every output time) and `steps`,
  one entry per kept instant: its index, time, whether it is interpolated, u per surface node and, with contact, the
  contact force magnitude per surface node; the top level is the last output time. A record keeps at most 101
  instants and at most 16 MiB of their encoded arrays (12 bytes per surface node and instant for u, 16 with the
  contact force; 16 and 21.3 bytes in base64): fewer are kept, evenly by index with the first and the last, and the
  page says "M of S times kept". Another instant comes from a run the server holds.
- **Exports.** `history.csv` (the kind's bytes), `cut.csv` and `surface.csv` at an output time, `probe.csv` (u and
  v at the point over every output time) and `run.json`.
- **Warnings.** `W-EXPLICIT-ENERGY-BALANCE` is shown on the Study row and `W-PENETRATION` on the contact rows,
  exactly when the kind raises them, each with its acknowledgement when `accept` gives one. In a contact run the
  energy warning adds the kind's sentence: lower `contact_step_limit` to 0.35 or 0.25. The contact warnings
  `W-CONTACT-SPHERE-SIZE`, `W-CONTACT-RESOLUTION` and `W-CONTACT-STEP` are shown on the run page and on the row their
  path names: a contact's row, or the step row for `contact_penalty_factor`. A sphere below twice the median face edge
  shows `W-CONTACT-SPHERE-SIZE` only; one between that and twice the largest edge shows `W-CONTACT-RESOLUTION` only. A line says that the absence of these
  warnings is not accuracy: they check the energy balance, the penetration and how finely the contact is resolved in
  space and time only.
- **Artificial viscosity.** The step row has one field for it, `C_l, C_q` (empty: off). The energy graph then adds its
  work D_q. When a step front rings in the largest speed, the values say so
  ([Step fronts ring](mechanics_explicit3d.md#step-fronts-ring)).
- **J2 plasticity.** A document with `model: {"type": "j2_plasticity"}` runs as the kind runs it. The material row
  names the model and its hardening; `W-EXPLICIT-PLASTIC-SHOCK` is shown on the run page and on the row its path
  names (an initial velocity, a prescribed motion, a support or a traction); the energy graph adds the plastic work
  D_p, so the graphed energies keep the impact energy; the values give the largest equivalent plastic strain with its
  time, tetrahedron and region, the plastic work and its ratio to the energy scale, and the pressure range. The
  surfaces show the displacement and the velocity only; the plastic strain and pressure fields are in the CLI's
  `fields.npz`.
- **A run that stops.** `E-SOLVE-STOPPED` (an inverted element) is an error that keeps nothing; its banner gives
  the kind's words, with the time reached and the element. After the model is edited, the page says that an earlier
  version stopped instead of showing the banner as the model's.
- **Held runs.** A finished run counts against the server's 512 MiB of held stepped runs; the oldest is freed
  first.
- **Identity with the engine.** The arrays of the solve child (time, interpolated, u, v, the contact force) equal
  `simcase.run`'s bit for bit, and the CLI's `fields.npz` within 1e-9 of their scale.

Checks: `tests/simcase/test_studio_explicit_dynamics3d.py` (identity on the two shipped examples and a moving plane at
μ = 0.3 with a sphere and a velocity table, the cost and the bound before any child, the time axis and the 64 KiB
cap case, answers at a time, the warnings, Cancel, a stopped run, the held-run cap, the refusals, the record
fixture), `studio_model3d_explicit.cjs` (the screen) and `tools/studio_browser/model3d_explicit_browser.mjs` (a local
browser check).

Measured on the development machine (Linux x86_64, one OpenBLAS thread): the shipped bar (1,944 tetrahedra, 2,280
steps under the contact step cap, 121 outputs) 5.2 s through the route, the mesh step included; the bar at 6.25 mm over 0.11 ms in 151 outputs
(111,696 tetrahedra, 184,298,400 element-steps, just under the bound) 124 s from Run to the drawn result in the
browser, against the kind's rough 4.3 min, its record keeping 88 of 151 times.

A slider redraw within 100 ms at the record's 16 MiB cap was registered, and the first version exceeded it: on that bar at
1440 × 900 the median over 20 moves was 143 ms (128 to 328 ms, one at 13 ms). A profile split each move into about
56 ms for colouring the surface, 23 ms for decoding the kept instant and 9 ms for the rest. The surface now maps each
position's colour once instead of at every triangle corner, and the drawn pixels are unchanged. The median over 20
moves is now 94 ms (80 to 133 ms, one at 11 ms), within the criterion but with a small margin. The cap is unchanged.

#### On the screen (explicit dynamics)

The heat page also has **Add Explicit dynamics**: it replaces the model's physics entry (Undo answers the notice)
with an initial velocity of 0 in each region and no contact, and a time-dependent study of 21 output times over
1 ms unless the document has one. The tree marks the kind's row "nothing would move" until a velocity, a motion, a
load or a moving contact surface is given.

- **Tree.** The material (E, ν ≤ 0.45, ρ) and model, the supports, the prescribed displacements and velocities with
  their drives, the initial values by region, the tractions and the body force with their factor drives, the
  damping, the contact entries (a plane or a sphere, μ, a moving surface), κ with the step, the safety factor, the
  contact step limit β and `maximum_element_steps`, and the Study with its output times. A row the check refuses is marked.
- **Drives.** Written as text: `2 mm` (a constant), `sine 1 mm, 100 Hz, 0.5 rad` (amplitude, frequency, phase) or
  `table 0 s = 0 m/s; 5 ms = -1 m/s` (time = value pairs, one unit each); a factor drive has no unit.
- **Run page.** The slider runs over every output time, the last first, with its words (the time, its place, and
  whether it is interpolated) in `aria-valuetext`; a **Colour by** menu, the deformation scale, the warnings, the
  values table and the history graphs; the probe answers at the shown time or over every output time.
- **Projects.** The record is a version 2 session; the Studio of the previous release refuses such a file in its own
  words. Compare takes two runs of this kind (largest |u| and |v|, the final kinetic energy, the energy ratio, the
  steps, the impulse).
- **Words.** The screen words join the English and Korean tables (the same keys); the screen shows the English ones.

### Moisture, swelling and orthotropic materials

The 3D run also takes `moisture.transient3d` and `mechanics.hygrothermal3d`
([moisture and swelling stress](moisture3d.md)), and `mechanics.elasticity3d` and `mechanics.thermoelastic3d` documents
with [orthotropic materials](mechanics_thermoelastic3d.md#orthotropic-materials). They are opened with **File › Open**
or made on the page.

- **Inputs.** **Add Moisture diffusion** and **Add Swelling stress** (Heat transfer page) put the type in place of the model's
  physics, with an initial humidity of 0 % and nothing else: the tree marks what is missing. The page has the initial
  humidity, the humidity held on each named face (it says whether the solid takes up moisture there or dries), each
  material's D (one value, or three along the material axes, such as `8e-12, 8e-12, 1e-12 m^2/s`), C_sat or *takes up no
  moisture*, the stored times (a range or a list; days are written as hours) and the
  solver's longest step. Without a longest step the reader's advice (`W-STEP-UNBOUNDED`) shows beside the times.
  Swelling stress adds the supports, the humidity without swelling, a temperature with its stress-free temperature, the
  element order and each material's β, E, ν and α. One type takes the place of the other and keeps the exposure. An edit
  is one Undo step and changes its own keys only.
- **Values along the material axes.** The material pages of Structure, Solid mechanics and Swelling stress have a switch
  *orthotropic* per material. It fills E1, E2, E3, ν12, ν13, ν23, G12, G13, G23 and α1, α2, α3 so that the material stays the
  same (three equal values and G = E / (2 (1 + ν))); each is then edited as three values, `140, 10, 10 GPa`. Switching back
  removes the record and leaves E and ν empty, because the page does not choose one of three. The conductivity k of a steady or
  time-dependent heat model or of Solid mechanics, and D, take one value or three.
- **Material axes.** Below the materials that have such values, the page lists their regions: turn one about z by an
  angle in degrees, or give axis 1 and axis 2 as `x, y, z`; edit or delete an entry. A multiple of 90° is written
  as exact directions. One entry turns the stiffness, the expansion, the conductivity and the diffusion of its region together.
  Not offered: axes drawn in the view, directions picked from faces, and a homogenization result as a material
  ([`simcase material`](homogenization.md#use-the-result-as-a-material) writes one).
- **What goes with an edit.** Changing the physics removes orthotropic records and conductivities of three values that the
  new physics does not read, and axes that turn nothing there. Marking a material as taking up no moisture removes its D, C_sat and β, and removing the
  moisture physics removes every moisture value of the materials and the stored times, because the reader refuses them
  there. A message says so, and Undo restores them.
- **Solving.** The two moisture types mesh as `thermal.steady3d` and are solved by `simcase.solve_moisture3d` in a
  process of its own, as the time-dependent heat run is, so **Cancel** ends the solve and keeps nothing. The engine's
  size bounds are checked before the solve, and its refusals come in its own words, code and path.
- **Times.** The menu offers the stored times, at most twelve: with more, twelve spread evenly with the first and the
  last. The server names an entry by `mode`, 1 to the number offered (the last when absent). The run opens at the last
  time, because the first is the state before the exposure.
- **Fields.** `relative_humidity` per node (grey at the nodes of impermeable materials alone) and
  `moisture_concentration` per tetrahedron (its mean); for the stress type also `von_mises_stress` (the default),
  `displacement_magnitude` and, from the server only, the six stress components (`stress_xx` …).
- **Values.** The absorbed mass and the range of the humidity at every offered time, the largest displacement and von
  Mises stress there, the mean concentration per region, the reaction forces at the last time, the mass balance.
- **Records.** `moisture-transient3d-run-v1` and `mechanics-hygrothermal3d-run-v1` keep every offered time's fields
  (`time_node_fields`, `time_triangle_fields`) in a version 2 session. An earlier Studio refuses such a file in its own
  words.
- **von Mises stress** does not judge the failure of an orthotropic material; a run that has one says so under its
  values (`von_mises_note`).

Checks: `tests/simcase/test_studio_moisture3d.py` (values, fields and records against `simcase.run`, Cancel, the size
bound), `studio_model3d_moisture.cjs` (the screen's functions) and, by hand,
`tools/studio_browser/model3d_moisture_browser.mjs`: three documents opened with File › Open and run in Chromium, the
shown values against `simcase run` of the same files, and Cancel during a solve (4 checks, about 25 s). The inputs:
`tests/simcase/test_studio_moisture_editing.py` (documents made with the page's functions against ones written by hand, and
69 values against the document reader), `studio_model3d_moisture_edit.cjs` and, by hand,
`tools/studio_browser/model3d_moisture_edit_browser.mjs` (uptake, drying and swelling models made from the blank model and
run, three diffusion coefficients, Undo and Redo of 20 edits, recovery; 6 checks, about 2 minutes). The values along the
material axes: `tests/simcase/test_studio_directions.py` (three documents made with the page's functions against ones written
by hand, 47 values against the document reader, a material made orthotropic against the isotropic one: 5.1e-15, and four
injected faults), `studio_model3d_directions.cjs` and, by hand, `tools/studio_browser/model3d_directions_browser.mjs` (a cross-ply
laminate made from the blank model and run, then its anisotropic heat conduction, against `simcase run`; a refused value; Undo and
Redo of 9 edits, recovery; an orthotropic record left behind by a removed Structure; 5 checks, about a minute).

### Natural frequencies under load

The 3D run also takes `mechanics.prestressed_modes3d`
([frequencies under static load](mechanics_prestressed_modes3d.md)): the lowest natural frequencies of a body that a
static load has already stressed. Open such a document with **File › Open**, or press **Add Natural frequencies under
load** on the Heat transfer page. A structure keeps its supports and loads when it becomes this kind.

- **Inputs.** The supports of the vibration, the static supports (what holds the body while it is loaded, when that
  differs), tractions, gauge pressures, a body force, the mode count, the element order and each material's E, ν and
  density, with k and α when the document has a temperature. The keys of a temperature field are shown and kept; they
  are edited in the file, and so are supports by component. A refusal is said at the value it is about.
- **Two views of a run.** *Mode shape* draws the chosen mode, whose size is relative: it has no unit and no stress.
  *Static state under the load* draws the displacement (m) and the stress (Pa) on the static supports; it belongs to no
  mode. With ten-node tetrahedra the surface and the sections are drawn from the values at the corner nodes, linearly between
  them; the probe answers the element's own quadratic value at the point.
- **When the frequencies are not usable.** Loads that already buckle the body on the static supports
  (`W-PRESTRESS-UNSTABLE`) give numbers that belong to no real state. The page says so above the table and writes *(not
  of a real state)* after every frequency of such a run: the table, the mode menu, the caption, the probe, the lists and
  Compare, which gives no difference for them. The displacement and stress of that static state carry the same words. `W-PRESTRESS-SUPPORT-RELEASED` says on what condition the frequencies
  hold. Both stand in the head of every CSV file, in the run's JSON and in the saved record.
- **Finished, not complete.** A run with warnings ends as *Run 1 finished — 1 thing to check*, not in the colour of
  success. Other kinds keep their words.
- **Solving.** `simcase.solve_prestressed_modes3d` runs in a process of its own, so **Cancel** ends it.
- **Size.** A model whose solve would need more than 4 GB is refused before it starts, and the words say that `simcase
  run` takes it. The memory is estimated from the bandwidth of the matrix, so a slender bar may have more nodes than a
  cube. Just under the bound a 10 × 10 × 200 mm bar (3,485 mesh nodes, ten-node elements) took 25 s and 3.6 GB, the same bar
  with 23,925 nodes, linear elements and 100 modes 177 s and 3.6 GB, and a 60 mm cube (1,160 nodes, ten-node elements,
  100 modes) 52 s and 2.5 GB (x86-64, one thread).
- **Without the load.** The page does not solve twice. It repeats the summary's advice: run the same document with a zero
  body force as its only load, and use Compare.
- **Records.** `mechanics-prestressed-modes3d-run-v1` keeps every mode and the whole static state at the surface in a
  version 2 session, so an opened file shows them without a solve. An earlier Studio refuses such a file in its own words.
- **Words.** The kind's own words are English or Korean, as the workspace's language.

Checks: `tests/simcase/test_studio_prestressed_modes3d.py` (the bits of `simcase.run`, warnings, refusals, Cancel, the
size bound), `studio_model3d_prestressed.cjs` (the page's functions) and, by hand,
`tools/studio_browser/model3d_prestressed_browser.mjs`: 10 checks in Chromium, about 1.5 minutes, among them 0.99 and 1.01
times the load that buckles the bar on its static supports, three window sizes and the keyboard alone.

### Periodic cells

The 3D run takes `mechanics.homogenization3d` and `thermal.homogenization3d` documents
([effective properties of a cell](homogenization.md)), opened with **File › Open**. The page runs them; the cell and the
materials are shown as the file has them, and shapes and the element size are edited as for any 3D model.

- **Solving.** `simcase.solve_homogenization3d` in a process of its own, which **Cancel** ends. The full cell may have 20,577
  unknowns (engine: 110,000). The rule was fixed before measuring: of 10,125, 20,577, 41,472 and 81,000 unknowns, the largest
  solved within 120 s and 2 GB. They took 4 s and 0.4 GB, 22 s and 0.9 GB, and 165 s and 3.0 GB; the last was not finished.
  Run a larger cell from the command line and take its two files, as below.
- **Results.** The effective tensors as tables, the volume fraction of each region, the cell and the relative asymmetry.
  **Load** chooses the unit strain or gradient (and the free cell heated by 1 K, if the materials give their expansion).
  **Colour by** gives the von Mises stress and |u| of the periodic part, or |heat flux| and the periodic part of the
  temperature. Of a mirrored cell the view draws the octant of the document; the tensors are the full cell's.
- **Keep as material** makes the run a material, in the words and with the refusals of `simcase material`. Open the part's
  document and add it under **Materials**, as below. A run read from a file must be recomputed first.
- **Records.** `mechanics-homogenization3d-run-v1` and `thermal-homogenization3d-run-v1` keep every load's fields at the
  surface; `values.result_sha256` has the SHA-256 of every result array.

Criteria HS1 to HS11, fixed on 2026-12-23 before the implementation, are met on Linux with Python 3.12: result arrays by
SHA-256 as `simcase.run`; tables the summary's numbers to six digits; the material and the document with it letter for
letter those of the command line, from a run and from the two files; every refusal in its words; Undo and Redo; untrusted
archives refused; no solve process 2 s after Cancel; and in Chromium at two sizes, in English and Korean and by keyboard, a
cell run, kept, added to a part and the part run, with reactions equal to the command line's bit for bit. Six injected
faults are each caught. Not run: other browsers, Windows, macOS.

Checks: `tests/simcase/test_studio_homogenization3d.py`, `studio_model3d_cell.cjs` and the files of the next section.

### Materials from a periodic cell

**Materials** has a section **From a periodic cell**. Choose `summary.json` and `fields.npz` of the results folder of a
[3D homogenization document](homogenization.md#use-the-result-as-a-material): the entry is the one `simcase material` prints,
and a cell it refuses is refused here in the same words, with "the result" in place of the folder's name. If the conductivity
is left out, from the entry or from a document that reads one value only, the reason is shown.

- The material stays in the tab, up to eight of them with those kept from runs, also when another document is opened. It is not saved in a project or
  session; **Download as JSON** gives the entry as a file.
- **Add to this document** adds it under the name you type, as one edit that Undo takes back. A name in use is refused and
  the document stays as it is. No region uses the material until you name it in the feature.
- `POST /api/model3d/material/files` takes a line `{"summary_bytes": n}`, the summary and the archive, at most 128 MB
  together; `POST /api/model3d/material/add` takes `{doc, name, material}` and answers `{doc, omitted}`. The archive is not trusted:
  its directory is bounded before it is opened, only the tensors are unpacked, and nothing is written to disk.

Checks: `tests/simcase/test_studio_homogenized_material.py` (the entry and the document against the command line, letter for
letter; the refusals; foreign and oversized archives), `studio_model3d_material.cjs` and
`tools/studio_browser/homogenized_material_browser.mjs` (a local browser check: the reactions of a part with the added
material are the command line's bit for bit, in Chromium at two sizes, English and Korean).

### Thermoelectric devices

The 3D run also takes `thermoelectric.steady3d` and `thermoelectric.transient3d` documents
([keys and signs](thermoelectric3d.md)). Open one from **Open…**; there is no form that starts one.

- **Solve.** Both types are solved by `simcase.solve_thermoelectric3d` in a child process, so Cancel ends the solve.
  Starting that process takes about 1 s per run (0.9 to 1.3 s measured), which a command line run does not pay.
- **Values.** The run's values are the engine's summary, unchanged, without its `timing`; its `diagnostics` are
  included.
- **Fields.** Temperature and electric potential per node; a steady run also has |J| and |q|, one value per
  tetrahedron. In a transient run the potential belongs to an interval and is asked for by the study time the interval
  ends at, so the first study time has none.
- **Contacts.** The temperature and the potential have two values at a [contact](thermoelectric3d.md#contact-resistance).
  Each contact face is held twice, once with each side's values, and no triangle mixes them. Hide one region to see the
  other side.
- **Records.** `thermoelectric-steady3d-run-v1` keeps all four fields at the surface.
  `thermoelectric-transient3d-run-v1` keeps the temperature maps of the first and last times and every
  number of the summary; the map of another time, or the potential, needs the run on the server and otherwise offers **Recompute**.
- **Refusals.** The engine's own words, code and path, before the mesh or from the solve.

#### On the screen (thermoelectric devices)

- **Edit.** Four kinds of value can be changed in place: a constant terminal current, a fixed potential, a fixed
  temperature and the two conductances of a contact. Write the number with its unit; the document keeps the unit as
  written, and one edit is one Undo step. Stepped currents, the resistor, heat flux, convection, materials, tables and
  times are shown and changed in the file.
- **Run page.** Terminals (potential, current in), electric power in, the resistor's power, the heat rate out of each
  boundary, both sides of each contact, and the energy balance residual. The meaning of each sign is written below the
  tables. A run in time has a slider and graphs of the highest temperature and of the heat rates.
- **Performance.** Choose the side the heat is taken from, and the page shows the figure and its definition:
  coefficient of performance (COP) = heat taken in through that side ÷ electric power in; efficiency = power in the
  external resistor ÷ heat taken in through that side. The file does not say which side is meant, so nothing is computed
  until you choose, and the figure is not saved. The page gives the reason and no number when no heat enters through that
  side, when the electric power is at most 1e-9 of that heat, when power is given out without an external resistor, and
  for a run in time.
- **Words.** On the Korean page these screens are in Korean. The engine's refusals stay in English.
- **Warnings and notices.** A run's warnings stand above its page. Its notices, such as a face that is insulated because
  nothing is given for it, are folded below the tables with their number. The detailed messages are the engine's and stay
  in English.
- **Not taken yet:** Compare and the VTU export.

Checks: `tests/simcase/test_studio_thermoelectric3d.py` (the values of seven documents equal those of `simcase.run`, bit
for bit; the surface, cut and probe against the solved arrays; both sides of a contact; Cancel ends the child within
2 s; refusals; warnings; records) and `studio_model3d_thermoelectric.cjs` (the page, both languages, editing, sessions), and, run
by hand, `tools/studio_browser/model3d_thermoelectric_browser.mjs` (the numbers on the page against the command line's,
Cancel, refusals, warnings, editing, the Korean page). They check what reaches the screen; the physics is checked
[elsewhere](thermoelectric3d.md#validation).

### Spinning components

The 3D run also takes `mechanics.rotating_modes3d` ([vibration of a spinning component](mechanics_rotating_modes3d.md)).
Open a document with **File › Open**. The page then edits the speeds, the axis and a point on it, the counts, the speed of the
mode shapes, the form of the static deformation, `axisymmetric_rotor`, the supports and the materials. Static loads,
`prestress_supports` and supports by component (`prescribed_displacement`, `prestress_displacement`) are shown as the file
has them and edited there.

- **Two frames.** Every frequency is first shown in the frame that turns with the body. The **Stationary frame** is offered
  only when the document declares `axisymmetric_rotor`. It shows a value only for the modes that have one there, and says
  how many points it leaves out.
- **Diagram.** Each speed's modes are marks: a triangle up whirls with the spin, a triangle down against it, a circle has no
  circular whirl, and a cross is unstable. Speeds beyond the range of the static form are shaded. The
  points are not joined, and a line beside the diagram says why: each speed is sorted on its own, so the same number at two
  speeds need not be the same mode.
- **Mode shapes.** The probe of a ten-node run answers the element's own quadratic value; the surface and the sections are
  drawn linearly between the corner nodes. The shapes are saved at `mode_shape_speed` only. At another speed the page says so and draws no shape. Choose the
  mode and the phase, 0° to 345° in steps of 15°; the shape turns as the mode whirls. It is relative, not a length, and the
  page gives the factor it is drawn with. The static displacement is drawn to scale. A run without shapes draws the body
  at rest.
- **Things to check.** A run with an unstable speed, or with a static state that is out of range or has buckled, ends as
  *Run 1 finished — 1 thing to check*, not as *complete*, and lists each one, also a warning that the document accepts. Stability is known at the listed speeds only.
- **Solving.** The run meshes as `thermal.steady3d` does and solves with `simcase.solve_rotating_modes3d` in a process of its
  own, which **Cancel** ends. The numbers equal those of `simcase run` bit for bit.
- **Studio's own limit.** Once the mesh is made, a run estimated above 5 minutes or 4 GB is refused before the solve. The
  refusal gives the estimate and names the command line, which has the larger limit of the engine alone. The estimate comes
  from the mesh, because a compact body costs far more than a slender one with as many nodes. It errs on the high side: runs
  estimated at 78 to 311 s took 45 to 127 s, and 1.4 to 2.2 GB were 0.9 to 1.6 GB (Linux, one BLAS thread). A slower
  computer needs longer than the estimate.
- **Records and files.** `mechanics-rotating-modes3d-run-v1` keeps the values of every speed and the complex shape of every
  mode on the surface, so an opened session shows them all without a new run. An earlier Studio refuses such a session.
  Exports: `campbell.csv`, `critical_speeds.csv`, and the mode shape on the surface as CSV.

Not here: a moving picture, modes followed from speed to speed, shapes at several speeds, bearings that stand still, and an
unbalance response.

Checks: `tests/simcase/test_studio_rotating_modes3d.py` (both examples against `simcase.run`, refusals, warnings, Cancel, the
limit), `studio_model3d_rotating.cjs` (the page's functions) and, by hand,
`tools/studio_browser/model3d_rotating_browser.mjs`: a document opened, edited, run, read by keyboard, saved and opened
again in Chromium at three window sizes, the shown numbers against `simcase run`, a refused, a cancelled and an unstable
run, and the Korean page (11 checks, about 90 s).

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
  complex's answers unchanged. A component with cylinders or spheres in no builder shape (stage 5,
  slice 5) is drawn from its exact complex
  ([general cylinders and spheres](geometry_engine3d.md#display-of-general-cylinders-and-spheres-slice-5-display)).
  Its mesh and run go through the meshloom route, and the mesh's face ids are the display's.
- The display answer keeps every field. Each face gains `shape` (`plane`, `cylinder`, `sphere`) and
  `segments` (n or f, 0 for a rectangle); a curved face has `axis` and `at` null; the answer gains
  `display_note`. Sections are exact: a cylinder cut by z gives its n-gon, cut by x or y two lines
  at ±√(r² − d²); a sphere cut at d < r a circle of ρ = √(r² − d²).
- The check (`check_view_shapes`) answers the features' coverage from exact volumes (a via is
  `full`; in C11 each sphere but the innermost is `partial`, "covered in part by" the inner ones; for
  a general component every feature, boxes and layers included, gets the boxes' rule below from its
  exact body and the exact volume it keeps, compared as a + bπ; there a cylinder or a sphere counts
  as sharing volume with another feature where its bounding box does),
  the regions with exact volumes, no selections, slice 3's estimate under `mesh`
  (route `builder`), and `run` as for boxes and layers (below): on card 2, `{"ok": true}`; a fixed
  temperature on `via.side` gives *Fixed temperature needs an outer face; via.side is inside.*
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
  ([geometry lab](geometry_lab.md#what-it-sends-and-answers)). Every 3D route that reads a body
  (display, section, check, selection, mesh/estimate, mesh, run, and a run's cut and probe) takes
  only `application/json` (else 415) up to 1 MiB, and answers a larger body with 413 "Studio request
  bodies are limited to 1048576 bytes." before reading it; the two cancel routes read no body.
- The display tessellation is built on the server from the exact complex, not
  from the mesh. A face whose edges all run along its two axes is split exactly, in
  pm integers, into rectangles over the grid of its own vertex coordinates; a face
  of a trapezoid or polygon extrude with sloped edges is cut exactly into trapezoids
  (strips at its vertices' coordinates); a sloped side is a vertical quad. Each
  rectangle, trapezoid or quad gives two triangles (one where a trapezoid ends in a
  point). Every triangle lies on its face's plane, inside its polygon, and carries
  its face's id.
- Arrays are little-endian base64: `positions` (float32, metres from the domain
  centre `origin_m`, each from its exact pm value), `indices` (uint32, three per
  triangle), `triangle_faces` (uint32, the face id of each triangle), and the face
  outlines `edges` (float32 segment end points) with `edge_faces`.
- `faces` gives per face: `id`, `axis` and `at` (its plane, in the component's
  length unit; both null on a sloped side of a trapezoid or polygon extrude, a vertical quad), `names` (the sorted provenance), the regions on its `minus` and
  `plus` sides, `exterior`, `tag`, the exact `area`, and its triangle range.
  `regions` gives name, material, `void`, exact `volume` and faces; `selections`
  and `tags` follow the engine; `summary` is a text listing.
- `POST /api/model3d/section` takes the same envelope plus `"axis"` (`x`, `y` or
  `z`) and `"at"` (a number in the component's length unit, rounded once to pm).
  It answers the segments where the plane meets the closed faces (`segments`,
  float32, two end points each, same frame; `segment_faces`), the faces cut and
  the regions met. A face is cut when the plane shares a segment of positive length with it (an edge
  of the face lying in the plane counts; a single point does not), so every segment has positive
  length; a face lying in the plane is not listed. On the prism route a region is listed when its intersection with the
  plane has positive area. A plane on a layer interface lists both layers. A vertical plane through
  a profile diagonal lists the extrude even when it crosses the outline only at vertices. Touching
  just a corner edge gives zero area.
  A plane outside the domain is refused by name.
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
    from 1) whose shape shares volume with it inside the domain and that keep volume themselves; a
    box in the notch of an L-shaped extrude does not cover it, although their bounding boxes
    overlap, nor does a feature that overlaps it only outside the domain. A later feature is still
    listed when an even later one hides the volume they share. The
    volume inside the domain is the footprint (a box, a slab layer, a rect, trapezoid or polygon
    extrude's profile) clipped to the domain times its z extent clipped to the domain, in exact
    rationals; `owned` sums the feature's cells in the complex. All of this is exact in pm until
    it is written in the unit.
  - `parameters`: SI value, unit, the written value, and `used_by`, the fields of
    the component that name the parameter.
  - `regions`, `selections`, and the display answer under `display`.
  - `mesh`: the estimate of meshing the component, `{"ok": true, "estimate": ..., "key": ...}`
    in the words of `/api/model3d/mesh/estimate` (`simcase.estimate_mesh3d`, the mesh job's
    reuse key), or the refusal that blocks meshing in the form below: E-MESH-ESTIMATE above the
    element count limit, a below-tolerance E-CONTRACT, or two values that round to one
    coordinate (E-3D-COMBINATION at `features[i]`). An E-MESH-ESTIMATE refusal also carries
    Studio's advice: `tetrahedra`, `limit`, `suggested_size` (the smallest size the limit takes)
    and `suggested_minute` (the smallest whose estimated time is at most 45 s), each with its
    estimate (`suggested_tetrahedra`, `suggested_seconds`, `minute_tetrahedra`, `minute_seconds`;
    the engine's estimate, not a measured time). The shape is formed either way, so the
    answer stays `"ok": true`; on the card it adds about 7 ms to the check's 8 ms.
  - `route`: the mesh route the run takes for the component (`simcase.thermal3d_mesh_route`:
    `extrude`, `builder` or `meshloom`; the same as the mesh estimate's `route`), on every answer of a
    formed component, also when `mesh` refuses the size. Cylinders and spheres in a builder shape are
    `builder`; general ones are `meshloom`, and there `boundary_keys` resolves each key on the display
    faces by tags and part names, as the run does, and named selections answer *a component with
    cylinders or spheres takes no selections yet*.
  - `selections_taken`: whether the component takes named selections (and boundary tags): `false` for
    a component with a cylinder or a sphere, in a builder shape or not, as the run refuses them there
    (`simcase.thermal3d_takes_selections`). A field of this answer only, not of the saved document.
  - `domain`: the component's domain in its length unit, with parameters and expressions evaluated
    (numbers), for the workspace's Domain row, size guards and Add feature's defaults.
  - `run`: whether Run would take the document, read as `POST /api/model3d/run` reads it before it
    starts anything (one `thermal.steady3d` physics entry, then the kind's reader): `{"ok": true}` or
    `{"ok": false, "refused": <the reader's words>, "code"}`, for example *Fixed temperature needs an
    outer face; via.z1 is inside.* (`E-CONTRACT`). It starts no run, mesh job or process (about 10 ms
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
| W8 | Cancel: a mesh job estimated ≥ 60 s and ≥ 250,000 tetrahedra (the card at 0.21 µm: 272,109 tetrahedra, about 73 s; at 0.28 µm before the 2026-11-29 time estimate), cancelled 3 s after it starts, on a real server process | the child process has exited 2 s after Cancel; no result is kept; server RSS within 50 MB of before | all hold | all hold, 3 of 3 runs (RSS +0.2 MB; no file left) | `tests/simcase/test_studio_mesh3d_job.py`, CI job `studio-mesh3d-w8` (main pushes and manual dispatch) |
| W9 | Estimate: the card at 0.5×, 0.99× and 1.5× the limit | `I-MESH-ESTIMATE` answered before meshing; the 1.5× document refused before a process starts | 3/3 | 3/3 | `tests/simcase/test_studio_mesh3d_job.py` |
| W12 (mesh view) | first mesh view of the card at 1440 × 900 and 390 × 844: no console error, no CSP violation, mesh canvas visible and not empty, no horizontal scroll at 390, faces list reachable by Tab; screenshots kept | all hold | all hold (faces list after 5 Tabs) | `tools/studio_browser/model3d_mesh_browser.mjs` |
| W6-E1 | E1 (three slab layers, the extrude route) through `POST /api/model3d/run` against `meshine.extrude` + `galerkin.solve_steady_heat_3d` called directly: SHA-256 of nodes, tetrahedra, temperature and reaction heat rate | identical | identical | `tests/simcase/test_studio_heat3d_run.py` |
| W6-card | the `layer-stack-3d` card (meshloom route, a via source) through the route against `build_mesh3d` + `solve_steady_heat_3d` called directly: the same SHA-256 | identical | identical | same |
| W7 | E1 through the route against `refsol.thermal3d.layered_slab` (exact for P1): max nodal \|T_h − T\|; relative error of the top heat rate (`heat_rate_by_selection.z1`) | ≤ 1e-10; ≤ 1e-9 | 1.4e-12 K; 2.5e-11 | same |
| W17 | the cut of E1 against an exact P1 slice computed in rational arithmetic (`fractions.Fraction`): same points, max \|T − T_exact\|; six planes (z on the 1 mm interface, z = 1.2345 mm, x = 3.3, y = 7.1, the faces x = 0 and z = 2.5 mm), extrude and meshloom routes, and `cut.csv` through the route at z = 1.2345 mm | ≤ 1e-12 K | 2.8e-14 K worst (0 on node planes) | `tests/simcase/test_studio_heat3d_slice.py`, `test_studio_heat3d_run.py` |
| W8-run | Cancel during a run's mesh step: the heat card at 8.4 µm (260,510 tetrahedra, about 70 s; at 11 µm before the 2026-11-29 time estimate), cancelled 3 s after the run starts, on a real server process | the child has exited 2 s after Cancel; the run is cancelled and keeps nothing; no file left | all hold | `tests/simcase/test_studio_heat3d_run.py`, CI job `studio-mesh3d-w8` |
| TH1 | E1 (extrude) and card 1 (meshloom) as `thermal.transient3d` through `POST /api/model3d/run`, against `build_thermal3d_mesh` and galerkin's `solve_transient_heat_3d` called directly with the inputs written out; and the route's record against the record written directly (run ids excluded) | SHA-256 of nodes, tetrahedra, T (S × N) and stored heat identical; records equal | identical 2/2; equal 2/2 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH2 | card 1, every face insulated, Q = 4 K/s × C per region on 0.25–1 s, times 0, 0.25, 0.75, 1, 1.5, 2 s, through the route | max \|T − T_exact\| ≤ 1e-10 K; stored-heat increments ≤ 1e-9 relative | 6.764e-12 K; holds | same |
| TH4 | card 1 at 40 µm, source always on, 200 times geometric to 10 s, against the `thermal.steady3d` route on the same kept mesh | max \|T(10 s) − T_steady\| ≤ 1e-6 K | 3.297e-12 K | same |
| TH5 | energy ledger per interval from the route's values: card 1 with flux, convection and a window; the TH3 bar (112 intervals) | ≤ 1e-9 relative, every interval | 8.862e-13; 5.454e-12 | same |
| TH6 | the cut (z = 550 µm, x = 123.4 µm) and the probe (6 points) at frames 2 and 5 against the rational P1 slice (W17's method) and the P1 interpolant; the probe series | ≤ 1e-12 K; first sample equals the initial temperature exactly | 2.841e-14 K, 3.477e-14 K; probe 5.124e-14 K; exact | same |
| TH7 | Cancel 3 s into a solve measured at 211 s (the TH3 bar at h = 2.1 mm, 105,633 nodes, 150 times), on a real server process | the solve child has exited 2 s after Cancel; nothing kept; RSS within 50 MB | all hold (RSS +7.0 MB, no file left) | `tests/simcase/test_studio_heat3d_transient_cancel.py`, CI job `studio-mesh3d-w8` |
| TH8 | the refusals in Studio's words: initial ≠ fixed, a window end that is not a study time, a missing heat capacity, times that do not increase, and the size of a kept mesh (200 times × 105,633 nodes) | words as written; no process started | 5 / 5 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH9 | the time slider of a run in 6 states: first, last, middle, after Save and Open, after Recompute, after an edit | the values rows equal `/values` (or the record's values) at that index; greyed when stale or not kept | 6 / 6 | `tools/studio_browser/model3d_transient_browser.mjs` |
| PX1 | Mesh, then a steady and a transient run of one geometry | mesh child processes after the first: 0 | 0 (solve children: steady 0, transient 1) | `tests/simcase/test_studio_heat3d_transient.py` |
| PX3 | the steady record of both cards and the version 1 session of the run fixture, against main 1749b6ed | bytes identical; a steady-only model is written as version 1 | identical (records 2/2, sessions 3/3) | `tests/simcase/studio_model3d_session_v2.cjs` (the comparison once, in the pull request) |
| PX4 | version 2 sessions with each new record: Save and Open; a Studio before T1 opening one | digests equal; refused in its own words, tab unchanged | equal; *This model3d session is version 2, newer than this Studio reads (version 1). Open it in a newer Studio.*, unchanged | same, and the browser script |
| PX5 | card 1 at 40 µm with 200 times (before its via mesh control) | run time, RSS and record size recorded; tab JS heap ≤ 300 MB | 6.57 s, 1,551 nodes, server RSS 119 → 131 MB (solve child peak 163 MB), record 213,765 bytes, 2.74 MB held; heap 8.1 MB | the browser script |
| PX6 | W12 (1440 × 900 and 390 × 844) and W13 (keyboard only) for the Study, Heat capacity and run pages | as W12 and W13 | all hold; 0 pointer events | same |
| TH10 | the energy balance line of a step: the page's text against the server's values through the page's formatter; a record written before `largest_gross_heat_rate` | *<imbalance> W (<key> of <D> W, the largest gross heat rate of the run)* with the shown D = sig(`largest_gross_heat_rate`) exactly; the older record keeps *of the summed heat rates* | as stated | `tests/simcase/studio_model3d_transient.cjs` |
| TH11 | `record?frames=1,3` of card 1: each kept surface value against the solve's float64 nodal temperature at its index | float32 of it exactly, so within 2⁻²⁴ relative; `frames` strictly increasing | equal; worst 5.716e-08 (2⁻²⁴ = 5.960e-08); frames 0, 1, 3, 4 | `tests/simcase/test_studio_heat3d_transient.py` |
| TH12 | a `thermal.transient3d` document posted to the 2D thermal routes (validate and run, steady and transient) | refused there (`unsupported_physics`); no job starts | 4 / 4 | same |
| TH13 | the size refusal, the 200-times guard and the heat-capacity and initial-temperature ranges with their constants changed | the numbers follow the guards' constants | as stated | same |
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
| TS4 (S1) | the engine's four support sets that free a motion, by the check route on a kept mesh and by the run route; a missing material constant and ν = 0.5, −1, 0.7, −1.5 | refused in Studio's words, no solver call; 4/4 | 4/4 (*Supports leave Component 1 free to move or turn in 3 independent ways; fix one face, or add rollers on three faces, normal to x, y and z.*, with 3, 1, 1 and 3 ways); 6/6; 0 solver calls | same |
| PX1 (S1) | Mesh, then steady, time-dependent, Joule and stress runs of one geometry | mesh child processes after the first: 0 | 0 | same |
| TS5 (S1, study) | the engine's three-layer strip (TS5) through the route at 0.4, 0.2 and 0.1 mm | recorded, no gate; u equals the engine's bit for bit | curvature error 20.07 %, 9.14 %, 3.13 %, slope 1.339 (the engine's); equal | `test_studio_stress3d_study.py` |
| Size (S1) | card 1 with Solid mechanics at 10 µm and at 8 µm through the route | 10 µm runs; 8 µm, with the size bound set one unknown below its count, refused in the engine's words (`E-MESH-COUNT`), no solve | runs; refused, 0 solver calls | `test_studio_stress3d.py` |
| Caps (S1) | card 1 at 9.5 µm and the bound's cube (meshloom 0.32 mm, extrude 0.37 mm), each as Studio runs it and with the iteration off, through the route in one fresh process (registered 2026-12-06 before measuring) | peak memory ≤ 4,096 MiB, run time ≤ 1,800 s | 6 / 6; largest 3,958.1 MiB and 277.13 s (the extrude cube, iteration off) | `test_studio_stress3d_caps.py` (main-only job `studio-stress3d-caps`) |
| PX3 (S1) | card 1's steady `/record` (run id removed) on main without thermal stress and with it | equal bytes | SHA-256 f0de2ff1…, 98,270 bytes, both | commit body |
| PX4 (S1) | Save and Open of a project with a stress run; a Studio without thermal stress opening it | version 2, digest, document and values equal; refused in its words, tab unchanged | 2, equal; *This model3d session holds a mechanics.thermoelastic3d document, which this Studio does not run; …*, unchanged | `model3d_stress_browser.mjs` |
| PX5 (S1, browser) | card 1 with Solid mechanics at 40 µm and at 10 µm, the run and every colour choice | tab JS heap ≤ 300 MB; time and record size recorded | 7.3 MB, 0.62 s, 131,502 B; 11.3 MB, 34.3 s, 995,020 B | same |
| PX6 (S1) | W12 at 1440 × 900 and 390 × 844 for Solid mechanics, Elastic material, Fixed, Roller, Free, Thermal expansion, the run page in each of the 12 quantities and the probe; W13 keyboard only | no console error or CSP violation, canvas drawn, no horizontal scroll at 390; 0 pointer events | pass at both sizes; 0 | same |
| PX7 (S1) | Compare: two stress runs (stress free at 300 K and 310 K); a steady and a stress run | cells equal the pair helper on `/values`; a mixed pair refused in the guard's words | equal; *Compare takes two runs of one kind; Run 3 is heat transfer, Run 2 is thermal stress.* | same |
| E1 (structure) | card 1 (also at `physics.solid`), the E2 bar, card 1 with a gauge pressure and a body force, through the route | SHA-256 of u, σ and the reactions equal to `solve_elasticity3d` on the kept mesh and to `simcase.run`; the record equals the one written from the direct result | 4/4 equal; records equal | `tests/simcase/test_studio_structure3d.py` |
| E2 (structure) | bar 100 × 10 × 10 mm, E 200 GPa, ν 0.3, rollers x0, y0, z0, traction 10 MPa on x1, 2.5 mm | u, von Mises stress and Σ R_x within 1e-6 of the closed form | 4.07e-14, 1.02e-13, 4.72e-14 (4,760 tetrahedra) | same |
| M1 (frequencies) | card 1 with 6 modes (also at `physics.solid`) and the M2 bar, through the route | SHA-256 of the frequencies, shapes and residuals equal to `solve_modes3d` on the kept mesh and to `simcase.run`; the record as E1's | 3/3 equal; records equal | same |
| N1 (nonlinear) | the shipped plasticity (also at `physics.solid`), large-deformation (element order 2 and 1) and rigid-sphere contact examples, a block on a rigid plane, two bodies across a gap, through the route | every array of the result against `solve_<kind>` on the kept mesh and `simcase.run`; the CLI's `fields.npz` (3 cases); the record against the one written from the direct result: ≤ 1e-9 of each array's largest entry; records equal | 7/7, 3/3, 3/3; 0 (bit for bit) under OpenBLAS Haswell and SkylakeX, one thread | `tests/simcase/test_studio_nonlinear3d.py` |
| P2 (plasticity) | bar 40 × 10 × 10 mm, σy 250 MPa, H 10 GPa, x1 pulled 0.2 mm, load factors 0.2, 0.6, 1, 0.5 | against the bilinear uniaxial law at every step: the equivalent plastic strain, u_x, the reaction on x0, the von Mises stress: ≤ 1e-6 relative (step 1: ≤ 1e-12) | holds at every step | same |
| H2 (large deformation) | block 20 × 10 × 10 mm, E 3 MPa, ν 0.45, stretched to λ = 1.5 in 10 steps | the stretch, J, the reaction on x0 and every step's u_x against the homogeneous stretch (brentq): ≤ 1e-6 relative | J 1.0350413322 against 1.0350413537 (float32 surface); reaction −107.584305576 N against −107.584305576 N | same |
| C3 (contact) | a block on a rigid plane; two bodies in series across a gap, closed and open | the contact pressure at the slave nodes against E δ / L and (d − g0)/(h/E1 + h/E2), 0 elsewhere; no contact when the gap stays open: ≤ 1e-6 relative; exactly 0 | 1.0 MPa exactly; 1.3333334e9 Pa (float32) against 1.3333333e9 Pa; open: all 0 | same |
| S1–S3, C1, R1–R5 | load steps, the kinds' own fields, the shared kept mesh, the refusals | every step's surface is its history row; end-only fields refused at other steps; triangle fields are their tetrahedron's; one mesh for four runs; the words, codes and paths: equal; as written | all hold | same |
| N1f (records) | the three nonlinear record fixtures against fresh route records, each solved on its stored mesh (the mesh job's files, made once on Linux; the 3D mesher builds other tetrahedra on macOS arm64) | exact apart from solve results; float64 within 1e-9 of its scale; float32 arrays within 1e-6 of their largest entry: as written | 3/3 under OpenBLAS SkylakeX, Haswell, Sandybridge, Nehalem and Prescott (largest float64 difference 2.8e-14) | `tests/simcase/test_studio_nonlinear3d_fixtures.py` |
| K1–K9 (nonlinear screen) | the nonlinear module, the session, recovery and Compare with the three record fixtures | add then remove gives the document back; the setters write the engine's keys and refuse in named words; version 2 digests equal and a Studio before this change refuses; the surfaces are the record's; words in English and Korean | 8/8 | `studio_model3d_nonlinear.cjs` |
| B1–B4 (nonlinear, browser) | the three shipped examples at 1440 × 900 and 390 × 844: every quantity and every load step, the probe; the refusals; Save and Open | no console error or CSP violation, a drawn canvas, no horizontal scroll at 390, the bar's unit (Pa, 1 (dimensionless)); the refusal words on screen; heap ≤ 300 MB; version 2 and equal digests, and a Studio before this change refuses | 15/15 on Linux Chromium; runs 1.5–2.7 s; largest heap 7.5 MB; projects 13,682–60,807 B | `tools/studio_browser/model3d_nonlinear_browser.mjs` (local) |
| I2–I4 (friction, models) | the friction example, the same with a pair μ, Mooney–Rivlin and Ogden (also at element order 1), through the route | every array against `solve_<kind>` on the kept mesh and `simcase.run`; the CLI; the record's document and values: ≤ 1e-9 of each array's largest entry | 6/6, 2/2, 4/4; 0 (bit for bit) under OpenBLAS Haswell and SkylakeX, one thread | `tests/simcase/test_studio_friction_model3d.py` |
| A1–A3 (friction, models) | the sheared block on a rigid plane, stick (0.99 of the threshold) and slip (1.01, 30°), both load factors; μ 0 against frictionless; Mooney–Rivlin and Ogden stretched to 1.5 | state, pressure, \|t_t\|, \|s\|, u_x against the uniform state; the principal-stretch laws: ≤ 1e-6 relative | holds (float32 surface answers; slip of the stick case ≤ 4.5e-21 m) | same |
| F1 (records) | the friction, Mooney–Rivlin and Ogden record fixtures on stored meshes | the structure fixtures' rules | 3/3 under OpenBLAS SkylakeX, Haswell, Sandybridge, Nehalem and Prescott (largest float64 difference 5.2e-14) | `tests/simcase/test_studio_friction_model3d_fixtures.py` |
| K1–K6 (friction and model screen) | the setters, the session and the drawing with the documents and record fixtures | removal gives the document back; the setters alone write the route tests' four documents (canonical JSON); refusals in named words; version 2 digests equal, the saved documents read back, a Studio before this change refuses the friction record and reads the model records; the record's contact pressure and state drawn | 6/6 | `studio_model3d_friction_model.cjs` |
| B1–B4 (friction and model, browser) | the friction example and the Mooney–Rivlin and Ogden documents set on screen at 1440 × 900 and 390 × 844: every quantity and step, the probe; two refusals; Save and Open | no console error or CSP violation, a drawn canvas, no horizontal scroll at 390, the bar's unit; the saved document is the route tests'; heap ≤ 300 MB; version 2, equal digests, a Studio before this change refuses the friction file | 14/14 on Linux Chromium; runs 0.9–2.6 s; largest heap 8.1 MB | `tools/studio_browser/model3d_friction_model_browser.mjs` (local) |
| M2 (frequencies) | axial bar 100 × 5 × 5 mm, ν 0, ρ 7850 kg/m³, x0 fixed, side rollers, 2.5 mm, 2 modes | f1 within 5e-3 and f2 within 1e-2 of (2n − 1)c/4L; both modes axial (x share ≥ 0.99); mass within 1e-12; residuals ≤ 1e-6 | 2.24e-5, 2.01e-4; 1.0, 1.0; 2.2e-16; 6.4e-13, 7.7e-14 (1,934 tetrahedra) | same |
| C1, R1–R11 (structure, frequencies) | one mesh for a structure and a modes run; every refusal of the two kinds | the mesh reused; each refusal in its words, code and path, nothing started before the mesh step, no solve after it | met; for `mode_count` "six" the engine's code is `E-UNIT-UNKNOWN`, not the `E-DOMAIN` or `E-CONTRACT` registered | same |
| K1–K9 (screen) | the Structure and Natural frequencies modules, the session, recovery and Compare with the route's records | add/remove and switching keep the document; version 2 digests equal and an older Studio refuses; the surfaces are the record's; words in English and Korean | 15/15 | `studio_model3d_structure.cjs`, `studio_model3d_modes.cjs` |
| Fixtures (structure, frequencies) | the two record fixtures against the route's records, on OpenBLAS's SkylakeX, Haswell, Sandybridge, Nehalem and Prescott kernels | keys, strings, integers, document, mesh and mesh arrays exact; a solve result within 1e-9 of its scale; a float32 solve array within 1e-6 of its largest entry (post hoc, after a CI kernel differed) | 5/5 kernels; largest 9.2e-13 and 1.5e-8 | `tests/simcase/test_studio_structure3d_fixtures.py` |
| B1–B4 (screen, browser) | W12 at 1440 × 900 and 390 × 844 and W13 keyboard only for both kinds; card 1 runs, every colour and mode; Save and Open; a Studio before them | no console error or CSP violation, a drawn canvas, no horizontal scroll; no pointer event; heap ≤ 300 MB; version 2 equal, refused by the older Studio | 9/9; heap 7.4 MB and 7.8 MB at most; runs 2.7 s and 0.6 s | `model3d_structure_browser.mjs` |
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
| heat card, 40 µm before its via mesh control: 6,774 tetrahedra | 2.1 s | 3 ms, 0.10 MB | 24 ms, 0.05 MB |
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
CI), except `model3d_faces_browser.mjs`, which CI runs in the job
`studio-3d-faces-browser` ([what CI runs](../../development.md#what-ci-runs)); run them against
a running Studio:

```sh
python -m simcase.studio --no-browser --port 8765 &
node tools/studio_browser/model3d_view_browser.mjs http://127.0.0.1:8765 out-dir
node tools/studio_browser/model3d_mesh_browser.mjs http://127.0.0.1:8765 out-dir-mesh
node tools/studio_browser/model3d_transient_browser.mjs http://127.0.0.1:8765 out-dir-transient [http://127.0.0.1:8766]
node tools/studio_browser/model3d_joule_browser.mjs http://127.0.0.1:8765 out-dir-joule
node tools/studio_browser/model3d_thermoelectric_browser.mjs http://127.0.0.1:8765 out-dir-thermoelectric
node tools/studio_browser/model3d_late_answers_browser.mjs http://127.0.0.1:8765 out-dir-late
```

## Limits

- Browser recovery keeps the 3D model's last copy and up to three earlier ones in this browser, offered in
  Library › Continue where you left off
  ([3D models in browser recovery](workspace.md#3d-models-in-browser-recovery-store-and-capture)); save the
  project or session for a file you can keep. A tab opened with **Open in a new tab** (`/workspace?card=…&fresh=1`)
  offers no browser recovery and writes none, so the recovery records of the tab it came from stay
  as they are.
- Boxes, slab layers and rect, trapezoid and polygon extrudes (stage 5 slices 1 and 2) and the
  builder shapes below; read-only (no feature editing in 3D). The workspace builder offers Box, Layers, Extrude, Cylinder and Sphere under **Add feature**.
- Studio's 3D routes (check, display, section, selection, mesh estimate, mesh and run) refuse a 3d
  component of more than 256 pieces before they read it: a box counts 1, each slab layer 1, an
  extrude of an n-point polygon n − 2 and of a rect or trapezoid 2; cylinders and spheres are not
  counted. A geometry block is counted whenever the reader takes it as version 1 (a `version` equal
  to 1: `1`, `1.0` or `true`). The refusal is `E-DOMAIN` at `geometry.components.<name>.features`, for example
  *component 'c': 257 pieces (boxes, slab layers, and extrude profile points minus 2 each); Studio's
  3D view takes at most 256 per component.* Python and the command line are not bounded. Below the
  limit, a component can still take minutes: many slab layers with many boxes, and boxes or
  extrudes that cross one another (each piece crossing many others) take minutes to check, and
  crossing extrudes also to cut a section. Observed on 1 Dec 2026 (Intel Xeon at 2.10 GHz, 4 vCPU,
  one process per request, domain 100 × 100 × 5 µm, element size 1 µm), seconds for check /
  display / section; the two crossing columns were measured the same day in one process (FastAPI
  TestClient) on an idle machine:

  | Pieces | One star | One spiral | Many 18-point stars | Boxes | 32 layers + boxes | Identical boxes | Identical stars | Crossing strips | Crossing bars |
  |---|---|---|---|---|---|---|---|---|---|
  | 256 | 4.1 / 0.78 / 0.77 | 5.5 / 0.51 / 0.34 | 8.5 / 0.97 / 0.66 | 31.0 / 3.62 / 5.42 | over 600 / 6.59 / 53.9 | 0.45 / 0.21 / 0.21 | 0.22 / 0.10 / 0.09 | check: no answer after 528 | — |
  | 128 | 1.06 / 0.25 / 0.22 | 1.50 / 0.19 / 0.14 | 2.22 / 0.30 / 0.25 | 8.22 / 1.36 / 1.52 | 286 / 2.39 / 14.9 | 0.30 / 0.13 / 0.12 | 0.14 / 0.07 / 0.06 | 111.8 / 6.0 / 304.4 | — |
  | 64 | 0.33 / 0.10 / 0.10 | 0.46 / 0.12 / 0.07 | 0.71 / 0.17 / 0.14 | 2.64 / 0.53 / 0.59 | 47.8 / 0.61 / 1.64 | 0.22 / 0.12 / 0.11 | 0.11 / 0.05 / 0.05 | 10.8 / 1.3 / 9.2 | check 398.8 |

  *Crossing strips*: slanted 4-point polygon extrudes (2 pieces each), half at one slope and half
  at the other, each crossing every strip of the other slope, their z ranges staggered; at 128
  pieces 302.6 s of the section is its scan of the 142,560 cells' spans. *Crossing bars*: 32 boxes
  along x and 32 along y, each crossing every bar of the other direction.

  The layers-plus-boxes family holds no extrude and takes the same time without the bound (its check
  49.2 s at 64 pieces on the code before it; 256 boxes 28.2 s there against 31.0 s here). Its time is
  the engine's mesh estimate, which grows with the layers times the footprint; pieces do not count
  that, so the bound does not cap it. The crossing bars hold only boxes and take as long on the code
  before the extrude routes (check 386.4 s there, 398.8 s here). The crossing strips are
  extrudes, which the 3D view takes only since this release, so extrude documents reach the
  section's cell scan only from it.
- The mesh is meshloom's (experimental) and its quality is meshloom's. The estimate is
  the engine's T; the actual count differs (the card: 20,160 estimated, 23,652 made).
  The steps are the ones Studio knows; inside meshloom there is no progress to show.
- The kept meshes live in the server's memory and end with it; the model workspace does
  not show the mesh yet.
- A steady run's solve cannot be interrupted; Cancel during it discards the result when it returns.
  The solve of a time-dependent run or a [thermoelectric](#thermoelectric-devices) one is a child process that Cancel ends. The server holds the mesh, the
  solution and its answers in memory for the last ten successful runs, counted over every tab of the
  server, and time-dependent ones within 512 MiB in total. When another tab's runs push out a record's
  run, the record says so when it is shown, or when a cut or probe of it is refused, and offers
  Recompute in place of its cut, probe and CSV exports: *Run 1 is no longer on the server (the server
  keeps the newest 10 runs); recompute it to cut, probe or export.* A Surface (CSV) link already on
  the page when the run is pushed out still answers 404 (*no such 3D heat run*); showing the record
  again replaces it.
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
