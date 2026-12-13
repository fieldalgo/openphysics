# CAD document version 10: transient heat, electric conduction and Joule heating

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v10.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 9](cad_document_v9.md) · [Version 6](cad_document_v6.md)

**Status: planned contract (draft for review).** This page is the contract for the first part of the
sixth stage of Studio CAD (6a): transient heat, steady electric conduction and Joule heating on every
model that version 9 can build, with the materials, face selections and meshes of the stage 4 heat
route. Studio and the CAD worker do not read or write version 10 yet. The tracks of section 13
implement it, and the acceptance cases are registered apart from them. A later change may amend this
page. The amending change must edit this page, its Korean counterpart and the affected tests together.

Version 10 extends [version 9](cad_document_v9.md), and through it the physics of
[version 6](cad_document_v6.md). Where this page does not restate a rule, the version 9 section
applies unchanged, and through it versions 8 to 4; the steady heat route of version 6 section 9 is
unchanged. Version 10 adds:

- material properties for transient heat (`density`, `specific_heat`) and electric conduction
  (`electrical_conductivity`);
- **studies**: named analysis settings kept in the document, of three kinds: transient heat, steady
  electric conduction, and Joule heating (electric conduction heating the bodies, steady or
  transient);
- the **electric** condition category, with fixed potential and total current conditions;
- the solves of the three kinds through simcase's public API, their result records, conservation
  checks, size limits, progress and cancelling;
- the upgrade from version 9 and the refusals of these routes.

Temperature-dependent material properties, conditions that vary in time, heat sources switched in
time, contact conductance between bodies, radiation, alternating current, magnetic effects, heating
of the electric conductivity by temperature (two-way coupling), structures and comparisons between
runs are not in this version (section 14 says why for each one that the engines already support).

**Why a new version.** Version 9 readers refuse unknown keys at every level (version 6 section 1).
Material properties, condition kinds and the `studies` list are new keys and values, so an amendment
of version 9 would make version 9 files that older version 9 readers refuse; a version 10 file is
refused by them with `CAD_VERSION_NEWER` instead, as every new version is.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 10,
  "name": "Busbar",
  "unit": "mm",
  "next_id": 13,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "YZ", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 100, "flip": false}
  ],
  "materials": [
    {"id": "mat4", "name": "Copper", "thermal_conductivity": 390, "density": 8940,
     "specific_heat": 385, "electrical_conductivity": 58000000}
  ],
  "bodies": [{"body": "body3", "material": "mat4"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc5", "kind": "potential", "volts": 0,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "bc6", "kind": "current", "amperes": 200,
     "faces": ["body3/extrude2/sketch1/end"], "unresolved": []},
    {"id": "bc7", "kind": "convection", "coefficient": 15, "ambient_kelvin": 293.15,
     "faces": ["body3/extrude2/sketch1/side/top", "body3/extrude2/sketch1/side/bottom"], "unresolved": []}
  ],
  "studies": [
    {"id": "study8", "name": "Resistance", "kind": "electric"},
    {"id": "study9", "name": "Warm-up", "kind": "joule", "initial_kelvin": 293.15,
     "time": {"end_s": 600, "steps": 120, "save_every": 10}},
    {"id": "study10", "name": "Cool-down", "kind": "transient_heat", "initial_kelvin": 350,
     "time": {"end_s": 600, "steps": 60}}
  ]
}
```

The sketch is abbreviated (a 10 × 5 mm rectangle on YZ whose sides are `top`, `bottom`, `left` and
`right`). A 200 A current enters the bar at its `end` cap and leaves at the `start` cap, held at 0 V;
the top and bottom faces lose heat by convection and the other faces are insulated. `study8` gives the
bar's resistance; `study9` heats it for ten minutes and keeps every tenth state; `study10` lets it cool
from a uniform 350 K, ignoring the electric conditions.

The keys are written in the order shown. `studies` is required and written as `[]` when empty, after
`conditions`. Readers refuse unknown keys at every level, as in version 6. An optional key is written
only when it differs from its default; a key read with its default value is accepted and kept as
written (version 6 section 1).

## 2. Identifiers

Version 9 section 2 applies. Studies take the prefix `study`; their IDs come from `next_id` like every
other ID.

## 3. Units

Version 6 section 3 applies. Physical values are in fixed SI units, whatever the document unit, and a
unit change leaves them unchanged. The new fields:

| Field | Unit | Range |
|---|---|---|
| `density` | kg/m³ | (0, 10⁵] |
| `specific_heat` | J/(kg·K) | (0, 10⁵] |
| `electrical_conductivity` | S/m | (0, 10⁹] |
| `volts` (potential) | V | [−10⁶, 10⁶] |
| `amperes` (current) | A, positive into the solid | [−10⁶, 10⁶] |
| `initial_kelvin` | K | [1, 2000] |
| `time.end_s` | s | [10⁻⁶, 10⁹] |
| `time.steps` | integer | 1–199 |
| `time.save_every` | integer | 1 to `steps`, default 1 |

Bounds are inclusive except where a parenthesis says otherwise. A value of the wrong type is
`CAD_SCHEMA` at its path; a number out of range is `CAD_RANGE` at its path. An integer field takes a
JSON number with no fraction (`120` or `120.0`); `120.5` is `CAD_SCHEMA`.

## 4. Materials

`materials` lists `{"id", "name", "thermal_conductivity", "density", "specific_heat",
"electrical_conductivity"}`, the last three optional and written in this order when present. `id`,
`name` and `thermal_conductivity` keep the version 6 rules. A material without a property can be
assigned and saved; a solve that needs the property refuses the body (section 9).

`density` and `specific_heat` are kept apart, as material tables give them; a transient solve uses
their product, the volumetric heat capacity ρc in J/(m³·K). `electrical_conductivity` is a constant: it
does not depend on temperature in this version.

**Conducting bodies.** In an `electric` or `joule` study, a body whose material has
`electrical_conductivity` is a **conducting body**; any other body is an electric insulator. Current
flows in the conducting bodies only, and an insulating body takes part in the heat solve of a `joule`
study as in any heat solve (a circuit board under a copper trace). Body settings (`bodies`) are
unchanged from version 6 section 4.

## 5. Studies

A study is a named analysis setting. `studies` lists at most 16 entries:

| Kind | Fields after `id`, `name`, `kind` | Solves |
|---|---|---|
| `transient_heat` | `initial_kelvin`, `time` | heat with heat capacity, from a uniform initial temperature |
| `electric` | — | steady electric conduction in the conducting bodies |
| `joule` | none, or `initial_kelvin` and `time` | steady electric conduction, then heat with the Joule heat as a source: steady without `time`, transient with it |

- `name` follows the material name rules (1–80 code points, not only white space; not unique).
- `time` is `{"end_s", "steps", "save_every"}`. The solve runs on the uniform grid
  `t_k = k · end_s / steps`, k = 0 … `steps` (at most 200 times, the transient engine's limit). The
  result keeps the values of every interval and the fields at `t_0`, at every `save_every`-th step and
  at `t_end` (section 10).
- A `joule` study has both `initial_kelvin` and `time` or neither; one without the other is
  `CAD_SCHEMA` at the study. A field of another kind (`time` on an `electric` study) is `CAD_SCHEMA` at
  that field.
- `initial_kelvin` is one temperature for the whole model; a temperature per body is not in this
  version (Q9).
- The steady heat of version 6 is not a study: a run that names no study is the version 6 heat route,
  unchanged (section 9).

Studies are checked in document order after the conditions, and the first failure is reported. A
study names nothing else in the document, so no edit of the model makes one invalid.

**Why in the document.** A run record embeds its document (version 6 section 9), so a study kept in
the document makes every run reproducible from its record and lets undo, saving and the comparison of
stage 6c treat analysis settings like the model. Mesh settings (`h_mm`, `curve_tolerance_mm`) stay in
the run request, as in version 6.

## 6. Conditions

A condition is `{"id", "kind", <value fields>, "faces", "unresolved"}` as in version 6 section 6.
Version 10 adds the **electric** category:

| Kind | Category | Value fields | Meaning |
|---|---|---|---|
| `fixed_temperature`, `convection`, `heat_flux` | thermal | as version 6 | unchanged |
| `mesh_size` | mesh | `size` | unchanged |
| `potential` | electric | `volts` | the potential of the exposed part of the faces |
| `current` | electric | `amperes` | an ideal electrode: the exposed part of the faces is one equipotential surface through which this total current enters the solid; its potential is solved |

A face without an electric condition is electrically insulated, as a face without a thermal condition
is thermally insulated; there is no `insulated` kind, and ground is a `potential` of 0 V, not a kind of
its own. One face may carry a thermal and an electric condition at once (a terminal that is also
cooled): they are in different categories and each applies in the studies that read it. Thermal conditions are constant in time in every
study. A study reads the categories it needs: `transient_heat` the thermal conditions, `electric` the
electric conditions, `joule` both.

- **Overlap.** A face may appear in at most one condition of each category: one thermal, one
  electric, one `mesh_size`. A document that breaks this is refused with `CAD_CONDITION_OVERLAP` as in
  version 6, and so is an editing operation.
- **At most 8 `current` conditions.** A ninth is `CAD_RANGE` at `/conditions/<i>` with `params`
  `{"limit": 8}` (the cost of section 9's superposition grows with their number).
- **Meeting electrodes.** Two electric conditions whose exposed parts meet at an edge or a point (after
  the node split of version 6 section 8) are refused for an `electric` or `joule` solve with
  `CAD_CONDITION_CONFLICT` and `params.faces`, the first such pair in document order, whatever their
  values: the electric solver takes disjoint electrodes, and each condition reports its own current.
  Faces of one condition may meet; they form one electrode. The mesh route does not check this.
- **Following faces, blocking, covered faces.** As in version 6 section 6 for every kind:
  `changeRecord → applyChangeRecord` moves electric conditions with their faces, an `unresolved` item
  blocks meshing and solving (`CAD_UNRESOLVED`), and an electric condition on a face with no exposed
  part is refused with `CAD_CONDITION_INTERFACE` for an `electric` or `joule` solve.

## 7. Editing operations and undo

Version 9 and version 6 section 7 apply. Version 10 adds these operations, each one history entry:

- set or clear `density`, `specific_heat` or `electrical_conductivity` of a material;
- apply, replace or remove an electric condition on a selection of faces. Replacing and removing name
  the electric category; the faces' thermal and `mesh_size` conditions are unchanged;
- add a study (an ID from `next_id`), rename it, change its kind or its fields, and delete it.
  Changing the kind keeps `id` and `name` and drops the fields the new kind does not take; Studio keeps
  the dropped values in the panel for the session, not in the document;
- a unit change does nothing to studies or electric conditions (SI values).

Deleting a material that a body entry names stays refused (`CAD_FEATURE_IN_USE`). A study is named by
no other entry, so deleting one is never refused; its saved runs become history (section 10).

## 8. Meshing

Version 9 section 7 and version 6 section 8 apply unchanged. Every study meshes the model as the steady
heat route does, with the same mesh key: the mesh depends on the geometry, the `mesh_size` conditions
and the run's `h_mm` and `curve_tolerance_mm`, not on studies or condition values, so one kept mesh
serves every study of a model.

## 9. The solves

**Inputs.** A run request names a study by its ID (`study`); a request without one is the version 6
steady heat run, unchanged, and a request that names an ID that `studies` does not hold is
`CAD_ID_UNKNOWN` at `/study`. The solve takes the study, the materials, body settings, conditions and
interface states from the document, and `h_mm` and `curve_tolerance_mm` from the request. A version 1–9
document has no studies, so it runs only the steady heat route.

**Order of refusals.** After the document checks of sections 3–6, a study run checks, each naming the
first offending item in document order:

1. `CAD_UNRESOLVED`, `CAD_MESH_UNSUPPORTED` and `CAD_CONDITION_INTERFACE` (thermal conditions for
   `transient_heat` and `joule`, electric conditions for `electric` and `joule`), as version 6;
2. `CAD_CONDITION_CONFLICT`: meeting fixed temperatures (version 6) for heat, meeting electrodes
   (section 6) for electric;
3. `CAD_MATERIAL_MISSING` (version 6) for a body without a material in a `transient_heat` or `joule`
   study; in an `electric` study such a body is an insulator and is not refused;
4. `CAD_MATERIAL_PROPERTY` with `params` `{"body", "material", "property"}`: for `transient_heat` and a
   transient `joule`, a body whose material lacks `density`, then `specific_heat`;
5. for `electric` and `joule`, `CAD_ELECTRIC` with `params.reason`: `no_conductor` when no body
   conducts; `insulator` with `params.face` for an electric condition on a face of a body that does not
   conduct; `anchor` with `params.bodies` for an electric group (conducting bodies joined by bonded
   contact areas) without an exposed face of a `potential` condition;
6. `CAD_HEAT_ANCHOR` (version 6 section 9) for a steady `joule` study only: a transient solve needs no
   anchor, since heat capacity fixes the temperature level;
7. `CAD_MESH_LIMIT`, then meshing and `CAD_MESH_QUALITY`, as version 6;
8. `CAD_RESULT_LIMIT` (section 10), on the mesh's node count, before solving;
9. the solve, and its checks: `CAD_ELECTRIC` or `CAD_HEAT` with `reason` `balance`; for a transient
   solve `params.interval` names the first interval that failed.

Each check up to step 6 needs only the document and the PLC, so no mesh is built for a run that would
be refused.

**Electric equation.** On the conducting bodies, `−div(σ grad V) = 0` with each body's constant σ;
`potential` conditions fix V on the exposed part of their faces; `current` electrodes are equipotential
with their total inward current fixed; every other face, the covered parts of separated pairs, and the
contact areas between a conducting and an insulating body are insulated. Bonded contacts between
conducting bodies carry current and keep V continuous. Tetrahedra are linear (P1), so the current
density `J = −σ grad V` and the Joule heat density `q_J = σ |grad V|²` are constant in each
tetrahedron.

**Current electrodes by superposition.** With σ constant the problem is linear. The solve holds every
`current` electrode at 0 V as a potential electrode for a base solve, and at 1 V (the others at 0 V)
for one solve per current electrode. The currents of these solves give the conductance matrix G of the
current electrodes; their potentials U solve `G U = I − I_base`, and the potential is the base solution
plus `Σ U_j` times the unit solutions. Each current electrode's potential is reported. G is regular
because every group has a `potential` electrode (step 5). A group with current electrodes only is
refused at step 5; its potential level would be undefined.

**Heat equation.** On every body, `ρc ∂T/∂t − div(k grad T) = q + q_J` (transient) or
`−div(k grad T) = q + q_J` (steady `joule`), with q the body's `heat_source_density` and q_J the Joule
heat (0 outside conducting bodies and in `transient_heat`). A conducting body may have both: its
`heat_source_density` adds to the Joule heat. The thermal conditions and interfaces are
those of version 6 section 9. Time stepping is backward Euler on the grid of section 5, with the
consistent P1 heat capacity.

**Initial temperature.** Every node starts at `initial_kelvin` except the nodes of faces with a
`fixed_temperature` condition, which take that condition's value from `t_0` on: a fixed face at another
temperature is a step change at `t_0` (the classic suddenly heated wall). The document-level engine
`thermal.transient3d` refuses a fixed temperature that differs from the initial one; the CAD route
allows the step because a user models exactly that case (Q1).

**Engine connection.** Studio reaches the engines only through simcase's public API (`simcase.__all__`;
`tests/simcase/test_studio.py::test_studio_uses_only_the_public_api` and
`tests/simcase/test_studio_thermal_acceptance.py::test_studio_thermal_uses_exported_physics_api_only`). The document-level functions `solve_transient_thermal3d` and
`solve_joule3d` take format 0.3 documents and refuse meshes of other routes, so the CAD routes do not
use them. Track C adds thin, documented wrappers to simcase's public API beside `solve_steady_heat3d`,
`mesh3d_from_mesher` and `heat_rates_by_name`, which stay as they are:

- `solve_transient_heat3d(mesh, time, initial_temperature, prescribed_temperature,
  thermal_conductivity, volumetric_heat_capacity, heat_source_density=None, inward_heat_flux=None,
  convection=None)`: galerkin's `transient_heat3d.solve_transient_heat_3d`, followed by the interval
  balance check of `thermal.transient3d` (`transient_checks.check_transient_result`: the level error of
  each interval at most 10⁻⁶ times the largest absolute temperature). Returns `(solution,
  solver_version)`; a failed check raises `ValueError` with `balance_error`;
- `solve_electric3d(mesh, prescribed_electric_potential, electrical_conductivity)`: galerkin's
  `electric3d.solve_steady_electric_3d`, which checks its free residual and its power balance at 10⁻¹⁰.
  Returns `(solution, solver_version)`.

A `joule` solve is `solve_electric3d` on the conducting bodies' tetrahedra, then `solve_steady_heat3d`
or `solve_transient_heat3d` on the whole mesh with `q + q_J` per tetrahedron (both galerkin solvers take
one source value per tetrahedron). With σ constant the electric field does not change with temperature
or time, so one electric solve serves every interval; galerkin's coupled
`transient_joule_heat3d.solve_transient_joule_heat_3d` is for temperature-dependent σ and is not used in
this version. The names above are the contract's; C may change them in the API reference before
landing if a review asks, and records the final names in section 15.

**Heat and current rates.** Heat rates per face, condition, interface and body are computed per body
from its element residual by the consistent boundary flux, as version 6 section 9 says, at the end of
each interval for a transient solve (the rates galerkin samples there). Currents are computed the same
way from the electric residual of each conducting body: `outward_a` of a face integrates the current
leaving the body through its exposed part.

## 10. Results

**Records.** A study run saves one record, `{"result", "run", "document", "study", "settings",
"mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}` in this order, like
`cad-steady-heat-v3` with `study` the study's ID and `result`:

| Study | `result` |
|---|---|
| `transient_heat` | `cad-transient-heat-v1` |
| `electric` | `cad-electric-v1` |
| `joule` | `cad-joule-v1` |

`settings` and `mesh_key`, `mesh` and `maps` are as in `-v3`. `versions` holds the versions of the mesh
key, `galerkin` and `analysis_adapter: 1`.

**Heat values** (`transient_heat`; the `heat` part of `joule`). For a steady `joule` study, exactly the
`values` of a `-v3` record. For a transient solve:

- `times_s`: the grid, `steps + 1` numbers;
- `outward_w`, `conditions_w` and `interfaces.<tag>.w`: as `-v3`, each a list of `steps` numbers, the
  rate over each interval (sampled at its end);
- `bodies.<body>`: `generated_w` (one number, constant in time), `volume_mm3`, and lists over the
  grid `stored_j` (`ρc ∫ T dV`, zero at 0 K), `minimum_k` and `maximum_k`;
- `balance_w`: a list of `steps` numbers, for each interval the stored heat's rate of change plus the
  sum of `outward_w` minus the sum of `generated_w`, zero up to the solver's precision;
- `level_error_k`: the largest interval level error of the balance check (section 9).

**Electric values** (`electric`; the `electric` part of `joule`):

- `outward_a`: per face reference of a conducting body with an exposed part, the current leaving the
  solid through that part (0 for insulated faces);
- `conditions`: per electric condition ID, `{"a", "v"}`: the current into the solid through its faces
  and its potential (given for `potential`, solved for `current`);
- `interfaces`: per contact tag between conducting bodies, `{"a", "area_mm2", "state"}`, the current
  from a to b (0 when separated);
- `bodies`: per conducting body, `joule_w`, `volume_mm3`, `minimum_v` and `maximum_v`;
- `balance_a`: the sum of `outward_a` (zero up to the solver's precision), and `power_w`: the electric
  power into the solid, `Σ conditions.a × conditions.v`, which equals the sum of `joule_w` to the
  solver's 10⁻¹⁰.

A `joule` record's `values` is `{"electric", "heat"}` with these two parts; a body's `generated_w`
there includes its `joule_w`.

**Fields.** `field` keeps the mesh as `-v3` does and:

- `temperature_k`: for a steady solve one nodal array; for a transient solve one array per saved time,
  with `saved_s` listing those times (`t_0`, every `save_every`-th step, `t_end`);
- `potential_v` (nodal) and `current_density_a_m2` (three numbers per tetrahedron), on the conducting
  bodies' tetrahedra, listed by `conducting_regions`.

`surface` holds, as in `-v3`, the exposed faces with the temperature at each saved time and, for
`electric` and `joule`, the potential. Values in the field and surface arrays are packed as in `-v3`.

**Size limits.** Before solving, with N the mesh's nodes, a transient run is refused with
`CAD_RESULT_LIMIT` and `params` `{"reason", "values", "limit"}`:

- `reason` `solve` when `(steps + 1) × N > 2 × 10⁷` (the temperature history the solver holds; the
  `thermal.transient3d` limit);
- `reason` `record` when `saved × N > 5 × 10⁶`, saved the number of saved times (the record's
  temperature fields, about 40 MB). Studio proposes a larger `save_every`.

**Runs as jobs.** A study run is a job, as the 3D runs outside CAD are (`heat3d_runs.py`):

- `POST /api/model3d/cad/runs` with `{document, study, h_mm, curve_tolerance_mm}` (`study` optional)
  starts a run after the checks of section 9 up to step 6, or answers their refusal; it returns
  `{run}`. Without `study` it is the steady heat run, which saves a `-v3` record as before;
- `GET /api/model3d/cad/runs/<run>` returns `{status, phase, interval, intervals, elapsed_s,
  estimate_s}` while it runs, then `{status: "done", record}` or `{status: "refused", <refusal>}`;
- `POST /api/model3d/cad/runs/<run>/cancel` ends it.

`status` is `running`, `done`, `refused` or `cancelled`. `phase` is `mesh`, `electric` or `heat`.
`interval` is the last completed interval of a transient heat phase out of `intervals` (= `steps`), and
0 otherwise. `estimate_s` is the remaining time: in `mesh`, the meshing estimate of version 9 section 7;
in a transient heat phase, `elapsed_s` of that phase times `(intervals − interval) / interval` once an
interval is done; `null` when unknown. Studio shows the saved fields from the record, at any saved time.

`POST /api/model3d/cad/heat` stays as it is, for compatibility: the synchronous steady heat route of
version 6. Cancelling ends the solve child at once, releases the compute slot, saves no record and
answers `CAD_RUN_CANCELLED`, which Studio shows as a notice, not an error. A run that exceeds the
server's time limit for study runs (default 900 s; the synchronous route keeps its 180 s) ends the same
way with `CAD_RUN_TIMEOUT`. One compute slot is shared with meshing and the steady route as today
(`CAD_HEAT_BUSY`). Records are kept with the model as `-v3` records are; this version does not change a
file or session format that holds them.

**Readers** refuse a record of these kinds with a field that this section does not list, at the top
level, in `settings`, in `values` and its parts, and in each entry; `versions` holds exactly the mesh
key's versions, `galerkin` and `analysis_adapter`.

**History.** A record is **current** when its study still exists with the same fields, its `settings`
equal the run settings shown, and its `document` equals the current document after removing what the
study does not read: the model `name`, every material and study `name`, every other study, the
conditions of categories the study does not read, and the material properties it does not use
(`density` and `specific_heat` for steady solves, `electrical_conductivity` for `transient_heat`).
Editing a Joule study does not make a transient heat result history. A `-v3` record of a version 10
document is compared the same way: studies, electric conditions and the three new properties do not
make it history. Otherwise a record is history, as in version 6 section 9.

## 11. Refusal codes

The version 9 codes apply. New and changed codes:

| Code | Meaning |
|---|---|
| `CAD_MATERIAL_PROPERTY` | a solve needs a property that a body's material lacks; `params` `{body, material, property}` |
| `CAD_ELECTRIC` | an electric or Joule study that cannot run, or whose electric solve failed; `params.reason`: `no_conductor` (no body conducts); `insulator` with `face` (an electric condition on a body that does not conduct); `anchor` with `bodies` (an electric group without a `potential` electrode); `balance` with `error_rel`, the residual or power ratio that failed (refused above 10⁻¹⁰) |
| `CAD_HEAT` | also for a transient solve; `reason` `balance` gives `error_rel` as the largest interval level error over the largest absolute temperature (refused above 10⁻⁶) and `interval`, the first interval that failed |
| `CAD_RESULT_LIMIT` | a transient run whose history or record would be too large; `params` `{reason, values, limit}` |
| `CAD_RUN_CANCELLED` | the user cancelled the run; no record |
| `CAD_RUN_TIMEOUT` | the run exceeded the server's time limit for study runs; no record |
| `CAD_CONDITION_CONFLICT` | also for two electric conditions whose exposed parts meet, whatever their values |
| `CAD_CONDITION_OVERLAP` | also for two electric conditions on one face |
| `CAD_CONDITION_INTERFACE` | also for an electric condition on a face with no exposed part |
| `CAD_ID_UNKNOWN` | also for a run request naming a study that does not exist (`/study`) |
| `CAD_RANGE` | also for a ninth `current` condition; `params.limit` 8 |

A change that adds a code adds it to this table in both languages.

## 12. Compatibility

- **Reading.** Readers accept versions 1–10. A version 9 file is checked against the version 9 grammar
  first (a key or kind that version 10 adds is `CAD_SCHEMA`), then upgraded, then checked as version 10.
  The upgrade sets `version` to 10 and appends `"studies": []` after `conditions`; nothing else changes.
  Versions 1–8 reach version 9 as version 9 section 9 says first.
- **Saving** writes version 10. An upgraded file replays, meshes and solves its steady heat as before.
- **Older Studio builds** read at most version 9 and refuse version 10 with `CAD_VERSION_NEWER`.
- **Saved results.** `cad-steady-heat-v3` records keep their meaning; their reader accepts an embedded
  document of version 6 to 10. Recomputing a record of an older version upgrades its document in memory.
- **Worker.** The worker reads version 10 through track A's document reader; worker protocol 8 and the
  PLC are unchanged.

## 13. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | `workspace-cad-schema.mjs`, `workspace-cad-physics.mjs`, `workspace-cad-features.mjs`, `workspace-cad-document.mjs`, `workspace-cad-heat-record.mjs` and a reader for the new records, `tools/studio_cad/document.rs`, `cad_replay.DOCUMENT_VERSION` | Version 10 read, validate and save in Studio and the worker alike; the upgrade from version 9; sections 3–7: material properties, studies, the electric category and its overlap and count rules, the editing operations; the record readers of section 10 and the history comparison |
| B — worker | `tools/studio_cad/` outside `document.rs` | No change expected: protocol 8 and the PLC carry electric conditions' faces as they carry thermal ones. B reviews that and the worker's upgrade path |
| C — solve | `cad_heat.py`, a new `cad_study.py` (or a name C chooses) for the three kinds, `cad_mesh.py` where needed, and the public wrappers of section 9 in simcase with their API reference pages | The refusal order of section 9; conducting sub-meshes; superposition for current electrodes; the transient, electric and Joule solves and rates; the records, size limits, jobs, progress, cancel and time limit of section 10; the `cad_heat.upgrade_v6` chain to version 10 (carried by whoever raises `DOCUMENT_VERSION`, A) |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-materials.mjs`, `workspace-cad-heat.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-cad-mesh.mjs`, the CAD wiring in `workspace-model3d-view.mjs`, a new panel for studies | Material properties; electric conditions on faces; the study list and editor; starting, following and cancelling a study run; results: time series per face, condition and body, a time slider over saved fields, potential and current density maps, resistance (`V / I` of a two-electrode study) shown as derived text; current and earlier results; the new refusals and notices in English and Korean |
| E — acceptance | the stage 6a corpus and its runner, apart from A–D | Cases with independent values: a slab after a step in surface temperature (series solution), a semi-infinite wall at early times (erfc), lumped capacitance, a bar's resistance `L / (σ A)` and its Joule heat `I² R`, two bodies in series, a current electrode, the steady Joule temperature of a bar with fixed ends (parabola), refusals of section 11, version 9 files upgraded, mesh and time step convergence |

The order of work: A's reader and operations (a types-first commit, as in stage 5c), then C and D in
parallel against A's branch, E registering cases before C's solves land.

## 14. Questions for review

- **Q1 Step at `t_0`.** Section 9 lets a fixed temperature differ from the initial one (a step).
  The document-level engine refuses that. Keep the step?
- **Q2 Meeting electrodes.** Section 6 refuses two electric conditions whose faces meet even with equal
  potentials, so that each reports its own current. The alternative merges equal-potential electrodes
  and splits the current by the consistent boundary flux, as `heat_rates_by_name` does for heat.
- **Q3 Temperature-dependent σ.** galerkin has `ConductivityModel` and the coupled transient solver.
  Leaving them out keeps 6a linear (one electric solve, superposition for current electrodes). A later
  version can make `electrical_conductivity` accept an object without changing version 10 files.
- **Q4 Insulating bodies.** Section 4 makes a body without `electrical_conductivity` an insulator in
  electric and Joule studies, so a trace on a board needs no conductivity for the board. A body without
  a material is also an insulator in an `electric` study (it is refused in `joule` and
  `transient_heat`, which need its heat properties).
- **Q5 Time grid.** Uniform steps only. Early-time cases (a semi-infinite wall) need small steps
  near `t_0`; a geometric grading (`time.ratio`) could come later. Adaptive stepping is not offered by
  the engine.
- **Q6 Limits.** `5 × 10⁶` saved temperature values per record (about 40 MB as doubles) and 8 current
  electrodes; 900 s per study run. C to confirm on the largest stage 5 model.
- **Q7 `density` and `specific_heat`** rather than one `volumetric_heat_capacity`: closer to material
  tables, and 6b may need density. The format 0.3 documents use `volumetric_heat_capacity`.
- **Q8 Record kinds.** One record kind per study kind keeps each reader strict; a single kind with
  optional parts was the alternative.
- **Q9 Initial temperature per body.** One `initial_kelvin` per study covers the registered cases; a
  per-body value (an entry in `bodies`, used by transient studies) could come later without changing
  version 10 files.
- **Q10 Steady heat as a job.** The job route also runs steady heat, and the synchronous route stays
  for compatibility; Studio may move its steady runs to the job route. Retiring the synchronous route
  is left to a later change.

## 15. Implementation notes

Added by the tracks as they land, in the order A, B, C, D.
