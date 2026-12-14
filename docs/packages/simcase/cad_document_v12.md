# CAD document version 12: parameter sweeps, comparison and export

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v12.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 11](cad_document_v11.md) · [Version 10](cad_document_v10.md)

**Status: planned contract (draft for review).** This page is the contract for the third part of the
sixth stage of Studio CAD (6c): running one study over several values of one parameter of the model,
comparing two runs, exporting the mesh and the results, size limits known before a run, and the
notices and checks of what is distributed. Studio and the CAD worker do not read or write version 12
yet. The tracks of section 13 implement it, and the acceptance cases are registered apart from them. A
later change may amend this page. The amending change must edit this page, its Korean counterpart and
the affected tests together.

Version 12 extends [version 11](cad_document_v11.md). Where this page does not restate a rule, the
version 11 section applies unchanged, and through it versions 10 to 4. Version 12 adds:

- one study kind, `sweep`: a study of the document (or the steady heat run) run once per value of one
  **parameter**: a sketch dimension, a numeric field of a feature, a material property or a condition
  value, with 2 to 16 values;
- the record `cad-sweep-v1`: per point the value, the point's mesh key and a **summary** of its
  results, or the refusal that stopped that point, without stopping the others;
- the **summary** of every record kind, a flat list of named scalars, and the **comparison** of two
  records of the same study;
- exports: the mesh as Gmsh MSH 4.1, results as VTU, summaries and sweeps as CSV, and a reproduction
  bundle;
- a memory estimate and limit before meshing, measured time and memory beside each record, one page
  of what geometry and physics are supported, and the notices of the worker binary.

Sweeps over two or more parameters at once, optimization, sweeps of sweeps, sweeps of the mesh size
(a convergence study), and the comparison of fields on different meshes (interpolation) are not in this
version (section 14).

**Why a new version.** Version 11 readers refuse an unknown study kind with `CAD_SCHEMA` at its `kind`,
so a version 11 file with a sweep would be refused in place, and changing what version 11 means is not
allowed once it lands. A version 12 file is refused by version 11 readers with `CAD_VERSION_NEWER`. The
upgrade from version 11 changes only the version.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 12,
  "name": "Busbar",
  "unit": "mm",
  "next_id": 9,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [20, 0]}, {"id": "c", "xy": [20, 10]},
                {"id": "d", "xy": [0, 10]}],
     "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
               {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                     {"id": "align-right", "kind": "vertical", "line": "right"},
                     {"id": "align-top", "kind": "horizontal", "line": "top"},
                     {"id": "align-left", "kind": "vertical", "line": "left"},
                     {"id": "length", "kind": "length", "line": "bottom", "value": 20},
                     {"id": "width", "kind": "length", "line": "right", "value": 10}]},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 5, "flip": false}
  ],
  "materials": [
    {"id": "mat4", "name": "Copper", "thermal_conductivity": 390, "electrical_conductivity": 58000000}
  ],
  "bodies": [{"body": "body3", "material": "mat4"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc5", "kind": "potential", "volts": 0.01, "faces": ["body3/extrude2/sketch1/side/left"],
     "unresolved": []},
    {"id": "bc6", "kind": "potential", "volts": 0, "faces": ["body3/extrude2/sketch1/side/right"],
     "unresolved": []}
  ],
  "studies": [
    {"id": "study7", "name": "Resistance", "kind": "electric"},
    {"id": "study8", "name": "Length sweep", "kind": "sweep", "study": "study7",
     "parameter": {"kind": "dimension", "sketch": "sketch1", "constraint": "length"},
     "values": [10, 20, 40, 80]}
  ]
}
```

A copper bar 20 × 10 × 5 mm between two electrodes. `study8` runs the electric study `study7` with the
bar 10, 20, 40 and 80 mm long; the resistance of each point is `L / (σ A)`.

The keys are written in the order shown. Readers refuse unknown keys at every level, as in version 11.

## 2. Identifiers

Version 11 section 2 applies. A sweep's ID has the prefix `study` like every study.

## 3. Units

Version 11 section 3 applies. A sweep's values are in the unit of the field the parameter names: a
length in the document unit, an angle in degrees, a count as a whole number, a physical value in its SI
unit of version 10 or 11 section 3. A unit change scales the values of a sweep whose parameter is a
length (a length, distance, radius, diameter or coordinate dimension, or a feature length such as
`depth`), and nothing else of this page.

## 4. Materials

Version 11 section 4 applies unchanged.

## 5. Studies

Version 12 adds the kind `sweep`, with the keys `id`, `name`, `kind`, `study` (optional), `parameter`
and `values`, in that order.

- `study` names the study the sweep runs: a study of the document of any kind but `sweep`. Without it,
  the sweep runs the steady heat run of version 6 (the run without a study). A missing study is
  `CAD_ID_UNKNOWN` at `/studies/<i>/study`; a sweep named there is `CAD_SCHEMA` at the same path.
- `parameter` is one of:

  | `kind` | Other keys | The field it names |
  |---|---|---|
  | `dimension` | `sketch`, `constraint` | the `value` of a dimension constraint (version 5 section 5: `length`, `coordinate`, `distance`, `radius`, `diameter` or `angle`) |
  | `feature` | `feature`, `key` | a numeric field of a command: `depth`, `angle`, `diameter`, `radius`, `distance`, `thickness`, `spacing`, `count`, `pitch` or `turns` where that command has it (`pitch` and `turns` of a helix path) |
  | `material` | `material`, `key` | a property of version 10 or 11 section 4, or `thermal_conductivity` |
  | `condition` | `condition`, `key` | a value field of the condition's kind (a `displacement` component only if the condition has it) |

  A name that is not in the document is `CAD_ID_UNKNOWN` at `/studies/<i>/parameter/<key>`; a key the
  target does not take is `CAD_SCHEMA` there.
- `values` holds 2 to 16 different numbers, in the order the points run (not sorted). Each is checked by the range of
  the field it is written to (`CAD_RANGE` at `/studies/<i>/values/<k>`, with the field's message); a
  `count` value must be a whole number. Whether a value gives a valid model (a sketch that solves, a
  pattern within its limit, faces that resolve) is decided when the point runs, not by the reader.
- A sweep counts toward the 16 studies of a document.

**A point** is the document with one value written to the parameter's field, every other key
unchanged (the sweep entry included). `cadSweepPoint(doc, sweep, k)` gives point `k`; the server writes
the same document (section 15).

## 6. Conditions

Version 11 section 6 applies unchanged.

## 7. Editing operations and undo

Version 11 section 7 applies. `addStudy` and `editStudy` take the kind `sweep` and its keys; a kind
change drops what the new kind does not take. An operation that would delete what a sweep names — its
study, the feature, sketch or dimension constraint of its parameter, the material or the condition —
is refused with `CAD_FEATURE_IN_USE` at that item's path, with `params` naming the item as version 11
does (`{study, dependents}`, `{feature, dependents}`, `{material, dependents}`,
`{condition, dependents}`, or `{dimension, dependents}` with `dimension` `<sketch>/<constraint>`), `dependents` the
sweeps in document order. Removing the faces of a condition keeps it while a sweep names it, even with
no faces. A unit change scales the sweep values of section 3.

## 8. Meshing and limits

Each point is meshed as version 11 meshes a run: replay, PLC, meshing, with the point's own mesh key. A
point whose geometry does not change (a `material` or `condition` parameter) has the same mesh key as
the others; the server may mesh it once and reuse the mesh, and each point still reports its mesh key.

**Before meshing.** The expected tetrahedron count of version 6 section 8 is 2.5 to 4.6 times smaller
than the count meshing gives on the registered cases. Version 12 keeps that estimate for
`CAD_MESH_LIMIT` (`reason` `elements` or `time`, versions 6 and 9) and adds a **calibrated estimate**: the
expected tetrahedra times a factor that track C fits on the registered corpus (the largest ratio of
meshed to expected count, stated in section 15), the nodes from it, and the expected peak memory of the
solve from a model of the study kind that C fits the same way. A run whose calibrated memory exceeds the
server's memory limit for one run is refused before meshing with `CAD_MESH_LIMIT` `reason` `memory`,
`params` `{"reason", "estimate", "limit"}` in MB. The estimate route

- `POST /api/model3d/cad/estimate` with `{doc, study, h_mm, curve_tolerance_mm}` answers, before any
  meshing, `{tetrahedra, nodes, memory_mb, time_s, limits: {tetrahedra, memory_mb, time_s}}` (calibrated
  values; for a sweep one entry per point in `points`), or the refusal the run would give before meshing.
  Studio shows it before a run is started.

**After meshing, before solving.** The exact check uses the mesh: with its nodes and tetrahedra, the
memory model gives the solve's peak memory, and a run above the limit is refused with
`CAD_RESULT_LIMIT` `reason` `memory`, `params` `{"reason", "values", "limit"}` (`values` the model's
megabytes), where version 10 section 10 refuses a transient run's history (`reason` `solve` or `record`).

**Supported range.** One page, `cad_support.md` (EN and KO), lists what versions 4 to 12 build and solve:
the features and their limits, the condition and study kinds, the size, memory and time limits with
their defaults, and what is known not to work (for example a sweep whose value breaks a sketch). Track C
writes it with B; the readers' and runs' limits link there.

## 9. Runs

**A sweep run** is a job of version 10 section 10, started with the sweep's ID as `study`. Before the
first point, the document checks and the sweep's own checks run; a refusal there refuses the run as
before. Then each point runs in the order of `values`: the point's document, the base study's checks of
versions 10 and 11 section 9 in their order, meshing, the size checks of section 8, the solve, and the
point's summary. **A refusal of one point does not stop the sweep**: the point is recorded with its
code, path and params, and the next point runs. The sweep's record is saved when the last point ends,
even when every point was refused.

**Progress.** `GET /api/model3d/cad/runs/<run>` adds `point` (the index of the running point) and
`points` to version 10's fields; `phase`, `interval` and `estimate_s` are those of the running point.
Studio shows it as "point k of n" with the phase.

**Time and cancelling.** Each point has the time limit of a study run (default 900 s); a point that
exceeds it is recorded with `CAD_RUN_TIMEOUT` and the next point runs. Cancelling acts on the whole sweep
(there is no cancelling of one point): it ends the running point and saves no record
(`CAD_RUN_CANCELLED`), as version 10 does. Whether a sweep has a limit of its own (for example 3600 s)
is section 14, Q1.

**Comparing two runs.** `compareCadRecords(a, b, {fields})` compares two records of the same study: the
current run and an earlier one, with the same result type and the same study kind (a sweep record with a
sweep record of the same parameter):

- the summaries (section 10): for every name in either, `{name, a, b, difference}` with `difference`
  `b − a` when both have it and `null` otherwise;
- with `fields` true, the differences of the field arrays when both records keep their maps, have the
  same `mesh_key` and the same numbers of nodes and tetrahedra: per array `b − a`, nodal or per
  tetrahedron as the record holds it. The counts are checked as well because whether the mesh key
  depends on the processor is still open (version 11 section 14).

Records of different kinds are refused with `CAD_COMPARE` and `params.reason` `kind`; fields of records
with different meshes with `reason` `mesh` (Studio then shows the summary table only), and of a record
without maps with `reason` `maps`. Two points of one sweep compare by their summaries (a sweep record
keeps no fields).

## 10. Results

**The summary** of a record is a flat list of `[name, value]` pairs, value a number, in the order below,
that every result kind gives and that sweeps, comparisons, plots and CSV share; Studio offers these
names, and no others, as plot axes. `cadRecordSummary(record)` gives it. Names join their parts with `/`;
IDs are the document's; the last part carries the unit as the record's keys do (`_k`, `_w`, `_a`, `_v`,
`_n`, `_mm`, `_pa`, `_j`, `_ohm`).

| Record | Names, in this order |
|---|---|
| `cad-steady-heat-v3`, the heat part of every other kind | `maximum_k`, `minimum_k` (over all bodies); `conditions_w/<condition>` per thermal condition; `interfaces_w/<tag>` per contact pair; `bodies/<body>/minimum_k` and `/maximum_k` per body; `balance_w`. A transient solve gives the values at the last time (the last interval for rates) |
| `cad-electric-v1`, the electric part of `cad-joule-v1` | `resistance_ohm` when the study has exactly two potentials of different volts (`ΔV` over the current through the first); `power_w`; `conditions_a/<condition>` per potential condition; `interfaces_a/<tag>`; `bodies/<body>/minimum_v` and `/maximum_v` per conducting body |
| `cad-structural-v1` | `max_displacement_mm`, `max_von_mises_pa` (over all bodies); `reactions_n/<support>/x`, `/y`, `/z` and `/magnitude`; `loads_n/<load>/x`, `/y`, `/z`; `overlaps_mm/<tag>`; `bodies/<body>/max_displacement_mm`, `/max_von_mises_pa`, `/min_principal_pa`, `/max_principal_pa`; `load_work_j`. For `thermo_structural` the heat part comes first, and the electric part before it for a Joule heat study |

**Record `cad-sweep-v1`.** `{"result", "run", "document", "study", "settings", "versions", "values"}`:
`study` the sweep's ID, `settings` the run's (`h_mm`, `curve_tolerance_mm`), `versions` those of the
base study's records. `values` holds `{"parameter", "points"}`: `parameter` as the sweep writes it, and
`points` one entry per value, in the order of `values`:

- `{"value", "status": "done", "mesh_key", "mesh": {"nodes", "tetrahedra"}, "summary"}`, `summary` the
  point record's summary as `[name, value]` pairs;
- `{"value", "status": "refused", "code", "path", "params"}` (`path` and `params` as the refusal gives
  them, `null` when it has none).

A sweep record keeps no field or surface. Studio runs a point again as an ordinary run of the base
study on that point's document to see its fields; the mesh key tells whether the mesh is the same.

**Measured cost.** Every run record (of versions 6 to 12) may carry `measured`: `{"elapsed_s", "phases", "max_rss_mb"}`, `phases` the seconds of each phase the run went through (`mesh`, `electric`,
`heat`, `structure`), `max_rss_mb` the solve child's peak resident memory (`ru_maxrss`), or `null` where
the platform does not tell. A sweep record's `measured` adds `points`: one such entry per point.
`measured` is not part of what a record means: readers accept it or its absence, `cadRecordView` and the
comparison ignore it, and two runs of the same document with the same settings on the same environment
give the same record apart from `run` and `measured`; those are the fields a reproduction check leaves
out (records carry no wall-clock time elsewhere).

**Exports.** Studio downloads each export as a file.

- **Document.** As Studio saves it today (the session file or the document JSON).
- **Tables.** Studio writes them from the record alone; the server's `csv` export gives the same bytes.
  `cadSummaryCsv(record)`: the columns `name,value`, one row per summary pair. `cadSweepCsv(record)`: the
  columns `value,status,code` and then every summary name that any point has, in first-seen order, one
  row per point. `cadTimeSeriesCsv(record)` (a transient heat part): the columns `time_s`, then
  `conditions_w/<condition>` (the rate over the interval that ends at the row's time, empty in the first
  row) and `bodies/<body>/minimum_k`, `/maximum_k` and `/stored_j`, one row per time. UTF-8 without a byte
  order mark, comma separated, one header row, `\n` after every row, RFC 4180 quoting, an empty cell for
  a missing value. A number is written as ECMAScript's `Number::toString` writes it: the shortest digits
  that read back to the same double, without a fraction for an integer below 10²¹ (`100`, `0.1`, `1e-7`,
  `1.5e+21`); the server writes the same text.
- **Server exports.** `POST /api/model3d/cad/export` with `{record, format, time_index}` answers the
  file body with a `Content-Disposition` file name `<model name>-<study>.<extension>`; `format` is
  `msh`, `vtu`, `csv` or `bundle`. `msh` and `vtu` need a record with maps (`CAD_EXPORT` `reason` `maps`
  otherwise).
- **Mesh (`msh`).** Gmsh MSH 4.1 ASCII as `meshine.write_msh` writes it, from the record's own field
  (no meshing): coordinates in metres written so that they read back exactly; volume physical groups of
  dimension 3 numbered 1 to n in the order of `field.region_names`, each named by its body ID; surface
  physical groups of dimension 2 numbered 1 to m in the order of `field.boundary_faces`, each named by
  the face reference; tetrahedra and boundary triangles only. Contacts are not written as groups;
  separated pairs keep their two nodes at one point. A name that `meshine.write_msh` refuses (longer than
  128 bytes in UTF-8, or holding a double quote, NUL or a line break) is refused with `CAD_EXPORT`
  `reason` `name` and `params.name`. `gmshio.read_msh` reads the file back to the same nodes,
  tetrahedra, regions and boundary faces.
- **Results (`vtu`).** `simcase.export_cad_record(record, output, *, time_index=-1)`, through the
  optional extra `simcase[export]` (meshio), as `simcase.export` writes VTU (binary, zlib), with the
  FieldData blocks `units` and `conventions` from the quantity registry. Arrays are written from the
  record's 64-bit values unchanged:

  | Record field | VTU array | Kind | Unit |
  |---|---|---|---|
  | `temperature_k` | `temperature` | point | K |
  | `potential_v` | `electric_potential` | point (NaN at nodes of insulating bodies only) | V |
  | `displacement_m` | `displacement` | point, 3 components | m |
  | `current_density_a_m2` | `current_density` | cell, 3 components | A/m² |
  | `von_mises_pa` | `von_mises_stress` | cell | Pa |
  | `principal_stress_pa` | `principal_stress` | cell, 3 components in decreasing order | Pa |
  | `regions` | `tetrahedron_regions` | cell, integer, indexes `field.region_names` | none |

  `principal_stress` is not in the registry yet; track C adds it to physmat (Pa, a vector of three
  principal values in decreasing order) in a commit of its own. A transient record writes, with
  `export_time_series`, one VTU per saved time and a ParaView collection (`.pvd`) whose timesteps are the
  saved times in seconds; the server answers them as one ZIP. Without meshio the export is refused with
  `CAD_EXPORT` `reason` `meshio`.
- **Reproduction bundle (`bundle`).** A ZIP of `manifest.json`, `document.json` and `record.json`: the
  manifest holds `{"format": "openphysics-cad-run", "version": 1, "result", "study", "settings", "mesh_key", "versions", "document_sha256"}`, with `versions` the record's and the worker's build.
  Running the document with the settings on the same environment gives the record again, apart from
  `run` and `measured`.

Readers refuse a field that this section does not list, at every level of a `cad-sweep-v1` record.

## 11. Refusal codes

The version 11 codes apply. New and changed codes:

| Code | Meaning |
|---|---|
| `CAD_COMPARE` | two records that cannot be compared as asked; `params.reason` `kind`, `mesh` or `maps` |
| `CAD_EXPORT` | an export that cannot be written; `params.reason` `meshio` (the optional extra `simcase[export]` is not installed), `maps` (a record without maps) or `name` (with `params.name`, a name the MSH writer refuses) |
| `CAD_MESH_LIMIT` | also with `reason` `memory`, from the calibrated estimate (section 8) |
| `CAD_RESULT_LIMIT` | also with `reason` `memory`, from the mesh (section 8) |
| `CAD_FEATURE_IN_USE` | also for what a sweep names (section 7), with `dimension` for a dimension constraint |

## 12. Compatibility and distribution

- **Reading.** Readers accept versions 1–12. A version 11 file is checked against the version 11
  grammar first, then only its version becomes 12.
- **Saving** writes version 12. Version 10 and 11 records keep their meaning; their readers accept an
  embedded document of version 10 to 12 (11 to 12 for `cad-structural-v1`) and the optional `measured`.
- **Older Studio builds** read at most version 11 and refuse version 12 with `CAD_VERSION_NEWER`.
- **Worker.** Protocol 8 and the PLC are unchanged: a point is an ordinary document.
- **Distribution.** The worker binary is shipped with a notice file listing each bundled Rust crate,
  its version and license, generated from the build's lock file; the installed wheel and binary are
  checked against the reviewed inventory as `tools/check_licenses.py` checks wheels today.

## 13. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | as in version 11 | Version 12 read, validate and save in Studio and the worker; the upgrade; sections 3, 5 and 7; `cadSweepPoint`; the record readers of section 10 (sweep, `measured`); `cadRecordSummary`, `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`, `cadTimeSeriesCsv`; `cadRecordView` for sweeps |
| B — worker | `tools/studio_cad/` outside `document.rs` | No new worker path expected (a point is an ordinary document); the worker's notice file and the installed check of section 12; `cad_support.md` with C |
| C — solve | `cad_study.py`, `cad_runs.py`, the export module | The sweep job (points in order, progress, per-point failure, time limit, cancel, mesh reuse); the point document in Python, equal to `cadSweepPoint`; the calibrated estimate, the memory model and the estimate route; the memory check after meshing; `measured`; the summary and CSV in Python, equal byte for byte to A's; the MSH, VTU and bundle exports and the export route; `principal_stress` in physmat (its own commit); `cad_support.md` with B |
| D — Studio | as in version 11 | The sweep editor (parameter picker, values in the order typed, helpers for even or logarithmic spacing); the estimate before a run; the sweep's progress ("point k of n" and the phase) and per-point refusals; the results table and a plot of any summary name against the value; running one point as a run; the comparison view (field differences on one mesh, else the summary table); the export menu (downloads); the new refusals in English and Korean |
| E — acceptance | the stage 6c corpus | Cases registered before the implementation: the resistance of a bar swept over its length (exact, `R = L/(σA)`), the heat flow through a slab swept over its thickness (`∝ 1/t`), a bar's extension swept over its length (`δ = FL/(EA)`) and over its Young's modulus, a sweep with one refused point, a VTU read back independently and compared with the record bit for bit, a MSH that reads back to the same mesh, a comparison of a model with itself (all differences 0), the limit refusals, and a rerun that gives the same record apart from `run` and `measured` |

## 14. Questions for review and their answers

Requests from the first review (tracks C, D and E), taken into this draft:

- **Parameters (D, E).** A parameter names one numeric field by IDs, not a JSON pointer, so that it
  survives edits that reorder commands. Dimension constraints need their sketch as well as their ID
  (constraint IDs are only unique within a sketch), hence `{kind, sketch, constraint}`. Material
  values, `young_modulus` among them, can be swept (E).
- **Values (D).** Kept in the order typed and run in that order; distinct, 2 to 16, not sorted.
- **Summary (D, E).** A fixed list of names per result kind, with whole-model values first
  (`maximum_k`, `resistance_ohm`, `max_displacement_mm`, `max_von_mises_pa`) and reaction magnitudes;
  Studio plots only these names.
- **Exports (C, D, E).** Studio writes the document and the tables from the record; the server writes
  MSH, VTU, CSV and the bundle from a record that Studio sends (a run's record may come from a saved
  session, so the route takes the record rather than a run ID). The number format of the tables, the VTU
  array names, kinds and units, the MSH group numbers and names, and the fields a reproduction check
  leaves out are fixed in section 10.
- **MSH (C, coordinator).** `meshine.write_msh` as it is, from the record's field; contacts are not
  written; a name it refuses is `CAD_EXPORT` `reason` `name`. Whether every CAD face reference passes its
  name check (`/` is allowed) is tested by C first.
- **Principal stress (C).** A new registry quantity `principal_stress` in physmat, rather than three
  scalar arrays borrowing the unit of `stress`.
- **Limits (C).** The pre-mesh estimate is calibrated on the corpus and refuses only from it; the exact
  memory check comes after meshing (`CAD_RESULT_LIMIT` `reason` `memory`).
- **Comparison (C, D).** Field differences need the same mesh key and the same node and tetrahedron
  counts; otherwise Studio shows the summary differences.

Open questions:

- **Q1 (C, D) A sweep's own time limit.** Each point has 900 s and cancelling discards the whole sweep.
  Should a whole sweep also have a limit (C suggests 3600 s), and should cancelling keep the finished
  points (a record with the rest marked `cancelled`) instead of saving nothing?
- **Q2 (C) Memory model and limit.** Which model of the solve's peak memory per study kind, and which
  default limit for one run? C fits both on the corpus and states them in section 15.
- **Q3 (D, E) Parameter kinds left out.** Body settings (`heat_source_density`, `mesh_size`) and study
  fields (`reference_kelvin`, a transient study's end time) cannot be swept in this draft. Should any
  come in?
- **Q4 (B) Worker.** Is replaying each point's document enough, or does the worker need a faster path
  when only a dimension changes?
- **Q5 (E) Summary names.** Enough for the registered cases?
- **Q6 (all) Open items carried over.** The rounding floor of version 11 section 14, the mesh key's
  dependence on the processor, and the stage 6a questions stay open and are not decided here.

## 15. Implementation notes

Added by the tracks as they land, in the order A, B, C, D.
