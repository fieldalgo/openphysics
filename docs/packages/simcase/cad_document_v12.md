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
- `values` holds 2 to 16 numbers in increasing order, each different. Each is checked by the range of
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
the others, and the server may mesh it once.

**Estimates before meshing.** Version 6 and 9 refuse a run before meshing with `CAD_MESH_LIMIT`
`reason` `elements` or `time`. Version 12 adds `reason` `memory`: the expected peak memory of the
solve, from the expected tetrahedra and the study kind (a model track C fits and states in section 15),
above the server's memory limit for one run. `params` are `{"reason", "estimate", "limit"}` in MB. The
estimate route

- `POST /api/model3d/cad/estimate` with `{doc, study, h_mm, curve_tolerance_mm}` answers
  `{tetrahedra, nodes, memory_mb, time_s, limits: {tetrahedra, memory_mb, time_s}}` before any meshing,
  or the refusal the run would give before meshing. For a sweep it answers per point.

**Supported range.** One page, `cad_support.md` (EN and KO), lists what versions 4 to 12 build and solve:
the features and their limits, the condition and study kinds, the size and time limits with their
defaults, and what is known not to work (for example a sweep whose value breaks a sketch). Track C writes
it with B; the readers' and runs' limits link there.

## 9. Runs

**A sweep run** is a job of version 10 section 10, started with the sweep's ID as `study`. Before the
first point, the document checks and the sweep's own checks run; a refusal there refuses the run as
before. Then each point runs in order of its value: the point's document, the base study's checks of
versions 10 and 11 section 9 in their order, meshing, the solve, and the point's summary. **A refusal
of one point does not stop the sweep**: the point is recorded with its code, path and params, and the
next point runs. The sweep's record is saved when the last point ends, even when every point was
refused.

**Progress.** `GET /api/model3d/cad/runs/<run>` adds `point` (the index of the running point) and
`points` to version 10's fields; `phase`, `interval` and `estimate_s` are those of the running point.

**Time and cancelling.** Each point has the time limit of a study run (default 900 s); a point that
exceeds it is recorded with `CAD_RUN_TIMEOUT` and the next point runs. The whole sweep has no separate
limit beyond `points × 900 s`. Cancelling ends the running point and saves no record
(`CAD_RUN_CANCELLED`), as version 10 does (section 14, Q1).

**Comparing two runs.** `compareCadRecords(a, b)` compares two records of the same study (the same
result type and the same study kind; a sweep record with a sweep record of the same parameter):

- the summaries (section 10): for every name in either, `{name, a, b, difference}` with `difference`
  `b − a` when both have it and `null` otherwise;
- with `fields: true`, the differences of the field arrays when both records keep their maps and have
  the same `mesh_key` (the same nodes and tetrahedra): per array `b − a`, nodal or per tetrahedron as
  the record holds it.

Records of different kinds are refused with `CAD_COMPARE` and `params.reason` `kind`; fields of records
with different mesh keys with `reason` `mesh`, and of a record without maps with `reason` `maps`. Two
points of one sweep compare by their summaries (a sweep record keeps no fields).

## 10. Results

**The summary** of a record is a flat list of `[name, value]` pairs, value a number, in the order below,
that every result kind gives and that sweeps, comparisons and CSV share. `cadRecordSummary(record)`
gives it. Names join their parts with `/`; IDs are the document's.

| Record | Names, in this order |
|---|---|
| `cad-steady-heat-v3`, the heat part of every other kind | `conditions_w/<condition>` per thermal condition, `interfaces_w/<tag>` per contact pair, `bodies/<body>/minimum_k` and `/maximum_k` per body, `balance_w`; for a transient solve the values at the last time (the last interval for rates) |
| `cad-electric-v1`, the electric part of `cad-joule-v1` | `conditions_a/<condition>` per potential condition, `interfaces_a/<tag>`, `bodies/<body>/minimum_v` and `/maximum_v` per conducting body, `power_w`, and `resistance_ohm` when the study has exactly two potentials of different volts (`ΔV` over the current through the first) |
| `cad-structural-v1` | `reactions_n/<support>/x`, `/y`, `/z`, `loads_n/<load>/x`, `/y`, `/z`, `overlaps_mm/<tag>`, `bodies/<body>/max_displacement_mm`, `/max_von_mises_pa`, `/min_principal_pa`, `/max_principal_pa`, `load_work_j`; the heat part first for `thermo_structural`, and the electric part before it for a Joule heat study |

**Record `cad-sweep-v1`.** `{"result", "run", "document", "study", "settings", "versions", "values"}`:
`study` the sweep's ID, `settings` the run's (`h_mm`, `curve_tolerance_mm`), `versions` those of the
base study's records. `values` holds `{"parameter", "points"}`: `parameter` as the sweep writes it, and
`points` one entry per value, in order:

- `{"value", "status": "done", "mesh_key", "mesh": {"nodes", "tetrahedra"}, "summary"}`, `summary` the
  point record's summary as `[name, value]` pairs;
- `{"value", "status": "refused", "code", "path", "params"}` (`path` and `params` as the refusal gives
  them, `null` when it has none).

A sweep record keeps no field or surface. Studio runs a point again as an ordinary run of the base
study on that point's document to see its fields; the mesh key tells whether the mesh is the same.

**Measured cost.** Every run record (of versions 6 to 12) may carry `measured`: `{"elapsed_s", "phases": {<phase>: seconds}, "max_rss_mb"}`, `max_rss_mb` the solve child's peak resident memory, or
`null` where the platform does not tell. A sweep record's `measured` adds `points`: one such entry per
point. `measured` is not part of what a record means: readers accept it or its absence, `cadRecordView`
and the comparison ignore it, and two runs of the same document on the same environment give the same
record apart from `run` and `measured` (section 14, Q2).

**Exports.**

- **Document.** As Studio saves it today (the session file or the document JSON).
- **Mesh.** `POST /api/model3d/cad/export/msh` with `{doc, h_mm, curve_tolerance_mm}` answers the mesh
  of a run as Gmsh MSH 4.1 ASCII (`meshine.write_msh`), coordinates in metres, one volume physical group
  per body named by its body ID and one surface physical group per exposed face reference, named by the
  reference; `gmshio.read_msh` reads it back to the same nodes, tetrahedra, regions and boundary faces.
- **Results.** `simcase.export_cad_record(record, output, *, time_index=-1)` writes the fields of a
  record with maps as VTU, through the optional extra `simcase[export]` (meshio), with the units and sign
  conventions in a FieldData block as `simcase.export` writes them. Point data: the temperature,
  potential and displacement; cell data: the current density, the von Mises and principal stresses and
  the body of each tetrahedron; names from the quantity registry (track C lists them in section 15). A
  transient record writes one VTU per saved time and a ParaView collection with `export_time_series`.
  Without meshio the route answers `CAD_EXPORT_UNAVAILABLE`.
- **Tables.** `cadSummaryCsv(record)` gives a record's summary as CSV with the columns `name,value`;
  `cadSweepCsv(record)` a sweep's points with the columns `value,status,code` and then every summary
  name that any point has, in first-seen order. UTF-8 without a byte order mark, comma separated, one
  header row, `\n` line ends, RFC 4180 quoting, numbers in the shortest form that reads back to the same
  double, an empty cell for a missing value.
- **Reproduction bundle.** A ZIP of `manifest.json`, `document.json` and `record.json`: the manifest
  holds `{"format": "openphysics-cad-run", "version": 1, "result", "study", "settings", "mesh_key", "versions", "document_sha256"}`, with `versions` the record's and the worker's build. Running the
  document with the settings on the same environment gives the record again (apart from `run` and
  `measured`).

Readers refuse a field that this section does not list, at every level of a `cad-sweep-v1` record.

## 11. Refusal codes

The version 11 codes apply. New codes:

| Code | Meaning |
|---|---|
| `CAD_COMPARE` | two records that cannot be compared as asked; `params.reason` `kind`, `mesh` or `maps` |
| `CAD_EXPORT_UNAVAILABLE` | a result export needs the optional extra `simcase[export]` (meshio), which is not installed |
| `CAD_MESH_LIMIT` | also with `reason` `memory` (section 8) |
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
| A — schema and editing | as in version 11 | Version 12 read, validate and save in Studio and the worker; the upgrade; sections 3, 5 and 7; `cadSweepPoint`; the record readers of section 10 (sweep, `measured`); `cadRecordSummary`, `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`; `cadRecordView` for sweeps |
| B — worker | `tools/studio_cad/` outside `document.rs` | No new worker path expected (a point is an ordinary document); the worker's notice file and the installed check of section 12 |
| C — solve | `cad_study.py`, `cad_runs.py`, the export module | The sweep job (points, progress, per-point failure, time limit, cancel); the point document in Python, equal to `cadSweepPoint`; the memory estimate and the estimate route; `measured`; the MSH and VTU exports and the bundle; `cad_support.md` with B |
| D — Studio | as in version 11 | The sweep editor (parameter picker, values, helpers for even or logarithmic spacing); the sweep's progress and per-point refusals; the results table and a plot of any summary name against the value; running one point as a run; the comparison view; the export menu; the new refusals in English and Korean |
| E — acceptance | the stage 6c corpus | Cases registered before the implementation: the resistance of a bar swept over its length (exact, `R = L/(σA)`), the heat flow through a slab swept over its thickness (`∝ 1/t`), a bar's extension swept over its length (`δ = FL/(EA)`), a sweep with one refused point, a VTU read back independently and compared with the record bit for bit, a MSH that reads back to the same mesh, a comparison of a model with itself (all differences 0), the limit refusals, and a rerun that gives the same record |

## 14. Questions for review

- **Q1 (C, D) Time limit and cancelling of a sweep.** The draft gives each point the 900 s limit (a
  timeout is a refused point) and lets cancelling discard the whole sweep, as version 10 discards a run.
  Should cancelling keep the finished points instead (a record with the rest marked `cancelled`), and
  should a whole sweep have its own limit?
- **Q2 (C, E) Measured cost and identical reruns.** The draft keeps time and memory in `measured`,
  outside what a record means, so that a rerun gives the same record. Is a separate field right, or
  should the measurements live only in the run's status?
- **Q3 (C, D) Where comparison and tables live.** The draft puts the summary, comparison and CSV in
  Studio's record module (pure functions over records Studio already holds, track A) and the MSH, VTU
  and bundle on the server (track C). Should C own all of them instead, on the server?
- **Q4 (B, C) MSH coordinates and names.** Metres, body IDs for volumes and face references (which
  contain `/`) for surfaces: do the names pass `meshine`'s name check and a Gmsh round trip, and should
  contacts be written as interface groups `~a|b`?
- **Q5 (C) VTU names.** Which registry names for the CAD fields, and does a transient structural or
  Joule record need anything beyond `export_time_series`?
- **Q6 (C) Memory model.** Which estimate of peak memory per kind (from tetrahedra and nodes), and which
  default limit? Is a node estimate needed beside the tetrahedron estimate?
- **Q7 (E, D) Parameter kinds.** Dimensions, feature fields, material properties and condition values:
  all four, or fewer in this version? Body settings (`heat_source_density`, `mesh_size`) and study
  fields (`reference_kelvin`, a transient study's end time) are left out; should any come in?
- **Q8 (D) Values.** Stored as 2 to 16 increasing values; even and logarithmic spacing are Studio
  helpers that write values, not stored rules. Enough?
- **Q9 (C) One mesh for physical parameters.** May the server mesh once for a `material` or `condition`
  sweep, and must it then still report each point's mesh key?
- **Q10 (B) Worker.** Is there any reason the worker needs a path of its own for points (for example to
  replay faster when only a dimension changes), or is replaying each point's document enough?
- **Q11 (E) Summary names.** Enough for the registered cases (`resistance_ohm` for the bar, the
  condition heat rates for the slab, `max_displacement_mm` for the bar in tension)?
- **Q12 (all) Open items carried over.** The rounding floor of version 11 section 14, the mesh key's
  dependence on the processor, and the stage 6a questions stay open and are not decided here.

## 15. Implementation notes

Added by the tracks as they land, in the order A, B, C, D.
