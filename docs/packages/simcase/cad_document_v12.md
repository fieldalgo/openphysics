# CAD document version 12: parameter sweeps, comparison and export

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v12.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 11](cad_document_v11.md) · [Version 10](cad_document_v10.md) · [Version 13](cad_document_v13.md)

**Status: contract, implemented.** This page is the contract for the third part of the sixth stage of
Studio CAD (6c): running one study over several values of one parameter of the model, comparing two
runs, exporting the mesh and the results, size limits known before a run, and the notices and checks of
what is distributed. Studio and the CAD worker read and validate version 12 and upgrade it to the
current version. All 29 cases registered for it in the [sweep acceptance corpus](cad_sweep_acceptance.md)
are wired and run. A later change may amend this page. The amending change must edit this page, its Korean counterpart
and the affected tests together.

Version 12 extends [version 11](cad_document_v11.md). Where this page does not restate a rule, the
version 11 section applies unchanged, and through it versions 10 to 4. Version 12 adds:

- one study kind, `sweep`: a study of the document (or the steady heat run) run once per value of one
  **parameter**: a sketch dimension, a numeric field of a feature, a material property, a condition
  value or a body's heat source density, with 2 to 16 values;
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
  | `condition` | `condition`, `key` | a value field of the condition's kind (a `displacement` component only if the condition has it); not a `mesh_size` condition, whose size changes the mesh key |
  | `body` | `body`, `key` | `heat_source_density` of the body's entry (version 6 section 4; an entry without it takes the value) |

  A name that is not in the document is `CAD_ID_UNKNOWN` at `/studies/<i>/parameter/<key>`; a key the
  target does not take is `CAD_SCHEMA` there.
- `values` holds 2 to 16 numbers in increasing order, each different; the points run in that order (Studio
  sorts what is typed and says so, and refuses a repeated value). A list that is not an array or holds
  fewer than 2 or more than 16 values is `CAD_SCHEMA` at `/studies/<i>/values`; a value that is not a
  number, or not greater than the one before it (a repeat included), is `CAD_SCHEMA` at
  `/studies/<i>/values/<k>`. Each is checked by the range of the field it is written to (`CAD_RANGE`, or
  the field's own code, at `/studies/<i>/values/<k>`, with the field's message); a `count` value must be
  a whole number (`CAD_SCHEMA` there). Whether a value gives a valid model (a sketch that solves, a
  pattern within its limit, faces that resolve) is decided when the point runs, not by the reader.
- A sweep counts toward the 16 studies of a document.

**A point** is the document with one value written to the parameter's field, every other key
unchanged (the sweep entry included). A value written where the field was absent (a material property, a
body entry's `heat_source_density`) takes its place in the writers' key order (a material's properties as
version 11 section 4 orders them; a body entry `body`, `material`, `heat_source_density`, `mesh_size`).
`cadSweepPoint(doc, sweep, k)` gives point `k`; the server writes the same document, and both are tested
against the same registered fixtures (section 13).

## 6. Conditions

Version 11 section 6 applies unchanged.

## 7. Editing operations and undo

Version 11 section 7 applies. `addStudy` and `editStudy` take the kind `sweep` and its keys; a kind
change drops what the new kind does not take. An operation that would delete what a sweep names — its
study, the feature, sketch or dimension constraint of its parameter, the material, the condition or the
body entry — is refused with `CAD_FEATURE_IN_USE` at that item's path, with `params` naming the item as
version 11 does (`{study, dependents}`, `{feature, dependents}`, `{material, dependents}`,
`{condition, dependents}`, `{body, dependents}`, or `{dimension, dependents}` with `dimension` `<sketch>/<constraint>`), `dependents` the
sweeps in document order. Removing the faces of a condition keeps it while a sweep names it, even with
no faces. A unit change scales the sweep values of section 3.

## 8. Meshing and limits

Each point is meshed as version 11 meshes a run: replay, PLC, meshing, with the point's own mesh key,
which the server computes before meshing. A point whose geometry does not change (a `material`,
`condition` or `body` parameter) has the same mesh key as
the others; the server may mesh it once and reuse the mesh, and each point still reports its mesh key.

**Before meshing.** The expected tetrahedron count of version 6 section 8 is not the count meshing
gives: on the 15 calibration meshes of section 15 meshing gave 0.789 to 1.854 times it, and over the whole
registered corpus 0.55 to 2.24 times ([stage 7c section 3.1](cad_stage7c.md#31-a-boundary-term-in-the-expected-tetrahedra)). Since stage 7c it adds
a surface grading term, `K × G` ([stage 7c section 3.1](cad_stage7c.md#31-a-boundary-term-in-the-expected-tetrahedra)). Version 12 keeps that estimate for
`CAD_MESH_LIMIT` (`reason` `elements` or `time`, versions 6 and 9) and adds a **calibrated estimate**: the
expected tetrahedra times a factor that the solve part fits on the registered corpus (the largest ratio of
meshed to expected count, stated in section 15), the nodes from it, and the expected peak memory of the
solve from a model of the study kind fitted the same way. A run whose calibrated memory exceeds the
server's memory limit for one run is refused before meshing with `CAD_MESH_LIMIT` `reason` `memory`,
`params` `{"reason", "estimate", "limit"}` in MB. The checks before meshing come in the order
`time`, `elements`, `memory`. `time` is version 9 section 7's bound on F (`estimate` F, `limit` 400): the
worker counts F while it replays the document for `--plc`, just before it applies each hole, pattern and
mirror, and refuses as soon as F exceeds 400, before that Boolean operation; so it comes before
`elements` (the estimate against the element limit, 600 000 tetrahedra), which needs the replayed PLC.
This refusal implements version 9's decision; it was missing before stage 6c. Version 12 sets its
`params` as counts, not in seconds as version 9 section 6 said: `estimate` is F (the curved faces times
their applications, as the worker counted them in the replay) and `limit` is 400. A time in seconds
differs between machines, version 9's own time model gives 19.2 s at F = 400 (1.6 + 0.02·F + 6e-5·F²),
under the worker's 20 s, and no implementation sent seconds.
A refusal's `estimate` before meshing is the value the estimate route gives for the same document and
settings: for `memory` the MB rounded up to a whole number, for `elements` the whole count of
tetrahedra. The limits are whole numbers, so comparing the value before or after rounding gives the
same verdict.

The memory limit is 8192 MB by default (since [version 16 section 31](cad_document_v16.md#31-a-solves-memory-limit), three quarters of the computer's memory,
and 8192 MB only where that cannot be read; the figures below are for 8192 MB); a server may set another with the environment variable
`OPENPHYSICS_CAD_MEMORY_LIMIT_MB` (the default and its measurement stay as section 15 states them). The
variable takes a positive whole number of MB (`4096` or `4096.0`); any other value (such as `115.5`, `0`
or a negative number) raises a `ValueError` when the server reads it, because the rounding rule above
needs a whole-number limit.
Within the element limit only structural runs can reach 8192 MB: refused before meshing above about
477 000 expected tetrahedra (1.86 × 477 470 × 9.061 / 1000 + 145 = 8192), and after meshing above about
888 100 tetrahedra. (Since version 16 section 21.2 a first-order structure solved once on one mesh is taken at 1.2
times the count, not 1.86: before meshing it is refused above about 740 000, just under the element limit of 750 000 that version 16 section 24 gives a run with a structure.) Heat and electric runs stay below 3 770 MB at the element limit. A transient heat run's history is bounded by version 10 section 10
(at most 2·10⁷ values, about 160 MB), so it is not refused for memory in practice. The estimate route

- `POST /api/model3d/cad/estimate` with `{doc, study, h_mm, curve_tolerance_mm}` answers, before any
  meshing, `{ok, tetrahedra, nodes, memory_mb, time_s, limits: {tetrahedra, memory_mb, time_s}}`
  (calibrated values: tetrahedra, nodes and MB rounded up to whole numbers, `time_s` rounded up to 0.1 s;
  `limits` 600 000 tetrahedra, the memory limit and the study time limit of 900 s), or the refusal the
  run would give before meshing. For a sweep it answers `{ok, points, time_s, limits}`, `points` one entry
  per point, either that shape or the point's refusal, and `time_s` the sum over the points that are not
  refused; a sweep that is itself invalid (a refusal whose path is under `/studies/<sweep>`) is answered
  with that one refusal, not point by point. Studio shows it before a run is started. The memory and
  time models are stated in section 15. The memory model is
  `memory_mb = a + b × tetrahedra` per study kind, and the nodes are estimated from the tetrahedra; the
  solve part fits the coefficients on the registered corpus by the peak memory of each run and states them, with
  the commit they were measured at, in section 15.

**After meshing, before solving.** The exact check uses the mesh: with its nodes and tetrahedra, the
memory model gives the solve's peak memory, and a run above the limit is refused with
`CAD_RESULT_LIMIT` `reason` `memory`, `params` `{"reason", "values", "limit"}` (`values` the model's
megabytes, `limit` the limit in MB), where version 10 section 10 refuses a transient run's history
(`reason` `solve` or `record`). The code tells the stage: `CAD_MESH_LIMIT` before meshing,
`CAD_RESULT_LIMIT` after.

**Supported range.** One page, `cad_support.md` (EN and KO), lists what versions 4 to 12 build and solve:
the features and their limits, the condition and study kinds, the size, memory and time limits with
their defaults, and what is known not to work (for example a sweep whose value breaks a sketch). The solve part
writes it with the worker part; the readers' and runs' limits link there.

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
exceeds it is recorded with `CAD_RUN_TIMEOUT` and the next point runs. A whole sweep has no limit of its
own beyond `points × 900 s`. Cancelling acts on the whole sweep (there is no cancelling of one point): it
ends the running point and discards it, and records that point and every later one as
`{"value", "status": "cancelled"}`. A finished point is one whose status is `done` or `refused` (a
timeout with `CAD_RUN_TIMEOUT` included). The record keeps the finished points and is saved, even when
every finished point was refused; when no point had finished, no record is saved and the run answers `CAD_RUN_CANCELLED`, as version 10 does.

**Running one point.** `POST /api/model3d/cad/runs` takes a point's document as it takes any document:
`{doc: cadSweepPoint(doc, sweep, k), study}`, `study` the sweep's study, runs that point as an ordinary run with
its fields.

**Comparing two runs.** `compareCadRecords(a, b, {fields})` compares two records of the same study: the
current run and an earlier one, with the same result type and the same study kind (a sweep record with a
sweep record of the same parameter):

- the summaries (section 10): for every name in either, `{name, a, b, difference}` with `difference`
  `b − a` when both have it and `null` otherwise;
- with `fields` true, the differences of the field arrays when both records keep their maps, have the
  same `mesh_key` and the same mesh (equal `field.nodes_m` and `field.tetrahedra`): per array `b − a`,
  nodal or per tetrahedron as the record holds it. The mesh key identifies a mesh only within one run
  environment (the same processor family included): with the same kernel, PLC, settings and mesh key a
  different CPU generation can give a different mesh (measured: TE4 at h 0.5 on Intel models 173 and 207
  gave 112 414 and 112 363 tetrahedra, values within 4.9e-5 relative; where the two diverge is not yet
  found), so the mesh itself is compared as well. A deterministic numerical path is an open item
  (section 14). With the same mesh, the surfaces
  have the same vertices in the same order, so Studio can take surface differences as well.

Records of different kinds are refused with `CAD_COMPARE` and `params.reason` `kind`; fields of records
with different meshes with `reason` `mesh` (Studio then shows the summary table only), and of a record
without maps with `reason` `maps`. Two points of one sweep compare by their summaries (a sweep record
keeps no fields).

## 10. Results

**The summary** of a record is a flat list of `[name, value]` pairs, value a number, in the order below,
that every result kind gives and that sweeps, comparisons, plots and CSV share; Studio offers these
names, and no others, as plot axes. `cadRecordSummary(record)` gives it, and `cadSummaryUnit(name)` the
unit of a name. Names join their parts with `/`; IDs are the document's. The unit is that of the name's
**quantity part**: the third part of `bodies/<body>/<quantity>`, the first part otherwise
(`conditions_w/<condition>` is in W, `reactions_n/<support>/x` in N):

| Quantity part ends in | `_k` | `_w` | `_a` | `_v` | `_n` | `_mm` | `_pa` | `_j` | `_ohm` | `/x`, `/y`, `/z`, `/magnitude` |
|---|---|---|---|---|---|---|---|---|---|---|
| Unit | K | W | A | V | N | mm | Pa | J | Ω | the quantity part's |

| Record | Names, in this order |
|---|---|
| `cad-steady-heat-v3`, the heat part of every other kind | `maximum_k`, `minimum_k` (over all bodies); `conditions_w/<condition>` per thermal condition; `interfaces_w/<tag>` per contact pair; `bodies/<body>/minimum_k` and `/maximum_k` per body; `balance_w`. A transient solve gives the values at the last time (the last interval for rates) |
| `cad-electric-v1`, the electric part of `cad-joule-v1` | `resistance_ohm` when the study has exactly two potential conditions with different volts; `power_w`; `conditions_a/<condition>` per potential condition; `interfaces_a/<tag>`; `bodies/<body>/minimum_v` and `/maximum_v` per conducting body |
| `cad-structural-v1` | `max_displacement_mm`, `max_von_mises_pa` (over all bodies); `reactions_n/<support>/x`, `/y`, `/z` and `/magnitude`; `loads_n/<load>/x`, `/y`, `/z`; `overlaps_mm/<tag>`; `bodies/<body>/max_displacement_mm`, `/max_von_mises_pa`, `/min_principal_pa`, `/max_principal_pa`; `load_work_j`. For `thermo_structural` the heat part comes first, and the electric part before it for a Joule heat study |

`resistance_ohm` is `(v₁ − v₂) / a₁`, with condition 1 the first of the two potentials in document order,
v their volts and `a₁` its current `a` (version 10 section 10: the current entering the solid through
that electrode); it is positive, since the current enters at the higher potential.

**Rules that make the summary the same in Studio and on the server:**

- Order: conditions in the order of the document's `conditions` (of the kinds the part names); bodies and
  contact tags in the order of the record's keys (the bodies in the order of their `new` features, as the
  record writes them). A `cad-joule-v1` record gives its electric part, then its heat part; a
  `thermo_structural` record its electric part (for a Joule heat study), then its heat part, then the
  structure. `load_time_s` is not a summary name.
- A transient part gives the last entry of each list: the last time for temperatures, the last interval
  for rates (`conditions_w`, and `interfaces_w` from each contact's `w` list).
- Only conducting bodies appear in an electric part; an insulating body has no `minimum_v` or
  `maximum_v`.
- A whole-model value is the largest (or smallest) of the bodies' values, with no other arithmetic. A
  `magnitude` is `sqrt(x*x + y*y + z*z)` evaluated in that order in double precision (`Math.sqrt`,
  `math.sqrt`; not `hypot`, whose last bit may differ).
- A summary holds no NaN or infinity (a potential's NaN lives in the field only). `-0` is written `0`.

**Record `cad-sweep-v1`.** `{"result", "run", "document", "study", "settings", "versions", "values"}`:
`study` the sweep's ID, `settings` the run's (`h_mm`, `curve_tolerance_mm`), `versions` those of the
base study's records. `values` holds `{"parameter", "points"}`: `parameter` as the sweep writes it, and
`points` one entry per value, in the order of `values`:

- `{"value", "status": "done", "mesh_key", "mesh": {"nodes", "tetrahedra"}, "summary"}`, `summary` the
  point record's summary as `[name, value]` pairs;
- `{"value", "status": "refused", "code", "path", "params"}` (`path` and `params` as the refusal gives
  them, `null` when it has none);
- `{"value", "status": "cancelled"}` for the point that was running when the sweep was cancelled and
  every point after it.

A sweep record keeps no field or surface. Studio runs a point again as an ordinary run (section 9) to see
its fields; the mesh key tells whether the mesh is the same.

**Measured cost.** Every run record (of versions 6 to 12) may carry `measured`: `{"elapsed_s", "phases", "max_rss_mb"}`, `phases` the seconds of each phase the run went through (`mesh`, `electric`,
`heat`, `structure`), `max_rss_mb` the solve child process's own peak resident memory, the `VmHWM` of
its `/proc/self/status` read at its end, or `null` on platforms other than Linux. `RUSAGE_SELF` is not
used: Linux carries the old address space's high-water mark across `exec`, so a child started by a large
server reports the server's peak (a child doing nothing reported 312.8 MB under a parent holding 300 MB
and 12.8 MB under a small one, with a `VmHWM` of 11 MB in both). The children's total that the server
could read is not one run's either. A sweep record's `measured` adds `points`: one such entry per point.
`measured` is not part of what a record means: readers accept it or its absence, `cadRecordView` and the
comparison ignore it, Studio only shows it, and two runs of the same document with the same settings on
the same environment (the same installed packages, worker and processor family) give the same record
apart from `run` and `measured`; those are the fields a reproduction check leaves out (records carry no
wall-clock time elsewhere).

**Exports.** Studio downloads each export as a file.

- **Document.** As Studio saves it today (the session file or the document JSON).
- **Tables.** Studio writes them from the record alone; the server's CSV export gives the same bytes.
  `cadSummaryCsv(record)`: the columns `name,value`, one row per summary pair. `cadSweepCsv(record)`: the
  columns `value,status,code` and then every summary name that any point has, in first-seen order, one
  row per point. `cadTimeSeriesCsv(record)` (a transient heat part): the columns `time_s`, then
  `conditions_w/<condition>` (the rate over the interval that ends at the row's time, empty in the first
  row) and `bodies/<body>/minimum_k`, `/maximum_k` and `/stored_j`, one row per time. UTF-8 without a byte
  order mark, comma separated, one header row, `\n` after every row, RFC 4180 quoting, an empty cell for
  a missing value. A number is written as ECMAScript's `Number::toString` writes it: the shortest digits
  that read back to the same double, without a fraction for an integer below 10²¹, with the exponent
  written without leading zeros (`100`, `0.1`, `1e-7`, `1.5e+21`); Python's `repr` differs (`1e-07`,
  `100.0`), so the server converts. Tests compare the text; acceptance cases may compare the numbers read
  back.
- **Server exports.** Each answers the file body with a `Content-Disposition` file name
  `<model name>-<study ID or steady>.<extension>`, characters other than letters, digits, `-`, `_` and `.`
  replaced by `_`:
  - `POST /api/model3d/cad/export/msh` with `{record}` (a record with maps) or `{doc, study, h_mm, curve_tolerance_mm}` (meshed first, as a run meshes);
  - `POST /api/model3d/cad/export/vtu` with `{record, time_index}`;
  - `POST /api/model3d/cad/export/csv` with `{record, table}` (`summary`, `sweep` or `time_series`);
  - `POST /api/model3d/cad/export/bundle` with `{record}`.

  A record without maps is refused for MSH and VTU with `CAD_EXPORT` `reason` `maps`. A refused export
  request is answered as the other CAD routes answer: `{"ok": false, "code", "refused", "path"}`,
  `refused` the English message and `path` at the top level for a field of the request (`CAD_SCHEMA` at
  `/time_index`, or at `/table` for a `table` other than `summary`, `sweep` or `time_series`); the other
  values (`reason`, `name` and the like) are in `params`, which is left out when empty.

  `time_index` is optional. For a record with saved times (transient heat, or Joule with times) it is an
  integer from 0 to the number of saved times minus 1, with no negative index (`-1` is refused), and
  selects the one VTU of that saved time; left out, the answer is one ZIP holding `fields_<k>.vtu`, k
  from 0 without padding (`fields_0.vtu`, `fields_10.vtu`), and `fields.pvd`, whose timesteps are the
  record's saved times in seconds. For a record without saved times it is only `-1`, and left out it is
  `-1`. Any other `time_index` (not an integer, out of range, or other than `-1` for a record without
  saved times) is refused with `CAD_SCHEMA` at `/time_index` (no new reason).

  The request body of every export route is at most 256 MiB; a larger body is answered with HTTP 413,
  checked on `Content-Length` first and again while the body streams in. This is separate from the limit
  on document requests (128 KiB plus 20 MiB). A record above it cannot be exported through the server;
  only the CSV tables, which Studio writes itself, remain.
- **Mesh (MSH).** `write_cad_msh` writes Gmsh MSH 4.1 ASCII through `meshine.write_msh` from the
  record's field: coordinates in metres, each written as Python's `repr` of the double (it reads back to
  the same double); `$PhysicalNames` lists the surface groups of dimension 2 numbered 1 to m in the order
  of `field.boundary_faces`, each named by the face reference, then the volume groups of dimension 3
  numbered 1 to n in the order of `field.region_names`, each named by its body ID; each group has one
  entity whose tag is the group's number; element blocks come surfaces first, then volumes, so the
  tetrahedra come back grouped by body, in body order and within a body in the record's order. Only
  tetrahedra and boundary triangles are written; contacts are not written as groups (their faces are
  inside the mesh and the field lists none), and separated pairs keep their two nodes at one point. A
  name that `meshine.write_msh` refuses (longer than 128 bytes in UTF-8, or holding a double quote, NUL
  or a line break) is refused with `CAD_EXPORT` `reason` `name` and `params.name`. `gmshio.read_msh` reads
  the file back to the same nodes, tetrahedra (up to that grouping), regions and boundary faces.
- **Results (VTU).** `export_cad_record(record, output, *, time_index=None)` in `simcase.export`,
  through the optional extra `simcase[export]` (meshio), always writes to `output` the same bytes as the
  route answers: `None` is the same as leaving `time_index` out of the route, and an integer follows the
  route's range rule. For a transient heat or Joule record with saved times and `time_index=None` it
  writes the ZIP (`fields_<k>.vtu`, one per saved time, and the ParaView collection `fields.pvd` whose
  timesteps are the saved times in seconds; a potential is repeated in every frame). For a transient heat
  or Joule record, `export_cad_time_series(record, output_dir)` writes `<name>_<k>.vtu`, one per saved
  time with k from 0 and no padding, and the ParaView collection `<name>.pvd` into a directory; unpacking
  the ZIP gives byte for byte the files that `export_cad_time_series` writes with its default name
  `fields`. `output` ends in `.zip` for the series and in `.vtu` otherwise, in any letter case (a
  `ValueError` otherwise, as for `write_cad_msh`'s `.msh`: an argument error, not a refusal), and an
  existing `output` raises `FileExistsError`. A `time_index` outside the route's rule (including a
  `bool`, a non-integer such as `1.0` or `"0"`, and a negative index on a record with saved times) raises
  `simcase.export.Refused` (a `ValueError` with `code` and `params`) with `CAD_SCHEMA` and `params`
  `{"path": "/time_index"}`, and nothing is written; the route answers it with `path` at the top level, as
  above. The
  checks come in the order record (a `ValueError` for a record that is not a CAD record or has no field),
  `time_index`, suffix, existing file. A `thermo_structural` record writes one
  VTU (its load temperature). Encoding: VTK XML UnstructuredGrid as meshio 5 writes it with `binary=True` and
  `compression="zlib"`: data inline, base64, a `UInt32` header, `LittleEndian` (meshio 5 writes no `header_type` attribute, so readers take VTK's
  default `UInt32`). Arrays are written from
  the record's 64-bit values unchanged, with the FieldData blocks `units` and `conventions` from the
  quantity registry as `simcase.export` writes them:

  | Record field | VTU array | Kind | Unit (registry string, written as is) |
  |---|---|---|---|
  | `temperature_k` | `temperature` | point | `K` |
  | `potential_v` | `electric_potential` | point (NaN at nodes of insulating bodies only) | `V` |
  | `displacement_m` | `displacement` | point, 3 components | `m` |
  | `current_density_a_m2` | `current_density` | cell, 3 components | `A/m^2` |
  | `von_mises_pa` | `von_mises_stress` | cell | `Pa` |
  | `principal_stress_pa` | `principal_stress_1`, `principal_stress_2`, `principal_stress_3` | cell, one each, in decreasing order | `Pa` |
  | `regions` | `regions` | cell, integer, indexes `field.region_names` | none (not in `units`) |

  The three principal stresses take the registry unit of `stress`, as the 2D export writes `stress_xx`
  from `stress`; `conventions` states that `principal_stress_1` is the largest. `regions` has no unit and
  is left out of `units`. Without meshio the export is refused with `CAD_EXPORT` `reason` `meshio`.
- **Reproduction bundle.** A ZIP of `manifest.json`, `document.json` and `record.json`. `document.json`
  is the record's document as UTF-8 JSON without spaces, keys in the writers' order (the bytes
  `JSON.stringify` gives); `document_sha256` is the SHA-256 of exactly those bytes. The manifest holds
  `{"format": "openphysics-cad-run", "version": 1, "result", "study", "settings", "mesh_key", "versions", "document_sha256"}`, with `versions` the record's and the worker's build. Running the document with the
  settings on the same environment gives the record again, apart from `run` and `measured`.

Readers refuse a field that this section does not list, at every level of a `cad-sweep-v1` record.

## 11. Refusal codes

The version 11 codes apply. New and changed codes:

| Code | Meaning |
|---|---|
| `CAD_COMPARE` | two records that cannot be compared as asked; `params.reason` `kind`, `mesh` or `maps` |
| `CAD_EXPORT` | an export that cannot be written; `params.reason` `meshio` (the optional extra `simcase[export]` is not installed), `maps` (a record without maps) or `name` (with `params.name`, a name the MSH writer refuses) |
| `CAD_MESH_LIMIT` | also with `reason` `memory`, from the calibrated estimate (section 8) |
| `CAD_RESULT_LIMIT` | also with `reason` `memory`, from the mesh (section 8) |
| `CAD_FEATURE_IN_USE` | also for what a sweep names (section 7), with `dimension` for a dimension constraint and `body` for a body |
| `CAD_RUN_CANCELLED` | a cancelled sweep with no finished point (section 9) |

## 12. Compatibility and distribution

- **Reading.** Readers accept versions 1–12. A version 11 file is checked against the version 11
  grammar first, then only its version becomes 12.
- **Saving** writes version 12. Version 10 and 11 records keep their meaning; their readers accept an
  embedded document of version 10 to 12 (11 to 12 for `cad-structural-v1`) and the optional `measured`.
- **Older Studio builds** read at most version 11 and refuse version 12 with `CAD_VERSION_NEWER`.
- **Worker.** Protocol 8 and the PLC are unchanged: a point is an ordinary document.
- **Distribution.** The worker is not distributed: it is built from source by
  `tools/studio_cad/build.py`, which writes its third-party notices beside the executable
  (`<output>.notices.txt`; also `openphysics-cad-worker --notices`), generated by
  `tools/studio_cad/build_worker_notices.py` from the pinned SolidCraft's Cargo metadata with every
  license text, and checked in CI. Decided on 2026-12-14: the worker binary is not shipped and stays
  built from source (section 14, Q13).

## 13. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and editing | as in version 11 | Version 12 read, validate and save in Studio and the worker; the upgrade; sections 3, 5 and 7; `cadSweepPoint`; the record readers of section 10 (sweep, `measured`); `cadRecordSummary`, `cadSummaryUnit`, `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`, `cadTimeSeriesCsv`; `cadRecordView` for sweeps. These JavaScript functions are the reference |
| Worker | `tools/studio_cad/` outside `document.rs` | No new worker path (a point is an ordinary document, section 14); the time refusal before meshing (F counted in the replay for meshing, sections 8 and 15); the worker's notices (`claude/cad6c-worker` a06c1cda: the generator, `THIRD_PARTY_NOTICES`, `--notices`, the docs); no installed check, since the worker is not shipped (section 12); in `cad_support.md` the worker's limits (128 entries per list, 256 pattern applications, helices of 0.1 to 20 turns, lofts of 2 to 50 sections, the import repair gap of 0.001 mm and its open item, STEP size and cache) |
| Solve | `cad_study.py`, `cad_runs.py`, the export module | The sweep job (points in order, progress, per-point failure, time limit, cancel, mesh reuse); the point document, summary and CSV in Python, equal to the schema part's on the same registered fixtures; the calibrated estimate, the memory model and the estimate route; the memory check after meshing; `measured`; `write_cad_msh`, `export_cad_record`, `export_cad_time_series`, the bundle and the export routes; `cad_support.md` with the worker part |
| Studio | as in version 11 | The sweep editor (parameter picker; values kept increasing, repeated values refused; helpers for even or logarithmic spacing that round to 6 significant digits and refuse values that become equal); the estimate before a run; the sweep's progress ("point k of n" and the phase), per-point refusals and cancelled points; the results table and a plot of any summary name against the value, with units from `cadSummaryUnit`; running one point as a run; the comparison view (field and surface differences on one mesh, else the summary table); the export menu (downloads); the refusals' words in English and Korean |
| Acceptance | the stage 6c corpus | Cases registered before the implementation: the resistance of a bar swept over its length (exact, `R = L/(σA)`), the heat flow through a slab swept over its thickness (`∝ 1/t`), a bar's extension swept over its length (`δ = FL/(EA)`) and over its Young's modulus, a sweep of an electrode's volts, a sweep with one refused point, a cancelled sweep, a VTU read back independently and compared with the record bit for bit, a MSH that reads back to the same mesh, a comparison of a model with itself (all differences 0), the limit refusals, a rerun that gives the same record apart from `run` and `measured`, and the shared fixtures (record to summary, document to sweep point) that the schema part's and the solve part's functions both pass |

## 14. Questions for review and their answers

Answered in the first review (the coordinator's decisions where the answers differed):

- **Q1 A sweep's time and cancelling.** Each point has 900 s (a timeout is a refused point) and the
  sweep has no limit of its own. Cancelling keeps the finished points (`done` or `refused`, a timeout
  included), discards the running one and marks it and the rest `cancelled`; with no finished point
  nothing is saved (section 9).
- **Q2 Measured cost.** A separate `measured`, outside what a record means; the solve child reports its
  own peak memory; `null` on platforms other than Linux; the same environment includes the processor
  family (section 10).
- **Q3 Where comparison and tables live.** In Studio's record module (the reference); the
  server's summary, sweep point and CSV equal them on fixtures that the acceptance part registers.
- **Q4 MSH.** `meshine.write_msh` from the record (or after meshing a document); names as it writes
  them, `/` allowed; contacts not written; numbering and order stated in section 10; a refused name is
  `CAD_EXPORT` `reason` `name`. A round trip through Gmsh itself is not tested here (no Gmsh in the test
  environment).
- **Q5 VTU names.** From the registry; the principal stresses as three arrays with the unit of `stress`,
  without a physmat change; function names `export_cad_record` and `export_cad_time_series`; encoding
  fixed in section 10.
- **Q6 Memory.** `memory_mb = a + b × tetrahedra` per kind, fitted by the solve part; the default limit follows the
  measurement (section 15).
- **Q7 Parameter kinds.** Dimensions, feature fields, material properties, condition values and a body's
  `heat_source_density`. `mesh_size`, `reference_kelvin` and a transient study's end time are left for a
  later version.
- **Q8 Values.** Increasing, distinct, 2 to 16; Studio sorts and says so, and its spacing helpers round
  to 6 significant digits.
- **Q9 One mesh for physical parameters.** Allowed; each point still reports its mesh key, computed before
  meshing.
- **Q11 Summary names.** Enough for the registered cases; `resistance_ohm`'s sign is fixed (section 10).
- **Comparison of fields.** Only on the same mesh, the node and tetrahedron arrays compared as well as
  the mesh key; the surfaces then match vertex for vertex.

- **Q10 Worker.** No path of its own: the worker rebuilds each document from scratch without state
  (about 3 ms to start once warm, reading a document in milliseconds), the time is the kernel's build
  (0.3 s for a plate, 3.5 s for the NIST import, about 1 s for a 20-turn helix), the pinned kernel has no
  incremental path, and replaying points in parallel is safe (the slot policy is the solve part's).
- **Refusals of a sweep's values.** As section 5 states: `CAD_SCHEMA` at `/values` for the list,
  at `/values/<k>` for a value out of order; the field's range at `/values/<k>`; an unknown target
  `CAD_ID_UNKNOWN` at its key under `/parameter`.
- **Memory.** The model, its coefficients and the measurement are the solve part's notes in section 15; the
  check order, the setting and the paths that reach the limit are in section 8.

Decided on 2026-12-14:

- **Q13 Distributing the worker.** The worker binary is not shipped; it stays built from source
  with its notices (section 12).
- **Rounding floor (version 11 section 14).** Not added; RF8 stays registered with the result it should
  give.

Open:

- **Q12 Open items carried over.** The mesh key's dependence on the processor: the mesh key
  identifies a mesh only within one run environment (the same processor family included); with the
  same kernel, PLC, settings and mesh key a different CPU generation can give a different mesh (TE4 at
  h 0.5 on Intel models 173 and 207: 112 414 and 112 363 tetrahedra, values within 4.9e-5 relative,
  where they diverge not yet found). A deterministic numerical path is judged after that point is
  found. The stage 6a questions also stay open.

## 15. Implementation notes

Added by the parts as they land, in the order schema, worker, solve, Studio.

- **Reader and editing.** `readCadDocument` in `workspace-cad-schema.mjs` and the worker's
  `tools/studio_cad/document.rs` read versions 1 to 12; the upgrade from 11 only sets the version, since
  `sweep` is a new study kind. A sweep's values are checked by validating a copy of the document without
  its sweeps, with each value written in by `cadSweepPoint`; an error at the swept field is reported at
  `/values/<k>` with that field's own code. Both readers give the same result or refusal for the 20 cases
  of `test_a_version_12_document_reads_alike`. A target a sweep names is refused on deletion with
  `CAD_FEATURE_IN_USE`: a feature, a sketch dimension, a material, a condition, a body's settings entry and
  a base study; removing a swept condition's last faces keeps the condition. A unit change scales the
  length values (`cadSweepIsLength`). Records that carry `measured` are read with the block set aside.
- **Summary, comparison and tables.** `workspace-cad-summary.mjs` exports `cadRecordSummary`,
  `cadSummaryUnit`, `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`, `cadTimeSeriesCsv` and
  `isCadSweepRecord`, tested in `tests/simcase/studio_cad_v12_summary.cjs` on constructed records. Tests
  on the solve part's sweep records and the Python twins that the acceptance part registers follow when those land.
- **The time bound F.** F is counted by the worker in a replay for meshing only. Just before
  each boolean of a `hole` or of a `pattern` (any kind, mirror included), the worker adds to F the
  analytic curved faces — faces on a cylinder, cone, sphere or torus — of the tools that boolean applies:
  a hole's tools, one per sketch point, and for a pattern (mirror included) the tools of every copy of
  every repeated feature. A hole is counted when it is applied, so a patterned hole counts its original
  once; a patterned feature that is not a hole counts its copies only. Faces of extrusions, revolves, sweeps and lofts
  that are not patterned, and free-form faces anywhere, are not counted. When F passes 400 the replay
  stops there, before the boolean, and the model is refused with `CAD_MESH_LIMIT`, without a path,
  `params` `{"reason": "time", "estimate": F, "limit": 400}`. A replay that is not for meshing counts
  nothing. Example: a through hole of 16 points patterned 25 times gives F = 16 + 24 × 16 = 400 and
  meshes; one more hole of one point gives 401 and is refused. Limitation: the replay for meshing of the
  F = 400 case takes 15.8 to 16.0 s on one test machine and 12.2 s on another, little margin below the
  worker's 20 s timeout; on a slower machine a model with F ≤ 400 can still end in `CAD_WORKER`
  `timeout`. Since stage 7c the replay for meshing waits 30 s plus 3 s per MiB ([stage 7c section
  3.6](cad_stage7c.md#36-the-replay-for-meshing-waits-30-s)), since stage 8 60 s: on CI the case took 21.7 s once, ended in
  the 20 s timeout once, and took 21.8 s on macOS; Windows is not measured.
- **Correction (stage 7b, contract version 14 section 9).** The model below undercounts the direct
  solver's fill on compact bodies: an electric run was measured on a 10 mm cube with 354 692
  tetrahedra at a resident peak of 2302 MB against the model's 1302 MB (1.77 times). Since stage 7b every
  solve runs under a memory cap (version 14 section 9), refused with `CAD_RESULT_LIMIT`
  `memory`; the thresholds below still refuse before solving. The estimate adds, as advice only
  (`memory_advice_mb`, version 14 section 9), the
  larger of the model below and a term per solver path: on a direct path (SuperLU)
  `145 + 3.0 × T / 1000 + 14 × F / 10⁶` MB with the factor's entries predicted after meshing as
  `F = c × n^1.65` (n the free unknowns, c 1.80 for electric and 1.62 for structural, each set by
  the most compact body measured so that every measured run is at or below 0.95 of the
  prediction: for electric a 10 mm cube, 1.80 from the largest measured `F / n^1.65`, 1.708, divided by
  0.95, with the 4:2:1 plate and the 40:1 bar below it; for structural an 18 × 18 × 5 mm slab held on one
  edge, the most compact body that galerkin factors directly (a support reach just above 3.5; a cube's
  reach is at most √3 and it is solved by conjugate gradients), 1.62 from the largest measured
  `F / n^1.65`, 1.531, divided by 0.95, at h 0.7 to 0.32 mm (17 361 to 144 000 free unknowns, commit
  77c0695c5), with the plate and the bar below it; on the slab the direct term is 1.20 to 1.58 times
  the measured peaks (peak/term 0.63 to 0.83), and its run at h 0.29 mm ended in `CAD_RUN_TIMEOUT`); on the
  structural conjugate-gradient path `145 + 7.0 × T / 1000` MB. On the cube the direct term is 1.33 to
  1.52 times the measured peaks (peak/term 0.66 to 0.75) and the conjugate-gradient term 1.12 to 1.18
  times (0.85 to 0.89). Inputs of the per-path term: the estimate route answers before meshing (it does
  not read the mesh cache), so only the form before meshing is computed; a route that answered from a
  mesh would take the real T and n and the path galerkin takes, which no route does yet. Before
  meshing, T and N are those of the memory model below
  (1.86 times the expected count, N = 0.35 T), and n is bounded by N for electric and by 3N for
  structural, since the held nodes are not known yet. The structural path is taken as direct when
  3N ≤ 10 000; above that, whether galerkin factors directly depends on the supports' reach, which is not
  known before meshing, so the estimate shows the larger of the direct and the conjugate-gradient terms.
  That overstates the advice for a body that galerkin solves by conjugate gradients; the support reach
  is not computed from the PLC.
- **Correction (stage 7d): the structural fill on a cube.** The structural fill above, set on the slab,
  undercounts a cube. With the direct path forced on a 10 mm cube, `F / n^1.65` measured 1.98,
  2.01, 2.08, 2.13 and 2.31 at about 16 000, 32 000, 44 000, 62 000 and 97 000 free unknowns, rising with
  n (identical with the elastic factorization reused): the direct term fell 1.05 times short of the
  resident peak at h 0.36 mm (2291 against 2415 MB) and 1.19 times at h 0.31 mm (4512 against 5350 MB),
  while with the measured F the rest of the term held the peaks at 0.87 of it at most. Since stage 7d the
  structural fill is therefore `F = max(1.62 × n^1.65, 0.94 × n^1.733, 0.49 × n^1.789)`. 0.94 is the largest
  measured `F / n^1.733` over the cube and the slab (0.891, the cube at about 97 000) divided by 0.95, the
  same margin as before, with the exponent of the fit over the cube's five points (0.867 × n^1.733); 0.49 is
  the fit over the cube's three largest points (0.465 × n^1.789) divided by 0.95, so that the prediction
  follows the fill's steeper rise beyond the measured range. The largest of the three keeps every earlier
  value and puts every measured run, slab and cube, at or below 0.95 of the prediction. The measured range
  is about 16 000 to 97 000 free unknowns on the cube and 17 361 to 144 000 on the slab; beyond it the fill
  is extrapolated. A fixed exponent of 1.65 would need a coefficient that keeps rising with n (2.44 at
  97 000 with the margin, about 2.5 needed at 200 000 by the trend). The term stays advice: it
  refuses nothing, and the cube is still solved by conjugate gradients (reach at most √3), so the direct
  term shows only where the estimate cannot tell the path (3N above 10 000, where the advice takes the
  larger of the direct and the conjugate-gradient terms) or on a direct fallback. Today only the direct path
  and that advisory maximum are affected.
- **Memory model.** Measured with the kernel 400c9e5d on an Intel processor (model 173,
  2.30 GHz): the plate, cylinder and stacked bond (h 2, 1 and 0.5 mm), the beam (h 4, 2 and 1 mm) and the
  bimetal strip (h 2, 1 and 0.5 mm), each as steady heat, transient heat (10 steps), electric and
  structural (fixed on body3's start face), and the beam and the strip also as cantilevers fixed on their
  x = 0 faces: 66 runs, each run's peak resident memory read with `RUSAGE_CHILDREN` (at least the solve
  child's own high-water mark, so the fit is an upper bound) (heat and electric on main 6664fb8f,
  structural after the support-check fix 14b70379; `tests/simcase/data/cad_memory_calibration.json`).
  Meshing gave 0.789 to 1.854 times the expected tetrahedra and 0.205 to 0.343 nodes per tetrahedron. In
  MB, with T the tetrahedra and N the nodes: `145 + k × T / 1000` (the base the server uses,
  `cad_limits.BASE_MB`; the slopes were fitted above a base of 115 MB, so the model is 30 MB above that
  fit), k 1.851 for steady heat, 2.493 for
  transient heat, 3.262 for electric (a Joule study takes the larger of its electric and heat parts) and
  9.061 for structural (a thermo-structural study the larger of its heat part and the structure); a
  transient heat solve adds `8e-6 × max(0, steps − 10) × N` for its history beyond the 10 calibrated
  steps. Each k is the largest measured slope over the runs above 5000 tetrahedra, rounded up, with the
  first base of 115 MB; all 66 runs are at or below their model. The base is 145 MB: on the CI runner
  (AMD EPYC 9V74) every run measured 17 to 22 MB more than on the Intel processor, its smallest runs 138.5
  to 141.2 MB (against 115 to 121), and the quarter tube of case LM4 at h 0.5 mm 177.8 MB as steady heat
  against 177.7 MB with a base of 115 (PR 709's CI); the base is the largest smallest run, rounded up to
  5 MB. The structural k covers both of galerkin's paths (conjugate gradients, and
  the direct factorization of the two cantilevers, whose supports reach farther than 3.5); a compact model
  on the direct path was not measured. Limits of the measurement: the direct path was seen on the two
  cantilevers only, on one processor and on Linux. Before meshing T is 1.86 times the expected count (1.2 for a
  first-order structure solved once on one mesh, version 16 section 21.2) and N is 0.35 T; after meshing the real T and N are used. The default limit is 8192 MB (since version 16 section 31, three quarters of the computer's memory).
- **Time model.** The estimate route's `time_s` is the expected wall time of a run in s, with T
  the tetrahedra: `2.2 + Σ k × T / 1000` over the run's solves, k 0.169 for steady heat (0.298 since
  version 16, section 15.6), 0.370 for transient heat (10 steps), 0.281 for electric and 0.282 for structural (0.379), plus `0.001 × T / 1000` for each
  step of a transient heat solve beyond 10. Before meshing T is 1.86 times the expected count, or 1.2 times
  where the study solves once on one mesh (version 16 section 21.2). It is an estimate only: a run is refused for time by the worker's bound F > 400 during the
  replay for meshing (section 8) and by the 900 s study limit, not by this value. It is fitted as the
  memory model (the largest rate, rounded up at the third decimal): the base and k from the same 66 runs
  (the wall time of replay, meshing and solve in one fresh process; the base the largest of the runs under
  1100 tetrahedra, 1.8 to 2.2 s; the structural k the cantilevers', larger than the other structural runs'
  0.222); the step term from runs of 40 and 100 steps on three meshes (0.00052 to 0.00093 per 1000
  tetrahedra and step over the 10-step run); the sum over solves checked on Joule and thermo-structural
  runs, which took 0.56 to 0.67 of it. All 78 runs are at or below the model
  (`tests/simcase/data/cad_time_calibration.json`, commit 2484fdec9). Not measured above 112 414
  tetrahedra or 100 steps, or on another processor.
- **Surface grading term of the expected count (stage 7c section 3.1).** `K` in
  `6.3 × V / h³ + K × G`: 20 tetrahedra per unit of G. On X3 at h 8 to 20 the meshed excess is 26.9 to
  29.1 times G. With 20 the 15 calibration meshes above stay at 0.79 to 1.85 times the count (on the kernel before MQ4), so K
  does not raise the factor; the MQ4 mesher kernel does, to 1.86 (the memory model above). The coverage rule over the whole registered corpus, which two coarse plain boxes
  (2.21 and 2.24 times, without grading) would raise to about 2.36, is not applied yet; H4 at h 2 is
  also above the factor (1.92 times), and 12 meshes fall below 0.70 times (stage 7c section 3.1). With
  `mesh_size` faces each body adds the larger of its own octree excess and `K × G_b`.
