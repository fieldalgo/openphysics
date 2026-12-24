# CAD stage 7d-2: partial recompute of large models

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_stage7d2.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 15](cad_document_v15.md) · [Version 14](cad_document_v14.md) · [Version 13](cad_document_v13.md) · [Stage 7c](cad_stage7c.md)

**Status: contract, implemented.** This page is the contract for stage 7d-2 of Studio CAD: after an
edit, a run recomputes only what the edit changed and reuses the rest of an earlier run. It follows the
user's answer to question Q5 of [version 15](cad_document_v15.md#15-questions-for-review): a separate
contract after the field transfer lands, since a reused upstream result reaches another mesh by that
transfer. The questions of section 9 were the user's, answered on 2026-12-17 as recommended; sections 1
to 8 follow the answers. All 19 cases registered for it in the
[partial recompute acceptance corpus](cad_partial_acceptance.md) are wired and run. A later change may
amend this page; the amending change edits this page, its Korean counterpart and the affected tests
together.

**No new document version (Q1).** Nothing in this stage changes the document's grammar or what a
document means. Reuse is the server's choice, and a run that reuses gives the same record as a run that
does not (section 4), apart from `run` and `measured`, which a reproduction check already leaves out
(version 12 section 10). So the readers of version 15 read every document of this stage, and what
changes is the server, an optional key of the record's `measured` (section 5) and the documentation. A
new version 16 would be needed only for a reuse whose results differ from a full recompute, which the
user left out of this stage (Q2): a document would then have to say whether it allows that, and a
version 15 reader would have to refuse the key that says so.

## 1. What is kept today

Read from the code on main at this page's commit, and confirmed by a survey of every cache and
reuse path (main 8ab8c24b0).

- **Meshes, across runs.** The server keeps up to four meshes in its process (`mesh3d_jobs.MAX_KEPT`),
  each under its mesh key (version 6 section 8): the SHA-256 of the versions of the CAD kernel, its
  protocol, the PLC, the adapter and meshloom, the mesh settings, the PLC and the size inputs (body mesh
  sizes and `mesh_size` conditions). A run whose mesh has the key of a kept mesh uses it, and so does a
  sweep point. The record does not say so. A kept mesh is lost when the server restarts.
- **Within one run only.** Every run solves in a new child process. A coupled thermo-elastic run whose E
  has no table builds and factors its elastic operator once and uses it for every structure solve of the
  run (`simcase.LinearElastic3D`, the elastic reuse of #730), each solve equal to a fresh one to the bit.
  A transient heat solve keeps its factorization over its steps, a coupled `joule` run keeps its
  conducting sub-mesh for all its electric solves, and a run on several meshes keeps its transfer plans
  (version 15 section 9). All of them end with the run's process. There is no warm start of an iterative
  solve.
- **Sweeps.** Each point replays, meshes (taking a kept mesh of the same key) and solves in a new child
  process, so nothing but the mesh passes from one point to the next.
- **Imported files.** The worker keeps a cache of imported STEP files (version 7 section 4); no result
  depends on it.
- **Nothing else.** No solve result, field transfer or factorization outlives its run, and a part
  definition's geometry is replayed again at every run.

A mesh is made by one call of the mesher over all bodies, the faces between bodies are shared facets (a
`separated` interface splits their nodes after meshing), plane facets take Steiner points and the size
field is global. So meshing one body again does not give the triangles and tetrahedra of a full
meshing, byte for byte. Version 15's several meshes are per physics part (electric, heat,
structure), each holding every body, not per assembly part.

## 2. What an edit changes

A run has these stages, each feeding the next: the geometry of each part definition, the placed solids
and their PLC, one mesh per mesh setting (version 15 section 5), the solves (electric, heat, structure,
in that order of dependence), and the field transfers between meshes (version 15 section 9). A coupled
loop, a `joule` study with a table of σ or a `thermo_structural` study with `coupling.thermoelastic`, is
one unit (the heat study of such a `thermo_structural` study is inside its loop). Keeping every unit, a
loop included, is exact (section 4) and allowed by this contract. This stage keeps only the units that
another unit of the run reads, and of the coupled loops only one: a coupled `joule` loop that feeds a
one-way structure (a `thermo_structural` study over it without `coupling.thermoelastic`), kept whole as
one unit. A thermo-elastic loop, a coupled loop that feeds nothing, any part of a loop on its own, and a
unit that feeds nothing (the run's last) are computed in every run and recorded as `not_kept` (the
coordinator's scope for this stage, 2026-12-17, widened the same day for the `joule` loop after a
measurement). The gain is where a downstream edit is solved again on a kept upstream result; a run of an
unchanged document still computes its last unit. The geometry column says what a geometry key would keep (section 3.1, not done); every
run replays the geometry. The table says which stages an edit makes stale;
every stage downstream of a stale one is stale too. "Kept" means the stage may be reused if its key
(section 3) is unchanged.

| Edit | Geometry | Mesh | Electric | Heat | Structure | Transfers |
|---|---|---|---|---|---|---|
| A part definition's parameter or command | stale for that definition and all its instances; others kept | stale (every mesh) | stale | stale | stale | stale |
| An instance's part replaced | stale for that instance | stale (every mesh) | stale | stale | stale | stale |
| An instance's placement | kept (the part's solid is the same) | stale (every mesh) | stale | stale | stale | stale |
| A body's or condition's mesh size, a study's `h_mm`, `curve_tolerance_mm` or `mesh` | kept | stale for that mesh only | stale if on that mesh | stale if on that mesh | stale if on that mesh | stale if they touch that mesh |
| σ, or a table of σ | kept | kept | stale | stale (its Joule source) | stale through the heat | stale downstream |
| k, ρ c, a heat source density | kept | kept | kept, unless in a coupled `joule` loop | stale | stale through the temperature | stale downstream |
| E or ν | kept | kept | kept | kept, unless in a thermo-elastic loop | stale with its factorization (the operator changed) | stale only for a transfer out of the structure |
| α | kept | kept | kept | kept, unless in a thermo-elastic loop | stale; its factorization is kept (α is in the load, not the operator) | stale only for a transfer out of the structure |
| An electric condition | kept | kept | stale | stale | stale through the heat | stale downstream |
| A heat condition | kept | kept | kept, unless in a coupled `joule` loop | stale | stale through the temperature | stale downstream |
| A structural support | kept | kept | kept | kept, unless in a thermo-elastic loop | stale with its factorization (the free unknowns changed) | stale only for a transfer out of the structure |
| A structural load (traction, body force) | kept | kept | kept | kept, unless in a thermo-elastic loop | stale; its factorization is kept | stale only for a transfer out of the structure |
| A study's time settings | kept | kept | kept, unless in a coupled `joule` loop | stale | stale | stale downstream |
| A study's `reference_kelvin` | kept | kept | kept | kept, unless in a thermo-elastic loop | stale; factorization kept | stale only for a transfer out of the structure |
| A coupling setting (`tolerance_k`, `iterations`, `relaxation`) | kept | kept | the loop is stale | the loop is stale | the loop is stale, and what it feeds | stale downstream |
| A name, label or description | kept | kept | kept | kept | kept | kept (the record is written again with the new names) |
| The unit of the document | kept if every value converts to the same SI number; otherwise as the values that changed | | | | | |
| The server's versions (CAD kernel, meshloom, simcase, galerkin) | stale | stale | stale | stale | stale | stale |

In an assembly every part shares each study's one conforming mesh (version 15, answer to Q2), so any
change of geometry or placement makes every mesh stale: no part's mesh can be kept apart from the others
(section 3.2 and question Q4).

## 3. Reuse keys

Every key is the SHA-256 of a canonical JSON form (sorted keys, no spaces), as the mesh key is. Inputs
enter in SI units, after each instance body's effective entry is resolved (version 13 section 7), so two
documents that mean the same solve have the same key whatever their unit or where a value was set. A key
also holds the versions that can change its result. A stage is reused only when an entry with its key is
kept; nothing else decides.

### 3.1 Geometry key, per part definition

The part definition as the worker replays it (its commands, parameters and imported files by content
hash), and the CAD kernel's commit and protocol. Placement is not in it. An instance whose definition's
key is kept takes the kept solid and is placed as written.

**Not done.** The geometry key and the kept solids are not in this stage, and no later piece of the CAD
work added them: keeping the replay saves 0.1 s or less, at most about 1.9 % of CA1x and 0.9 % of
CA1x-3F (section 7), so the work was closed without it (2026-12-21). Every run replays every part
definition, and the record has no geometry key and no `geometry` stage (section 5).

### 3.2 Mesh key

Unchanged: version 6 section 8, one key per mesh, over the whole PLC. With one conforming mesh for all
parts there is no per-part mesh key: meshing one part again would change the triangles its neighbours
share, so a part's mesh cannot be reused while another's is made again. A per-part mesh key needs
non-matching meshes between parts, which is version 15's Q2, a later sub-stage (question Q4).

### 3.3 Solve key, per solve unit

For each unit (electric, heat, structure, or a coupled loop as one): the mesh key of its mesh; for each
body on it the material properties the unit reads (σ for electric; k, ρ c and the heat source density
for heat; E, ν and α for structure; tables as written); its conditions with their faces; the study
settings it reads (time, `reference_kelvin`, coupling); the solve keys of the units whose fields it
receives and the transfer keys of those fields; and the versions of simcase, galerkin, NumPy and SciPy.
The heat unit of a `thermo_structural` study with `heat` is the heat study's unit, so two studies that
share a heat study share its key. A coupled loop's key is that of the loop as one unit: the inputs its
electric and heat parts read, the mesh keys of both parts and the versions. Every loop and every unit has
a key, but this stage keeps only those section 2 names: a coupled `joule` loop under a one-way structure,
and units that another unit reads. A key may hold more of the run's inputs than its unit reads (the
implementation keys the heat unit over all inputs but the structure's); it then reuses less often, never
wrongly. It may never hold less.

### 3.4 Transfer key

The source unit's solve key, the source and target mesh keys, the field and the method (version 15
section 9.1), and the simcase version. The outside-node limit depends only on the two meshes, so it adds
no input.

### 3.5 Factorization key

Kept only within one process (question Q3). The mesh key, the bodies' E and ν (without tables), the
supports (the set of fixed unknowns), the interfaces and the solver path. Loads, α, the temperature and
`reference_kelvin` are not in it: they change the right-hand side only.

## 4. Results equal to a full recompute

A run that reuses gives the same record as the full recompute of the same document and settings on the
same environment, byte for byte, apart from `run` and `measured`. This is version 12's reproduction rule
(section 10), and it holds for every reuse of this stage:

- a kept **mesh** or **geometry** is the object the earlier run made from the same key;
- a kept **solve result** or **transfer** is the arrays the earlier run computed from the same inputs, and
  the computation is deterministic on one environment;
- a kept **factorization** gives each solve equal to a fresh solve to the bit, as the elastic reuse
  already shows within a run (#730).

A reuse that cannot meet this rule is not in this stage: warm starts of an iterative solve or of a
coupled loop, which reach a different iterate within the solver's tolerance, and the solve of only the
changed part and its neighbours, which approximates the global solution (question Q2). A registered case
compares the reused record with the full one (section 7).

## 5. The record

`measured` (version 12 section 10) may carry `reuse`; it stays outside what a record means, and readers
accept it or its absence. When present:

```json
"reuse": {
  "keys": {"geometry": {"<part definition>": "<key>"}, "meshes": ["<mesh key>"],
           "units": {"heat": "<key>", "structure": "<key>"}, "transfers": ["<key>"]},
  "reused": [{"stage": "mesh", "of": "0", "key": "<key>", "saved_s": 41.2},
             {"stage": "solve", "of": "heat", "key": "<key>", "saved_s": 50.3}],
  "recomputed": [{"stage": "solve", "of": "structure", "reason": "no_entry"}]
}
```

- `keys`: every key of the run, so two records show which stage an edit changed. `units` names a unit
  by its physics part, `electric`, `heat` or `structure`, or `coupled` for a loop, never by an assembly
  part; `meshes` and `transfers` follow the order of version 15's `meshes` and `transfers`. `geometry`
  maps a part definition's ID to its key; it is absent in this stage (section 3.1). In this stage no
  entry has the stage `geometry` or `factorization`: the replay is not kept, and a factorization lives only
  within its run (section 3.5), so neither is listed, reused or recomputed.
- `reused`: each stage taken from a kept entry: `stage` one of `geometry`, `mesh`, `solve`,
  `transfer`, `factorization`; `of` what it is, always a string: the physics part (`electric`, `heat`,
  `structure`, `coupled`) for a solve or a factorization, the decimal index in version 15's order (`"0"`,
  `"1"`) for a mesh or a transfer, the part definition's ID for geometry; `key` its key; and `saved_s`
  the seconds that stage took when it was computed, kept with the entry.
- `recomputed`: each stage computed in this run, with `stage` and `of` as above and `reason` one of
  `disabled` (the run was asked to reuse nothing, section 6), `not_kept` (this stage keeps nothing for it: a
  coupled loop other than a `joule` loop under a one-way structure, a part of a loop on its own, a unit no
  other unit reads, or a factorization across runs), `check_failed` (a kept entry with its key
  failed its check, section 6), `upstream` (a stage it depends on was recomputed in this run) or
  `no_entry` (no kept entry has its key: the first run, an input changed, or the entry was dropped).
  When several apply, the first in that order is recorded. A stage whose key has a kept entry is reused
  whatever happened upstream.

A sweep record has no `reuse` of its own: each point's entry in `measured.points` (version 12 section
10) carries the reuse of that point's run. The record readers accept `reuse` in `measured` and in each
of its `points` with exactly these keys; `compareCadRecords` and the reproduction check leave it out
with the rest of `measured`.

## 6. When a stage cannot be reused

A run never fails because of reuse. When no entry has the key, or a kept entry fails its check (its
stored key differs from the key asked for, or its arrays do not have the shapes of the mesh its key
names), the stage is computed as in a full run and the record says why (section 5). The refusals and
limits of version 15 apply as before and in the same order: a stage taken from a kept entry is not
checked against the element or memory limit again, since the run that made it was. Kept entries live in
the server's process, are lost when it restarts, and nothing is kept on disk (Q5). The server keeps up
to four meshes, as now, and besides them at most 1 GB of kept solve results and transfers, counted by
the bytes of their arrays; beyond that the entry used least recently is dropped first.

A run request may ask for a full recompute (Q6) with `"reuse": false` beside the request's settings;
absent or `true`, the run reuses as above; any other value is refused with `CAD_SCHEMA` before the run
starts. A run so asked reuses nothing, records every stage as
recomputed with reason `disabled`, and keeps what it computes as any run does. On a sweep it applies to
every point. The key is not part of the record's `settings` or `run`, so the record of a run with
`"reuse": false` equals that of a run that reused, outside `measured`. The keys hold the versions the
code reports, not the identity of every binary: two builds of the meshloom kernel have given different
meshes under one mesh key (a finding of this stage). Kept entries live only in the server's process, and a
process does not change its mesher or worker, so a change of either, or of any version, starts with
nothing kept. Keeping entries on disk would need the binaries' identity in the keys. Only one run computes at a time (version 12 section
8); a kept entry is read, never changed, by a run.

Beside the meshes the server keeps what the two checks before meshing found for the last 64 meshing inputs: that
no two bodies nearly touch, the expected tetrahedra and their volume term. They are found under the mesh key's
content and what else the two checks read: each body's exact measures, the contacts, and the checks' own
constants. Only these answers are kept, a count over the element limit like one within it, so that the same request
is refused at once with the same numbers. A gap is looked for again each time, and the element and memory limits are
compared with the counts in every run. The checks are no
stage: `measured.reuse` does not list them, and a run with `"reuse": false` takes a kept answer too, as it takes
the worker's kept meshing input ([version 16 section 10](cad_document_v16.md)).

Besides the budget, the server keeps the records of the last two finished runs, so that a run's poll can
read its record once it is done. Studio reads a finished run's record once, when its poll sees the run
done: Studio's results, comparison and exports work on the copy Studio keeps (an export sends the record
in its request), and a run's id is not kept in the session. A kept record is the whole record, its maps
included: 43.8 MB for TR4's finest level (heat mesh 23,880 nodes, structure 12,230), which is why ten,
as before, held about 0.6–0.7 GB of the server's memory. With two clients, a run's record can be
dropped before the client that started it reads it, if the other client finishes two runs in between.

## 7. Registered cases

Registered as acceptance cases (`tests/simcase/cad_partial_cases.json`). Each PR case runs the document, makes
the edit, runs again, then runs the edited document with `"reuse": false`, and compares the two records
apart from `run` and `measured`: byte for byte equal. It also checks `measured.reuse`: the stages listed
as reused and recomputed, and their reasons. Geometry is replayed in every run and is not listed
(section 3.1).

| Case | Document and edit | Reused | Recomputed |
|---|---|---|---|
| PR1 | A heat study on one part; k of the body changed | mesh | heat (`not_kept`) |
| PR2 | A `thermo_structural` study with a transient `heat`, without coupling; a traction changed | mesh, heat | structure (`not_kept`) |
| PR3 | PR2 with the structure on its own mesh (version 15 section 5); a support changed | both meshes, heat, the transfer of temperature | structure (`not_kept`) |
| PR4 | PR2; a heat condition changed | mesh | heat (`no_entry`), structure (`not_kept`) |
| PR5 | An assembly of two instances of one part definition and one of another; a parameter of the second definition changed | nothing | every mesh (`no_entry`), every upstream unit (`upstream`), the last unit (`not_kept`) |
| PR6 | PR5; an instance's placement changed | nothing | as PR5 |
| PR7 | A one-way `joule` study (no table), with no structure; a convection coefficient changed | mesh, electric | heat (`not_kept`) |
| PR8 | A `thermo_structural` study with `coupling.thermoelastic`; E changed | mesh | the loop, with its heat study (`not_kept`) |
| PR9 | A sweep over a structural load; the second point and later | mesh, heat, per point | structure per point (`not_kept`), in `measured.points` |
| PR10 | PR2 with the kept heat entry altered (its stored key changed) before the second run | mesh | heat (`check_failed`), structure (`not_kept`) |
| PR11 | PR1 after more distinct runs than four meshes and 1 GB keep | nothing | mesh (`no_entry`), heat (`not_kept`) |
| PR12 | PR1's second run with `"reuse": false`, then a third run as usual | nothing; then mesh | every stage (`disabled`); then heat (`not_kept`) |
| PR13 | A `joule` study with a table of σ (a coupled loop) read by a `thermo_structural` study without `coupling.thermoelastic`; the structure's support changed (fixed on every face, then a symmetry plane on each face) | mesh, the loop (`coupled`) | structure (`not_kept`); closed forms before and after the edit, with C3F's bounds: 330.1483494934614 K within 1e-6 K, 6.507417474673069 A within 1e-8 relative, hydrostatic stress −60.297 MPa within 1e-6 relative |

The closed-form cases PX1 to PX6 (a series bar and two bars side by side, after a geometry, k, σ,
no-op or α edit) check the physics after an edit independently of reuse; their reuse expectations follow
the table of section 2 and the reasons above (PX5, a no-op edit: every kept stage reused, the last unit `not_kept`).

Times: each case also records `saved_s` and the run's elapsed time against the full run's, for the
user's report; no time is a pass or fail item.

**Baseline (main 8ab8c24b0, 4 cores, medians of three runs, each in a fresh process).** Where a run's time goes before this stage:

| Run | Whole | Replay | Mesh | Electric | Heat | Structure |
|---|---|---|---|---|---|---|
| CA1x: two-part assembly, coupled `joule`, h 0.7 mm, 33 000 tetrahedra | 144.7 s | 0.1 s | 5.9 s | 125.1 s | 12.5 s | none |
| CA1x-3F: the same with a `thermo_structural` study over the `joule`, with `coupling.thermoelastic` | 302.0 s | about 0.1 s | 5.5 s | 195.2 s | 15.5 s | 85.8 s |
| CA1x-1W: CA1x with a one-way `thermo_structural` study over the `joule` (no `coupling.thermoelastic`), 33 303 tetrahedra | 151.0 s | 0.09 s | 5.6 s | 129.5 s | 12.4 s | 1.9 s |
| TR4's finest level: one plate, two meshes | 57.8 s | about 0 s | 23.3 s (both meshes) | none | 7.1 s | 24.2 s, with the transfer's 5.5 s |

What this stage can save follows from it:
- **A geometry edit** (one part's dimension) saves almost nothing: every mesh and solve is computed again,
  and only the replay could be kept, 0.1 s or less (section 3.1, not done). At most about 1.9 % of CA1x
  and 0.9 % of CA1x-3F.
- **An edit downstream of a kept upstream unit** saves that unit and the mesh. TR4's study is
  thermo-elastic (`coupling.thermoelastic`), so its heat is inside a loop this stage does not keep: a
  structural edit keeps both meshes only, about 40 % of the run (23.3 s of 57.8 s). Keeping the heat as
  well (about 52 %, 30.4 s) would need the thermo-elastic loop kept.
- **CA1x-3F's structure is inside a thermo-elastic loop** (`coupling.thermoelastic`), which this stage
  does not keep (section 2): a structural edit there recomputes the whole loop and saves the mesh only,
  about 2 % (5.5 s of 302.0 s). The gain of a kept `joule` loop is for the one-way variant CA1x-1W,
  where the electric and heat parts are upstream of the structure: a structural edit (the support moved
  to other faces) keeps the mesh and the loop, about 98 % of the run (147.5 s of 151.0 s), and leaves
  the structure's 1.9 s and about 2 s of the run to compute. The edited document run in full took
  149.7 s.

**Measured with the implementation** (the server, the same process, three runs each):

| Run and edit | Full run | Reusing run | Saved | Reused |
|---|---|---|---|---|
| CA1x-1W, a structural support moved | 156.4 to 158.1 s | 3.1 to 4.1 s | 98 % | mesh, the `joule` loop |
| TR4's finest level, `reference_kelvin` changed | 58.8 to 64.1 s | 35.2 to 39.8 s | 37 to 40 % | both meshes |

`saved_s` agreed with the measured difference within 2 to 4 s, and all six reusing records equalled the
full recompute's outside `run` and `measured`. The solve's resident peak in the reusing run was 345 to
349 MB on CA1x-1W (425 to 453 MB in the full run) and 1 167 to 1 170 MB on TR4.

**Memory of kept entries** (the server's resident growth per kept run, about 3 to 4 times the JSON of
its results, about 0.13 kB per tetrahedron): TR6 at its registered settings (239 362 tetrahedra) 31.5 MB;
TR4's finest level 33 MB and 16 MB for its two meshes; CA1x-3F 6.5 MB; CE8 at h 0.25 mm 2.4 MB. The
1 GB budget of section 6 holds about 30 runs of TR6's size, or about 13 at the element limit (about 80 MB
each, extrapolated).

**Share of factorization** in a run's time, for question Q3: CA1x-1W 40 % (the electric part is factored
again at every iteration, since σ changes with temperature), CA1x-3F 29 %, TR4's finest level 16 % (its
structural factor peaks at 473 MB, 40 % of the run's peak), CE8 0.3 %, TR6 none. A factorization kept
across runs would not serve a `joule` loop, whose operator changes at every iteration; its gain would be
limited to structural or heat factors (TR4: 9.6 s).

## 8. Who changes what

| Part | Changes |
|---|---|
| Schema and editing | This page; the record readers accept `measured.reuse` (section 5); the editing operations are unchanged. |
| Worker and measurement | The baseline and the saved times of section 7; the geometry key and the kept solids (section 3.1) were not done. |
| Server and solve | The keys of sections 3.3 and 3.4, the kept entries, their budget and their checks (section 6), the request for a full recompute, `measured.reuse`, and reuse in runs and sweeps. |
| Studio | Shows what a run reused and why the rest was recomputed, from `measured.reuse`, beside the run's time, and offers to run again with nothing reused (section 6). |
| Acceptance | The cases of section 7. |

## 9. Questions for review

- **Q1 A new document version.** (a) No new version: an amendment as this page proposes, since a reused
  run gives the same record; (b) version 16. *Answer (user, as recommended):* (a). Nothing in the document changes, and
  every reuse here is exact (section 4). Choose (b) only together with an approximate reuse in Q2, which
  a document would have to allow.
- **Q2 Reuse whose result differs from a full recompute.** Warm starts of an iterative solve or a coupled
  loop, or solving only the changed parts and their neighbours. *Answer (user, as recommended):* not in this stage. A
  warm start saves iterations, not factorizations, and the direct solves that dominate the large models
  gain nothing from it; a local re-solve has no error bound, since a change anywhere moves the whole
  solution. If wanted later, as an option the document states (version 16), with a tolerance per case
  against the full recompute.
- **Q3 A factorization across runs.** Keeping it needs a solving process that outlives the run, and the
  memory of the largest factorization (several GB at the element limit) held between runs.
  *Answer (user, as recommended):* not in this stage; keep factorizations within a run, as now (each sweep point is its
  own run). Reconsider with a measurement of how much of a large run's time is the
  factorization.
- **Q4 A mesh per part.** Remeshing only the changed part needs non-matching meshes between parts, which
  is version 15's Q2 (coupling across interfaces). Meshing one body again inside the conforming mesh is
  not equal to a full meshing (section 1). A per-body meshing made the rule for every run, with the
  shared faces meshed first and fixed, would make it exact, but would change every mesh from today's.
  *Answer (user, as recommended):* not in this stage; reuse whole meshes by key, and take it up with version 15's Q2.
- **Q5 Where and how much to keep.** Kept results in the server's memory, dropped oldest first beyond a
  budget, and lost at a restart; or also on disk. *Answer (user, as recommended):* memory only, with a budget of 1 GB of
  kept results besides the four meshes, and no disk. Results on disk would outlive a version change and
  need their own invalidation; the saving is in the next runs of one session.
- **Q6 Showing reuse.** Studio shows what was reused and what was recomputed (from `measured.reuse`).
  *Answer (user, as recommended):* yes, beside the run's time, with a way to run again with nothing reused, so the user
  can check a result.
