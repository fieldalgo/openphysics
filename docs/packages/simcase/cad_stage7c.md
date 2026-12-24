# CAD stage 7c: contact pairs after a part is replaced, and the supported scale and accuracy

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_stage7c.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 14](cad_document_v14.md) · [Version 13](cad_document_v13.md) · [CAD support](cad_support.md)

**Status: contract, implemented.** This page is the contract for stage 7c of Studio CAD. It has two
parts, which the user chose from the stage 7 list: what happens to the contacts of an assembly when a
part is replaced or a STEP file is imported again (section 1), and a published statement of the scale
and accuracy the CAD studies support (section 2). Both are implemented: the cases RC1 to RC11 of
section 1.7 run, and the [support page](cad_support.md) is generated and checked as section 2 says.
Partial recomputation and field transfer between meshes are not in this stage. A later change may amend
this page; the amending change edits this page, its Korean counterpart and the affected tests together.

**No new document version.** Neither part changes the document's grammar: an interface is still
`{"bodies": [a, b], "state": "separated"}` (version 6 section 5) between qualified bodies (version 13
section 7), and the readers of version 14 read every document of this stage. What changes is the
worker's reply (worker protocol 10, section 1.1), the editing operations and their notices (sections 1.2 to
1.5), an optional key of the run record (section 1.6) and the documentation (section 2).

## 1. Contact pairs after a part is replaced or imported again

Version 13 keeps a body entry or an interface of an instance whose part definition is replaced when the
new part definition has a body with the same ID, and drops it otherwise (version 13 section 6); after an
edit Studio lists the pairs that appeared and the pairs that no longer touch, without blocking a run
(version 13 section 7 and question Q6). Two cases are left: a body whose ID changes loses its
`separated` state without notice, and a body that keeps its ID may now be another body touching
elsewhere. This section matches the touching pairs before and after a change by their geometry.

### 1.1 The patch of a contact (worker protocol 10)

The worker's `contacts`, in the reply to a part document and to an assembly, keep one entry per touching
pair, in the order of protocol 9 (the pair in body order), with the keys of protocol 9 unchanged:
`bodies`, the two qualified body IDs in body order, and `area_mm2`, the pair's whole contact area, among
them. Each entry adds `patches`, the patches the pair touches over, in the order of the first body's
faces:

| Key of a patch | Meaning |
|---|---|
| `area_mm2` | the patch's contact area; the patches' areas sum to the entry's `area_mm2` |
| `centroid_mm` | the area centroid of the patch, in the assembly's (or the part document's) coordinates |
| `normal` | a unit vector: for a `plane` patch its normal, outward from the first body; for a `cylinder` patch the cylinder's axis (its sign carries no meaning); for an `other` patch the area-weighted mean outward normal, normalized, or `null` when that mean is shorter than 1e-6 (a closed ring) |
| `surface` | `plane`, `cylinder` or `other`, the kind of the two faces' common surface |

A **patch** is the area where one face of the first body touches one face of the second. Two adjacent
faces of a body that lie in one plane give two patches, and a face that a new part definition splits in
two gives its pair a patch more, which section 1.3 treats as `changed`.

Both requests move to protocol 10 (protocol 8 is the part reply of version 9 section 8, protocol 9 the
assembly reply of version 13); a reply of an earlier protocol has no patch and Studio then matches by body IDs alone, as version
13 does.

### 1.2 Which pairs match

A patch after the change **matches** a patch before when all five hold:

1. **The same instances.** Its bodies belong to the same two instances (or to the same instance, for a
   pair inside one), whatever their body IDs. The change at hand concerns one instance or one part
   definition; a pair cannot move between instances.
2. **The same surface kind.** A contact cannot turn from a plane into a cylinder and still be the same
   interface the user chose.
3. **The centroids within `max(1e-3 × d, 1e-3 mm)`**, d the larger bounding-box diagonal of the two
   bodies after the change. This is a thousand times the contact rule of version 6 (`1e-6 × d`), wide
   enough for a patch that moved with a dimension edit's rounding, narrow enough that two patches of one
   pair on a part of ordinary size do not swap.
4. **The normals within 1e-3 rad**, or opposite within 1e-3 rad when the body order of the pair flipped.
   A replaced part that touches on the same face keeps its normal to rounding; a face turned by more
   than about 0.06 degree is a different contact. Two `cylinder` axes are compared up to sign. A patch
   whose `normal` is `null` (before or after) skips this criterion only: it must still meet 1 to 3 and
   5, and the rule of uniqueness below applies to it as to any patch.
5. **The areas within a factor of 2** (`0.5 ≤ A_after / A_before ≤ 2`). A part made shorter or longer
   keeps its contact with a smaller or larger patch; a patch that grew or shrank more than that is
   treated as another contact, which the user confirms.

These are starting values; the cases of section 1.7 test each side of each edge, and a value that
has to move after testing moves in a change of its own, with its reason.

A patch before with exactly one matching patch after, which matches no other patch before, is **matched**.
Two or more candidates on either side make every patch involved **ambiguous**.

### 1.3 What carries over

The operation that made the change (section 1.4) applies the result in the same history entry. Each
patch before and after gets one status:

| Status | When | What happens to `interfaces` |
|---|---|---|
| `kept` | matched, the same two body IDs | nothing changes |
| `remapped` | matched, a body ID changed | a `separated` entry is rewritten to the new IDs; a bonded pair has no entry |
| `changed` | the same two body IDs touch, but over no matching patch | the entry stays as it is and is flagged |
| `ambiguous` | two or more candidates | nothing is carried; an entry of the old IDs stays, with no effect (version 6), and is flagged; if an old ID no longer exists, the entry is dropped (below) |
| `gone` | a patch before without a match | its entry, if any, stays with no effect (version 6); if an old ID no longer exists, the entry is dropped (below) |
| `appeared` | a patch after without a match | none; the pair is bonded (version 6 default) |
| `inert` | after a reopen, an entry whose two bodies exist and do not touch (section 1.5) | the entry stays, with no effect, until removed |

An `interfaces` entry may only name bodies the document makes (version 13 refuses any other with
`CAD_ID_UNKNOWN`). So when a body ID of an `ambiguous` or `gone` entry no longer exists after the
change, the entry is **dropped**, as version 13 drops it, and listed in the notice's `interfaces`
(dropped) key, its row keeping the status `ambiguous` or `gone`.

A pair touching over several patches carries over when every patch of it is `kept` or `remapped` to one
new pair; otherwise it is `changed` or `ambiguous` as a whole. `changed` and `ambiguous` pairs are
**unconfirmed** until the user chooses their state (section 1.5). Bonded pairs carry nothing, since
bonded is the default; they are listed all the same, so that the user sees the topology change.

### 1.4 The operations

- `replaceCadInstancePart(doc, id, part, references)` (version 13 section 8) applies section 1.3 to the
  pairs of that instance, from the worker's replies before and after.
- **New:** `replaceCadFile(doc, file, {name, text})` replaces the text of a STEP file kept in the document
  (version 7 section 3) in one history entry: `name`, `sha256`, `bytes` and `text` of the entry change, its
  ID and the imports that read it stay. A text that version 7 refuses (encoding, size) is refused the
  same way, with `CAD_IMPORT`. The imported bodies keep their IDs, so their contacts are `kept`, `changed`
  or `gone`; their face references (`<body>/<import>/face/<n>`) follow version 7 section 5 and version 4
  section 6 through the change record (a face whose STEP number no longer resolves becomes `unresolved`
  with the reason `deleted`; a feature whose edge no longer resolves refuses the edit, version 7
  section 6). In an assembly the edit changes every instance of the part definition (version 13
  section 6) and section 1.3 applies to each. File IDs belong to a part definition, so in an assembly the
  operation goes through the part edit of version 13 section 8,
  `editCadPart(doc, part, (d) => replaceCadFile(d, file, {name, text}))`, with `file` the ID within that
  part definition; there is no part-qualified file ID. There was no such operation before; adding a file and
  imports is `addImport` (version 7).

  **The imports must still read the same solids, remapped where the file renumbered them.** STEP
  numbers its entities anew when a file is written again, so an import's `item` can name another solid,
  or none, in the new text. Before it replaces the text, the operation lists the new file (`--step-list`,
  version 7 section 10) and, for each import that reads the file, in command order, compares the old
  file's solid at the import's `item` and `occurrence` with the new file's. A solid is the **same** as
  the old one when its product `names` and its face count are equal; it **meets** the old one when, in
  addition, its volume is within relative 1e-5 and its centroid within 1e-3 mm of the old solid's, the
  acceptance tolerances for files from other CAD systems (volume, and the box tolerance)
  ([part acceptance](cad_part_acceptance.md#tolerances)).
  - **The same solid at the import's `item`:** kept, even when its measures changed (a part made
    larger), unless it misses the old solid's volume and centroid while another same solid of the new
    file meets them; then it is treated as renumbered (below).
  - **Renumbered** (no solid at that `item`, or another solid there): the operation looks among the
    new file's solids with the same product `names` and the same `occurrence` path. One such solid: the
    import is **remapped** to it, even at a changed size. That solid can be the one at the import's own
    `item`, when it has the same names but another face count and nothing else qualifies: the import is
    then remapped from that `item` to itself, and the notice lists it. Several: the one that meets the old solid is
    taken, when exactly one does. None, or several left: the replacement is refused with `CAD_IMPORT`,
    reason `item` (no solid at the old `item`) or `renumbered` (another solid there),
    `params` `{reason, import, item, occurrence, candidates}`, worded as the new file numbering its
    solids differently, with `candidates` the `{item, occurrence}` of the new file's solids whose
    product `names` equal the old solid's.
  - **A remap** rewrites the import's `item` and `occurrence` (version 7 section 4) in the replacement's
    history entry, so one Undo restores both the text and the imports, and the notice lists each remap
    under `remapped`, `[{"import", "from", "to"}]` with the old `item` and the new `item`.

  A refused replacement changes nothing. Section 1.3's matching runs after the remaps, on the bodies
  the new text makes.

  **Limitation.** Face references are STEP entity numbers too (version 7 section 5), and a remapped
  import's faces are numbered anew; so are those of a solid whose face count changed, even at the same
  `item`, which is why that case is a remap to itself. So every face reference of a remapped import
  (`<body>/<import>/face/<n>`) becomes `unresolved` with the reason `deleted`, for the user to pick
  again (version 7 section 6, version 4 section 6), and a fillet or chamfer on that import's edges
  refuses the replacement as any edit whose edge no longer resolves does (version 7 section 6). A kept
  import's face references follow its face numbers as before.
- The state of a pair is set with the existing `setInterfaceState(doc, a, b, state)` (version 6 section
  7, `workspace-cad-physics.mjs`): `separated` or `bonded`, in a history entry of its own.

### 1.5 What Studio shows

The notice of the change (`cadOperationNotice`) replaces version 13's `contacts` `{appeared, lost}` by a
list, one entry per pair after the change and per pair before that has none, in body order:

```json
{"contacts": [
  {"before": "~inst4:body3|inst5:body2", "after": "~inst4:body7|inst5:body2", "status": "remapped",
   "state": "separated", "area_before_mm2": 200.0, "area_after_mm2": 180.0}]}
```

`before` and `after` are contact tags (version 6), `null` where a side has none; `state` is the state the
next run will use. Studio shows the list in the notice, puts `changed` and `ambiguous` rows first, and
offers for each of them **Keep separated** and **Make bonded**, each a `setInterfaceState`; choosing
either confirms the row. Once the user has chosen with `setInterfaceState`, the stored state is explicit
and needs no flag. An edit that brings a confirmed pair back into question flags it again.

**After a reopen.** The flags are not stored in the document (that would change its grammar), so on
opening a document Studio derives again what the document shows, so that a reopen never drops a
warning silently: every `interfaces` entry whose two bodies do not touch in the worker's reply is
listed with the status `inert` and flagged, and it is in the warning before a run (`state` `none`, since
the entry has no effect). The user clears it with **Remove** (`setInterfaceState` with `bonded`, which
deletes the entry) or by making the bodies touch again. This covers the `ambiguous` and `gone` rows
whose entries of the old IDs stay inert. It cannot cover a `changed` pair: its entry still applies to
two bodies that touch, and the geometry they touched over before is gone with the session. This is a
limitation of this stage; Studio asks the user to confirm every flagged row before saving, and says
that an unconfirmed `changed` row is not flagged again after a reopen.

A **dropped** entry (section 1.3) cannot be covered either. An `ambiguous` entry that was `separated`
and is dropped loses that state for good: after the change it is warned in the notice and before every
run of that session, but a reopen cannot derive it again, since the document no longer holds it. This
is a limitation of this stage too; Studio's prompt to confirm before saving covers the dropped rows as
well.

**Before a run.** While pairs are unconfirmed, Studio shows the warning `CAD_CONTACT_UNCONFIRMED`
beside the estimate, `params` `{"pairs"}`, one `{"contact", "status", "state"}` per pair: the pair's tag,
its status and the state the run will use, worded for example "ambiguous → bonded (default)". It does
not block the run (question Q6 of version 13 and the user's warn-only rule).

**Refusals.** Choosing a state for a pair that does not touch is refused by `setInterfaceState`'s
callers with `CAD_ID_UNKNOWN`, `params` `{contact}`; nothing else in this section refuses.

### 1.6 The record

A run started with unconfirmed pairs writes, in its record, the optional top-level key
`unconfirmed_contacts` after `versions`: the list of the warning's `pairs`. A record without it was run
with every pair confirmed or before this stage. Readers accept it or its absence; it is not part of what
a record means (comparison and reproduction ignore it, as `measured`), but it makes a result computed
with an unconfirmed carry-over traceable.

### 1.7 Registered cases

Each rule has an acceptance case, with the independent check named:

| Case | Change | Expected |
|---|---|---|
| RC1 | replace a part by `duplicateCadPart`'s copy; the condition whose face reference the replacement leaves unresolved (version 13 section 6) is resolved again onto the copy's face before the second run | every pair `kept`; every key of the record except `run`, `measured`, `document` and `instances` equals the run before bit for bit; `document` equals it except the replaced part definition's entry and the IDs that entry carries; `instances` (version 13 section 10) equals it except the replaced instance's `part` ID |
| RC2 | replace by a part 1 mm shorter | the pair `kept`, both areas listed, a `separated` pair stays separated |
| RC3 | replace by a part whose touching body has another ID | `remapped`, `separated` carried to the new IDs |
| RC4 | two symmetric candidate patches | `ambiguous`, nothing carried, the warning before a run, the record's `unconfirmed_contacts` |
| RC5 | the same body ID now touches on another face | `changed`, flagged |
| RC6 | the instance moved off the contact | `gone`, its entry stays with no effect |
| RC7 | a new touching pair | `appeared`, bonded |
| RC8 | `replaceCadFile` with the same text | every pair `kept` |
| RC9 | a wall of two slab instances held at two temperatures, run through RC3's replacement twice: (a) with the interface bonded, (b) with it `separated` | (a) the series resistance from the held faces' rates equals the run before the replacement and the closed form `R = Σ tᵢ/(kᵢ A)` (relative 1e-9; P1 reproduces one-dimensional conduction exactly); (b) a `separated` interface passes no heat (version 6 section 5): before and after, the interface's rate is exactly 0 and each held face's rate has an absolute value at most 1e-12 times the bonded wall's closed-form rate `ΔT / R`, and the state is carried to the new IDs |
| RC10 | patches placed just inside and just outside each edge of section 1.2 (centroid, normal, area): the normal edge and the upper area edge (a factor 2) on hand-made patches only, since touching solids cannot place a normal just past 1e-3 rad; the centroid edge and the lower area edge (a factor 0.5) on hand-made patches and on the worker's patches | each pair matches inside and does not outside |
| RC11 | RC4's replacement, saved without confirming, then reopened | the entry of the old IDs listed `inert` and the warning before a run again; after **Remove**, no flag |
| RC12 | `replaceCadFile` with a file whose solids are numbered differently (the same parts written again), one solid per product name | each import remapped to the solid with its names and occurrence; the notice lists `remapped` (old → new `item`); every face reference of a remapped import `unresolved` (`deleted`); section 1.3 matches the contacts after the remap; one Undo restores text and imports |
| RC12b | `replaceCadFile` with a file whose solid is the same at a changed size (same numbers, names and face count) | allowed; the import keeps its ID and its `item`, and section 1.3 matches its contacts (`kept` or `changed` by the area rule) |
| RC13 | a renumbered file with two solids of the import's names and occurrence, one of them meeting the old solid's volume and centroid | remapped to the one that meets them |
| RC13b | a renumbered file with two such solids, both or neither meeting the old solid | refused with `CAD_IMPORT` (`item` or `renumbered`), the document unchanged, `candidates` naming both |

## 2. The supported scale and accuracy

**Where.** `cad_support.md` (EN and KO) gains a section **Supported scale and accuracy**. It is written
by a script from the registered cases' records and the recorded runs, never by hand; the script is
deterministic (the same inputs give the same bytes), and CI regenerates it and fails when the page
differs. Each number on it comes from a record or a recorded-run file named with its commit; a value
with no recorded source is not allowed.

**What it states.**

- **Per physics and study kind** (steady heat, transient heat, electric, Joule, coupled Joule,
  structural, thermo-structural, coupled thermo-elastic, sweep) and **model type** (part document,
  assembly): the registered cases; the independent reference of each (a closed form, scikit-fem, or
  another named tool); the element sizes and the tetrahedra tested; the parts and instances tested; the
  error against the reference at each size and the observed order; and the largest run measured (its
  tetrahedra, wall time and peak memory). A cell without a registered case reads "no registered case",
  never a number.
- **The limits, as they are.** Version 13's limits for assemblies (64 instances, 32 part definitions,
  256 bodies) and version 12's (600 000 tetrahedra, the memory limit, 900 s a study), with no new limit.
- **The time and memory model, with what it does not promise.** The thresholds of version 12 before
  solving; the advisory per-path terms and the coupled advisory sum (version 14 section 9), the latter
  with the runs that set its factor; the typical iteration counts and the cases they were measured on; the
  memory cap during the solve: the watchdog on Linux with the `RLIMIT_AS` backstop, on macOS best effort
  with its measured overshoot and no backstop, on Windows provisional, with no passing record on macOS or Windows yet; and, per study
  kind, the time model's measured error band, the recorded wall time over the estimate's `time_s`
  (section 3.2).
- **Validity.** The shapes measured (the 4:2:1 plate, the 40:1 bar, the 10 mm cube), the platforms
  measured, and the commit each number comes from.

## 3. Estimates, the quality floor and the worker's time

The user decided six open questions of stage 7 on 2026-12-15; they land in this stage. Each subsection
states a decision and what it changes. None changes the document's grammar.

### 3.1 A boundary term in the expected tetrahedra

The expected tetrahedron count of version 6 section 8 (`6.3 × V / h³` for a uniform size) has no term
for the surface. A curved face sampled finer than the size, by the curve tolerance, gets locked boundary
triangles that the count does not expect. This was measured on X3 (NIST CTC-05, stage 7b) at the
default 0.1 mm tolerance. The curved faces keep 40 000 to 45 000 boundary triangles at every size, with
about 3.8 tetrahedra per boundary triangle. The meshed count is 1.88 times the expected count at h 8
and 10.0 times at h 20.

Since this stage the expected count is `6.3 × V / h³ + K × G`:

- **G** is the surface grading of the replayed PLC: the sum over each body's boundary triangles of
  `A × (1 / s² − 1 / h_b²) / 2`, where A is the triangle's area, s its longest edge capped at the body's
  size h_b = min(h, the body's `mesh_size`) of version 6 section 8. It counts the triangles the replayed surface has beyond one triangulated at the size, so a
  face sampled at the size adds nothing. The element check already needs that PLC (version 12
  section 8).
- **K = 20** tetrahedra per unit of G; since [version 16 section 21.3](cad_document_v16.md#213-how-the-tetrahedra-are-counted), which
  also counts flat surfaces, 14.859. On X3 the meshed excess over the volume term is 26.9 to 29.1
  times G at h 8 to 20. Over the 271 meshes of the CAD tests and the registered corpus, K = 20 leaves
  the 15 calibration meshes of version 12 section 15 at 0.79 to 1.85 times the count (on the kernel
  before MQ4; 1.854 with it). The parts with
  small curved features (MQ, MF, T and X3) go from up to 101 times the count down to 0.55 to 1.66
  times. K leaves the factor of version 12's calibrated estimate at 1.85; the MQ4 mesher kernel
  raised it to 1.86 (version 12 section 15).
- **With `mesh_size` faces,** the fine triangles of such a face are counted by both G and the octree
  excess of version 6 section 8, so each body adds the larger of its own two excesses, not their sum:
  the count is `6.3 × V / h³ + Σ_b max(6.3 × E_b, K × G_b)`, with E_b the octree excess counted in body
  b. A body without such a face nearby (E_b = 0) adds its full `K × G_b`.
- **Not adopted:** a term proportional to the number of boundary triangles B. The explanatory fit
  on X3, 3.7 to 3.9 per triangle, over-counts the planar faces that are already triangulated at the
  size: with 3.8, 87 of 176 corpus meshes fall below 0.70 times the count.
- **Open:** two coarse plain boxes (PR11 at h 5, EL4 at h 4) mesh to 2.21 to 2.24 times the count with
  or without G, and H4 at h 2 to 1.92 times (2.05 without G). Applying the coverage rule (every measured
  run at most 0.95 of the calibrated estimate) to the whole corpus would need a factor of about 2.36.
  That is decided separately. The term also over-counts: 12 meshes fall below 0.70 times the count,
  the lowest MQ12 at h 2 (0.55 times), all far below the element limit.

The term raises the count that `CAD_MESH_LIMIT` `elements` compares with 600 000. A registered case
that the new count would refuse is reported to the coordinator before the change lands. With K = 20
none is. The largest count the term changes is X3's at h 8, about 260 000. The largest on the
corpus stays 403 200 (TH1c, no grading).

### 3.2 The time model keeps its coefficients

Version 12's time model (section 15) and version 14's typical iteration counts stay as they are. The
estimate's time only warns since stage 7b (version 14 section 9), so a wrong time gives a wrong warning,
not a refusal. Section 2 publishes, per study kind, the measured band of the recorded wall time over the
estimate's `time_s`, from recorded runs only. The runs recorded so far show both directions:

- **Steady heat on 256 bodies** takes 1.30 to 1.62 times the estimate at h 3 to 1.8, with meshing 85 to
  88 % of the time. A second machine gave 1.19 times after its machine factor of 1.20.
- **Structural** takes 0.92 to 1.15 times the estimate.
- **Steady coupled Joule** is over-estimated about 7 to 8 times, because the estimate multiplies a
  conservative single-solve model by the typical count of 8. The recorded runs at h 0.46 to 0.285 took
  7.5 to 7.8 times as long as the same runs with constant σ.

A refit of the coefficients is after stage 7c. It would cover each study kind, add a meshing term per
boundary triangle (section 3.1), and use a coupled run's measured cost per iteration.

### 3.3 X3 is not held to the K2 floor

The K2 floor (the smallest `V / h³` at least 1e-6, stage 5a) is not applied to X3 (NIST CTC-05). X3's
0.205 mm feature beside its curved faces sets the smallest `V / h_loc³`, measured on the
worker `52efef34b` as the mesh check computes it: 1.85e-6 at h 8, 9.61e-7 at h 10, 1.31e-7 at h 12,
6.73e-8 at h 15 and 1.08e-7 at h 20. It meets the floor at h 8 only, falls 4 % short at h 10 and 8 to 15
times short at h 12 to 20, while every size meshes (295 000 tetrahedra at h 8 to 202 000 at h 20) and
solves, far above Studio's sliver refusal below 10⁻¹² (version 6 section 8). The floor is a quality
heuristic, not a bound on correctness, so applying it would refuse sizes that work. The smallest `V / h³` of
each X3 size is recorded instead (version 9 section 7). The case X3a's expectation is amended to
match.

### 3.4 X3's worker time is a registered timing case

Version 7's worker limit, 20 s plus 3 s per MiB of file text, is 20.94 s for X3's 326 817-byte file.
The timing case measures X3's margin against it. Section 3.6 raises the limit of the replay for meshing
alone, which for X3 becomes 30.94 s. After the worker's speed fixes (stage 7b, `f833b67b0` and `4a9583e07`), X3's replay for
meshing at h 8 takes 13.9 to 14.4 s under load and 8.2 s idle on one test machine. That is a margin of
about 1.45 under load, and the margin on slower runners is unknown.

A registered timing case meshes X3 at h 8 and fails when the worker's time exceeds 0.8 of that limit,
16.75 s. The case runs on Linux, macOS and Windows in the CI workflow that runs CAD on those systems,
so the margin is measured on each and drift is caught before the limit is reached. The threshold
stays 16.75 s under section 3.6, so the case still guards X3's margin below version 7's limit. It is an
absolute drift alarm: it does not follow the `--plc` limit.

### 3.5 One typical iteration count per study kind

The estimate keeps one typical iteration count per study kind (version 14 section 9), not one per
material, table or relaxation. A coupled thermo-elastic interval takes 6 iterations for a free steel
body. A synthetic free body at relaxation 0.5 takes 7 to 8 (71 over 10 intervals), and a held body takes
2 (stage 7b). Transient coupled Joule takes 9 per interval and steady coupled Joule 8.
Predicting the count from the material would need the restraint, which the estimate does not know
before solving, and the restraint alone changes the count threefold. The worst case at the iteration
limit is already shown beside the typical time, and the time only warns.

### 3.6 The replay for meshing waits 30 s

This is a looser limit, with the user's approval. The bound on F stays at 400 (version 9 section 7,
version 12 section 8). Studio now waits up to 30 s plus 3 s per MiB of file text for the worker's
replay for meshing (`--plc`). Every other worker request keeps version 7's 20 s plus 3 s per MiB.
Stage 8 raised both to 60 s plus 3 s per MiB ([version 7 section 10](cad_document_v7.md)).

**Why.** The F = 400 case's replay for meshing has little margin below 20 s, and it has failed on CI:
- It took 21.7 s on one CI run, which still passed.
- It ended in the 20 s timeout on another (the installed-tests job, run 49247285607).
- It took 21.8 s on macOS.
- After the worker's speed fix (`4a0a33f4b`) it takes 16.4 to 17.8 s in the coordinator's container and
  9.5 s in another.
- It is not measured on Windows.

Lowering F would refuse models that have meshed since stage 5d. Raising the wait only for this request
costs only waiting time on the largest models.

**What else it changes.**
- A model whose free-form faces take 20 to 30 s, such as version 9's twenty-turn helix at 23 to 24 s,
  is no longer refused by the timeout. The acceptance run measures the helix at h 1 under the new
  limit and records the result as a measurement, not as a new expectation.
- The timing case of section 3.4 keeps its own threshold.
- The F = 400 case is rerun on Linux, macOS and Windows.

## 4. Who changes what

| Part | Changes |
|---|---|
| Schema and editing | This page (EN and KO); the generator of section 2 (`tools/cad_support_page.py`) and its check |
| Contact pairs | Section 1 apart from the worker's patches: the matching of section 1.2 and the statuses of 1.3 in `workspace-cad-assembly.mjs` (`cadContactNotice`), `replaceCadFile`, the notice's `contacts` list and its dropped rows, the record readers' `unconfirmed_contacts`, Studio's rows, choices and warning before a run, the record's key in the results, and the cases RC1 to RC11 |
| Worker | Protocol 10: the patch of each contact (section 1.1), in part document and assembly replies; the boundary-triangle count B of the replayed PLC (section 3.1) |
| Solve | The run request's unconfirmed pairs written to the record; the timing and memory columns of section 2 from recorded runs; the fit of `c_b` and the refitted factor (section 3.1); the 30 s wait for `--plc` (section 3.6; `plc_time_limit` in `cad_replay.py`, done in `52efef34b`) |
| Studio | Links to section 2 from the estimate |
| Acceptance | Running the contact-pair cases RC1 to RC11 as acceptance; the inputs of section 2's generator (its inventory); X3a's expectation without the K2 floor (section 3.3); X3's timing case on three systems (section 3.4); the F = 400 case on three systems, and X3a's stated limit (section 3.6) |

## 5. Questions for review

All answered by the coordinator (2026-12-15): no new document version; the operation for a STEP file
is new (`replaceCadFile`) and the state of a pair reuses `setInterfaceState`; the warning does not block
and names the state a run will use, and the record keeps the unconfirmed pairs; the tolerances of
section 1.2 are starting values; no new limits.
