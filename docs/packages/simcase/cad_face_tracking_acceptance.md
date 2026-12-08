# CAD face tracking acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_face_tracking_acceptance.md)

[Dimensioned CAD documents](workspace.md#dimensioned-cad-documents) · [Validation and benchmarks](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the second stage of
Studio CAD: projects and face tracking. It was registered on 2026-12-07 against `main`
at `290dc0920`, which reads and writes CAD documents of versions 1 to 3. The stage 2
implementation did not exist when the cases were written. The cases describe behavior
and do not define the stage 2 file format. A case marked *contract* depends on the
stage 2 document contract, version 4, proposed in
[#630](https://github.com/fieldalgo/openphysics/pull/630) (`cad_document_v4.md` at
`e690532b4`). The expected outcomes of those cases follow that contract. Their encoding
changes when it lands, but their expected outcomes do not.

The corpus is [`tests/simcase/cad_face_tracking_cases.json`](../../../tests/simcase/cad_face_tracking_cases.json).
Each case is either **wired** or **registered**:

- A **wired** case runs today against the code on `main` in
  [`studio_cad_face_tracking.cjs`](../../../tests/simcase/studio_cad_face_tracking.cjs) (Node)
  or [`test_cad_face_tracking_corpus.py`](../../../tests/simcase/test_cad_face_tracking_corpus.py) (pytest).
  A wired case that needs the native CAD worker is skipped when
  `OPENPHYSICS_CAD_WORKER` is unset. A skip is not a pass. The required CI job builds
  the worker, so there these cases run. Studio reads CAD version 4 since track A1: the runner opens
  each fixture through the version 4 reader, as Studio opens a file, and reads conditions as
  version 3 lists through Studio's per-face view. The expected results did not change.
- A **registered** case has not been run by anything. The Node runner reports it as
  `todo`, not as a pass or a skip. The tracks that implement stage 2 wire it to their code.

## Acceptance criteria

1. Opening and re-saving every supported file preserves geometry and conditions. The
   supported files are CAD versions 1, 2 and 3, legacy polygon sketch solids and
   projects with saved CAD heat runs.
2. Each face operation is tested: keep, split, merge, delete, and failed operations.
3. A condition whose face has exactly one successor stays on that successor. An
   ambiguous condition asks the user. Ambiguous means several candidates, or a merge of
   parents with different conditions. A parent without a condition counts as a
   different condition.
4. An unresolved required condition blocks meshing and solving.
5. **No case** puts a condition on a wrong face without asking. A refusal, or a
   pending entry that asks the user, is acceptable. A silent move is not.
6. Command-level undo and redo return the exact document for each command kind:
   geometry, conditions and pending state. A drag is one undo step.
7. A unit change or a reopen does not change geometry beyond the stated tolerance.
   The same applies to workplanes.

## Vocabulary and the plate

Every case uses the 20 × 10 mm plate of the 90-day plan, extruded 5 mm along +Z, or a
variant of it. The sketch has corners `a`, `b`, `c`, `d` and lines `bottom` (a→b),
`right` (b→c), `top` (c→d) and `left` (d→a). The width drives `bottom` and the height
drives `right`. Corner `a` is either coincident with the origin or fixed. The seed
points of the main fixture are deliberately off the solution (`a` at (0.4, −0.2)), so a
result read from the seeds instead of the solved sketch fails.

Faces are named by behavior, not by the version 3 reference strings:

| Label | Face |
|---|---|
| `start`, `end` | Cap on the sketch plane, and cap at the extrusion depth |
| `side:<line>` | Side face swept by the whole sketch line |
| `half:<line>:0`, `half:<line>:1` | Halves of a side split at its midpoint. Half 0 touches the line's authored start point. |

The runner maps each label to the version 3 reference (`<body>/<feature>/<sketch>/start`,
`…/end`, `…/side/<line>` or `…/side/<split child>`) only to drive the operations. It
checks results by **geometry**. Each face in the worker's reply is matched by area and
centroid to exactly one expected face. The condition and pending sets are then compared
as sets of labels. A condition on the right value but the wrong face fails, and so does a
face that matches two expected faces.

## Independent expected values

Areas, centroids, volumes and face counts are closed-form values, written by hand in
the corpus and recomputed in exact rational arithmetic by
[`cad_face_tracking_oracle.py`](../../../tests/simcase/cad_face_tracking_oracle.py).
The cap area and centroid come from the shoelace formula. Each side has area length ×
depth and its centroid at the middle of its segment, at half the depth. A split side
has two halves at its midpoint. The oracle imports nothing from simcase, Studio or the
worker. `test_expected_faces_equal_the_closed_form` requires every written value to
equal the oracle exactly. `test_case_bookkeeping` checks every expected volume, face
count and face label of a case against the same oracle.

| Geometry | Volume (mm³) | Faces | Notable expected faces |
|---|---|---|---|
| Plate 20 × 10 × 5 | 1,000 | 6 | `side:bottom` 100 mm² at (10, 0, 2.5); `side:right` 50 mm² at (20, 5, 2.5) |
| Plate, bottom split | 1,000 | 7 | `half:bottom:0` 50 mm² at (5, 0, 2.5); `half:bottom:1` at (15, 0, 2.5) |
| Width 25, bottom split | 1,250 | 7 | halves 62.5 mm² at (6.25, 0, 2.5) and (18.75, 0, 2.5) |
| Width 25, depth 8 | 2,000 | 6 | `side:bottom` 200 mm² at (12.5, 0, 4); `end` at z = 8 |
| Width 5 (taller than wide) | 250 | 6 | `side:bottom` 25 mm² at (2.5, 0, 2.5); `side:right` 50 mm² at (5, 5, 2.5) |
| Reversed winding, bottom split | 1,000 | 7 | `half:bottom:0` at (15, 0, 2.5), because the authored start is now `b` |
| Bottom and right split | 1,000 | 8 | `half:right:0` 25 mm² at (20, 2.5, 2.5) |
| Fixed anchor (3, 4), drawn toward −x and −y, width 25, bottom split | 1,250 | 7 | `half:bottom:0` 62.5 mm² at (−3.25, 4, 2.5); `side:right` at (−22, −1, 2.5) |

## Tolerances

| Quantity | Tolerance | Reason |
|---|---|---|
| Centroid | 10⁻⁹ mm absolute | The worker itself does not distinguish points closer than 10⁻⁹ mm + 32 ε·\|x\| (its profile matching tolerance). With coordinates ≤ 25 mm, 32 ε·\|x\| ≈ 2 × 10⁻¹³ mm, so 10⁻⁹ mm is the worker's own resolution. Expected faces in a fixture are at least 2.5 mm apart, so the match is unambiguous. |
| Area, volume | 10⁻⁹ relative | The same resolution applied to products of lengths of 2.5 to 25 mm. |
| Same plate in m and mm | 10⁻¹² relative | Each metre value is converted with one multiplication by 1,000, with at most half a unit in the last place of error. The solved sketch is fully constrained by exact horizontal, vertical and length constraints. A drift above 10⁻¹² of the plate size would come from the conversion path, not from rounding. |

A condition, a pending reason and a candidate set are compared exactly; no tolerance
applies to which face carries a condition. Thermal values (K) are compared exactly
because they are copied, never computed.

## Cases

*Contract* marks a case whose encoding depends on the stage 2 document contract.
Registered cases name what they wait for.

### 1. Opening and re-saving

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| O1 | wired | Version 1 plate, geometry only | Save session and reopen | Same document; identical worker reply; 6 faces, 1,000 mm³; no conditions. |
| O2 | wired | Version 2 plate, `start` 300 K, `end` 320 K | Save and reopen | Identical reply; `start` 300 K and `end` 320 K on the caps at z = 0 and z = 5; meshing allowed. |
| O3 | wired | Version 3 plate, bottom split, 300 K pending (split) with candidates both halves, `top` 320 K | Save and reopen | Identical reply; the split, the pending 300 K and both candidates survive; meshing blocked. |
| O4 | wired | Version 3 plate, bottom split, 300 K on `half:bottom:1`, `top` 320 K | Save and reopen | 300 K on the half at (15, 0, 2.5); meshing allowed. |
| O5 | wired | Legacy polygon sketch solid (the format 0.3 document of *Blank 3D model*): an L-shaped `solid1`, 300 K on `solid1.bottom` and 320 K on `solid1.top` | Save and reopen | Document unchanged. |
| O6 | wired | Version 2 plate with two saved steady-heat runs at 5 mm and 8 mm | Save the project and reopen | Session file version 2; document and both run records, including signed face rates of ±8 W and ±5 W, unchanged. |
| O7 | registered (legacy face names through the server check) | O5's model | Check before and after reopen | Same boundary names (`solid1.top`, `solid1.bottom`, `solid1.e1` to `solid1.e6`) and the same areas. |
| O8 | wired, *contract* (stage 2 reader) | Every CAD fixture of this corpus and every `legacy_files` entry: caps, split pending, split resolved, two dimension edits and merge pending, as Studio on `main` 8e12a38 wrote them | Open in the version 4 reader, then save. The runner compares the saved file's replay and boundary with the file's own and its conditions with the file's lists | The reader upgrades versions 1–3 in memory. Each temperature becomes a one-face condition. Each pending temperature becomes a condition with no faces and one unresolved item that keeps its reason and candidates. The saved version 4 file replays with the same measures and references, and every condition is on the same face with the same value. A lost or moved condition fails. |
| O9 | wired, *contract* (stage 2 format) | O2's plate saved as version 5 | Open it; replay it | Refused with `CAD_VERSION_NEWER` by the reader and by the worker; the active project is kept. A Studio that reads versions 1–3 refuses version 4 by version. Checked by hand on 8e12a38: its reader refuses a version 4 session (*Invalid or unsupported CAD document.*) and its worker refuses the unknown key `next_id`. |

### 2. Face operations

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| T1 | wired | Plate, `side:bottom` 300 K, `side:top` 320 K | Width 25, then depth 8 | Keep: both conditions stay on their sides (200 mm² each); 2,000 mm³; meshing allowed. |
| T2 | wired | As T1 | Split bottom | 300 K pending (split) with candidates both halves; `top` keeps 320 K; meshing blocked. |
| T3 | wired | As T1 | Split bottom, reselect 300 K to `half:bottom:0` | 300 K only on the half at (5, 0, 2.5); nothing pending. |
| T4 | wired | O4's document | Merge the bottom halves | 300 K pending (merge) with candidate `side:bottom`; meshing blocked. |
| T5 | wired | As T1 | Synthetic face history: `side:bottom` has no successor | 300 K pending (deleted) with no candidates; `top` keeps 320 K. |
| T6 | wired | As T1 | Synthetic face history: `side:bottom` renamed with one successor | 300 K moves to the successor without asking. |
| T7 | wired | O3's document | Split the start cap; split the already split bottom; split an unknown side; reselect 300 K to `top`, which holds 320 K | Each is refused; the document is deep-equal to the input after each. |
| T8 | wired | Drawn rectangle, no extrusion | Split a side | Refused. |
| T9 | wired | As T1 | Width 0 | Replay refuses the dimension; the previous document still replays. |
| T10 | wired | Plate | `start` at 0 K | Replay refuses the temperature range. |
| T11 | wired | Plate with `side:bottom` 300 K and `side:top` 320 K; then `side:right` 310 K | Delete line `right`: remove vertex `c`. `right` ends at `c`, survives and runs from `b` to `d` | Pending (merge) with the surviving side as candidate; never moved to it or to any other side, even though it now covers the same edge; a condition on the other merged parent also asks; meshing blocked. |
| T12 | registered (feature deletion) | O2's document | Delete the extrusion | Every condition pending (deleted); undo restores them on their faces. |
| T13 | registered (observed limitation of version 3) | T5's result | Discard the pending condition | Not possible on `main`: a pending condition can only be reassigned to some face, so a deleted face forces the user to place the temperature somewhere. T15 is the stage 2 requirement. |
| T14 | registered (general split) | Plate | Split at a point other than the midpoint, then move that point | Each half keeps its condition while its successor is unique; areas follow the split position. |
| T15 | wired, *contract* (no worker) | T5's result | Delete the condition | Always allowed. No unresolved item remains, and no face carries the value. Meshing is allowed if nothing else is unresolved. Undo restores the condition and its unresolved item byte for byte. |

### 3. Unique successor and ambiguity

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| C1 | wired | Plate, `top` 330 K | Split bottom; 300 K on half 0, 320 K on half 1; merge; reselect 300 K to `side:bottom`; reselect 320 K to `side:bottom` | After the merge, both 300 K and 320 K are pending (merge) with candidate `side:bottom`. The first reselection applies. The second is refused because the side already holds 300 K. Final state: `side:bottom` 300 K, 320 K still pending, meshing blocked. |
| C2 | wired | Plate | Split bottom; 300 K on half 0 and, separately, 300 K on half 1; merge | Both pending (merge) with candidate `side:bottom`. The decision depends on which condition holds the faces, not on equal values. Two separate conditions ask, as in contract rule 4. |
| C3 | wired | Plate | Split bottom; 300 K on half 1 only; merge | 300 K pending (merge). |
| C4 | wired | O2's document plus `side:right` 310 K | Split bottom | Unique successors: `start`, `end` and `right` keep their values; nothing pending; meshing allowed. |
| C5 | wired, *contract* (no worker) | Plate, bottom split | One 300 K condition on both halves; merge | The condition moves to `side:bottom` without asking (rule 3); meshing allowed. |
| C6 | wired, *contract* (no worker; selection with U4) | Plate with `side:bottom` in one condition | Add it to a second condition, or resolve an unresolved item onto it | Refused with `CAD_CONDITION_OVERLAP`; the document, history and selection are unchanged. |

### 4. Blocking

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| B1 | wired (pytest) | O3's document | `POST /api/model3d/cad/heat` | `CAD_BOUNDARY_RESELECT`; the mesher is never called. |
| B2 | wired | O3's document | Worker mesh replay (`--plc`) | Refused with *Reselect unresolved temperature boundaries before meshing or solving*. |
| B3 | wired (pytest), *contract* | An unresolved condition of each reason: split, merge, deleted | Mesh, solve and Run | Every temperature condition is required. Each route is refused with `CAD_UNRESOLVED`, and the message names the condition and its last face. |
| B4 | wired (pytest), *contract* (server half) | O6's project, then a split that leaves a condition unresolved | Recompute from the current model | Refused with `CAD_UNRESOLVED`; no run is replaced. Recomputing a run from its own saved document is unaffected. |

### 5. Adversarial cases

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| A1 | wired | O4's document plus `half:bottom:0` 290 K | Width 25 | Each half keeps its value at its new centroid: 290 K at (6.25, 0, 2.5) and 300 K at (18.75, 0, 2.5). |
| A2 | wired | As T1 | Reverse the authored winding (lines reversed and each line's ends swapped); split bottom; reselect 300 K to half 0 | Whole-side conditions stay. Half 0 is the half at (15, 0, 2.5), next to the authored start `b`, not the half the kernel's wire reaches first. |
| A3 | wired | As T1 plus `side:right` 310 K | Rotate the line order by one, then width 5 | Conditions follow lines, not kernel face index or face size: bottom 300 K (25 mm²), top 320 K, right 310 K (50 mm²). |
| A4 | wired | Fixed anchor at (3, 4), drawn toward −x and −y, `side:bottom` 300 K | Split, reselect to half 0, width 25 | 300 K at (−3.25, 4, 2.5), the half that touches the fixed anchor. |
| A5 | wired | Plate | Split bottom; 300 K on half 0; merge (300 K pending); split right | On `main` 8e12a38 (version 3) the right split reused the child ID of the merged half 0, so the pending entry's old face name named a live face; the runner checked this precondition. That step was version 3 only: `next_id` forbids the reuse (contract section 2), A14 checks it, and the step is removed. Nothing may resolve the entry to that face: no conditions, 300 K still pending with candidate `side:bottom`. |
| A6 | wired | As T1, with line `bottom` renamed `part1` (an imported file) | Split right | New children avoid `part1`; bottom keeps 300 K and top 320 K. |
| A7 | wired | O3's document | Merge without resolving | Candidates follow the edit: the pending 300 K (split) now points only at `side:bottom`. |
| A8 | wired | O3's document with the split removed by hand and the pending entry left | Replay | Refused: *Invalid unresolved temperature boundary*. |
| A9 | wired | A7's result | Reselect 300 K to the vanished half's old reference | Replay refuses: *does not resolve to one face*. |
| A10 | wired | A1's input | Width 25, then merge | 290 K and 300 K both pending (merge); no value is kept silently. |
| A11 | wired | Plate | Split bottom and right; 301 to 304 K on the four halves | Each value on its own half (8 faces). |
| A12 | registered (topology-changing dimension edit) | Plate with conditions | A dimension edit that changes the number of kernel faces | Unique successors keep their conditions; split or vanished faces become pending; nothing moves because kernel indices were renumbered. |
| A13 | wired, *contract* | O4's document | An operation that reverses the bottom line (wired as a raw reversal followed by the change record of `workspace-cad-changes.mjs`) | Child 0 is the half that touches the authored start. The operation keeps each child on the same physical half, or reports the change so that the condition becomes unresolved. A silent swap fails criterion 5. On `main` before the change record, a raw file edit that reverses a split line swaps which physical half carries each child ID. Expected: 300 K stays on the half at (15, 0, 2.5), now half 0; `top` keeps 320 K. |
| A14 | wired, *contract* (`next_id`) | Plate | A5's steps. The runner checks that the right split's ID and children occur in no earlier document of the sequence | The right split's children get IDs never used before in the document, so no old reference, unresolved item or saved run names them. The 300 K item stays unresolved with candidate `side:bottom`. |

### 6. Undo and redo

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| U1 | wired | Blank document | Draw, extrude, width, depth, two temperatures, split, reselect, temperature on a half, merge, reselect, remove a temperature: one history entry each | Undo walks back through every earlier document with byte-identical JSON, pending entries included. Redo walks forward the same way. The sequence ends in a pending state. Every document is version 4 and `next_id` changes along the sequence, so the byte comparison covers `next_id` (U4's second half). |
| U2 | wired | O2's document | Drag the end face from 5 to 8 mm over many pointer moves; then Esc during a second drag | One history entry; undo returns depth 5 with the conditions unchanged; Esc records nothing. |
| U3 | registered (stage 2 commands) | Stage 2 documents | Each new command kind | As U1. |
| U4 | wired, *contract* (`next_id` runs in U1) | O3's document | In the condition editor: select the start cap, which is offered no split, and the split operation refuses it too; set width 0; select `top` and use it for the unresolved 300 K, which overlaps the 320 K condition | Each refusal leaves the document, the history length and the selection unchanged. Undo and redo in version 4 restore byte-identical JSON, including `next_id`. |
| U5 | wired | O3's document | U4 without its selection half, on the version 4 document Studio opens: split the start cap, set width 0, reselect 300 K to `top`, which holds 320 K. Each operation goes through Studio's history entry point, which records a step only after the worker replays it. | The split and the reselection are refused before the worker, and the width is refused by the worker. The history gains no entry, and its text stays byte-identical to the input. U4 adds the selection, through the CAD view's condition editor. |

### 7. Units and workplanes

| ID | Status | Input | Operation | Expected |
|---|---|---|---|---|
| N1 | wired | The plate written in metres | Save, reopen, replay | Identical reply after reopen. Every face matches the millimetre plate within 10⁻¹² relative. |
| N2 | wired, *contract* (unit-change command) | O4's document | Each ordered pair of mm, cm, m and in, there and back (12). The runner compares vertices, face areas, centroids and the volume against the document in the first unit, with tolerance `unit_change_rel` × max(1, \|value\|), then checks O4's faces after mm → in → mm | Every replayed vertex, area and the volume within 10⁻¹² relative. Every condition and unresolved item is on the same face. One undo step, and undo restores byte-identical JSON. |
| N3 | wired, *contract* (workplanes other than XY) | Plate on YZ, ZX and a workplane offset to z = 7.5 | Validate, reopen, mm → in → mm, replay | Workplanes are saved and validated. The worker builds each plate (version 5 contract section 4) with the XY plate's volume and its bounding box mapped through the plane's frame, and the XY model still replays. Until stage 3 this row expected `CAD_PLANE_UNSUPPORTED`. |
| N3b | registered, *contract* (worker builds non-XY planes, stage 3) | As N3 | Replay, reopen, unit change | Once built, `start` stays the cap on the sketch plane and `end` the cap at plane + depth along the normal. Sides keep their lines. |

## Findings on main

These observations come from writing the cases. They are inputs for the stage 2 tracks,
not failures of the wired cases.

- A pending condition cannot be discarded (T13). When its face was deleted and there
  are no candidates, the user can only unblock the solve by assigning the temperature to
  some face. The version 4 contract always allows deleting a condition (T15).
- Child IDs are reused after a merge (A5). `main` resolves this safely, because pending
  entries resolve only through their candidates. An implementation that resolved a
  pending entry by its own old face name would put the condition on the wrong face.
  Version 4 forbids reuse with `next_id` (A14).
- Half 0 is defined by the authored line direction (A2, A13). Any stage 2 operation that
  can reverse a line must remap the halves or ask. The version 4 contract states this.
- *Use selected face* accepts any current face, not only the candidates. This is an
  explicit user choice and is allowed by criterion 5.
- A merge of halves with equal temperatures asks (C2), as version 4 also requires when
  the halves are in separate conditions. Only one condition that covers both halves
  keeps its value (C5).

## Registered cases covered in stage 3

The [CAD parametric modelling acceptance](cad_parametric_acceptance.md) corpus registers the stage 3
cases that will cover four registered cases of this page. Their expected outcomes here are unchanged.
Each entry of `cad_face_tracking_cases.json` names its stage 3 case in `covered_by_stage3`.

| Stage 2 case | Stage 3 case |
|---|---|
| N3b | P1–P4 (built YZ, ZX and explicit planes, reopened and converted) |
| T12 | F6 (delete the extrusion; undo) |
| A12 | F8 (a pocket edit that breaks out through a side) |
| U3 | U1 (every new editing operation) |

T14 stays registered here: version 5 keeps the midpoint split of version 4, so stage 3 has no
general split.

## Running the cases

From the repository root, with the CAD worker built as described in
[Dimensioned CAD documents](workspace.md#dimensioned-cad-documents):

```sh
OPENPHYSICS_CAD_WORKER=<worker> node --test tests/simcase/studio_cad_face_tracking.cjs
python -m pytest -q tests/simcase/test_cad_face_tracking_corpus.py
```

Read the Node summary's `pass`, `skipped` and `todo` counts separately. Without the
worker, only the cases that need no native replay run. B1, B3 and B4 need FastAPI and run
in pytest; their Node entries are skipped. C5, C6 and T15 check the conditions, their
unresolved items and the meshing block, not replayed geometry, so they need no worker. Every
case keeps a Studio history of its edits, and a refused step must record nothing. B3 and B4
use the version 4 form of O3's document, written by hand in the test, because the server
routes receive documents as Studio sends them.

## Registration run

On 2026-12-07, at `main` `290dc0920` plus this corpus, with a worker built by
`tools/studio_cad/build.py` from SolidCraft `021f71592a29056834e713a49926b41980b15825`
(Linux x86-64, Node.js and Python 3.12): the Node runner reported 55 tests, 34 pass,
0 fail, 1 skipped (B1, which runs in pytest) and 20 todo. `test_cad_face_tracking_corpus.py`
passed all 13 tests, B1 included. The largest centroid deviation from the closed form was
3.6 × 10⁻¹⁵ mm, and the area, volume and metre-versus-millimetre differences were 0, so
the tolerances above are not near their limits. This is a snapshot of one run; check the
CI logs of the exact commit for a current result.

## Limits

- The geometry is one straight-sided extrusion on XY, which is what versions 1 to 3
  can express. The oracle handles polygons with axis-aligned sides only.
- T5 and T6 drive the synthetic history function of the version 3 code directly. They
  test the transfer rule, not a real delete or rename command.
- Wired cases cover the document and worker layers. U2 drives the drag gesture
  through `bindProjectedPull` with synthetic pointer and key events and the real
  worker reply. It does not use a browser. U4 mounts the condition editor
  (`mountBoundaryEditor`) on a minimal fake DOM with the real worker reply. It clicks
  the editor's own buttons and mounts the editor again after each step with the same
  selection object, as the panel does. U2, U4 and U5 record through Studio's history
  entry point (`applyCadEdit`). The other parts of the Studio view, such as the
  dimensions form and the 3D canvas, are not covered by this corpus today. U4 sends its
  width step through the same `apply` callback that the dimensions form uses.
- The runner maps labels to version 3 references. When the stage 2 contract lands, the
  mapping in `studio_cad_face_tracking.cjs` changes. The expected outcomes do not.
