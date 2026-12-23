# CAD parametric modelling acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_parametric_acceptance.md)

[Dimensioned CAD documents](workspace.md#dimensioned-cad-documents) · [CAD document version 4](cad_document_v4.md) · [CAD face tracking acceptance](cad_face_tracking_acceptance.md) · [Validation and benchmarks](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the third stage of Studio CAD:
basic parametric modelling. It was registered on 2026-12-08 against `main` at `7ad1f87`, which
reads and writes CAD documents of version 4. No stage 3 code existed when the cases were written.
The cases follow the version 5 document contract proposed in
[#649](https://github.com/fieldalgo/openphysics/pull/649) (`cad_document_v5.md` at `b631af1`).
Writing the cases raised five questions about the draft (**Q1** to **Q5** below). The contract
answers them at `b631af1`, and the cases follow the answers. When the contract lands, the encoding
of the fixtures may change, but the expected volumes, areas, centroids, diagnostics, refusal
codes and condition outcomes do not.

The corpus is [`tests/simcase/cad_parametric_cases.json`](../../../tests/simcase/cad_parametric_cases.json).
It has 100 cases. Each case is either **wired** or **registered**:

- A **wired** case runs today against the code on `main`, in
  [`studio_cad_parametric.cjs`](../../../tests/simcase/studio_cad_parametric.cjs) (Node).
  All 100 cases are wired (97 run in Node, 3 in pytest). Two pin behaviour that stage 3 must keep: a
  box drawn from a blank document
  with its volume before and after dimension edits (S0), and meshing of the stage 2 shape class
  (M0). The schema work wired the feature list refusals R8–R10b and R18 and the version cases V2, V3 and V6,
  which run the document operations and the reader without the worker. R8–R10b and R18 check that
  the document and a Studio history are unchanged: the operation runs on the history's document and
  what it returns is recorded, as in stage 2's history cases. Studio's own entry point for feature
  tree edits and the selection are checked by R15. V6 checks the session save and the
  reader; the recompute path itself is the Studio editing work's. The worker sketch work wired the sketch diagnostics G1–G5 and
  their save and reopen (V7), which replay their fixture in the worker, and the plates on `YZ`, `ZX`
  and explicit planes (P1–P4), rebuilt from a blank document with the schema work's steps, reopened and
  converted mm → in → mm, each checked face by face, and the refusals of a feature on an
  under-constrained or redundant sketch (G6, G7) through Studio's refusal path. The worker feature work wired the meshing
  scope of the worker's `--plc` replay (M1, M2, M4 and M6), and, on top of the schema work's document steps,
  the feature refusals (R1–R7, R11, R13, R16, R17, R19, R20, P9b), the face tracking cases F1–F5 and
  F7–F12 (conditions carried through each edit by the change record of both replays), S18, G8, M3,
  V1 and V4, and the geometry cases S1–S16, S7b–S7e and P5–P9. Each geometry check matches every
  face by surface, area and centroid and checks its reference (none for a merged face or a piece),
  and checks each hole's diameter from its wall and from its removed volume. A refusal comes from the document reader or from the worker's replay of the edited
  document; only a document that replays is recorded. The Studio editing work wired the Studio interaction cases on
  Studio's own code: G9 words the worker's diagnostics of G1, G4 and G5 through the sketch panel's
  functions; G10 draws lines with the sketcher's snap and edit functions, each recorded through
  Studio's edit entry point; R15 does every refusal of R1–R14 and R16–R18 through the feature list or Studio's one
  edit entry point (`runCadEdit`) with a face selected; D1–D5 drive the face drag through the CAD
  view's gesture binding with synthetic pointer and key events, as stage 2's U2 did. A refused step
  whose `unchanged` names the selection (U2 and the refusal cases) is also done through Studio's path. The heat cases M5, M7 and M8 need Studio's
  heat route, so pytest runs them
  ([`test_studio_cad_parametric_heat.py`](../../../tests/simcase/test_studio_cad_parametric_heat.py)):
  each reads its steps from the corpus by ID, runs the heat steps through the route and every other
  step in Node exactly as the Node runner does. Their `runner` key names the test, and the Node
  runner skips them with that name. A wired case that needs
  the native CAD worker is skipped when `OPENPHYSICS_CAD_WORKER` is unset. A skip is not a pass.
- A **registered** case has not been run by anything. The Node runner reports it as `todo`, not
  as a pass or a skip, and names the work it waits for. No case is registered now: the work
  that implements stage 3 wired every case to its code: the schema and feature list, the worker's
  sketches and planes, the worker's features and face sources, and Studio
  editing. A case added later starts as registered.

[`test_cad_parametric_corpus.py`](../../../tests/simcase/test_cad_parametric_corpus.py) (pytest)
checks the corpus itself: every expected value against the oracle, the bookkeeping and both pages.
It runs no Studio or worker code and prints how many cases are registered and not run.

## Acceptance criteria

1. From a blank document, each solid of the corpus has its expected volume, face count, face
   surface kinds and hole diameters, before and after its dimension edits.
2. Sketches on `XY`, `YZ`, `ZX`, explicit planes, offset planes and planar faces build the
   expected solid. Reopening and changing the unit keep start and end orientation and side identity.
3. Under-constrained, conflicting and redundant sketches are explained: degrees of freedom, free
   entity IDs, and conflicting and redundant constraint IDs.
4. A refused operation returns to the last valid model. The document, the history and the selection
   are unchanged, and the refusal names its code and path.
5. The feature history and the sketch constraints save and restore. Version 1–4 files upgrade
   with the same measures, references and conditions, and version 5 files round-trip byte for byte.
6. Through the new features, no condition ends up on a face that the transfer rule does not give
   it. The count over the corpus must be zero. A refusal, or an unresolved item that asks the user,
   is acceptable. A silent move is not.
7. Undo and redo of each new editing operation return byte-identical documents. A refused
   operation records nothing.
8. Meshing keeps the stage 2 shape class and refuses every other model with a reason, without
   treating the model as broken.
9. Dragging the end cap of an extrusion edits its depth. Other faces are not draggable, and Studio
   says which dimension to edit.

## Fixtures and face names

Every fixture is a complete document in the proposed version 5 encoding, except `v4_blank` and
`v4_plate_caps`, which are version 4 documents that `main` reads today. `blank` is an empty
version 5 document. `v5_plate_caps` is the version 5 document that the upgrade must produce from
`v4_plate_caps`, written out by hand. The main sketch is always `sketch1`, its feature
`extrude2` or `revolve2` and its body `body3`, as Studio's identifier allocation gives them from
a blank document. Point seeds are deliberately off the solution, so a result read from the seeds
instead of the solved sketch fails.

Faces are named by their version 5 references, for example `body3/extrude2/sketch1/side/right`,
`body3/hole7/sketch5/wall/p6` or `body3/revolve2/sketch1/end`. A face that the contract leaves
without a reference has a label that starts with `?`. These are merged caps (`?caps:start`,
`?merged:bottom`) and the pieces of a split face (`?start:0`). Such a face can take no condition,
and the bookkeeping test refuses a case that puts one on it. Runners match the faces of a replay to
the expected faces by surface kind, area and centroid, never by kernel order, and require each
worker face to match exactly one expected face.

## Independent expected values

Volumes, face areas and face centroids are exact closed forms, typed by hand in the corpus as
strings `a + b*pi + c*pi^2 + d/pi` with rational coefficients, for example `4800 - 96*pi`,
`20 + 10/pi` or `1000*pi^2`. [`cad_parametric_oracle.py`](../../../tests/simcase/cad_parametric_oracle.py)
recomputes each of them from the shape parameters alone, in exact arithmetic. It uses rectangle
and disc areas, prism and cylinder volumes, the lateral area π·d·h of a cylinder, Pappus's theorems
for the torus (2π²Rr² and 4π²Rr) and the half-turn sectors, and the centroid 2r/π of a half circle
and of a half cylinder. It imports nothing from simcase, Studio or the worker.
`test_expected_measures_equal_the_closed_form` requires every written value to equal the oracle
exactly. A centroid component written `null` is not fixed by the corpus. This applies only to the
swept faces of the quarter revolve, whose centroids involve √2, and to one cap of S16 after the hole moves.

Each hole is checked in two ways: its diameter is the wall area divided by π·h, and it is also
2·√((V_box − V)/(π·h)). The test checks both identities in exact data, and a runner applies both to
the replayed measures. Each sketch that a feature uses counts zero degrees of freedom in an
independent count: 2 per point, 1 per circle and −1 per arc, minus the weight of each constraint.
The expected diagnostics agree with the same count. The expected upgrade of `v4_plate_caps`
equals the contract's version 4 → 5 rule as the oracle implements it.

| Geometry | Fixture | Volume (mm³) | Faces | Surface kinds |
|---|---|---|---|---|
| `plate` | `plate` | 1000 | 6 | 6 plane |
| `plate_w25` | `v4_blank` | 1250 | 6 | 6 plane |
| `plate_w25_d8` | `v4_blank` | 2000 | 6 | 6 plane |
| `cyl_a` | `cylinder` | 250π | 3 | 1 cylinder, 2 plane |
| `cyl_b` | `cylinder` | 540π | 3 | 1 cylinder, 2 plane |
| `cyl_drag` | `cylinder` | 375π | 3 | 1 cylinder, 2 plane |
| `hole_a` | `plate_hole` | 4800 - 96π | 7 | 1 cylinder, 6 plane |
| `hole_b` | `plate_hole` | 6400 - 200π | 7 | 1 cylinder, 6 plane |
| `blind_a` | `plate_blind` | 8000 - 36π | 8 | 1 cylinder, 7 plane |
| `blind_b` | `plate_blind` | 8000 - 112π | 8 | 1 cylinder, 7 plane |
| `pocket_a` | `pocket` | 7760 | 11 | 11 plane |
| `pocket_b` | `pocket` | 7568 | 11 | 11 plane |
| `pocket_deeper` | `pocket` | 7640 | 11 | 11 plane |
| `pocket_through` | `pocket` | 7400 | 10 | 10 plane |
| `open_a` | `pocket_open` | 820 | 11 | 11 plane |
| `open_b` | `pocket_open` | 760 | 10 | 10 plane |
| `slot_a` | `slot` | 800 + 100π | 6 | 2 cylinder, 4 plane |
| `slot_b` | `slot` | 960 + 64π | 6 | 2 cylinder, 4 plane |
| `tube_a` | `tube` | 1000π | 4 | 2 cylinder, 2 plane |
| `tube_b` | `tube` | 2400π | 4 | 2 cylinder, 2 plane |
| `sector_a` | `tube_sector` | 250π | 6 | 2 cylinder, 4 plane |
| `sector_b` | `tube_sector` | 500π | 6 | 2 cylinder, 4 plane |
| `sector_mirror` | `sector_axis_down` | 250π | 6 | 2 cylinder, 4 plane |
| `rcyl` | `revolved_cylinder` | 200π | 3 | 1 cylinder, 2 plane |
| `torus_a` | `torus` | 1000π² | 1 | 1 torus |
| `torus_b` | `torus` | 800π² | 1 | 1 torus |
| `join_a` | `boss_join` | 4000 + 150π | 8 | 1 cylinder, 7 plane |
| `join_b` | `boss_join` | 4000 + 225π | 8 | 1 cylinder, 7 plane |
| `cut_a` | `boss_cut` | 4000 - 150π | 8 | 1 cylinder, 7 plane |
| `cut_b` | `boss_cut` | 4000 - 200π | 8 | 1 cylinder, 7 plane |
| `isect_a` | `boss_intersect` | 250π | 3 | 1 cylinder, 2 plane |
| `isect_b` | `boss_intersect` | 640π | 3 | 1 cylinder, 2 plane |
| `two_boxes` | `two_boxes` | 5000 | 12 | 12 plane |
| `union` | `boolean_union` | 4750 | 10 | 10 plane |
| `cut_ab` | `boolean_cut` | 3750 | 8 | 8 plane |
| `isect_ab` | `boolean_intersect` | 250 | 6 | 6 plane |
| `joined` | `joined` | 1500 | 6 | 6 plane |
| `plate_yz` | `plate_yz` | 1000 | 6 | 6 plane |
| `plate_zx` | `plate_zx` | 1000 | 6 | 6 plane |
| `plate_offset` | `plate_offset` | 1000 | 6 | 6 plane |
| `plate_down` | `plate_down` | 1000 | 6 | 6 plane |
| `stacked_a` | `stacked` | 1072 | 12 | 12 plane |
| `stacked_b` | `stacked` | 1672 | 12 | 12 plane |
| `side_hole_a` | `side_hole` | 1000 - 10π | 7 | 1 cylinder, 6 plane |
| `side_hole_b` | `side_hole` | 1200 - 12π | 7 | 1 cylinder, 6 plane |
| `strip` | `strip_cut` | 880 | 10 | 10 plane |
| `two_holes` | `two_holes` | 4800 - 48π | 8 | 2 cylinder, 6 plane |
| `hole_pair_a` | `hole_pair` | 4800 - 48π | 8 | 2 cylinder, 6 plane |
| `hole_pair_b` | `hole_pair` | 4800 - 48π | 8 | 2 cylinder, 6 plane |
| `cyl_a_dia12` | `cylinder` | 360π | 3 | 1 cylinder, 2 plane |
| `sector_cap_a` | `sector_on_cap` | 250π + 8 | 12 | 2 cylinder, 10 plane |
| `sector_cap_b` | `sector_on_cap` | 500π + 8 | 12 | 2 cylinder, 10 plane |
| `under_a` | `under` | 1072 | 12 | 12 plane |

## Tolerances

These were chosen before any stage 3 code ran and are not to be tuned to an implementation. If an
implementation misses one, that is a finding. A change of tolerance needs its own change to this
page with a reason that does not come from the implementation's output.

| Quantity | Tolerance | Reason |
|---|---|---|
| Area, volume and centroid of a solid with only planar faces | 10⁻⁹ relative; centroid 10⁻⁹ mm | As in stage 2: the worker's own point resolution of 10⁻⁹ mm. S0 on `main` deviates at most 3.6 × 10⁻¹⁵ mm. |
| Area and volume of a curved face, or of a solid that has one | 10⁻⁶ relative | The kernel's mass properties on curved faces come from an integration over the exact surface, not from a closed form. On parts of at most 50 mm, such an integration is well inside 10⁻⁶. A measure taken from a display tessellation is off by 10⁻⁴ to 10⁻³ at usual chord tolerances and fails. 10⁻⁶ still catches a diameter wrong by 8 nm on Ø8. |
| Centroid of a curved face, or any centroid of such a solid | 5 × 10⁻⁵ mm | 10⁻⁶ of the largest part dimension in the corpus (50 mm). Expected faces are at least 1 mm apart, so a match is never ambiguous. |
| Hole diameter from the wall area | 10⁻⁶ relative | d = A/(π·h), where h comes from planar geometry and is exact. The error of d is the error of A. |
| Hole diameter from the volume | 10⁻⁶ · V / (2 (V_box − V)) relative | d = 2·√((V_box − V)/(π·h)). V_box is planar and exact, so the volume error is amplified by V/(V_box − V) and halved by the root. S2: 7.5 × 10⁻⁶. |
| Unit round trip mm → in → mm | 10⁻¹² relative | Version 4 section 3, kept by version 5. It holds for curved faces too. If the kernel cannot meet it there, the contract is amended. The corpus tolerance does not change. |

Diagnostics, refusal codes and paths, references, conditions, unresolved items and document text
are compared exactly.

## Contract questions and their answers

Each question was raised while writing the cases and answered in the contract before any stage 3
code ran. The cases named after each answer follow it.

- **Q1** (diagnostics). `conflicting` and `redundant` are taken in document order. A constraint
  is conflicting when it cannot hold together with the kept constraints before it, and redundant
  when they already imply it. Neither is kept, and the degrees of freedom and free entities count
  only the kept constraints. G4 and R14: only `top-length` conflicts, with zero degrees of freedom.
- **Q2** (merged faces). A join or union merges coplanar faces that meet along an edge into one face
  listing both sources. The merged face has no reference, so a condition on any parent becomes
  unresolved (merge) with no candidates. S13 and F4; the merge was confirmed on the pinned
  kernel. A cut or intersect does not merge: a face on coincident faces of both operands lists the
  source of the operand named in `body` and has a reference (S15).
- **Q3** (feature deletion). `params.dependents` lists direct referrers only, in document order. A
  field that names the feature, its sketch or a sketch entity, the body the feature creates, or a
  face of the feature refers to it. R10 and R10b.
- **Q4** (meshing). When several reasons apply, the first of `bodies`, `curved`, `inner_loop` is
  given. `CAD_UNRESOLVED` is checked before `CAD_MESH_UNSUPPORTED`. M6 and M7. Version 6 replaces these
  reasons with `overlap`, `contact` and `surface` (CAD v6 contract, section 8); M1, M2, M3, M5 and M6 follow it.
- **Q5** (holes). A hole's sketch plane may lie outside the body. Depth is measured from the plane,
  and `apart` means only that the tool misses the body. P9.

## Cases

The `steps` of a registered case describe the user's actions for the work that wires it. Their
operation names are corpus vocabulary, not a Studio API. `build_from_blank` adds the fixture's
workplanes, sketches and features one action at a time from a blank document, with identifiers
from `next_id`. Every refused step expects the document, the history and the selection unchanged.

### 1. Solids from a blank document

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| S0 | wired | Box from a blank version 4 document: draw 20 × 10, extrude 5, width 25, depth 8 | 1,000 → 1,250 → 2,000 mm³, six planar faces each. Runs on main; stage 3 must keep it. |
| S1 | wired | Cylinder: circle Ø10 extruded 10; Ø12, depth 15 | 250π → 540π mm³; 3 faces, the side is one cylinder. |
| S2 | wired | Plate 40 × 20 × 6 with a Ø8 through hole on the top cap; Ø10, thickness 8 | 4800 − 96π → 6400 − 200π mm³; 7 faces; diameter from the wall and from the volume. |
| S3 | wired | Plate 40 × 20 × 10 with a Ø6 × 4 blind hole; Ø8 × 7 | 8000 − 36π → 8000 − 112π mm³; 8 faces with a planar floor. |
| S4 | wired | Pocket 10 × 6 × 4 cut from a sketch on the top cap; width 12, depth 6 | 7,760 → 7,568 mm³; 11 planar faces. |
| S5 | wired | Slot of two arcs and two tangent lines, centres 20 apart, r 5, depth 4; 30 and r 4 | 800 + 100π → 960 + 64π mm³; 6 faces. |
| S6 | wired | Full revolve of a 5 × 8 rectangle at r 10–15 (tube); outer radius 20 | 1000π → 2400π mm³; 4 faces, no caps. |
| S7 | wired | Quarter revolve of the same rectangle, then 180 degrees | 250π → 500π mm³; 6 faces with planar caps. |
| S7b | wired | Quarter revolve about a construction line on the sketch y axis, drawn up | End cap at (0, 4, −12.5); 250π mm³, six faces; the axis line sweeps no face. |
| S7c | wired | The same axis line drawn down | End cap at (0, 4, +12.5); mirrored in z. |
| S7d | wired | Drawn up, flipped | End cap at (0, 4, +12.5). |
| S7e | wired | Drawn down, flipped | End cap at (0, 4, −12.5). |
| S8 | wired | Revolve of a rectangle touching the axis (cylinder) | 200π mm³; 3 faces; the axis line sweeps none. |
| S9 | wired | Torus: circle Ø10 at 20 from the axis; 25 and Ø8 | 1000π² → 800π² mm³; one face of 400π² mm². |
| S10 | wired | Join: Ø10 boss on a 20 × 20 × 10 box; boss depth 6 → 9 | 4000 + 150π → 4000 + 225π mm³; 8 faces. |
| S11 | wired | Cut: Ø10 pocket from the top; depth 6 → 8 | 4000 − 150π → 4000 − 200π mm³; 8 faces. |
| S12 | wired | Intersect: the box with a cylinder spanning it; Ø16 | 250π → 640π mm³; 3 faces; the caps keep the box's references. |
| S13 | wired | Boolean union of two overlapping box bodies | 4,750 mm³; tool body consumed; 10 faces, the coplanar caps merged (**Q2**). |
| S14 | wired | Boolean cut of one box body by the other | 3,750 mm³; 8 faces. |
| S15 | wired | Boolean intersection of the two box bodies | 250 mm³; 6 faces; each cap lists one source (body3's cap) and has a reference. |
| S16 | wired | One hole feature at two points; one point moved to x = 32 | 4800 − 48π mm³; one wall reference per point. |
| S17 | wired | Face counts and surface kinds of every solid | Each replay reports exactly the faces of its measures entry with their surface kinds. |
| S18 | wired | Join of two boxes sharing a face | One body, 1,500 mm³, with F4's merged faces. |

### 2. Sketch planes

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| P1 | registered (B, A) | Box on YZ; reopen; mm → in → mm | Start on the plane, end at +X 5, sides on their lines (N3b). |
| P2 | registered (B, A) | Box on ZX; reopen; unit round trip | End at +Y 5 (N3b). |
| P3 | registered (B, A) | Box on an explicit plane at z = 7.5 | Start at z = 7.5, end at 12.5 (N3b). |
| P4 | registered (B, A) | Box on an explicit plane with normal −Z | End at z = 2.5; sketch y runs toward −Y (N3b). |
| P5 | wired | Sketch on the top cap, offset 2, new body; base depth 5 → 8 | Two bodies; the second box rises 3 mm with the cap. |
| P6 | wired | Sketch on a side face, Ø2 through hole; plate height 10 → 12 | 1000 − 10π → 1200 − 12π mm³; the hole runs along +Y. |
| P9 | wired | Ø2 through hole from the side-face plane moved 3 mm outward | Same as P6: the plane may lie outside the body (**Q5**). |
| P9b | wired | Ø2 hole from the same outside plane at x = 30, beyond the plate | CAD_HOLE apart; the plate stays (**Q5**). |
| P7 | wired | Sketch on the end cap of a quarter revolve; angle 90 → 180 | The cap frame turns with the angle; the box moves with it. |
| P8 | wired | Sketch on the start cap of an extrusion | Outward normal −Z; sketch y runs toward −Y. |

### 3. Constraint diagnostics

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| G1 | wired | Rectangle without its height | 1 degree of freedom; free c, d, right, top, left. |
| G2 | wired | Circle centred on the origin with no size | 1 degree of freedom; free rim. |
| G3 | wired | A lone unconstrained point | 2 degrees of freedom; free p2. |
| G4 | wired | Top length 30 against bottom 20 | 0 degrees of freedom; only top-length conflicting (**Q1**). |
| G5 | wired | Top length 20 implied by the others | 0 degrees of freedom; top-length redundant. |
| G6 | wired | Extrude the under-constrained sketch | CAD_SKETCH_CONSTRAINTS with G1's diagnostics; nothing changes. |
| G7 | wired | Extrude the redundant sketch | Refused although dof is 0. |
| G8 | wired | Add the missing height, then extrude | 0 dof, then the 1,000 mm³ plate. |
| G9 | wired | Studio explains diagnostics in English and Korean | From the reported fields only (G1, G4, G5 replayed in the worker). |
| G10 | wired | Snaps write explicit constraints | One history entry with the drawn curve; grid snap writes coordinates only. |

### 4. Refusals that keep the last valid model

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| R1 | wired | Revolve profile crossing the axis | CAD_REVOLVE. |
| R2 | wired | Revolve about a profile line | CAD_REVOLVE; the tube stays. |
| R3 | wired | Cut removing the whole body | CAD_BOOLEAN empty; the plate stays. |
| R4 | wired | Cut splitting the body in two | CAD_BOOLEAN disconnected. |
| R5 | wired | Depth edit that would split the body | CAD_BOOLEAN disconnected; the 880 mm³ model stays. |
| R6 | wired | Hole point off the body | CAD_HOLE apart. |
| R7 | wired | Hole sketch with curves | CAD_HOLE. |
| R8 | wired | Sketch used by two features | CAD_SKETCH_REUSED. |
| R9 | wired | Move a command before what it refers to | CAD_FEATURE_ORDER, both ways. |
| R10 | wired | Delete an extrusion a workplane is on | CAD_FEATURE_IN_USE, dependents exactly [wp4] (**Q3**). |
| R10b | wired | Delete an extrusion whose body a hole uses | CAD_FEATURE_IN_USE, dependents [wp4, hole7] in document order (**Q3**). |
| R11 | wired | Revolve angle 90 → 360 removes the cap a workplane is on | CAD_REF_UNRESOLVED at /workplanes/0/on_face; the 90 degree model stays. |
| R12 | wired | Workplane on a cylinder side | CAD_PLANE_FACE. |
| R13 | wired | Boolean with a far tool: cut and union | CAD_BOOLEAN apart, then disconnected. |
| R14 | wired | Extrude the conflicting sketch | CAD_SKETCH_CONSTRAINTS with G4's diagnostics. |
| R15 | wired | Every refusal through the Studio panel | Selection, history and document unchanged; message in both languages (24 refusals of R1–R14, R16–R18 through runCadEdit or the feature list). |
| R16 | wired | Join into body6 after boolean7 consumed it | CAD_FEATURE_ORDER at /commands/6, params {body6, boolean7}; the union stays. |
| R17 | wired | A later boolean with the consumed body6 as tool | CAD_FEATURE_ORDER at /commands/5, params {body6, boolean7}. |
| R18 | wired | Boolean tools empty, its own body, or a repeated body | CAD_SCHEMA at /commands/4/tools, each. |
| R19 | wired | Cut, intersect or Ø2 hole touching the plate only along a face or a line | CAD_BOOLEAN or CAD_HOLE apart, each; the plate stays. |
| R20 | wired | Join of a box touching the plate only along an edge | CAD_BOOLEAN disconnected. |

### 5. Face tracking through features

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| F1 | wired | Cylinder side 300 K and end 320 K; Ø12, depth 15 | Both stay. |
| F2 | wired | Hole wall 310 K and start 300 K; Ø10, thickness 8 | Both stay. |
| F3 | wired | Start 300 K, end 320 K, bottom side 305 K; a strip cut splits the start cap | 300 K unresolved (split), no candidates; 320 K and 305 K stay. |
| F4 | wired | Start 300 K, left 310 K, right 315 K; a join merges coplanar faces | 300 K unresolved (merge), no candidates (**Q2**); 310 K stays; 315 K unresolved (deleted). |
| F5 | wired | Tool body side 330 K; boolean union | 330 K follows to body3 without asking. |
| F6 | wired | Caps 300/320 K; delete the extrusion; undo | Both unresolved (deleted); undo byte-identical (T12). |
| F7 | wired | Two hole walls 300/310 K; move features | Same geometry, same conditions. |
| F8 | wired | A pocket edit breaks out through a side | Trimmed faces keep 300/320/310 K; the vanished wall's 305 K unresolved (deleted) (A12). |
| F9 | wired | Revolve caps and outer side; angle 90 → 180 | All stay. |
| F10 | wired | Two walls of one hole feature; one point moved | Both stay; walls told apart by point. |
| F11 | wired | Pocket wall and floor; width and depth edits, reopen, units | Both stay. |
| F12 | wired | Boss side 300 K, boss end 310 K, box start 320 K; change the boss from join to cut | 300 K and 310 K unresolved (deleted), no candidates; 320 K stays. |
| Z1 | wired | Every check_conditions step of the corpus | Misplaced conditions: 0. |

### 6. Undo and redo

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| U1 | wired | Every new editing operation, one history entry each; undo all, redo all | Byte-identical in both directions, next_id included (U3). |
| U2 | wired | Three refused operations | History length and document text unchanged. |

### 7. Saving and restoring

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| V1 | wired | Every stage 2 corpus file opened and saved as version 5 | Same measures, references and conditions. |
| V2 | wired | Version 4 plate with cap temperatures opened | Exactly the hand-written version 5 document. |
| V3 | wired | Every version 5 fixture saved after reopening | Byte-identical. |
| V4 | wired | Slot, union, hole pair and cap sketch reopened | Same commands, constraints, diagnostics and measures. |
| V5 | wired | mm → in → mm on a revolve with a cap sketch | Lengths × 1/25.4 exactly, angles unchanged; geometry within 10⁻¹². |
| V6 | wired | Saved version 4 heat run in a version 5 project | Embedded document stays version 4. |
| V7 | wired | Under-constrained sketch reopened | Same diagnostics as G1. |

### 8. Meshing scope

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| M0 | wired | Version 4 plate with cap temperatures, worker --plc | Meshes. Runs on main; stage 3 must keep it. |
| M1 | wired | Two planar bodies | Since version 6 (stage 4 A5, L3) they mesh as two regions: each face's facets add up to its exact area and each body's facets enclose its exact volume. Two overlapping bodies (two_boxes): overlap. |
| M2 | wired | Cylinder | Since version 6 (stage 4 A3) it meshes: closed bodies, the curved faces' triangles locked with a positive deviation, and the exact volume within twice the deviation times the curved area; also torus and slot. |
| M3 | wired | Blind and through rectangular pockets | Since version 6 (stage 4 A2) they mesh: the face with the pocket outline is one facet with a hole; exact face areas and volume as M1. |
| M4 | wired | Plate on XY, YZ and an offset plane; boolean cut; join | Mesh. |
| M5 | wired (pytest) | Cylinder: mesh, heat, then edit and save | Since version 6 the cylinder meshes (stage 4 L2 and L3 carry the meshing refusals); the heat route refuses CAD_HEAT_ANCHOR before meshing, no face holding a temperature; the model stays editable. |
| M6 | wired | Round through hole; boss; two bodies, one curved | Since version 6 (stage 4 L3, L6) all mesh, checked as M1 and M2. |
| M7 | wired (pytest) | A hole wall's condition left unresolved by removing its point; mesh and heat | CAD_UNRESOLVED before CAD_MESH_UNSUPPORTED (**Q4**). |
| M8 | wired (pytest) | Joined box with conditions on two sides; heat run; save | Meshes; merged faces insulated; no merged-face label or internal tag in the saved record. |

### 9. Face drags

| ID | Status | Input and operation | Expected |
|---|---|---|---|
| D1 | wired | Drag the cylinder's end cap 10 → 15 | Only extrude2 depth changes; one entry. |
| D2 | wired | Drag a pocket floor 4 → 6 | Cut depth 6; 7,640 mm³. |
| D3 | wired | Drag a rectangle side to width 25 | 1,250 mm³ (version 4 drag). |
| D4 | wired | Drag the start cap, a cylinder side, a hole wall, a revolve cap, a torus, an arc side | Not draggable; Studio names the dimension. |
| D5 | wired | Esc during a drag | Nothing recorded. |

## Stage 2 cases covered here

| Stage 2 case | Covered by | Note |
|---|---|---|
| N3b | P1–P4 | Built YZ, ZX and explicit planes; reopen and unit change keep start, end and sides. |
| T12 | F6 | Deleting the extrusion makes every face condition unresolved (deleted); undo restores. |
| A12 | F8 | A dimension edit that changes the number of faces. |
| U3 | U1 | Undo and redo for every new command kind. |
| T14 | not covered | Version 5 keeps the midpoint `split_side` of version 4, so a split at another point is not a stage 3 operation. T14 stays registered in stage 2. |

## Findings from writing the cases

These come from writing the cases against the draft contract. They are inputs for the contract and
the implementation, not failures.

- A sketch on an extrusion's `start` cap has its normal opposite to the extrusion and keeps the
  sketch plane's x axis, so its y axis runs opposite to the base sketch's y axis (P8). A sketch on
  the end cap of a quarter revolve likewise has y along −Y (P7). Both frames are right-handed and
  follow the draft, but a user sketching on the bottom sees y mirrored. Studio should show the
  sketch axes.
- Changing an extrusion's `operation` from `join` to `cut` keeps the sources of its swept faces. By
  source alone, a condition on a boss side would follow to the wall of the pocket that replaces it.
  The coordinator agreed that this edit must ask. The amendment that followed #649 (contract
  version 5 section 7) gives every face of a feature whose operation changes no successor. F12 was
  registered with that expectation and is wired now that the amendment has landed.
- Sketches on a start cap stay mirrored as specified; Studio is to draw the plane axes.
- A feature refuses a sketch with a redundant constraint, even when the sketch has zero degrees of
  freedom (G7, contract section 5). A duplicated dimension therefore blocks an extrusion, and
  Studio's message has to say that the extra constraint is the reason.
- A merged face has no reference, so a condition on a merged face's parent can only be put back
  on the merged face after a later version names merged faces (**Q2**). Until then the user
  reselects a face or deletes the condition. The caps of a boolean intersection (S15) are not
  merged faces: they keep the source of `body3`'s caps and their references.

## Running the cases

From the repository root, with the CAD worker built as described in
[Dimensioned CAD documents](workspace.md#dimensioned-cad-documents):

```sh
OPENPHYSICS_CAD_WORKER=<worker> node --test tests/simcase/studio_cad_parametric.cjs
python -m pytest -q tests/simcase/test_cad_parametric_corpus.py
```

Read the Node summary's `pass`, `skipped` and `todo` counts separately. Without the worker, the
wired cases that need it (`needs_worker`) are skipped.

## Registration run

On 2026-12-08, at `main` `7ad1f87` plus this corpus, with a worker built by
`tools/studio_cad/build.py` from SolidCraft `021f71592a29056834e713a49926b41980b15825`
(Linux x86-64, Node.js 22 and Python 3.12): the Node runner reported 100 tests, 2 pass, 0 fail,
0 skipped and 98 todo. Without the worker it reported 2 skipped and 98 todo.
`test_cad_parametric_corpus.py` passed. In S0 the volumes were exact and the largest centroid
deviation from the closed form was 3.6 × 10⁻¹⁵ mm. This is a snapshot of one run; check the CI
logs of the exact commit for a current result.

## Fully wired run

On 2026-12-08, at `main` `16befd7`, after the stage 3 work had wired every case: the Node runner
reported 100 tests, 97 pass, 0 fail, 3 skipped and 0 todo. The three skips are M5, M7 and M8, which
it names as running in pytest; `test_studio_cad_parametric_heat.py` runs them.
`test_cad_parametric_corpus.py` reported 100 wired (97 Node, 3 pytest) and 0 registered. The worker
was built by `tools/studio_cad/build.py` from the same SolidCraft revision. The repository's
Validate workflow passed on that commit (run 48165270883); its installed-package shard that holds
`test_studio_cad_parametric_heat.py` reported 1,393 passed and nothing skipped, so the three pytest
cases ran with the worker and the compiled mesher. Like the registration run, this is a snapshot; check the CI logs of the exact commit
for a current result.

## Limits

- The oracle covers the shape families of this corpus only: prisms on axis-aligned frames,
  cylinders, holes, rectangular pockets, the slot, rectangle and circle revolves, booleans of two
  boxes and pairs of bodies. Its centroids are exact where they are rational or a rational multiple
  of 1/π; elsewhere the corpus leaves them open.
- Registered steps are not executable until the implementation wires them. It may refine their
  encoding to the merged contract, but not their expected outcomes.
- Studio interaction (G9, G10, R15, D1–D5) is described in words. The work that wires it
  decides how it is driven, as stage 2 did with synthetic pointer events.
- The document-side steps (`build_from_blank`, `edit_dimensions`, `edit_feature`, `edit_sketch`,
  `change_plane`, `add_commands`, `add_sketch`, `add_feature`, `move_feature`, `delete_feature`,
  `unit_change`, `unit_round_trip`, `expect_document_values`, `undo_redo_last`) run in
  [`lib/cad_parametric_steps.cjs`](../../../tests/simcase/lib/cad_parametric_steps.cjs) on the Studio
  document functions, for the runner and for a dry run in `studio_cad_features.cjs`. The dry run
  executes them for every registered case tagged A and wires no case. `build_from_blank` rebuilds
  each fixture byte for byte, `next_id` included, and checks that `next_id` exceeds every integer
  suffix of the rebuilt document. `add_sketch` takes from `next_id` each ID that `next_id` gives at
  that point and keeps the others as written; like every add operation, a kept ID moves `next_id`
  past its integer suffix. The runner
  records every step that changes the document in a Studio history, which `undo_redo_last` undoes and
  redoes byte for byte. `save_reopen` is a runner step. These steps change the document; a
  case's `check` steps judge the result against the oracle's values. Only `build_from_blank`
  (against the fixture) and `expect_document_values` (against the corpus's exact values) compare
  with independent data themselves.
- S0 and M0 start from version 4 documents, which Studio now upgrades to version 5 when it opens
  them; their expected values do not change.
- V3 and V6 were registered without steps. The schema work gave them one step each
  (`save_reopen_every_v5_fixture`, `heat_record_keeps_embedded_version`) that does what their
  expected outcome says; the outcome is unchanged.
