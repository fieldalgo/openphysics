# CAD document version 13: assemblies of part instances

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v13.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 12](cad_document_v12.md) · [Version 14](cad_document_v14.md) · [Version 6](cad_document_v6.md) · [Version 5](cad_document_v5.md)

**Status: contract, implemented.** This page is the contract for the first part of the seventh stage of
Studio CAD (7a): assemblies. An assembly places several **instances** of reusable **part definitions**,
positions them by a small set of **assembly constraints**, and carries the materials, conditions,
contacts and studies of version 12 per instance. Studio and the CAD worker read and validate version 13
and upgrade it to the current version. All 32 cases registered for it in the
[assembly acceptance corpus](cad_assembly_acceptance.md) are wired and run. A later change may amend this page. The amending change must edit this page, its Korean counterpart
and the affected tests together.

Version 13 extends [version 12](cad_document_v12.md). Where this page does not restate a rule, the
version 12 section applies unchanged, and through it versions 11 to 4. Version 13 adds:

- a second document kind, the **assembly**: embedded part definitions (the geometry of a version 12
  document), a list of instances, each a part definition placed by a rigid motion, and assembly
  constraints (`fixed`, `mate`, `concentric`);
- **instance-qualified IDs and references**: a body or face of an instance is named
  `<instance>:<body>` or `<instance>:<face reference>`, so materials, body settings, conditions and
  constraints can differ between instances of one part definition;
- the face-tracking rules of versions 4 and 5 applied per instance after a part definition is edited
  (every instance follows) or an instance's part definition is replaced;
- contacts, interference checks and the shared-face meshing of version 6 between bodies of different
  instances, and every study kind of versions 10 to 12 on an assembly.

A version 13 **part document** is a version 12 document with version 13: the upgrade changes only the
version, and a part document means what it meant before.

Not in this version (section 14): sub-assemblies (an assembly as a part definition), part definitions
kept in other files, mirrored instances, patterns of instances, sweeps of placements and constraint offsets, motion or
kinematics, two-way coupling
between physics, transfer of fields between meshes, meshing one instance and copying its mesh to the
others, electromagnetics and fluids, and partial recomputation (stage 7b and later).

**Why a new version.** Version 12 readers refuse the unknown keys `kind`, `parts`, `instances` and
`constraints` with `CAD_SCHEMA`, and an instance-qualified reference is not a version 12 reference, so an
assembly cannot be written as a version 12 file. Changing what version 12 means is not allowed once it
lands. A version 13 file is refused by version 12 readers with `CAD_VERSION_NEWER`. The upgrade from
version 12 changes only the version.

## 1. Document

A version 13 document is one of two kinds, told apart by the optional key `kind`:

- **Part document** (`kind` absent, its default `"part"`): the version 12 shape with `"version": 13`.
  Every rule of version 12 applies to it unchanged.
- **Assembly document** (`"kind": "assembly"`):

```json
{
  "format": "openphysics-cad",
  "version": 13,
  "kind": "assembly",
  "name": "Heater block",
  "unit": "mm",
  "next_id": 9,
  "parts": [
    {"id": "partdef1", "name": "Plate", "next_id": 4, "files": [], "workplanes": [],
     "commands": [ ... the commands of a version 12 document ... ]},
    {"id": "partdef2", "name": "Heater", "next_id": 4, "files": [], "workplanes": [], "commands": [ ... ]}
  ],
  "instances": [
    {"id": "inst3", "part": "partdef1"},
    {"id": "inst4", "part": "partdef2",
     "placement": {"translation": [5, 5, 10], "rotation": {"axis": [0, 0, 1], "angle": 90}}},
    {"id": "inst5", "part": "partdef1", "placement": {"translation": [0, 0, 20]}}
  ],
  "constraints": [
    {"id": "ac6", "kind": "fixed", "instance": "inst3"},
    {"id": "ac7", "kind": "mate", "faces": ["inst3:body3/extrude2/sketch1/end", "inst4:body3/extrude2/sketch1/start"]},
    {"id": "ac8", "kind": "mate", "faces": ["inst4:body3/extrude2/sketch1/end", "inst5:body3/extrude2/sketch1/start"], "offset": 0}
  ],
  "materials": [],
  "bodies": [{"body": "inst4:body3", "heat_source_density": 2000000}],
  "interfaces": [{"bodies": ["inst4:body3", "inst5:body3"], "state": "separated"}],
  "conditions": [ ... faces named "<instance>:<face reference>" ... ],
  "studies": []
}
```

- The keys are written in the order shown. Readers refuse unknown keys at every level. `parts`,
  `instances` and `constraints` are required in an assembly and written as `[]` when empty; an assembly
  has no `files`, `workplanes` or `commands` of its own (they belong to its part definitions), and those
  keys in an assembly are refused with `CAD_SCHEMA` at their own path (`/files`, `/workplanes`,
  `/commands`).
- A **part definition** is `{"id", "name", "next_id", "files", "workplanes", "commands"}`: the geometry
  of a version 12 document (version 7 `files`, version 4 `workplanes`, and the commands of versions 4 to
  9). Its commands mean what they mean in a part document. It holds no materials, bodies, interfaces,
  conditions or studies: those belong to the assembly and are written per instance.
- `materials`, `bodies`, `interfaces`, `conditions` and `studies` have the version 12 shapes; every body
  and face they name is instance-qualified (section 6), except that a body entry may also name a body of
  a part definition, `<part definition>:<body>`, as the default for every instance of it (section 7).
- An optional key is written only when it differs from its default, as in version 5.

## 2. Identifiers

- **Two levels of namespace.** The assembly's IDs (part definitions, instances, constraints, materials,
  conditions, studies) are unique across the assembly and come from its `next_id`. The IDs inside a
  part definition (its sketches, features, bodies, workplanes, files) are unique within that part
  definition and come from its own `next_id`; two part definitions may both have `body3`.
- **Prefixes.** `partdef` (part definition), `inst` (instance) and `ac` (assembly constraint) join the
  prefixes of version 4. `part` is already the prefix of a split child (version 4 section 2), so a part
  definition does not use it.
- **Instance IDs** are 1 to 32 characters (`CAD_SCHEMA` otherwise), so that a qualified body ID stays
  within the 128 bytes that `meshine.write_msh` allows for a volume group name (version 12 section 10).
- **The instance separator `:`.** `:` is outside the ID characters of version 4 section 2 and in no
  reference grammar, so it joins an instance ID (or, in a body entry, a part definition ID) and an ID or
  reference of its part definition without ambiguity: `inst4:body3` is body `body3` of instance `inst4`, and
  `inst4:body3/extrude2/sketch1/end` is that face of instance `inst4`. The text after the first `:` is
  read with the reference grammar of the part definition. Summary names (`bodies/inst4:body3/…`),
  contact tags (`~inst4:body3|inst5:body3`), region names and exported group names take the qualified
  IDs unchanged, and splitting them on `/` still finds the quantity part of version 12 section 10. A `/`
  as separator (`inst4/body3/…`) would make the instance the second part of a summary name and of a face
  reference, whose parts are read by position (version 8 section 5), so it is not used. Internal tags
  keep their first character: a face without a reference is `?<instance>:<body>/<n>` (version 5 section
  10), a contact tag `~<instance>:<body>|<instance>:<body>`, a separated trace
  `~<instance>:<body>|<instance>:<body>@<instance>:<body>` (version 6 section 13).
- **No reuse** and **no positions**: as version 4.

## 3. Units

An assembly has one `unit`, and every length in its part definitions, placements, constraint offsets and
conditions uses it. Changing the unit scales, as version 4 section 3 says, every length of every part
definition (the lengths of versions 4 to 12), each `translation` and each `mate` `offset`; rotations
are angles in degrees and do not change. When a part document with another unit is inserted as a part
definition (section 8), its lengths are converted to the assembly's unit the same way first.

## 4. Part definitions and instances

- **Instance** `{"id", "name"?, "part", "placement"?}`, its `name` 1 to 80 characters, not only spaces,
  as a material's. `part` names a part definition
  (`CAD_ID_UNKNOWN` at `/instances/<i>/part` otherwise). Every instance of one part definition has the
  same geometry; editing the part definition changes every instance (section 6). An assembly has 1 to
  64 instances and at most 32 part definitions; a part definition no instance uses is kept (Studio may
  offer to delete it).
- **Placement** `{"translation"?, "rotation"?}`, default the identity. `translation` is `[x, y, z]` in
  the document unit, each component within ±1e6 mm (`CAD_RANGE` at its path otherwise). `rotation` is `{"axis": [x, y, z], "angle"}`: a
  right-handed turn by `angle` degrees about the axis through the part definition's origin, then the
  translation. The axis is nonzero (`CAD_SCHEMA` at `/instances/<i>/placement/rotation/axis`) and need
  not be unit length: readers normalize it. `angle` is in (0, 180]; a rotation of 0 is written by
  leaving `rotation` out, and a turn of more than 180° is written as the opposite axis with 360° minus
  the angle (`CAD_SCHEMA` at `.../angle` otherwise, for 0, more than 180 or a value that is not a
  number). At exactly 180° a turn about an axis and about its opposite are the same, so the first
  nonzero component of the axis is positive (`CAD_SCHEMA` at `.../axis` otherwise); this keeps one
  written form per placement up to the axis's length. Writers write the axis as given and do not
  normalize it in the file. Every number of a placement, including those the solve of section 5 writes,
  is written as the shortest decimal that reads back to the same double (ECMAScript `Number::toString`),
  without rounding to fewer digits.
- **Who applies it.** The worker places each instance's bodies with the kernel's rigid transform built
  from the stored placement (the axis normalized first; for an angle that is a whole multiple of 90°
  and an axis along x, y or z the matrix entries are exactly 0, 1 or −1, so that a turn of 180° leaves
  no rounding tail and axis-aligned faces stay aligned), so a run depends only on the stored numbers.
  A rigid transform keeps the kernel's face and edge numbering and face history, so an instance's face
  table is its part definition's table moved, and instances of one part definition share it.
  An identity placement (no `translation` and no `rotation`) applies no transform at all, so the bodies
  of such an instance have the coordinates of its part definition bit for bit. Studio computes the same
  transform for display and for the constraint solve (section 5); differences in the last bits between
  Studio and the worker change no stored value.
- **No mirror.** A placement is a proper rigid motion (determinant +1). A mirrored copy of a part is a
  separate part definition with a version 8 `mirror` pattern or a mirrored sketch; mirrored instances
  are not in this version (section 14).

## 5. Assembly constraints

Each constraint has an `id` and a `kind`:

| Kind | Fields | Meaning | Degrees of freedom removed |
|---|---|---|---|
| `fixed` | `instance` | the instance keeps its stored placement | 6 |
| `mate` | `faces: [a, b]`, `offset`? (default 0, a length) | two planar faces of different instances face each other: opposite outward normals, and the signed distance from `a` to `b` along `a`'s outward normal is `offset` (0: touching) | 3 |
| `concentric` | `faces: [a, b]` | two faces of different instances whose surfaces are cylinders or cones have the same axis line | 4 |

- `faces` are instance-qualified face references of two **different** instances (`CAD_SCHEMA` at
  `/constraints/<i>/faces` otherwise). A face whose surface does not suit the kind (a `mate` face that is
  not planar, a `concentric` face that is not a cylinder or a cone) is refused with
  `CAD_ASSEMBLY_FACE`, `params` `{constraint, face, surface}`, `surface` the worker's face-table kind
  (`plane`, `cylinder`, `cone`, `sphere`, `torus` or `other`, version 5 section 7). The faces are read
  as the diagnostics reach each constraint, in the solve's order (section 15): first the face of the
  instance the constraint places, then `faces[0]` and `faces[1]`; the first face that does not suit is
  the one named. Studio and the worker apply the same rule.
- **Diagnostics**, as version 5 section 5 for sketches: Studio solves the constraints in document order
  and reports `degrees_of_freedom` (the sum over instances), `free`, `conflicting` and `redundant`
  (constraint IDs, each list in document order). `free` lists, for each instance that can still move
  (sorted by ID), `{"instance", "degrees_of_freedom", "motions"}`, `motions` its free rigid motions in the form of version 11 section 9
  (`translation`, `rotation` about an axis through `point_mm`, or `other`): each free turn about its own
  line, `point_mm` the point of that line nearest the instance's placed origin, listed translations
  first, then turns, then other motions (section 15). A constraint is `conflicting` when it
  cannot hold together with the constraints before it that are kept, and `redundant` when those
  constraints already imply it. Neither is kept. A second `fixed` on one instance is redundant.
- **The stored placement is what is meshed.** The solve is an editing operation: it writes the
  placements it finds, and the worker never moves an instance. Before meshing the worker checks every
  kept constraint against the stored placements, within 1e-9 of the model size for distances and 1e-9
  rad for angles, and refuses a constraint that does not hold with `CAD_ASSEMBLY_PLACEMENT`, `params`
  `{reason: "residual", constraint, residual_mm, residual_deg}`. For a `mate`, with `p_a`, `n_a` a point
  and the outward unit normal of face a's plane and `p_b`, `n_b` those of b, `residual_mm` is
  `|(p_b − p_a)·n_a − offset|` and `residual_deg` the angle between `n_b` and `−n_a`; for a
  `concentric`, `residual_mm` is the distance from b's axis point to a's axis line and `residual_deg` the
  angle between the two axis lines (at most 90°). A `mate` with offset 0 whose faces the worker does not
  then find touching (section 7) is refused with `CAD_ASSEMBLY_PLACEMENT` `reason` `contact`, `params`
  `{reason, constraint, faces}`, rather than run without the contact. So a run is reproducible from the
  file alone.
- **A run needs a determined assembly.** Meshing, solving and the estimate route refuse an assembly with
  any degree of freedom left, or any conflicting or redundant constraint, with
  `CAD_ASSEMBLY_CONSTRAINTS`, `params` `{degrees_of_freedom, free, conflicting, redundant}`, as a
  feature refuses an unfinished sketch. `fixed` makes any instance determined where it stands. An
  assembly that is not used for a run may be under-constrained. The **worker** gives this refusal: it
  runs the diagnostics above by the procedure of section 15 from the stored placements and writes
  nothing (it does not solve), with the same code and `params` as Studio's `cadAssemblyDiagnostics` on
  the same document and face tables: the counts, instance IDs, motion kinds and constraint lists equal,
  `point_mm` and axes within 1e-9 of the model size. The schema part writes this check in the worker's document
  module, alike with Studio's and tested on the same cases; the worker part calls it in the worker's flow. A
  document Studio has solved is diagnosed the same by both, since the solve does not move its
  instances again.
- **Deterministic solve.** The solve is closed-form and in document order: each instance is placed by the
  constraints that tie it to instances already placed (a `mate` turns it by the smallest angle that
  makes the normals opposite and moves it along the normal to the offset; a `concentric` turns it by the
  smallest angle that aligns the axes, either direction of an axis line being the same (two cones may
  open the same way or face each other), and moves it onto
  the axis by the shortest vector), with no iteration and no random start. When a `mate` needs a turn of
  exactly 180° (the normals point the same way), the turn is about `normalize(n × e)`, `n` the normal of
  the moving face and `e` the coordinate axis x, y or z least aligned with it (the first on a tie).
  The same document and face tables give the same placements. The exact procedure is the schema part's note in
  section 15 (question Q5).

## 6. References, selections and face tracking

- **Instance-qualified references.** In an assembly, every body named in `bodies`, `interfaces` and
  studies, and every face named in `conditions` and constraints, is `<instance>:<body>` or
  `<instance>:<face reference>`. An unknown instance is `CAD_ID_UNKNOWN` at the reference; a reference
  that does not resolve in the instance's part definition is unresolved as in version 4 section 5. A
  selection in Studio is the pair (instance, face) and is written in this form.
- **Per-instance physics.** Because the instance is part of the reference, two instances of one part
  definition carry their own material, body settings, conditions and constraint faces.
- **Editing a part definition.** The edit replays the part definition once. Its change record (version
  5 section 7) is applied to every instance of it, with each `from` and `to` reference qualified by that
  instance, through the one path `changeRecord → applyChangeRecord`. The transfer rule of version 4
  section 6 applies unchanged: a unique successor is kept, a split or merge becomes `unresolved` with
  its candidates, a lost face becomes `unresolved` with reason `deleted`, and **no other path assigns a
  condition or a constraint to a face**. A `mate` or `concentric` constraint gains the optional
  `unresolved` list of conditions, written only when it is not empty. Its `faces` keep their two
  references in place, since their order matters (a `mate` measures its offset from `a` to `b`): an item
  names the one of the two that no longer resolves, and resolving it (`resolveCadConstraintItem`)
  replaces that reference in place. A constraint with a nonempty `unresolved` list blocks the solve and
  every run with `CAD_UNRESOLVED`. An item's keys are written `face`, `reason`, `candidates`, then `part`
  for the reason `replaced`.
- **Replacing an instance's part definition** (`replaceCadInstancePart`). The kernel gives no history
  between two part definitions, so no face of the old one has a successor by history. Every reference
  of the instance in conditions and constraints becomes `unresolved` with the new reason `replaced`
  (the item also holds `part`, the part definition replaced), and its candidate is the reference with the same text in the new part definition when that resolves
  there (for a part definition made by copying and editing the old one), otherwise none. Studio may
  offer "use the same-named faces"; it does not apply that choice automatically, so nothing lands on a
  face of the new part without the user's confirmation. Body entries and interfaces of the instance are
  kept when the new part definition has a body with the same ID and dropped otherwise, in the same
  history entry, listed in the notice of the change (section 8).
- **Deleting.** Deleting a part definition that an instance or a body entry uses, or an instance that a
  condition, constraint, body entry, interface or study names, is refused with `CAD_FEATURE_IN_USE`,
  `params` `{part, dependents}` or `{instance, dependents}`, `dependents` the direct referrers in
  document order, as version 5 section 9: conditions, constraints, instances and studies by their IDs,
  a body entry by its `body` text (`inst4:body3` or `partdef1:body3`, as version 6 lists a material's
  dependents) and an interface by its contact tag (`~inst4:body3|inst5:body3`, the pair in body order).

## 7. Bodies, contacts and conditions

- **Telling the two kinds of body entry apart.** A body entry's text before the first `:` is the ID of an
  instance or of a part definition; which one is decided by the list that holds the ID (the assembly's
  namespace keeps them apart), never by its prefix.
- **Bodies.** The bodies of an assembly are the bodies of every instance, named `<instance>:<body>`, in
  instance order and, within an instance, in the order of their `new` features. A body entry
  (`material`, `heat_source_density`, `mesh_size`) names either a part definition's body,
  `<part definition>:<body>`, as the default for every instance of it, or an instance body,
  `<instance>:<body>`, whose fields override the default one by one. A material is thus set once per
  part and changed where one instance differs; conditions are always per instance.
- **Contacts.** Two bodies touch, of one instance or of two, under the rule of version 6 section 5:
  faces on the same surface with opposite outward normals that overlap over an area. Between placed
  bodies the worker meshes a contact only when its two faces lie within the PLC's **merge distance**
  δ = `max(1e-9 × D, 1e-9 mm)`, with D the largest bounding-box diagonal of all placed bodies of the
  document: the sampler merges points that close, and faces farther apart give a PLC the mesher
  refuses. With d the larger of the pair's two bounding-box diagonals, the results are deterministic:

  | Faces of a contact apart by | Result |
  |---|---|
  | a gap or a penetration of at most δ | touching, meshed as one contact |
  | a gap above δ and at most `max(1e-6 × d, 1e-6 mm)` (the worker's contact rule of version 6) | refused with `CAD_MESH_UNSUPPORTED` `reason` `contact`, `params` `{reason, bodies}` (the two qualified body IDs in body order) |
  | a wider gap | apart (no contact; nothing passes between them) |
  | a penetration above δ and below 1e-4 mm | refused with `contact`, as above |
  | a penetration of at least 1e-4 mm | interference, refused with `reason` `overlap` `{bodies, instances}` (below) |

  The worker measures, before meshing, the separation of each contact between planar faces (the
  planes' distance) and between cylindrical faces (the axes' distance plus the radii's difference).
  A contact on cones, spheres, tori or other surfaces is outside that check and may still end in
  `CAD_MESH_QUALITY` from the mesher (not measured in 7a). The worker part's note in section 15 has the
  measurement through the mesh. A part document keeps the behaviour of version 12 in 7a: two of its
  bodies farther apart than δ but touching end in `CAD_MESH_QUALITY` `mesher`, a candidate for the same
  refusal in the next piece. Studio's solve places the faces of a `mate` with offset 0 to rounding, far
  within δ, so such a `mate` is a contact; one whose faces are
  not found touching is refused, never passed over (section 5). The worker finds the touching pairs from the placed geometry; they
  are not stored. A pair is **bonded** (the mesh shares
  nodes on the contact area, a continuous interface) unless `interfaces` lists it as **separated**
  (coincident nodes not shared, no interface), as version 6; an assembly does not change that default
  (question Q15). Studio lists every touching pair with its area and state, from the worker's
  `contacts`.
- **Contacts after an edit.** After a part definition is edited, an instance is moved or its part
  definition is replaced, Studio compares the touching pairs before and after and lists, in the notice
  of the change, the pairs that appeared (bonded by default) and the pairs that no longer touch (their
  `interfaces` entries are kept and have no effect, as version 6). Whether an appeared pair must be
  confirmed before a run is question Q6.
- **Interference.** Two bodies whose intersection has a volume above 1e-9 of the smaller body's volume
  overlap and are refused before meshing with `CAD_MESH_UNSUPPORTED` `reason` `overlap`, `params.bodies`
  the two qualified body IDs in body order and, between instances, `params.instances` their instance
  IDs, as version 6 section 8; `params` carry no volume. Between placed instances this volume rule holds
  only for penetrations of about 1e-4 mm and more; thinner ones follow the table above. Studio shows the overlap as soon as the worker's reply has it, without
  waiting for a run.
- **Conditions.** Every condition kind of versions 4 to 12 applies to instance faces with its version 12
  rules (one condition per category per face, exposed parts of faces, `CAD_CONDITION_INTERFACE`).

## 8. Editing operations and undo

Every operation is one undo step and leaves a valid document or is refused without change:

- `makeCadAssembly(partDocument)`: a **new** model (its own history; the part document and its undo
  history are not changed): an assembly with the part document's geometry as one part definition and one
  instance at the identity with a `fixed` constraint, its materials, body entries, interfaces, conditions
  and studies kept with every body and face qualified by that instance. Its runs mesh the same PLC as
  the part document's, with qualified names (section 10).
- `insertCadPart(assembly, partDocument)`: a new part definition from a part document of version 1 to
  13 (read, upgraded and converted to the assembly's unit first); its physics is not taken.
- `addCadInstance`, `deleteCadInstance`, `setCadPlacement` (followed by the solve in the same step, so
  the degrees of freedom the constraints hold are put back and only free motions change),
  `replaceCadInstancePart` (section 6), `duplicateCadPart` (a copy of a part definition under a new ID,
  for editing one instance's part apart from the others), `editCadPart(assembly, part, operation)` (an
  operation of versions 4 to 12 applied to a part definition, followed by the change records of
  section 6 for every instance).
- `addCadConstraint`, `editCadConstraint`, `deleteCadConstraint`, `solveCadAssembly` (writes the
  placements of section 5; adding or editing a constraint solves at once), and
  `cadAssemblyDiagnostics(assembly, faceTables)` (section 5) without changing the document.
- **Signatures.** An operation that makes something with a new ID returns `{doc, id}`; every other one
  returns the document. `faceTables` is the worker's last reply's face tables per instance body
  (section 9); the operations that solve take it and refuse without it.

  | Operation | Arguments | Returns |
  |---|---|---|
  | `makeCadAssembly` | `(partDocument)` | document |
  | `insertCadPart` | `(doc, partDocument)` | `{doc, id}` |
  | `addCadInstance` | `(doc, {part, name?, placement?})` | `{doc, id}` |
  | `deleteCadInstance` | `(doc, id)` | document |
  | `setCadPlacement` | `(doc, id, placement, faceTables)` | document |
  | `replaceCadInstancePart` | `(doc, id, part)` | document |
  | `duplicateCadPart` | `(doc, part)` | `{doc, id}` |
  | `editCadPart` | `(doc, part, operation)`, `operation` a function from a part document to a part document | document |
  | `addCadConstraint` | `(doc, {kind, instance} \| {kind, faces, offset?}, faceTables)` | `{doc, id}` |
  | `editCadConstraint` | `(doc, id, {offset}, faceTables)` | document |
  | `deleteCadConstraint` | `(doc, id)` | document |
  | `resolveCadConstraintItem` | `(doc, id, index, face)`: item `index` of the constraint's `unresolved` list put on `face`, as `resolveItem` does for a condition | document |
  | `solveCadAssembly` | `(doc, faceTables)` | document |
  | `cadAssemblyDiagnostics` | `(doc, faceTables)` | `{degrees_of_freedom, free, conflicting, redundant}` |
  | `cadContactNotice` | `(before, after)`, two worker replies | `{appeared, lost}` |

- These live in `workspace-cad-assembly.mjs`. Their notices (`cadOperationNotice`) are objects with the
  keys that apply: `instances` (the instances a part edit changed), `bodies` and `interfaces` (entries
  dropped), `unresolved` (the qualified references that became unresolved) and, after the worker's next
  reply, `contacts` `{appeared, lost}` (lists of qualified body pairs in body order) from
  `cadContactNotice(before, after)`.
- The editing operations of versions 4 to 12 act on a part definition (its commands) or on the
  assembly's physics, with references qualified as section 6 says. A part definition is edited in place
  inside the assembly, and the edit changes **every** instance of it (section 6); Studio says so before
  the edit and names the instances. To change one instance alone, `duplicateCadPart` first.

## 9. Meshing and limits

- **Worker protocol 9.** An assembly request carries the part definitions and the placed instances. The
  worker replays each part definition once, from scratch and without state as before, places each
  instance's bodies by its stored placement, checks the constraints (section 5) and interference
  (section 7), finds the touching pairs and their faces, and answers face tables per instance body
  with the surface geometry the constraints need, both in the part definition's coordinates and placed.
  A part document's request and reply are unchanged from protocol 8. The reply's names:
  - `bodies[].id` is the qualified body ID (`inst4:body3`), with `instance` and `part` beside it;
  - each face-table entry of a plane, cylinder or cone carries `geometry` (part definition coordinates)
    and `placed_geometry` (placed): a plane `{"point_mm", "normal"}` (the outward unit normal), a cylinder
    or cone `{"axis_point_mm", "axis"}` (a unit vector); other faces carry neither;
  - the sketch diagnostics, solved points and unresolved sources are per part definition, in a top-level
    `parts` list of `{"id", "sketches", "points_mm", "unresolved_sources"}`.
- **PLC and mesh.** The placed bodies form one PLC of several bodies with the shared contact facets of
  version 6 section 8; meshing, the node split of separated pairs and the size checks of version 12
  section 8 are unchanged. The time bound F of version 12 counts per instance: sampling and the
  imprint of contacts work on each placed instance, so the assembly's F is the sum over instances of
  their part definition's F, each counted once in that part definition's replay (pattern copies included,
  as version 12 counts them) and multiplied by its number of instances; the refusal keeps `params`
  `{"reason": "time", "estimate", "limit": 400}` (16 holes in a part definition with 30 instances give 480 and are refused). Instances of
  one part definition are not meshed once and copied: the mesh of the whole PLC is made at once, so that
  the contact facets are shared and the result does not depend on how instances repeat.
- **Tilted planes.** A plane tilted about an axis other than x, y or z is sampled as triangles locked to
  that plane's lattice of size h, as version 7 section 8 samples it. Exact planar facets are not possible
  there (a vertex shared by three faces cannot be moved by one unit in the last place without breaking
  another face), so this is a limit of 7a: the worker part measured 1 % fewer to 39 % more tetrahedra than with
  the same plane on an axis (h from 1/20 to 1/5 of the face size; section 15).
- **Mesh key.** The key covers what version 6 section 8 lists. For an assembly the PLC holds the placed
  coordinates, so a placement enters the key through it and nothing is added: two assemblies that
  differ only in a placement never share a mesh.
- **Limits.** 1 to 64 instances, at most 32 part definitions and at most 256 bodies over all instances
  (`CAD_ASSEMBLY_LIMIT`, `params` `{reason, count, limit}` with `reason` `instances`, `parts` or
  `bodies`, checked in that order before any replay; the pointer is `/instances` for instances and
  bodies and `/parts` for part definitions). An assembly without instances is
  `{reason: "instances", count: 0, limit: 64}`. The readers (Studio's and the worker's) check these
  right after the grammar and before any replay, so an edit that would break them is refused; on the
  run, mesh and estimate routes the server passes the reader's refusal on and does not check them first
  (no second refusal, the order of section 11 kept). The server's copy of the rule serves the estimate
  route and the tests that compare the two. The bodies are counted from the document: for each
  instance, the bodies its part definition makes (a `new` feature or an `import`) and does not consume
  (a `boolean`), so 5 bodies in 52 instances give 260 and are refused for `bodies`. The element, time and memory
  limits of version 12 section 8 apply as well. The list limits of version 12 stay in assemblies: 128 body entries and 128 interfaces per document (part-level body
  entries keep the first short; question Q16).
- **Measurement.** The memory and time models of version 12 apply with T the tetrahedra of the whole
  assembly. They were measured on models of at most two bodies; before version 13 lands, the solve part
  measures again with 1 to 64 instances (separated and bonded) and 2 to 256 bodies and states the result
  in section 15. Coefficients only grow (every measured run at or below its model). The largest
  unmeasured risk is the memory of a structural run of many bodies on the direct path.
- **Limit of the time model.** The solve part's measurement for 7a (Intel model 173, machine factor 1.20
  corrected against a run of version 12's corpus on the same machine): every run of 1 to 64 bodies
  within the calibrated range (at most 112,414 tetrahedra) is within the time model, and every run of 1
  to 256 bodies within the memory model. With 256 bodies (about 250,000 tetrahedra, outside the
  calibrated range) steady heat and structural runs of instances apart took up to 1.19 times the time model, mostly in
  volume meshing (about 52 s). So the time model can underestimate large meshes outside its calibrated
  range. It is an estimate only and refuses nothing (`CAD_MESH_LIMIT` `time` is the bound on F of
  version 12 section 8); its coefficients are unchanged.

## 10. Studies, runs and results

- Every study kind of versions 10 to 12 runs on an assembly unchanged, with bodies and faces
  qualified. Thermal, electric and structural groups are bodies joined by bonded contacts, now across
  instances.
- A sweep's parameter of kind `dimension` or `feature` gains `part` (the part definition whose sketch or
  feature it names; missing, `CAD_SCHEMA` at `/parameter/part`; unknown, `CAD_ID_UNKNOWN` at
  `/parameter/part`; a sketch, constraint or feature not in that part definition, `CAD_ID_UNKNOWN` at its
  key), and changing it changes every instance of that part definition. A `body` parameter names the
  body entry as written, `<instance>:<body>` or `<part definition>:<body>` (the latter changing every
  instance that has no override). Sweeps of placements and constraint offsets are not in this version
  (section 14).
- **Records** keep the version 12 shapes, with the result names of the next item. `field.region_names`, `bodies`,
  `interfaces` and `overlaps` are keyed by qualified IDs. A record has `instances` exactly when its
  `document.kind` is `assembly` (each record reader states this rule, the sweep record's included),
  written right after `document` (`result, run, document, instances, settings, …` for steady heat,
  `result, run, document, instances, study, settings, …` for study and sweep records, `measured` still
  last): a list in instance order of
  `{"instance", "part", "placement"?}`, `placement` the instance's object exactly as stored (absent for the
  identity), so the same document and settings give the same `instances`. Summaries, comparison, CSV,
  MSH, VTU and the bundle follow version 12 section 10 with the qualified names; a group name that
  `meshine.write_msh` refuses (above 128 bytes) is refused with `CAD_EXPORT` `reason` `name`, as there.
- **Result versions.** The rates of held faces are read from the assembled residual (version 6
  section 9 and version 10 section 9 as amended in 7a), so the records that hold such rates take a new
  result name: `cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`, `cad-joule-v2`,
  `cad-structural-v2` (its heat part) and `cad-sweep-v2` (its points' summaries come from those rates),
  each in the shape of the name it replaces. A run writes the new names, for part documents and
  assemblies alike. Readers still read the earlier names (`cad-steady-heat-v3`, `cad-transient-heat-v1`,
  `cad-electric-v1`, `cad-joule-v1`, `cad-structural-v1`, `cad-sweep-v1`) as written, without
  recomputing them, and Studio summarizes and compares a record of an earlier name as one of the new
  name. The values differ only where a `fixed_temperature` face or a `potential` electrode shares a node
  (an edge or a corner) with a bonded contact area between two bodies, of one part document or of two
  instances; elsewhere the same solve gives the same numbers under both names.
- **Part documents and one-instance assemblies.** With the same worker build, a version 13 part document
  gives the record of the version 12 document it was upgraded from, the same mesh key, versions and
  field, apart from `record.document.version`. The assembly that `makeCadAssembly` makes from it (identity
  placement, no transform) meshes the same PLC, so its mesh and field are the same apart from the
  qualified names.

## 11. Refusal codes

New codes and new uses; every other code is as in version 12.

| Code | Meaning |
|---|---|
| `CAD_ASSEMBLY_CONSTRAINTS` | the assembly is not determined, or has a conflicting or redundant constraint, when a run, meshing or an estimate needs it (`degrees_of_freedom`, `free`, `conflicting`, `redundant`) |
| `CAD_ASSEMBLY_FACE` | a constraint names a face whose surface does not suit its kind (`constraint`, `face`, `surface`) |
| `CAD_ASSEMBLY_PLACEMENT` | `reason` `residual`: a stored placement does not satisfy a kept constraint (`constraint`, `residual_mm`, `residual_deg`); `reason` `contact`: a `mate` with offset 0 whose faces are not found touching (`constraint`, `faces`) |
| `CAD_ASSEMBLY_LIMIT` | too many instances, part definitions or bodies (`reason`, `count`, `limit`) |
| `CAD_UNRESOLVED` | also for a constraint with unresolved faces, and with the new reason `replaced` (section 6) |
| `CAD_MESH_UNSUPPORTED` | `reason` `overlap` also between bodies of different instances, with qualified IDs and `instances`; `reason` `contact` also for the faces of a contact between placed bodies farther apart than the merge distance, gap or penetration (`bodies`, section 7) |
| `CAD_FEATURE_IN_USE` | also for a part definition or an instance that something names (`part` or `instance`, `dependents`) |
| `CAD_EXPORT` | also `reason` `assembly`, at `/kind`: an assembly is not exported as STEP in this version (section 12) |

Checks come in this order: the document grammar (`CAD_SCHEMA`, `CAD_ID_UNKNOWN`, `CAD_RANGE`),
`CAD_ASSEMBLY_LIMIT` (instances, part definitions, bodies), all in the readers; then, in the worker on a
mesh, solve or estimate request: the replay of each part definition, which gives the face tables (with
the replay's own refusals); `CAD_UNRESOLVED`; `CAD_ASSEMBLY_FACE`, found as the diagnostics read the
constraint faces; `CAD_ASSEMBLY_CONSTRAINTS` (section 5); `CAD_ASSEMBLY_PLACEMENT` `reason` `residual`
(section 5); the contacts of section 7 (`CAD_MESH_UNSUPPORTED` `overlap` and `contact`, then
`CAD_ASSEMBLY_PLACEMENT` `reason` `contact`); then the version 12 checks before meshing, and the mesh.
Each step names the first refusal it finds in document order. The worker gives every refusal after the
readers'; the server passes it on (section 9).

## 12. Compatibility and distribution

- **Reading.** Readers accept versions 1–13. A version 12 file is checked against the version 12
  grammar first, then only its version becomes 13; it is a part document.
- **Saving** writes version 13. A part document stays a part document; it becomes an assembly only by
  `makeCadAssembly`, which writes a new document.
- **Older Studio builds** read at most version 12 and refuse version 13 with `CAD_VERSION_NEWER`.
- **Worker.** Protocol 9 for assemblies (section 9); part documents keep protocol 8 requests.
- **STEP export.** An assembly is not exported as STEP in this version: the worker's `--step-export`,
  the server's STEP export route and Studio's STEP export refuse it with `CAD_EXPORT`, path `/kind`,
  `params` `{"reason": "assembly"}`, rather than write an empty or partial file (section 14). Part
  documents export as version 7 section 9 says.
- **Distribution.** Unchanged from version 12: the worker is built from source and not shipped.

## 13. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and editing | `workspace-cad-schema.mjs`, the editing modules, `tools/studio_cad/document.rs` | The version 13 readers in Studio and the worker with the same code, pointer and parameters; the upgrade; qualified references; the per-instance change records and the reason `replaced`; the operations of section 8; part-level body defaults; the constraint solve and its diagnostics; the `part` of sweep parameters |
| Worker | `tools/studio_cad/` outside `document.rs` | Protocol 9: one replay per part definition, placement by the kernel's rigid transform, the constraint check, interference and contacts between placed bodies, face tables with surface geometry per instance body; first, whether the pinned kernel gives a rigid transform of a body and contacts between transformed bodies (question Q10) |
| Solve | `cad_study.py`, `cad_runs.py`, the export module | Meshing of the placed bodies with the mesh key of section 9, the studies on assemblies, `instances` in records, qualified names in summaries and exports, the estimate route and the limits |
| Studio | the version 13 files of this part | The instance tree, placement and constraint editing with the diagnostics, instance selection (instance and face), the notices of section 6 and section 7, the new refusals in English and Korean |
| Acceptance | the acceptance pages and cases | Cases for placement, each constraint kind and its refusals, per-instance conditions, part edits followed by every instance, replacement, contacts and interference between instances, and studies on assemblies against independent references |

## 14. Questions for review

Decided by the coordinator in the first review:

- **Kernel (Q10).** The pinned SolidCraft (021f7159) places solids by a rigid transform that keeps
  face and edge numbering and history, and finds contacts between placed solids; the instance face
  tables, the 90° rule and the contact bands of sections 4 and 7 follow from the worker part's probes.
- **Contacts beyond the merge distance** are refused with `CAD_MESH_UNSUPPORTED` `contact` naming the
  pair (section 7), and the guaranteed bands are those of the table there.
- **Whole multiples of 90°** give exact matrix entries (section 4).
- **Tilted planes** stay sampled on their lattice in 7a, a limit with the worker part's measurement (sections 9 and
  15).
- **Contact bands, second review.** The gap rule is the worker's relative one of version 6, and a
  penetration between 1e-8 and 1e-4 mm is meshed as a contact or refused with `contact`, depending on the
  kernel (section 7); the earlier band of 3e-8 to 1e-5 mm, always refused, came from a turn of 90° in
  radians whose cosine left a rounding tail (section 15).
- **Contact bands, third review (coordinator).** Measured through the mesh rather than the PLC, a
  contact meshes only within the PLC's merge distance; a gap or penetration between it and the
  contact rule's 1e-6 of the size failed in the mesher (`InvalidPLC`, `RegionError`) and is now refused
  with `contact` before meshing, for every turn measured. This replaces the kernel-dependent band of the
  second review (section 7; the worker part's note in section 15).
- **Interface names.** The reply names of protocol 9 that the worker part implemented, the operation
  signatures and `resolveCadConstraintItem` (section 8), the limits checked by the readers and the server
  alike with 0 instances a `CAD_ASSEMBLY_LIMIT`, body entries told apart by the list that holds the ID,
  the place of `instances` in records, dependents of body entries and interfaces (section 6) and the path
  of an assembly's own `commands` (section 1).
- **Sweeps of placements and offsets** are not in 7a. Kept for the next piece as written for review:
  two parameter kinds, `constraint` `{constraint, key: "offset"}` (a `mate` offset, a length) and
  `placement` `{instance, key}` with `key` `x`, `y`, `z` (a translation component, a length) or `angle`,
  for an instance held by `fixed` only (`CAD_SCHEMA` at `/parameter/instance` otherwise); each point's
  document solved (section 5) after the value is written, a point that the solve cannot place a refused
  point, and the lengths scaled on a unit change.
- **STEP export of assemblies** is not in 7a: refused with `CAD_EXPORT` `assembly` alike in Studio, the
  worker and the server (section 12); kept for the next piece.
- **`instances` in records** without a record version of their own: present exactly when
  `document.kind` is `assembly`, in the shape of section 10.
- **Rates of held faces (the user's decision, 2026-12-14).** Applied: a `potential` or
  `fixed_temperature` condition takes its rate from the assembled residual (each body its own element
  residual where held faces of several bodies meet), and a bonded contact's rate from body a's side, its
  held faces' share less its element residual (version 6 section 9 and version 10 section 9 as amended),
  so a face that meets a bonded contact at an edge no longer gives the
  contact part of its rate; part documents with several bodies change alike. Body values, fields, heat
  flux and convection rates and the structural reactions of version 11 (assigned per node from the whole
  solve) do not change. The records take new result names (section 10). No registered case checks a
  changed rate; a case with the solve part's geometry is added by the acceptance part.
- **Contact tolerance** at least the placement check's, and a `mate` with offset 0 whose faces are not
  found touching refused with `CAD_ASSEMBLY_PLACEMENT` `contact` (sections 5 and 7); the number is
  settled after question Q10.

Answered in the text (notes of the parts; review may change them):

- **Rotation.** Axis and angle in degrees, the angle in (0, 180], written without rounding as the
  shortest round-trip decimal; a zero turn is no `rotation`; at 180° the axis's first nonzero component is
  positive (section 4). Studio's proposal to round to 1e-9 mm and 1e-9° is not taken: rounding would move a
  solved placement off its constraints.
- **Materials and conditions per part or per instance.** Part-level body entries as defaults,
  instance entries override field by field; conditions per instance only (section 7).
- **Editing a part inside the assembly.** Allowed through `editCadPart`, changing every instance;
  `duplicateCadPart` separates one (section 8).
- **Who solves.** Studio, as an editing operation; `setCadPlacement` solves in the same step; the
  worker checks, with the residuals of section 5; `free` is `{instance, degrees_of_freedom, motions}`.
- **Grammar.** `:` rather than `/`; internal tags keep `?` and `~` first (section 2).
- **A version 12 part document.** It stays a part document with the same record apart from the
  version, and `makeCadAssembly` makes a new one-instance model whose mesh is the same (sections 8, 10).
- **Deleting, interference, notices, surfaces, replaced items.** `CAD_FEATURE_IN_USE`
  `{part|instance, dependents}`; overlap bodies in body order with their instances; the notice keys of
  section 8; the surface kinds of version 5; `part` on a `replaced` item (sections 5 to 8).
- **Limits and counting.** Counted from the document in the order instances, part definitions,
  bodies; the list limits of 128 stay; F summed over instances (section 9); measurement before landing.
- **Ties and orders.** The 180° turn rule, axis lines without direction, conflicting and redundant
  in document order, a second `fixed` redundant (section 5); sweep `part` refusals (section 10).

Open (proposals in the text above; answers will replace them):

- **Q1 One file.** Part definitions are embedded in the assembly, so a run and its bundle depend
  on one file. Part definitions kept in other files would need a file identity and an update rule;
  proposed for a later version.
- **Q2 Rotation.** Axis and angle in degrees (section 4); the alternative is a rotation matrix
  or a quaternion, exact for the worker but harder to edit.
- **Q3 Mirrored instances.** Proposed: not in this version (a placement has determinant +1).
- **Q4 Determined assemblies.** A run needs zero degrees of freedom (section 5), with `fixed`
  available for any instance; the acceptance part agrees. The alternative lets free motions keep their stored placement.
- **Q5 The solve.** The closed-form order of section 5 and its tolerances (1e-9 of the model size
  and 1e-9 rad; the acceptance part proposes 1e-9 for planes and 1e-12 for rotated normals); a `mate` that aligns the
  normals instead of opposing them (aligned or flipped); and other kinds (`parallel`, `distance` between
  points, `angle`) later.
- **Q6 Contacts after an edit.** Listed in the notice without blocking (E: testable so); or
  confirmed before a run.
- **Q7 Replacement candidates.** The reason `replaced` with the same-named reference as the
  only candidate, applied only by the user (section 6).
- **Q8 Interference.** The volume rule of version 6 (1e-9 of the smaller body) between
  instances (E: keep), which holds from penetrations of about 1e-4 mm (section 7), and whether Studio
  should show the overlap volume (the refusal carries none).
- **Q9 Cost.** F summed over instances, and the measurement of section 9.
- **Q11 Limits.** 64 instances, 32 part definitions, 256 bodies, to be confirmed by the solve part's
  measurement.
- **Q13 Part defaults.** Whether conditions should also have part-level defaults (proposed: no).
- **Q14 Contact tolerance.** The bands of section 7 (contacts mesh within the merge distance
  `max(1e-9 × D, 1e-9 mm)`), measured on one kernel revision and one sampler; whether a later kernel
  or sampler must be measured again before its bands are stated.
- **Q15 Default contact state.** Bonded unless listed as separated, as in version 6; the user may
  decide otherwise for assemblies.
- **Q16 List limits.** 128 body entries and 128 interfaces per document, against 256 bodies.

## 15. Implementation notes

Added by the parts as they land, in the order schema, worker, solve, Studio.

- **The constraint solve (`workspace-cad-assembly.mjs`).** Constraints with an `unresolved`
  item take no part. The kept ones are taken in document order, in passes: `fixed` places its instance;
  a `mate` or `concentric` with one instance placed moves the other one, with both placed the one whose
  rows still leave freedom (the second on a tie), and with neither placed waits for a later pass. When a
  pass places nothing, the first instance of the first waiting constraint is taken as placed where it
  stands. A `mate` turns its moving instance about the moving face's placed point by the smallest turn
  that makes the normals opposite (at exactly 180° about `normalize(n × e)` of section 5), then moves it
  along the reference normal to the offset; a `concentric` turns it about the moving axis point by the
  smallest turn that makes the axis lines parallel, then moves it by the shortest vector onto the
  reference axis. Each kept constraint puts rows on its moving instance's twist [v, ω] about the placed
  origin: a `mate` one row for the distance along the normal and two for the turns about axes in the
  plane, a `concentric` two for the axis point's motion across the axis and two for the turns across
  it, `fixed` all six. A constraint whose rows add no rank is redundant when it holds and conflicting
  when not; a move that breaks a kept constraint of the moved instance is not made and the constraint
  is conflicting. Holding means within 1e-9 of the model size (the largest absolute coordinate of the
  translations and face points, at least 1 mm) and 1e-9 rad. An instance's degrees of freedom are 6
  minus the rank of its rows; its free motions are the null space in row echelon form with the turns
  first, so that each free turn is one motion about its own line. A constraint that already holds within
  these tolerances moves nothing, so a solved document solves to itself. The placements written are the
  shortest round-trip decimals of the rotation's axis and angle and of the translation; the identity's
  fields are left out. The angle is `atan2(|w| / 2, (tr R − 1) / 2)`, w the matrix's skew part: a turn
  within 1e-9 rad of none is not written, and one within 1e-9 rad of a half turn is written as 180°.
  The axis is w normalized, except past 90° where w is too small to give it (its norm at most 2·10⁻⁶);
  there it is the column of `(R + Rᵀ − 2 cos θ I) / (2 (1 − cos θ))` at its largest diagonal entry, with
  the sign of w.

- **Kernel probes (recorded by the schema part).** On SolidCraft 021f7159 a rigid transform keeps face and
  edge numbering and history, and placed solids touch over areas within 1e-13 after translations and
  turns of 30°, 37°, 90° and 180°. The contacts of section 7 were measured through the mesh: the worker part's
  note in this section has the table, which replaces the PLC-only measurement recorded here before. A
  plane tilted about another axis
  is sampled on its lattice (version 7 section 8): exact planar facets would need a vertex shared by
  three faces to move by one unit in the last place, which breaks another face, and the tetrahedra
  measured 1 % fewer to 39 % more than with the plane on an axis, for h from 1/20 to 1/5 of the face size.
**Worker (protocol 9).** `tools/studio_cad/placement.rs` replays each part definition once with
the commands of a part document, places each instance's bodies with `kernel::transform_matrix` (an
identity placement is not transformed; a turn of 90° or 180° about x, y or z has entries exactly 0, 1
or −1), and answers the bodies `<instance>:<body>` with `instance` and `part`, face tables whose
references are qualified and whose rows carry `geometry` (the part definition's coordinates) and
`placed_geometry` (placed) for planes (`point_mm`, outward `normal`) and cylinders and cones
(`axis_point_mm`, `axis`), and `parts` (per part definition: `sketches`, `points_mm`,
`unresolved_sources`). F is counted in each part definition's replay times its number of instances,
and the refusal's `estimate` is the assembly's F where it first passes 400 (16 holes in 26 instances
give 416). A one-instance assembly at the identity gives the PLC of its part document, the same
vertices, facets, samples and locks, with the tags qualified.

*Tilted planes (limit of 7a, coordinator's decision).* The mesher needs a facet's points exactly
coplanar on the doubles. A turn about an axis other than x, y or z moves the corners of a box's faces
off their planes by about 1e-15 mm, and a corner is shared by three faces, so no rounding of the
points makes all of them exact. The worker samples such a face on its plane's lattice at the size h
as locked triangles (version 7 section 8), which keeps it planar; unlocked triangles instead would be
near-coplanar facets meeting at segments, the mesher's `RoundingError` case. Measured on one 10 mm
box (the worker's PLC meshed by `simcase.studio.cad_mesh.build`, quality `practical`, one thread on a
cloud container with an Intel Xeon at 2.30 GHz, 2026-12-14):

| h (mm) | axis-aligned | turned 30° about z | turned 37° about (1, 2, 3), lattice |
|---|---|---|---|
| 2 | 1,056 tetrahedra | 1,002 | 1,470 (+39 %) |
| 1 | 6,060 | 6,034 | 6,533 (+8 %) |
| 0.5 | 42,104 (5.1 s) | 42,356 (4.7 s) | 41,696 (−1 %, 3.8 s) |

Two such boxes turned alike and touching face to face mesh at h = 1 mm with 13,086 tetrahedra, each
body's volume 1000 mm³ within 5e-13 relative, and 330 triangles on the shared contact. A turn about z
alone keeps the faces exactly planar (one facet each).

Measured again on 2026-12-14 (worker of claude/cad7a-integ-rehearsal-5 ec394d089, h = 2 mm,
`simcase.studio.cad_mesh.build`, quality `practical`): AS19's plate and plate_hole, each turned about 20
random axes by random angles (40 placements, seed 7). With the planes on their lattice (as the worker
does) all 40 mesh, with 1.12 to 1.70 times (mean 1.36) the tetrahedra of the same part unturned; the
worst face of each placement has 1.34 to 1.64 times (median 1.49) its triangles unturned, never over
AS19b's bound of 2 (AS19b's own 37° about (1, 2, 3): 1.49). With each tilted plane given instead as the
constrained Delaunay triangles of its boundary, unlocked so that the mesher refines it as a plane, none
of the 40 meshes: 39 stop with `RefineError` 'subfacet … is degenerate in doubles' (near-coplanar
triangle facets) and one passes the mesher's 200,000-point cap. So tilted planes stay on their lattice.

*Contacts, measured through the mesh.* Two faces mesh as one contact only when they lie within the
PLC's merge distance, max(1e-9 of the largest body's box diagonal, 1e-9 mm) (`sample.rs` merges points
that close); farther apart, the worker's contact (found up to 1e-6 of the size) gave a PLC the mesher
refused. Two 10 mm boxes (diagonal 17.3 mm, merge distance 1.7e-8 mm), moved or turned 90° about z,
meshed at h = 2 mm by `simcase.studio.cad_mesh.build`:

| Faces apart by | Before (PLC only checked) | Mesh before | Worker now |
|---|---|---|---|
| gap or penetration ±1e-12 to ±1e-8 mm | contact, 100 mm² | about 2,000 tetrahedra | the same |
| penetration 3e-8, 1e-7, 1e-6, 1e-5 mm | contact | `InvalidPLC` (facets cross) | `CAD_MESH_UNSUPPORTED` `contact` |
| gap 3e-8, 1e-7, 3e-7, 1e-6, 1e-5 mm | contact | `RegionError` (a region leaks) | `CAD_MESH_UNSUPPORTED` `contact` |
| penetration 1e-4 mm | overlap | — | overlap |

Two boxes turned 37° about (1, 2, 3) gave the same: ±1e-8 mm and 0 meshed, 3e-8 to 1e-5 mm either way
refused as `contact`, 1e-4 mm an overlap. The worker checks, before meshing, the separation of each
contact's planar and cylindrical faces (the planes' distance; the axes' distance plus the radii's
difference) against the merge distance. Part documents keep their behaviour in 7a: two bodies of one
part document 1e-9 to 1e-6 of the size apart still end in `CAD_MESH_QUALITY` `mesher`, a candidate for
the same refusal in the next piece.