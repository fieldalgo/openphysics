# CAD document version 13: assemblies of part instances

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v13.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 12](cad_document_v12.md) · [Version 6](cad_document_v6.md) · [Version 5](cad_document_v5.md)

**Status: planned contract (draft for review).** This page is the contract for the first part of the
seventh stage of Studio CAD (7a): assemblies. An assembly places several **instances** of reusable
**part definitions**, positions them by a small set of **assembly constraints**, and carries the
materials, conditions, contacts and studies of version 12 per instance. Studio and the CAD worker do not
read or write version 13 yet, and implementation starts after version 12 lands. The tracks of section
13 implement it, and the acceptance cases are registered apart from them. A later change may amend this
page. The amending change must edit this page, its Korean counterpart and the affected tests together.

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
kept in other files, mirrored instances, patterns of instances, motion or kinematics, two-way coupling
between physics, transfer of fields between meshes, electromagnetics and fluids, and partial
recomputation (stage 7b and later).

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
  keys in an assembly are refused with `CAD_SCHEMA`.
- A **part definition** is `{"id", "name", "next_id", "files", "workplanes", "commands"}`: the geometry
  of a version 12 document (version 7 `files`, version 4 `workplanes`, and the commands of versions 4 to
  9). Its commands mean what they mean in a part document. It holds no materials, bodies, interfaces,
  conditions or studies: those belong to the assembly and are written per instance.
- `materials`, `bodies`, `interfaces`, `conditions` and `studies` have the version 12 shapes; every body
  and face they name is instance-qualified (section 6).
- An optional key is written only when it differs from its default, as in version 5.

## 2. Identifiers

- **Two levels of namespace.** The assembly's IDs (part definitions, instances, constraints, materials,
  conditions, studies) are unique across the assembly and come from its `next_id`. The IDs inside a
  part definition (its sketches, features, bodies, workplanes, files) are unique within that part
  definition and come from its own `next_id`; two part definitions may both have `body3`.
- **Prefixes.** `partdef` (part definition), `inst` (instance) and `ac` (assembly constraint) join the
  prefixes of version 4. `part` is already the prefix of a split child (version 4 section 2), so a part
  definition does not use it.
- **The instance separator `:`.** `:` is outside the ID characters of version 4 section 2 and in no
  reference grammar, so it joins an instance ID and an ID or reference of its part definition without
  ambiguity: `inst4:body3` is body `body3` of instance `inst4`, and
  `inst4:body3/extrude2/sketch1/end` is that face of instance `inst4`. The text after the first `:` is
  read with the reference grammar of the part definition. Summary names (`bodies/inst4:body3/…`),
  contact tags (`~inst4:body3|inst5:body3`), region names and exported group names take the qualified
  IDs unchanged, and splitting them on `/` still finds the quantity part of version 12 section 10.
- **No reuse** and **no positions**: as version 4.

## 3. Units

An assembly has one `unit`, and every length in its part definitions, placements, constraint offsets and
conditions uses it. Changing the unit scales, as version 4 section 3 says, every length of every part
definition (the lengths of versions 4 to 12), each `translation` and each `mate` `offset`; rotations
are angles in degrees and do not change. When a part document with another unit is inserted as a part
definition (section 8), its lengths are converted to the assembly's unit the same way first.

## 4. Part definitions and instances

- **Instance** `{"id", "name"?, "part", "placement"?}`. `part` names a part definition
  (`CAD_ID_UNKNOWN` at `/instances/<i>/part` otherwise). Every instance of one part definition has the
  same geometry; editing the part definition changes every instance (section 6). An assembly has 1 to
  64 instances and at most 32 part definitions; a part definition no instance uses is kept (Studio may
  offer to delete it).
- **Placement** `{"translation"?, "rotation"?}`, default the identity. `translation` is `[x, y, z]` in
  the document unit, each component within ±1e6 mm. `rotation` is `{"axis": [x, y, z], "angle"}`: a
  right-handed turn by `angle` degrees about the axis through the part definition's origin, then the
  translation. The axis is nonzero (`CAD_SCHEMA` at `/instances/<i>/placement/rotation/axis`) and need
  not be unit length: readers normalize it. `angle` is in (0, 180]; a rotation of 0 is written by
  leaving `rotation` out, and a turn of more than 180° is written as the opposite axis with 360° minus
  the angle (`CAD_SCHEMA` at `.../angle` otherwise). Writers write the axis as given and do not
  normalize it in the file.
- **Who applies it.** The worker places each instance's bodies with the kernel's rigid transform built
  from the stored placement, so a run depends only on the stored numbers. Studio computes the same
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
  `CAD_ASSEMBLY_FACE`, `params` `{constraint, face, surface}`, from the worker's face table.
- **Diagnostics**, as version 5 section 5 for sketches: Studio solves the constraints in document order
  and reports `degrees_of_freedom` (the sum over instances), `free` (the instances that can still move,
  sorted by ID), `conflicting` and `redundant` (constraint IDs). A constraint is `conflicting` when it
  cannot hold together with the constraints before it that are kept, and `redundant` when those
  constraints already imply it. Neither is kept.
- **The stored placement is what is meshed.** The solve is an editing operation: it writes the
  placements it finds, and the worker never moves an instance. Before meshing the worker checks every
  kept constraint against the stored placements, within 1e-9 of the model size for distances and 1e-9
  rad for angles, and refuses a constraint that does not hold with `CAD_ASSEMBLY_PLACEMENT`, `params`
  `{constraint, residual_mm, residual_deg}`. So a run is reproducible from the file alone.
- **A run needs a determined assembly.** Meshing, solving and the estimate route refuse an assembly with
  any degree of freedom left, or any conflicting or redundant constraint, with
  `CAD_ASSEMBLY_CONSTRAINTS`, `params` `{degrees_of_freedom, free, conflicting, redundant}`, as a
  feature refuses an unfinished sketch. `fixed` makes any instance determined where it stands. An
  assembly that is not used for a run may be under-constrained.
- **Deterministic solve.** The solve is closed-form and in document order: each instance is placed by the
  constraints that tie it to instances already placed (a `mate` turns it by the smallest angle that
  makes the normals opposite and moves it along the normal to the offset; a `concentric` turns it by the
  smallest angle that aligns the axes and moves it onto the axis), with no iteration and no random start.
  The same document and face tables give the same placements. The exact procedure is track A's note in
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
  condition or a constraint to a face**. Constraints gain the `unresolved` list of conditions: a
  constraint with a nonempty `unresolved` list blocks the solve and every run with `CAD_UNRESOLVED`.
- **Replacing an instance's part definition** (`replaceInstancePart`). The kernel gives no history
  between two part definitions, so no face of the old one has a successor by history. Every reference
  of the instance in conditions and constraints becomes `unresolved` with the new reason `replaced`,
  and its candidate is the reference with the same text in the new part definition when that resolves
  there (for a part definition made by copying and editing the old one), otherwise none. Studio may
  offer "use the same-named faces"; it does not apply that choice automatically, so nothing lands on a
  face of the new part without the user's confirmation. Body entries and interfaces of the instance are
  kept when the new part definition has a body with the same ID and dropped otherwise, in the same
  history entry, listed in the notice of the change.
- **Deleting.** Deleting a part definition that an instance uses, or an instance that a condition,
  constraint, body entry, interface or study names, is refused with `CAD_FEATURE_IN_USE` and
  `params.dependents`, as version 5 section 9.

## 7. Bodies, contacts and conditions

- **Bodies.** The bodies of an assembly are the bodies of every instance, named `<instance>:<body>`, in
  instance order and, within an instance, in the order of their `new` features. Body entries
  (`material`, `heat_source_density`, `mesh_size`) are per instance body.
- **Contacts.** Two bodies touch, of one instance or of two, under the rule of version 6 section 5:
  faces on the same surface with opposite outward normals that overlap over an area. The worker finds
  the touching pairs from the placed geometry; they are not stored. A pair is **bonded** (the mesh shares
  nodes on the contact area, a continuous interface) unless `interfaces` lists it as **separated**
  (coincident nodes not shared, no interface), as version 6. Studio lists every touching pair with its
  area and state, from the worker's `contacts`.
- **Contacts after an edit.** After a part definition is edited, an instance is moved or its part
  definition is replaced, Studio compares the touching pairs before and after and lists, in the notice
  of the change, the pairs that appeared (bonded by default) and the pairs that no longer touch (their
  `interfaces` entries are kept and have no effect, as version 6). Whether an appeared pair must be
  confirmed before a run is question Q6.
- **Interference.** Two bodies whose intersection has a volume above 1e-9 of the smaller body's volume
  overlap and are refused before meshing with `CAD_MESH_UNSUPPORTED` `reason` `overlap`, `params.bodies`
  the two qualified body IDs, as version 6 section 8. Smaller intersections are kernel tolerance and
  count as touching or apart. Studio shows the overlap as soon as the worker's reply has it, without
  waiting for a run.
- **Conditions.** Every condition kind of versions 4 to 12 applies to instance faces with its version 12
  rules (one condition per category per face, exposed parts of faces, `CAD_CONDITION_INTERFACE`).

## 8. Editing operations and undo

Every operation is one undo step and leaves a valid document or is refused without change:

- `makeCadAssembly(partDocument)`: an assembly with the part document's geometry as one part definition
  and one instance at the identity with a `fixed` constraint, its materials, body entries, interfaces,
  conditions and studies kept with every body and face qualified by that instance. The part document is
  not changed.
- `insertCadPart(assembly, partDocument)`: a new part definition from a part document of version 1 to
  13 (read, upgraded and converted to the assembly's unit first); its physics is not taken.
- `addInstance`, `deleteInstance`, `setPlacement`, `replaceInstancePart` (section 6), `duplicatePart`
  (a copy of a part definition under a new ID, for editing one instance's part apart from the others).
- `addConstraint`, `editConstraint`, `deleteConstraint`, `solveCadAssembly` (writes the placements of
  section 5; adding or editing a constraint solves at once).
- The editing operations of versions 4 to 12 act on a part definition (its commands) or on the
  assembly's physics, with references qualified as section 6 says.

## 9. Meshing and limits

- **Worker protocol 9.** An assembly request carries the part definitions and the placed instances. The
  worker replays each part definition once, from scratch and without state as before, places each
  instance's bodies by its stored placement, checks the constraints (section 5) and interference
  (section 7), finds the touching pairs and their faces, and answers face tables per instance body
  with the surface geometry the constraints need (a plane's point and normal, a cylinder's or cone's
  axis point and direction). A part document's request is unchanged from protocol 8.
- **PLC and mesh.** The placed bodies form one PLC of several bodies with the shared contact facets of
  version 6 section 8; meshing, the node split of separated pairs and the size checks of version 12
  section 8 are unchanged. The time bound F counts every instance's faces, as each instance's tools
  are applied in its part definition's replay once and its copies are placed by transform (question Q9).
- **Mesh key.** The key covers what version 6 section 8 lists, which for an assembly includes the PLC
  of the placed bodies; it also covers the part definitions' geometry and each instance's part and
  stored placement, so two assemblies that differ only in a placement never share a mesh.
- **Limits.** 1 to 64 instances, at most 32 part definitions and at most 256 bodies over all instances
  (`CAD_ASSEMBLY_LIMIT`, `params` `{reason, count, limit}` with `reason` `instances`, `parts` or
  `bodies`), besides the element, time and memory limits of version 12 section 8.

## 10. Studies, runs and results

- Every study kind of versions 10 to 12 runs on an assembly unchanged, with bodies and faces
  qualified. Thermal, electric and structural groups are bodies joined by bonded contacts, now across
  instances.
- A sweep's parameter of kind `dimension` or `feature` gains `part` (the part definition whose sketch or
  feature it names), and changing it changes every instance of that part definition. Sweeping a
  placement or a constraint offset is not in this version.
- **Records** keep the version 12 shapes. `field.region_names`, `bodies`, `interfaces` and `overlaps`
  are keyed by qualified IDs; a record also holds `instances`: per instance its part definition and
  stored placement, so a result shows where each body was. Summaries, comparison, CSV, MSH, VTU and the
  bundle follow version 12 section 10 with the qualified names.

## 11. Refusal codes

New codes and new uses; every other code is as in version 12.

| Code | Meaning |
|---|---|
| `CAD_ASSEMBLY_CONSTRAINTS` | the assembly is not determined, or has a conflicting or redundant constraint, when a run, meshing or an estimate needs it (`degrees_of_freedom`, `free`, `conflicting`, `redundant`) |
| `CAD_ASSEMBLY_FACE` | a constraint names a face whose surface does not suit its kind (`constraint`, `face`, `surface`) |
| `CAD_ASSEMBLY_PLACEMENT` | a stored placement does not satisfy a kept constraint (`constraint`, `residual_mm`, `residual_deg`) |
| `CAD_ASSEMBLY_LIMIT` | too many instances, part definitions or bodies (`reason`, `count`, `limit`) |
| `CAD_UNRESOLVED` | also for a constraint with unresolved faces, and with the new reason `replaced` (section 6) |
| `CAD_MESH_UNSUPPORTED` | `reason` `overlap` also between bodies of different instances, with qualified IDs |
| `CAD_FEATURE_IN_USE` | also for a part definition or an instance that something names |

Checks come in this order: the document grammar (`CAD_SCHEMA`, `CAD_ID_UNKNOWN`), `CAD_ASSEMBLY_LIMIT`,
`CAD_UNRESOLVED`, `CAD_ASSEMBLY_CONSTRAINTS`, the worker's replay and `CAD_ASSEMBLY_FACE`,
`CAD_ASSEMBLY_PLACEMENT`, then the version 12 checks before meshing.

## 12. Compatibility and distribution

- **Reading.** Readers accept versions 1–13. A version 12 file is checked against the version 12
  grammar first, then only its version becomes 13; it is a part document.
- **Saving** writes version 13. A part document stays a part document; it becomes an assembly only by
  `makeCadAssembly`, which writes a new document.
- **Older Studio builds** read at most version 12 and refuse version 13 with `CAD_VERSION_NEWER`.
- **Worker.** Protocol 9 for assemblies (section 9); part documents keep protocol 8 requests.
- **Distribution.** Unchanged from version 12: the worker is built from source and not shipped.

## 13. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | `workspace-cad-schema.mjs`, the editing modules, `tools/studio_cad/document.rs` | The version 13 readers in Studio and the worker with the same code, pointer and parameters; the upgrade; qualified references; the per-instance change records and the reason `replaced`; the operations of section 8; the constraint solve and its diagnostics |
| B — worker | `tools/studio_cad/` outside `document.rs` | Protocol 9: one replay per part definition, placement by the kernel's rigid transform, the constraint check, interference and contacts between placed bodies, face tables with surface geometry per instance body; first, whether the pinned kernel gives a rigid transform of a body and contacts between transformed bodies (question Q10) |
| C — solve | `cad_study.py`, `cad_runs.py`, the export module | Meshing of the placed bodies with the mesh key of section 9, the studies on assemblies, `instances` in records, qualified names in summaries and exports, the estimate route and the limits |
| D — Studio | the version 13 files of track D | The instance tree, placement and constraint editing with the diagnostics, instance selection (instance and face), the notices of section 6 and section 7, the new refusals in English and Korean |
| E — acceptance | the acceptance pages and cases | Cases for placement, each constraint kind and its refusals, per-instance conditions, part edits followed by every instance, replacement, contacts and interference between instances, and studies on assemblies against independent references |

## 14. Questions for review

Open (proposals in the text above; answers will replace them):

- **Q1 (all) One file.** Part definitions are embedded in the assembly, so a run and its bundle depend
  on one file. Part definitions kept in other files (linked, updated from their file) would need a
  file identity and an update rule; proposed for a later version.
- **Q2 (A, B, D) Rotation.** Axis and angle in degrees (section 4), as every other angle in the
  document; the alternative is a rotation matrix or a quaternion, exact for the worker but harder to
  edit. Which, and how many digits writers keep.
- **Q3 (all) Mirrored instances.** Proposed: not in this version (a placement has determinant +1); a
  mirrored part is its own part definition.
- **Q4 (A, D, E) Determined assemblies.** A run needs zero degrees of freedom (section 5), with `fixed`
  available for any instance. The alternative lets free degrees of freedom keep their stored placement.
- **Q5 (A) The solve.** The closed-form order of section 5 and the tolerances (1e-9 of the model size,
  1e-9 rad), and which other constraint kinds (`parallel`, `distance` between points, `angle`) are
  wanted later.
- **Q6 (all) Contacts after an edit.** Whether a pair that appears after an edit must be confirmed
  (bonded or separated) before a run, or stays bonded by default as in version 6; the proposal lists it
  in the notice without blocking.
- **Q7 (A, D, E) Replacement candidates.** The reason `replaced` with the same-named reference as the
  only candidate, applied only by the user (section 6).
- **Q8 (B, C, E) Interference.** The volume rule of version 6 (1e-9 of the smaller body) between
  instances, and whether Studio should show the overlap volume.
- **Q9 (B, C) Cost.** Replaying each part definition once and placing copies; how the time bound F of
  version 12 counts instances, and the memory model for many bodies.
- **Q10 (B) Kernel.** Whether the pinned SolidCraft gives a rigid transform of a solid and the imprint
  of version 6 section 13 between transformed solids, checked through its public API only.
- **Q11 (all) Limits.** 64 instances, 32 part definitions, 256 bodies (section 9).
- **Q12 (A, C) Sweeps.** `part` in dimension and feature parameters (section 10); sweeping placements
  or offsets later.

## 15. Implementation notes

Added by the tracks as they land, in the order A, B, C, D.
