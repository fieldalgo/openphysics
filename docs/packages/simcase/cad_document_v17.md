# CAD document version 17: natural frequencies

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v17.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 16](cad_document_v16.md) · [Version 12](cad_document_v12.md) · [Version 11](cad_document_v11.md) · [Support](cad_support.md)

**Status: contract, implemented.** Studio and the CAD worker read and check version 17 and upgrade earlier versions to
it. This page says what version 17 adds: a study of the natural frequencies and mode shapes of a CAD part or assembly.
All 12 cases of section 8 are wired and run ([acceptance](cad_modes_acceptance.md)). Section 11, frictionless contact
between bodies, is implemented: Studio, the CAD worker and the server read, check and solve it, and 18 of its 19 cases
are wired ([contact acceptance](cad_contact_acceptance.md); CT10 compares other corpora's records and is run by a
script). A later change that corrects this
page updates it, its Korean page and the tests together. Section 17, linear buckling, is built in the readers and the server (section 17's status
says what follows).

**Why a new version.** The study kind `modes` is unknown to a version 16 reader (`CAD_SCHEMA`). A version 17 file is
refused by version 16 readers with `CAD_VERSION_NEWER`. The interface state `contact` of section 11 is
unknown to a version 16 reader too (`CAD_SCHEMA`). So are the study kind `buckling` and the material property `yield_strength` of section 17.

## 1. Document

The document shape of version 16 with `version` 17. A study may be of the kind `modes` (section 2) or `buckling`
(section 17), an interface may have the state `contact` (section 11), and a material may have `yield_strength`
(section 17.6). Nothing else changes.
Readers accept versions 1 to 17; a version 16 file is checked against the version 16 grammar first, and then
only its version becomes 17. A run of an upgraded document gives the record of version 16 bit for bit apart from the
embedded document's `version`.

## 2. The study

```json
{"id": "study7", "name": "Frequencies", "kind": "modes", "count": 6, "element_order": 2}
```

| Key | Meaning |
|---|---|
| `count` | required, a whole number from 1 to 40: how many of the lowest frequencies are found |
| `element_order` | optional, 1 or 2, as version 16 section 15.1 |
| `bodies` | optional, as version 16 section 18.1 |
| `mesh` | optional, as version 15 section 5 |

The keys come in this order after `id`, `name` and `kind`. `element_shape`, `acceleration_m_s2`, `heat`, `coupling`
and `reference_kelvin` are not keys of this kind.

Refusals, in the reader, with S the path `/studies/<i>`, the same code and path from Studio, the worker and Python:

1. `CAD_SCHEMA` at `S/count`: absent, not a whole number, or out of order; `CAD_SCHEMA` at the kind on a document of
   version 16 or earlier;
2. `CAD_RANGE` at `S/count`: below 1 or above 40;
3. for `element_order`, `bodies` and `mesh`, the refusals of their own sections.

A number without a fraction counts as whole (`6.0` is 6), as for `element_order`.

An edit that changes a study's kind to `modes` gives `count` with it, or is refused as above. A change of kind between `structural` and `modes` keeps `element_order`, `bodies` and `mesh`; `element_shape` and
`acceleration_m_s2` are dropped. A sweep (version 12) may name a `modes` study.

## 3. The solve

The free vibration of the bodies about their unloaded shape: `K u = (2π f)² M u` with the stiffness K of version 11
section 9 at the study's element order and the consistent mass M of the same elements. No damping.

- **Materials.** Every solved body needs `young_modulus`, `poisson_ratio` and `density`
  (`CAD_MATERIAL_PROPERTY`, in that order). A `young_modulus` table is refused with `CAD_MATERIAL_RANGE`,
  `reason` `no_temperature`, as for a `structural` study (version 14 section 4).
- **Supports.** `fixed`, `symmetry` and `displacement` hold their components at zero, at every node of the exposed
  faces (vertices and, at order 2, edge nodes). A `displacement` with a value other than 0 holds the component too: the
  body vibrates about the displaced position, and in this linear study the displacement does not change the
  frequencies.
- **Loads take no part.** `pressure` and `force` change nothing here: a load changes the frequencies only by the stress
  it makes, and this study does not model that. The record lists them (section 4) and Studio says so before the run.
- **Rigid motion.** Every group of bonded bodies must be held, as in a `structural` study:
  `CAD_STRUCTURE_ANCHOR`, `reason` `none` or `rigid`. A free body, with six frequencies of zero, is not in this version.
- **Contacts.** Bonded bodies share their nodes. A separated contact transfers nothing: its two sides move freely, also
  through each other, and each side needs its own support.
- **A symmetry plane** leaves only the modes that are symmetric about it. The others of the whole body are missing from
  the list, and Studio says so.

The order of the checks is that of version 11 section 9 with `density` after the elastic properties. The engine is
`galerkin.structural_modes3d.solve_structural_modes_3d`, reached through simcase's public API like the other solves.

**Order 2 has straight edges.** The mass and stiffness of curved ten-node elements are not in the engine's modes, so a
curved face is the mesh's polygonal face at either order (version 16 section 15.2). A round body's frequencies then
carry the error of that shape, of order h².

**Order 1 is far too stiff in bending**, so its frequencies are too high. The engine warns where the modes show it, and
the record carries that warning. A new `modes` study starts at order 2 where that fits, by the rule of version 16
section 29.

## 4. The record

`{"result": "cad-modes-v1", "run", "document", "study", "settings", "mesh_key", "mesh", "versions", "values", "field",
"surface"}`, as version 11 section 10 with these parts:

- `values.modes`: one entry per mode, by rising frequency: `frequency_hz`; `relative_residual` (the engine's residual
  of the pair); `relative_rounding` (how far rounding can move the frequency, relative to it); and
  `effective_mass_kg`, `[x, y, z]`: the mass that takes part when the supports shake along each axis,
  `(φᵀ M e)² / (φᵀ M φ)` with e the unit motion of every node along the axis, the held ones too;
- `values.mass_kg`: the mass of the solved bodies on the mesh, `Σ ρ V`;
- `values.bodies`: per body, `volume_mm3` and `mass_kg`;
- `values.unused_loads`: the IDs of the pressure and force conditions with a face on a solved body, in the document's
  order, only when there are any;
- `values.warnings`: the engine's warnings, `{"code", "message"}`, only when there are any, under the codes simcase
  documents use: `W-P1-LOCKING` (first-order elements too stiff) and `W-FREQUENCY-ROUNDING` (rounding above 1 %);
- `values.unused_conditions`: as version 16 section 18.5, last;
- `field.mode_shapes`: `count` arrays of three numbers per node, each scaled so that its largest displacement magnitude
  is 1. A mode has no size of its own, so the record gives no displacement in metres and no stress;
- `surface.mode_shapes`: the same at the surface's vertices.

Both are a list of `count` packed arrays, also when `count` is 1, in the packing of version 14's per-time fields: 64-bit
floats in `field`, 32-bit floats in `surface`. The other keys of `field` and `surface` are those of a structural record
without its displacement and stress. A node on the rim of a bonded contact is one surface vertex, since no value jumps
there.

**A mode's sign, and the shapes of equal frequencies.** The sign of a mode has no meaning. The record fixes it so that
the largest component is positive (the first in node order among equals), so that a run repeats. Where frequencies are
equal, any mix of their modes is as good a set; a comparison of two records compares frequencies and, for shapes, the
space the equal ones span.

**Checks before a record is written.** Each `relative_residual` is at most 10⁻⁶, the engine's own limit; the
frequencies are finite, positive and in rising order; the effective masses along each axis sum to at most `mass_kg`
within 10⁻⁹ of it. A record that fails one is refused with `CAD_STRUCTURE`, `reason` `modes`.

**Summary (version 12 section 8).** `mode_1_hz` to `mode_<count>_hz`, then `mass_kg`; before them
`element_order`, where the study writes it (version 16 section 15.5), as for a structural study. A sweep's table and chart
therefore follow each frequency by its place in the list. Two modes that cross exchange places, and the page says so.

## 5. Refusals of the engine

| Code | When |
|---|---|
| `CAD_STRUCTURE` `reason` `modes_count` | `count` above the free displacement components of the mesh; `params` `{"reason", "count", "limit"}` |
| `CAD_STRUCTURE` `reason` `modes` | the engine's refusal of a residual, of rounding above 10 %, or of modes it cannot separate, with its words |
| `CAD_STRUCTURE` `reason` `modes_memory` | section 6; `params` `{"reason", "unknowns", "factor_mb", "limit_mb", "element_order"}` |

## 6. Size, memory and time

The engine factors the stiffness; there is no iteration to fall back on. A compact block of 70,644 unknowns took 31 s
and 1.6 GB, and one of 26,460 took 8 s and 0.6 GB (one thread), so memory decides what fits.

- The limits of elements and unknowns are those of a `structural` study.
- The record holds `count` × 3 × (nodes of the solved bodies) shape values. Above 5 × 10⁶, version 10 section 10's limit
  on a record's fields, the run is refused after meshing with `CAD_RESULT_LIMIT` `reason` `record`, `params` as there.
- Before the factorization its memory is counted from the mesh, in a child with its own limit, as version 16 section
  15.4 does for a static solve. A count above the run's memory limit is refused with `modes_memory` and nothing is
  factored. The watchdog of the run stays.
- The count (`simcase.modes_factor_counts`) is the most numbers the engine's dense-front factor of K holds at once, on
  the free components. The check refuses where what the run holds plus 13.4 bytes per counted entry is above the
  limit: the smallest of every measured run above 10,000 unknowns (13.4 to 57.3 bytes on the dissection path, 66.4 to
  68.4 on SuperLU's own order for slender parts), so that no part that fits is refused. A part it lets through can
  still stop at the watchdog.
- A part whose dense-front factor fails the condition test (on either search) takes the engine's earlier route with
  its earlier memory, which the count does not see. nist_ctc_03 at D/12, order 1: its first factor fails, and the run
  held 1,571 MB against a count of 550 MB (its advice before meshing is 3,790 MB); its second factor passes the test
  with 2.5 to 3.1 times to spare, and one that failed it there would take the earlier route, which stopped at 12,800 MB.
- What refuses, in order. Before meshing, the expected tetrahedra (`cad_mesh.estimate_tetrahedra`) set the figure that
  refuses, `CAD_MESH_LIMIT` `reason` `memory`: 145 MB plus 1.803 MB (order 1) or 57.14 MB (order 2) for every 1,000 of
  0.73 times them, the smallest ratio of a mesh's tetrahedra to their expected count measured (0.738 on 13 CAD parts,
  0.789 on the calibration meshes), so that no part that fits is refused; at order 2 the estimated unknowns over
  820,000 refuse first (`reason` `unknowns`). After meshing the same line at the mesh's own tetrahedra refuses with
  `CAD_RESULT_LIMIT` `reason` `memory`, then the count above with `modes_memory`. The advice, which refuses nothing,
  is 145 MB plus 10.095 or 109.88 MB for every 1,000 of 1.86 times the expected tetrahedra (every measured run at or
  below 0.95 of it at its mesh's count). The time is 2.2 s plus 0.281 or 1.885 s for every 1,000 of 1.2 times them,
  plus what follows; over the study's time limit it gives the time warning and refuses nothing.
- **The time of a large or thick part.** The factor grows faster than the count, and more so the thicker the part, so the time
  adds `(a + b v) g` s (`cad_limits.modes_time_s`), v the share of the count that the volume gives, near 0 for thin parts and 0.9
  for a cube. At order 1 a is 12, b 90 and g rises from 0 at 150,000 counted tetrahedra to 0.6 at 400,000, 1.15 at 500,000
  and 2.5 at 750,000; at order 2 a is 45, b 160 and g rises from 0 at 20,000 to 0.33 at 40,000 and 1 at 65,000, and stays 1.
  Without it a second-order cube of 65,000 took 284 s of an expected 149 s. The expected time over the measured one, in 41
  runs (`tests/simcase/data/cad_modes_time.json`, six of them run after the numbers were fixed):

  | | without the addition | with it |
  |---|---|---|
  | cubes and thick blocks, order 2 | 0.53 to 1.28 | 1.13 to 1.86 |
  | a plate and public parts, order 2 | 0.85 to 2.16 | 1.11 to 2.55 |
  | cubes and thick blocks, order 1 | 0.66 to 1.20 | 1.16 to 1.59 |
  | a plate and public parts, order 1 | 1.06 to 1.76 | 1.13 to 2.09 |

  One run of 14,000 tetrahedra, left out of the table, took 7.2 s of 6.9, its line alone. No run within the limits is newly
  warned of. Order 2 was measured up to 68,000 counted tetrahedra and order 1 up to 600,000.
  Beyond that a second-order cube takes longer than it says: judged from its factor's entries, one of about 118,000 takes
  600 to 900 s where the time says 458, and larger ones pass the 900 s limit without a warning; such a factor alone needs more than 20 GB. The
  second-order public parts that did not fit at 12,800 MB are judged at 170 to 460 s in the same way, under their expected time.
- The second-order parts that the watchdog stopped at 12,800 MB, as the route answers them: nist_ctc_05 at D/12 is
  refused before meshing for its unknowns (939,979 estimated) under any limit. Under 12,800 MB nist_ctc_01 at D/10
  and D/16, nist_ctc_03 at D/12 and nist_ftc_06 at D/10 pass before meshing (7,255 to 8,346 MB), after it (8,412 to
  9,061 MB) and the count (6,532 to 11,297 MB), with an advice of 34,981 to 40,327 MB above the limit, and the
  watchdog stops them. A run the watchdog stops answers `CAD_RESULT_LIMIT` `reason` `memory` (the solve needed more
  than the limit; use a larger mesh size), with no record, and is not solved again. Under 8,192 MB nist_ctc_01 at
  D/10 and nist_ctc_03 are refused before meshing (8,346 and 8,243 MB), nist_ctc_01 at D/16 and nist_ftc_06 after it
  (8,412 and 9,061 MB).
- The largest second-order parts measured: under 8 GB nist_ftc_11 at D/16, 394,449 unknowns, 5.5 GB and 142 s; under
  12 GB plate 0.6, 592,977 unknowns, 9.6 GB and 175 s. At order 1 nist_ctc_03 at D/12, 143,121 unknowns, takes 1.6 GB.
  The figures are fitted on `tests/simcase/data/cad_memory_modes.json`: 40 engine runs, 17 whole Studio runs, 6 parts
  stopped by the watchdog and the expected tetrahedra of 13 CAD parts, one thread.

## 7. Studio

The study panel offers **Natural frequencies** with the number of modes, the element order, the bodies and the mesh.
The result shows a table of the modes (frequency, effective mass along x, y and z), and the shape of the chosen mode
drawn on the part, deformed, coloured by its relative displacement from 0 to 1, still or moving. The words say that
the size of the motion is not a result. The table exports as CSV. The server's MSH and VTU exports (version 12 section 10) and, in
Python, `simcase.export` with VTU and XDMF take the record like any other: one file with every mode, a vector `mode_<n>` per node for each, and the
frequencies `frequency_hz` as field data.

## 8. Registered cases

Fixed before any code runs. References are closed forms or an independent solve; no gate is set from a result.

| Case | What | Gate |
|---|---|---|
| MO1 | a slender bar with its sides held by `symmetry`, ν = 0, the first three axial modes, each on its own: f_n = (2n − 1)/(4L) √(E/ρ) with one end held, n/(2L) √(E/ρ) with both, orders 1 and 2, three sizes | on the mesher's coarsest mesh and its even divisions (each tetrahedron into eight, twice), error falls at order at least 1.7 (order 1) and 3.4 (order 2) on the last pair, where both errors of the pair are above 100 times the run's `relative_rounding`, which the third mode must meet; at the mesher's three sizes the error falls at every step, and at order 2 and the finest size is within 10⁻⁴. The mesher does not divide evenly when the size is halved, so its sizes do not show the order |
| MO2 | a slender cantilever at order 2: the first two bending pairs against Timoshenko beam theory | within 1 % |
| MO3 | the cantilever of MO2 with a square section: the two bending modes of a pair | equal within 10⁻³ at the finest size, and the record says the same frequencies on a repeated run |
| MO4 | two bonded bodies of different materials in series, sides held by `symmetry`, ν = 0 in both, one end held, axial modes: the roots of tan(k₁L₁) tan(k₂L₂) = Z₁/Z₂, Z = A √(Eρ), body 1 the held one | within 10⁻³ at order 2 |
| MO5 | half of a symmetric body with a `symmetry` plane against the whole body | each frequency of the half is in the whole's list within 10⁻³ |
| MO6 | the effective masses of MO1's bar: 8/((2n − 1)² π²) of the mass for mode n | within 10⁻³ at order 2 |
| MO7 | a `structural` and a `modes` study on one document with a pressure; and a `displacement` support with a value other than 0 | the frequencies are those without the pressure, and with the value 0, bit for bit; `unused_loads` names the pressure; `mass_kg` is Σ ρ V |
| MO8 | an imported STEP part at order 2 against an independent finite element code on the same ten-node mesh | within 10⁻⁶ |
| MO9 | the refusals of sections 2, 3 and 5 | code, path and `params` |
| MO10 | a sweep of the cantilever's thickness | each point's frequencies are those of a single run, bit for bit |
| MO11 | two bars of different length that touch but are separated, each with its own support | the list is the two bars' closed-form frequencies together, within 10⁻³ at order 2 |
| MO12 | a slender cantilever at order 1 | the record carries `W-P1-LOCKING`, and its first frequency is above the beam reference of MO2 |

## 9. Who changes what

| Part | Changes |
|---|---|
| Readers and editing | version 17 and the kind `modes` in Studio's reader and editor and in the worker's reader, with shared fixtures |
| Server | the checks, the solve, the record, the summary, the memory count, the estimate, the MSH and VTU exports and `simcase.export` |
| Studio | the panel, the table with its CSV, the shapes, and the buttons of the server's exports |
| Acceptance | the cases of section 8, written before the solve lands |

## 10. Later, not promised

A free body; curved second-order elements; frequencies of a loaded part (prestress), which the engine has; a frequency
response.

## 11. Frictionless contact between bodies

**Status: contract, implemented.** This section is read, checked and solved; its cases are registered and wired in the
[contact acceptance](cad_contact_acceptance.md). It says what must hold; how the engine holds it (its factorization) is left to the
engine. Where the engine's measurements settled a choice (the normal, the pressure at order 2), this section states it. What was decided and what is left to measure are in
section 11.14.

### 11.1 What it adds

A pair of touching bodies may be in **contact**, a third interface state beside `bonded` and `separated` (version 6
section 5). Where the two bodies touch at the start, they press on each other and do not pass through each other; they
part freely where the load pulls them apart, and they slide over each other without friction. A `structural` study
solves this at element order 1 and 2. Section 11.4 says what the other study kinds do with such a pair.

### 11.2 The document

```json
"interfaces": [{"bodies": ["body3", "body8"], "state": "contact"}]
```

- `state` takes `separated` or, from version 17, `contact`. Any other value is refused with `CAD_SCHEMA` at
  `/interfaces/<i>/state`, and so is `contact` in a document of version 16 or earlier, since it is not a value of that
  grammar. Studio, the worker and Python give the same code and path.
- Everything else about an entry is as version 6 section 5 and, in an assembly, version 13 (instance-qualified body IDs):
  two distinct bodies, a pair at most once in either order, the order kept as written, and an entry for two bodies that
  do not touch kept without effect. A bonded pair is still the absence of an entry. The list limit stays 128 entries per
  document. Any body may be named, a region body of version 16 section 6 included.
- **Editing.** The operation that sets a pair's state (version 6 section 7) accepts `contact` in a version 17 document.
  Studio offers it only for pairs the worker reports as touching, as it does for `separated`. Feature edits keep and
  remove entries as version 6 says, whatever their state. Nothing sets `contact` by itself; the default stays `bonded`.
- **Meshing.** A run meshes a contact pair in the state its study solves it as (section 11.4): in a `structural` or
  `modes` study as a separated pair, with coincident nodes on the two sides of its contact area that are not shared
  (version 6 section 8); in the steady heat run, `transient_heat`, `electric` and `joule` as a bonded pair, with one node
  on its contact area. At both element orders, the run's mesh, its key and its node split are those of the same document
  with the pair in that state. So a heat run of a document with a contact pair gives the mesh of that document with the
  pair bonded, and a structural run that of the pair separated. The mesh key does not cover interface states (version 6
  section 8: the node split is made after the mesh its key names), so both runs have the key of the unsplit mesh, as a
  bonded and a separated pair have today. Why: each solve then runs on exactly the mesh it runs on today, so its answer
  is that of a known document bit for bit, and no solve needs a tie between nodes that the mesh split. The only study
  that solves heat and structure on one mesh is `thermo_structural`, and it is refused when it solves a contact pair, so
  no mesh has to be both.

### 11.3 What does not change

A document without a `contact` entry gives every record bit for bit as before this section, at every version and in
every study kind. A `contact` entry changes only what section 11.4 says about the pairs it names.

### 11.4 Each study kind

The rule of each kind, with its reason (decided by a maintainer, 2027-01-01).

| Kind | A contact pair is | Why |
|---|---|---|
| `structural` | solved as contact (section 11.5) | what the state is for |
| the steady heat run (version 6) and `transient_heat` | bonded: heat passes as through a bonded pair | pressed metal conducts, and a pair whose state was changed to contact for the structure should not stop conducting heat. The resistance of a contact, which depends on its pressure (version 14, Q2c), is not counted: the whole area conducts, also where a load would part the bodies |
| `electric` and `joule` | bonded: current passes as through a bonded pair | the same reason; the contact resistance is not counted |
| `modes` | separated: each side needs its own support (section 3) | a contact without pressure opens in half a cycle of any vibration, so it has no linear modes. Holding it closed while letting it slide is the linear model of a contact pressed by a static load, which needs that load's solve first (prestress, section 10) |
| `thermo_structural` | refused, `CAD_STRUCTURE` `reason` `contact_kind` | the engine's contact solve takes no thermal strain, and treating the pair as separated would let heated bodies pass through each other, which is what contact is meant to stop |
| `buckling` (section 17) | refused, `CAD_STRUCTURE` `reason` `contact_kind`, as `thermo_structural` | the prestress would need the contact solve, and the buckling problem a rule for what holds across a pressing contact; neither is built |
| `sweep` | as in the study it names | each point is a single run of that study, bit for bit |

Where a pair is treated as bonded or separated, the run's record is that of the same document with the pair in that
state, bit for bit apart from the embedded document, which keeps `contact`. Where a record names the state of a contact
tag (version 6's heat record, the `interfaces` of its values), it names the state solved, `bonded` or `separated`: the
record says how the run solved the pair, and its document says what the user set. Before the run Studio says how the
study treats each contact pair: in a heat, electric or Joule study that heat and current pass as through a bonded pair
and that the contact's resistance is not counted; in a `modes` study that the pair is separated and each side needs its
own support.

**Heat that passes and a refusal in one document.** A document may hold a `transient_heat` study and a
`thermo_structural` study over it. The heat study runs on its own with the contact pair bonded; the
`thermo_structural` study is refused with `contact_kind` before any solve, its heat part included, unless its `bodies`
leave out a body of every contact pair, in which case it solves no contact pair and runs as today. When it runs, its
heat part, which solves on every body (version 16 section 18.1), passes heat through each contact pair as through a
bonded pair, as the heat study does; only its structure part leaves the body out. Its record is that of the same
document with the pair bonded, bit for bit apart from the embedded document.

A study whose `bodies` (version 16 section 18.1) leave out one body of a contact pair treats the pair as version 16
section 18.2 treats a contact with a left-out body: its face is free. Listed bodies that are each bonded to a body
the study leaves out share no node where they meet it, unless they are bonded to each other (version 16 section
18.2): listed bodies bonded to each other stay joined, as one group. A pair in contact between listed bodies, or
between groups of listed bodies bonded together, is solved as any other.

### 11.5 The solve

The equation, materials, supports, loads and `acceleration_m_s2` are those of a `structural` study (version 11
section 9, version 16), at the study's element order, 1 or 2, and at order 2 with the study's `element_shape`. The
contact adds what follows. What must hold is stated; how the engine holds it is its own.

- **Small strain and small sliding.** The pairs are found once, on the unloaded shape. Each point of one side stays
  opposite the point of the other side it started at, to first order in the displacement.
- **No friction.** The pressure acts along the normal only; nothing resists sliding.
- **The contact area only.** The faces of a pair that touch at the start are paired, and their gap starts at zero: their
  nodes coincide (section 11.2), edge nodes at order 2 included. Faces that do not touch at the start never touch in
  this version, however the load moves them (section 11.12).
- **Slave and master.** The first body of the entry, as written, is the slave; the other is the master. The pressure,
  the gap and the normal are taken on the slave's side. On coincident meshes the two choices give the same answer up to
  rounding (case CT1).
- **The gap.** `g = (u_m − u_s) · n_s`: the master's displacement at the point opposite minus the slave's, along the
  slave's normal, with the displacement of the study's element order on both sides.
- **The conditions.** On the contact area, the gap is not negative, the pressure `p` is not negative (compressive
  positive), and where one is positive the other is zero: `g ≥ 0`, `p ≥ 0`, `p g = 0`. The pressure is carried at the
  vertices of the slave's contact area and is linear between them, at both orders, and the conditions hold there, in
  their weighted form; between the vertices the gap can be slightly negative, and the record says how much (section
  11.8). The pressure pushes the slave along `−n_s` and the master along
  `+n_s`, with equal and opposite total forces.
- **The normal.** `n_s` is the true outward unit normal of the slave's CAD face at each point where the gap is
  weighed, the surface's own normal, not that of a mesh triangle; both sides use it. It is the same at both orders and
  with either `element_shape`. A mesh with no CAD face under it (none in this version's runs) takes the outward normal
  of the slave's face triangle. Why: on an uneven mesh of a round pin in its hole, the normal of the triangles, or their
  mean at a vertex, makes the pin's turning about its axis look held (the smallest singular value of the holding check
  0.0025 to 0.046 of the largest, at 16 to 64 segments round the circle), where the true normal finds it free (below
  10⁻¹⁶); the pressures are about as accurate either way. The gap is measured from the displacement, so it still starts
  at exactly zero on a curved face.
- **One load.** The load is applied at once, as in a `structural` study. The engine finds which parts of the contact
  press; a run in which it does not settle within its own limit is refused (section 11.9).
- **Supports on a contact area.** As for a separated pair, a condition cannot be put on a contact area (version 6);
  the covered parts carry no traction but the contact pressure.

The engine is `galerkin.matched_contact3d`, reached through simcase's public `solve_matched_contact3d` like the
other solves. It pairs the coincident vertices of the split mesh (section 11.2) one to one, holds the bodies by their
supports and contacts together (section 11.6) and takes no thermal strain. At order 2 each body is solved on its
ten-node mesh, with the curved edge nodes of `element_shape` `"curved"` where the study has them, every node of the
pair's six-node faces paired (edge nodes included) and the pressure on the slave's vertices (section 11.7). The server
states before the solve that the two sides' edge nodes lie at one place, pair by pair, as their vertices do; a body in
no pair has its supports checked on its vertices. An order 2 record carries what an order 2 `structural` record
carries (version 16 section 15.5): the ten-node mesh (`quadratic_edges`, and `edge_nodes_m` where curved), the stress
at the nodes and `solver`, as the engine reports its route:
`{"preconditioner": null, "iterations": 0, "factorized": true}` for one direct factor, or
`{"preconditioner": "amg", "iterations": <n>, "factorized": false}` for the solve without a factor of section 11.10,
n the engine's count of its iterations.

**The normal of a free-form face.** A plane, cylinder, cone, sphere or torus (version 16 section 17) gives its normal
in closed form, from the worker's values of that surface (below). A free-form face (a spline surface, version 16 import) has none here: its
normal would come from a patch through the face's edge nodes, which order 1 does not have. At order 1 it takes the
outward normal of the slave's face triangle, as a mesh with no CAD face under it does, with `W-CONTACT-P1-CURVED`
(section 11.9). At order 2 it takes the normal of the slave's six-node face, which follows the CAD face where the study
curves its elements, with no warning; on straight elements that face is flat and the record carries
`W-CONTACT-FACETS`.

**One normal per CAD face.** A contact area can span several faces of the slave (a pin on a hole's wall and floor, a
stepped pin, a rounded edge, two parts touching in two holes), and each face has its own normal. The server takes the
worker's pairs of faces for every structural study with an interface in contact (version 16 section 18.2.1): each
contact triangle carries the pair of faces it lies on, and each point where the gap is weighed takes the normal of
the CAD face of the slave face the engine made the point on (the engine names each point's face), never of the
nearest face, and the point is not found again from its coordinates: on a curved six-node face its rim lies off the
corner triangles. Each curved face takes its normal in closed form from the worker's values of its surface: for a
study with an interface in contact the worker's protocol 12 gives, beside each `contacts` entry's `faces`, a list
`surfaces` as long (only for a pair whose state is `contact`), each item the pair's two surfaces:
`{"kind": "cylinder", "origin_mm", "axis", "radius_mm", "outward"}`,
`{"kind": "cone", "apex_mm", "axis", "half_angle_rad", "outward"}`,
`{"kind": "sphere", "center_mm", "radius_mm", "outward"}`,
`{"kind": "torus", "center_mm", "axis", "major_mm", "minor_mm", "outward"}`, or the kind alone for `plane`,
`bspline` and `other`, in the placed model's coordinates, the kernel's values unrounded. `outward` is +1 where the body's outward normal points along the surface's
reference normal (away from the axis of a cylinder or a cone, from the centre of a sphere, from the tube's centre
circle of a torus) and −1 otherwise (a hole, a groove). The normal is that reference normal times `outward`; its sign
is never turned towards the triangle, and every point takes it, however far its triangle turns from the surface;
only where the surface has no normal (on an axis, at a cone's apex) does the point take its triangle's outward normal.
The sign is checked once for each face: the surface's normals at the face's contact facets, weighed by their areas,
must point out of the slave (a positive sum of the normal times each facet's outward area vector). Where they do not,
the worker's `outward` is wrong for that face; it is not turned, and the run is refused with `CAD_STRUCTURE` `reason`
`internal`, `params` `{"reason", "pair"}`. Surface values without `outward` give the face its triangles' normals, as
values absent do. The engine checks the same once for each pair. Why no check at each point: slivers at a cone's apex
lie past a right angle from the surface whose normal is right there, and any threshold at a point took some of them to
their triangles' normals and the answer with them. On a whole cone of radius 0.3 mm and 2 mm long with a 2 mm collar,
in a seat 4 mm wider, at h 1 mm, the normal force times the sine of the half angle missed the load by 0.64 % at order 1
and 0.67 % at order 2 with a threshold of a cosine of −0.5 (120°); the registered slender cone in the same seat by
3.8·10⁻⁴; with the surface's normal at every point both balance it to 10⁻¹⁵, under a load and under a pushed top. A face's values are used where every contact PLC vertex of that face lies within the curve
tolerance in effect, or 10⁻⁶ of the face's size where that is larger, of its surface (the PLC holds its points to the
curve tolerance: a spline face the kernel holds as a loosely fitted torus has its points, or at least its edges' points,
on the spline, up to the fit's distance off the torus); otherwise, and for a face the worker
gives no values, the face takes its triangles' outward normals, as a free-form face does, with
`W-CONTACT-P1-CURVED` at order 1 and `W-CONTACT-FACETS` at order 2 on straight elements. The run is not refused
for it. This catches another face's surface given to a face
whatever the mesh's size. Why: one cylinder fitted to all the points of a pin in a blind hole (quarter model, h 2 mm)
missed them by 9.2 mm and tilted the floor's normal by up to 86°; the run passed at order 1 with 22 GPa and a 0.028 mm
overlap where about 20 MPa and none are right. Surfaces fitted to the points were dropped for the worker's values: a
torus through two circles of points is not fixed by them, and a fit that tilted such a torus's normals by 35° passed
every check with a side force 20 % high. Why the curve tolerance: on such a band (a torus 0.028 mm off its spline,
minor radius 20 mm) the written torus's normals lay at most 1.3·10⁻³ rad from the spline's, its triangles' up to
3.7·10⁻² rad, so the written values are kept while the points are as close as the PLC promises.

### 11.6 Holding the bodies

Without friction, a body resting flat on another slides sideways under the smallest sideways load, and nothing in the
contact stops it turning about the normal. A `structural` study today refuses a group of bonded bodies that its supports
leave free (`CAD_STRUCTURE_ANCHOR`, version 11 section 9). With contact, **the supports and the contacts together**
hold a group.

- **All groups at once.** Groups that touch through contact pairs can hold each other, or only seem to: two blocks
  that touch, each held only at its sides, are each held along the normal by the other, yet move along it together;
  three blocks stacked on a held floor are held, the upper ones through the ones below. So the check is one check over
  the rigid motions of every group together, not one per group: a set of rigid motions, six for each group, is left free
  when it moves no supported component of any group and no contact point of any pair along its normal relative to the
  other side, `(r_b(x) − r_a(x)) · n_s = 0` with `r_a` and `r_b` the rigid motions of the two sides' groups at the point
  x. What is left free is the space of such sets. A chain of any length of groups held only through contact, and any
  ring or branching of them, is covered by the same rule, since the check takes every group and every contact point at
  once.
- **Before the solve: held.** Every point of every contact area counts as pressing. First, a group that touches no
  contact pair is checked alone as today (`reason` `none` or `rigid`, version 11 section 9). Groups joined through pairs
  in contact hold each other only where one of them is supported: where none of them has a support, they are refused
  before meshing with `reason` `none` as a separated or bonded layout is, `bodies` all of their bodies in the reply's
  order. Then the check above runs
  over the groups that touch a contact pair; a space left free is refused with `CAD_STRUCTURE_ANCHOR`, `reason`
  `contact_free`, `params` `{"reason", "bodies", "free"}` (below). A block on a flat plate with only a downward force
  leaves the translations along x and y and the rotation about z free and is refused; with two `symmetry` planes it is
  held. The check looks at the supports and the contacts, not at the load: a group is refused even when the load along
  every motion it leaves free is exactly zero, as for that block pressed straight down.
- **Before the solve: balanced.** A load that lifts bodies off leaves the solve no final state to look at, so it is found
  before the solve. Over the rigid motions that the supports leave free, the load must be balanced by pressures that
  are not negative at the contact points: a small linear programme asks whether such pressures exist. When none do, the
  run is refused with `CAD_STRUCTURE`, `reason` `contact_lifts`, `params` `{"reason", "bodies", "free", "one_way"}`:
  `free` holds the motion along which the load does work and which no such pressures stop (the programme's
  certificate), and `one_way` is true. Its entry lists the groups that move as below, but each group's motion is
  always `{"kind": "other", "rotation", "translation_mm", "centroid_mm"}`, about the group's centroid that
  `centroid_mm` gives (`[x, y, z]`), all groups divided by one factor (the
  largest rotation of any group, in rad, or where none turns the largest translation, in mm): the certificate's sense
  and the ratios between its groups are what prove it, and `translation` and `rotation` name an axis without a sense,
  each normalized alone. A block pulled away from its wall along −x gives `translation_mm` `[-1, 0, 0]`. The certificate is not unique: any motion that moves no
  supported component, closes no contact point and along which the load does positive work proves that no balance
  exists, and the engine may give any of them; a case compares these three properties, not the motion itself. A contact that can
  push only one way against a load the other way, and a block tipped over by a load outside what it rests on, are
  refused here.
- **After the solve: fixed.** The groups are held when the only set of rigid motions that moves no supported component,
  moves no pressing point along its normal relative to the other side, and closes no point that touches without
  pressing is no motion at all: at a pressing point `(r_b(x) − r_a(x)) · n_s = 0`, at a touching point
  `(r_b(x) − r_a(x)) · n_s ≥ 0`, and a point that has opened holds nothing. A block that fits between two walls on a held
  floor, pressed down only, may end with no pressure on either wall, yet it is held: moving it toward one wall closes
  that wall's gap. A pin that fits a hole is held the same way. A block beside one wall only, with no sideways load, is
  not: it can move away from the wall. The load, balanced by then, does no work along such a motion: an equilibrium
  exists, but where the bodies sit along it is not decided. The run is refused with `CAD_STRUCTURE`, `reason`
  `contact_unfixed`, `params` `{"reason", "bodies", "free", "one_way"}`. Add a support along that motion.
- **Touching and pressing.** A point touches when its gap is at most 10⁻⁹ of the largest displacement, and presses when
  its pressure is above 10⁻⁹ of the largest pressure. The engine measured the gaps of touching points at most
  1.7 × 10⁻¹⁶ of the largest displacement and the smallest gap of an open point 2.7 × 10⁻⁴ of it. Without these floors
  every case with a point that touches without pressing went round without settling; with them they settled in 2 or 3
  steps.
- **During the solve.** While the engine looks for where the contact presses, a step whose pressing points do not hold
  the groups is not a refusal by itself and needs no handling of its own: the solve goes on, and only its final state
  decides, `contact_unfixed` when that state leaves motions free and `contact_settle` when no state settles.
- **Two reasons, two fixes.** `contact_lifts` (no equilibrium: change the load, or add a support that takes it) and
  `contact_unfixed` (an equilibrium whose position is not decided: add a support along the free motion) are kept apart
  because they are fixed in different ways.
- **What the refusal says.** `free` is a basis of the space left free, in the form of version 11 section 9 taken over all
  the groups checked: their motions in the order of the groups' first bodies, six for each (tx, ty, tz, rx, ry, rz about
  the group's centroid), reduced to row echelon form in that order and normalized. Each entry of `free` is one motion of
  that basis, `{"moves": [{"bodies", "motion"}]}`: for each group that moves in it, in the order of the groups, its
  bodies and its own motion in the kinds of version 11 (`translation`, `rotation` with its `point_mm`, or `other`);
  a group that does not move in it is not listed. The two blocks above give one entry, both blocks moving along z;
  a block on a plate gives three entries, each naming the block. `bodies` lists every body that moves in any entry, in
  body order. So the first entry names the first group, by body order, that can move.
  After the solve the motions left free need not be a space: where a touching point lets a motion go one way only, they
  are a cone. `free` is then a basis, in the same form, of the smallest space that holds every motion left free, and
  `params` adds `"one_way": true` when some of them are free in one sense only; it is `false` otherwise. Where it is
  true, `free` is instead that one-way motion alone, in the sense in which it is free, in `contact_lifts`'s form (section
  11.9). The block beside one wall gives one entry, the translation away from the wall, with `one_way` true.
- **The same answer where it was held.** Where every group is held by its own supports, the displacement and the
  pressure are those of a solve that counts only the supports, up to rounding.

### 11.7 Element order

Both orders are solved. At order 2 the displacement is that of the ten-node elements on both sides, and the gap and
the conditions of section 11.5 use it. Where `element_shape` curves the elements (version 16 section 17), the edge
nodes of the two sides still coincide, so the gap starts at zero; the normal stays that of section 11.5. The curved
elements of a contact run are integrated with a rule of 27 points exact to degree 5 (a conical product rule), in the
solve and in the record's stresses and works alike, where curved elements take 8 points exact to degree 3 in the other
studies: det J times a product of gradients is more than a cubic on a curved element. Why: on a quarter pin in its
hole with a 1 mm fillet at its foot, coarse curved elements, the side force was 1.7 × 10⁻⁴ below an independent code's
converged value with 8 points and 2 × 10⁻⁶ with 27, and the largest model of the contact sweep took 36.8 s against
36.6 s. Without contact the same three models moved by at most 2 × 10⁻⁵, so the other studies keep their rule. At order 2 the
pressure stays on the vertices, linear between them, as at order 1 (section 11.5), so the record's pressures are at the
same vertices at both orders and records of the two orders can be compared (section 11.8). The engine measured this
pairing exact on a patch (6 × 10⁻¹³) and, under a smooth manufactured pressure, converging at orders 3.04 (displacement
in L2), 1.96 (energy) and 2.05 (pressure in L2). A new study starts at order 2 where that fits,
by the rule of version 16 section 29, contact or not.

### 11.8 The record

The record of a `structural` study, as its study gives it (`cad-structural-v1` to `v3`), with these additions, present
only when the study solves a contact pair:

- `values.contacts` (the structure part's `values`), after `overlaps`: per contact tag `"~a|b"` of each contact pair
  that touches, in the order of `overlaps`:
  - `slave`: the slave body's ID;
  - `force_n`: `[x, y, z]`, the total contact force on the slave body, `−∫ p n_s dA`; the master takes its opposite;
  - `normal_force_n`: `∫ p dA`, not negative;
  - `area_mm2`: the slave area where the pressure is positive, as the engine measures it, which can overestimate the
    true area by about one ring of elements;
  - `paired_area_mm2`: the contact area at the start;
  - `max_pressure_pa`: the largest pressure at a vertex of the slave's contact area. Along the edge of a contact it is
    more the force of a thin strip than a pressure, and it converges slowly: the force and the area are the measures to
    trust;
  - `max_gap_mm`: the largest gap after the solve, how far the pair opened;
  - `max_overlap_mm`: as `overlaps` measures it (version 11): at each coincident point of the pair,
    `max(0, −(u_master − u_slave) · n)`, `n` the area-weighted mean of the outward normals of the slave's triangles of
    the pair that meet there, edge nodes included at order 2; the largest. How far the sides pass through each other
    between the weighted conditions of section 11.5: on a curved face or at order 2 it is of the discretization's size,
    not zero, and it is recorded, not refused;
  - `pressing_vertices` and `vertices`: the slave vertices of the contact area with a positive pressure, and all of
    them;
  - `iterations`: the engine's count of the steps in which it found where the contact presses.
- `overlaps` keeps naming separated pairs only; a contact pair is never in it, nor a pair with a body the study leaves
  out (version 16 section 18.5), whose other side is not in the mesh.
- `values.warnings`: `{"code", "message"}`, only when there are any, with the codes of `mechanics.contact3d`:
  `W-CONTACT-COARSE`, `W-CONTACT-PRESSURE` and `W-CONTACT-P1-CURVED`, and `{"code", "message", "params"}` for
  `W-CONTACT-FACETS` (section 11.9).
- The works: `load_work_j` still equals `stress_work_j`, since the contact's work `∫ p g dA` is zero by the conditions;
  that work is kept as `contact_work_j`, the check of `p g = 0`.
- `field.contacts`: per contact tag, `{"nodes", "pressure_pa", "gap_m"}`: the slave vertices of its contact area
  (32-bit integers), the pressure and the gap at each (64-bit floats), packed as the record's other fields.
- `surface.contact_pressure`: per surface vertex in Pa (32-bit floats), the pressure at a slave vertex and that of its
  coincident slave vertex at a master vertex; 0 elsewhere. The surface holds the exposed faces only, and a contact area
  lies between two bodies, so it shows this pressure only where a contact area meets the exposed faces, along its rim.
  A vertex on the contact areas of two pairs takes the larger. With it `contact_pressure_max`
  (`{"value", "unit": "Pa"}`), the largest pressure of every contact area, rim or not.
- `surface.contact_faces`: the contact areas themselves, for a map of the pressure. Per contact tag of `values.contacts`,
  in its order, `{"positions", "indices", "pressure", "displacement"}`: the slave's face of the contact area as
  first-order triangles on its own vertices, `positions` (32-bit floats, three per vertex, in metres from the surface's
  `origin_m`, as the surface's `positions`) and `indices` (32-bit integers, three per triangle, into those vertices),
  and at each vertex the contact `pressure` in Pa and the `displacement` `[x, y, z]` in metres (32-bit floats). A vertex
  the engine gives no pressure at has 0. At order 2 the triangles are the ten-node faces' corner triangles, so both
  orders are drawn alike.
- **Checks before a record is written.** Each against the engine's own conditions or the record's own numbers; a
  failed check refuses the record with `CAD_STRUCTURE`, `reason` `contact`:
  - every pressure is finite and none is negative;
  - `|contact_work_j|` is at most 10⁻⁹ of the load's work (or, where the load does none, of the work the stiffness
    gives at the largest displacement);
  - the conditions of section 11.5, as the engine checks them: each vertex's weighted gap is at least −10⁻⁹ of the
    largest displacement;
  - each group of bonded bodies balances its loads, reactions and contact forces within 10⁻⁹ of the run's forces;
  - each pair's `force_n` equals `−∫ p n dA` of its own vertex pressures over the slave's contact faces as the solve
    used them, the pressure linear between the vertices and `n dA` each face's own: the flat triangles at order 1, the
    six-node faces at order 2 (curved where the study curves them), within the sum over the faces of
    `2 sin(δ_T/2) ∫_T p dA`, `δ_T` the largest angle on face T between a normal the solve used and the engine's face
    normal at its point, and within 10⁻⁹ of the pair's normal force on a flat pair: the two differ by
    `∫ p |n − n_face| dA`, at most that sum. A sliver far off its face thus widens the allowance by its own small force
    only;
  - each pair's two forces are equal and opposite: the contact forces the nodes of each group of bonded bodies
    receive equal the forces of its pairs (each pair's force on the slave, and its opposite on the master), within 10⁻⁹
    of the sum of those pairs' forces, reactions kept out;
  `max_overlap_mm` never refuses (above).
- **Summary (version 12 section 8).** After `overlaps_mm/<tag>`: `contacts/<tag>/normal_force_n`, `/area_mm2`,
  `/max_pressure_pa` and `/max_gap_mm`.

### 11.9 Refusals and warnings

| Code | When |
|---|---|
| `CAD_SCHEMA` at `/interfaces/<i>/state` | a value other than `separated` or `contact`; `contact` in version 16 or earlier |
| `CAD_STRUCTURE_ANCHOR` `reason` `contact_free` | the groups that touch a contact pair, taken together, are left a rigid motion by their supports and all their contact points (section 11.6); `params` `{"reason", "bodies", "free"}`, `free` a list of `{"moves"}`. In these contact refusals an `other` motion also carries `centroid_mm`, the centroid of its group that its rotation and translation are about, so that the record alone places a group of several bodies; version 11's records are unchanged |
| `CAD_STRUCTURE` `reason` `contact_lifts` | before the solve, no pressures that are not negative balance the load over the motions the supports leave free: no equilibrium (section 11.6); `params` `{"reason", "bodies", "free", "one_way"}`, `free` the motion along which the load does work, each group's motion `other` with its `centroid_mm`, with its sense and the ratios between groups kept (section 11.6) |
| `CAD_STRUCTURE` `reason` `contact_unfixed` | after the solve, the supports, the pressing points and the touching points leave the groups a rigid motion: an equilibrium whose position is not decided (section 11.6); `params` `{"reason", "bodies", "free", "one_way"}`, `free` a basis of the smallest space that holds the motions left free, in the kinds of `contact_free`; where `one_way` is true, `free` is instead the one-way motion alone, in the sense in which it is free, written as `contact_lifts` writes its certificate (each group's motion `other` with its `centroid_mm`), so that the record says which way the bodies can go |
| `CAD_STRUCTURE` `reason` `contact_settle` | the engine does not settle where the contact presses within its limit; `params` `{"reason", "iterations"}` |
| `CAD_STRUCTURE` `reason` `contact_kind` | a `thermo_structural` or `buckling` study with a contact pair it solves (sections 11.4 and 17.5), before any solve, its heat part included; `params` `{"reason", "pairs"}`, `pairs` the contact tags it would solve |
| `CAD_STRUCTURE` `reason` `contact_same_group` | before meshing, a pair in contact whose two bodies are also joined through bonded pairs (one group of bonded bodies, version 11 section 9), such as two blocks each bonded to one plate and in contact with each other; the engine solves a group as one body and cannot put it in contact with itself, and this version does not solve it; `params` `{"reason", "pair", "bodies", "bonded"}`: the contact tag, its slave and master, and the bonded pairs inside that group in the reply's order. A body the study leaves out (its `bodies`), and its bonded pairs, do not count. To do: set to `contact` or `separated` one of the bonded pairs that alone parts the two bodies, which the message names; where none does (they are joined more than one way, a ring), enough of those bonded pairs that they are no longer joined |
| `CAD_STRUCTURE` `reason` `contact_memory` | section 11.10; `params` `{"reason", "unknowns", "contact_vertices", "need_mb", "limit_mb", "element_order"}`, and at order 2 also `"direct_mb"`, the factor's count rounded up, and, only where PyAMG is missing so that the iteration was not counted, `"iterative": "unavailable"` |
| `CAD_STRUCTURE` `reason` `contact_time` | the contact solve stopped itself at the run's time left (section 11.10); `params` `{"reason", "duration_s", "sets", "unknowns"}`: the s it ran, the active sets it began and its unknowns |
| `CAD_STRUCTURE` `reason` `contact` | a check of section 11.8 fails |

The order: the checks of a `structural` study (version 11 section 9) up to the supports, then the study kind (section
11.4), then before the solve the holding (`contact_free`) and the balance (`contact_lifts`) of section 11.6, then the
memory, then the solve (`contact_settle`, `contact_time`), then after it the fixing (`contact_unfixed`) and the
record's checks (`contact`). A contact pair gives no refusal and no warning in a
heat, electric, Joule or `modes` run beyond those of the state it is solved as; Studio's note before the run says how
it is treated.

**Warnings.** They are put in `values.warnings`, and Studio shows them with the result. They use the engine's tests, as
`mechanics.contact3d` words them:

- `W-CONTACT-COARSE`: a pressing patch fewer than 3 slave vertices across, fewer than 3 elements from its middle to its
  edge, or less than 1 element below the surface to half the contact's width: the force itself can be off. This is
  where a contact area is small against the element size;
- `W-CONTACT-PRESSURE`: 3 to 6 elements to the edge, fewer than 2 below the surface, or a largest pressure more than 12 %
  above the mean around its vertex: the force is within about 5 %, the largest pressure is not right;
- `W-CONTACT-P1-CURVED`: a contact area on a curved CAD face solved at order 1. Its vertex pressures are rough there: on
  a core in a ring under outside pressure they were up to 19 to 21 % off Lamé's pressure with 32 segments round the
  circle and 5 to 8 % with 128, where order 2 was within 1.4 to 1.7 % with straight edges and 0.3 to 0.4 % with curved
  ones at 32. The message says that the total force and the contact area can be trusted, and that order 2 gives the
  pressure. It is given whatever the mesh, since the segments a user would need are not known before the run;
- `W-CONTACT-FACETS`, from the server, with `params` `{"pair", "faces"}` (the pair's tag and the slave's CAD faces, in
  the contact's order): curved faces of a pair, free-form ones included, that took their triangles' normals at order 2
  on straight elements (section 11.5: a free-form face, no surface values, or points off the worker's surface by more
  than the curve tolerance), one warning per pair, after the others, in pair order. The message says that these faces
  are solved with their triangles' directions, that the largest contact pressure can be far off, and that curved
  elements give it. Why: measured on the same models with the worker's normals and with the triangles' forced, against
  curved elements, the largest pressure went from 1.3 to 34 % off on a torus in its groove (h 2 mm), from 4.0 to 20 %
  on a ball in its seat (h 3 mm) and from 1.2 to 5.2 % on a pin with a 0.2 mm fillet (h 5 mm); on curved elements the
  two normals differed by less than 1 % on all seven shapes tried, so there is no warning there, and order 1 keeps
  `W-CONTACT-P1-CURVED`.

There is no warning or refusal for a missed contact. The pairs are the coincident vertices of the split mesh from the
start (section 11.2), so every point of a contact area is paired before the solve and none can be missed; an overlap
between the paired vertices, where the pressure is linear and the conditions hold only in their weighted form, is what
`max_overlap_mm` measures (section 11.8). The engine of `mechanics.contact3d`, which finds its pairs by a search on
non-matching meshes, is the one that needs them.

A contact area in which every slave vertex presses gives none of these but `W-CONTACT-P1-CURVED` and
`W-CONTACT-FACETS`, which a curved face solved at order 1, or with its triangles' normals on straight second-order
elements, gives however much of it presses (case CT5). The counts were measured at order 1; whether
they hold at order 2 is measured before the warnings are given there (section 11.14).

### 11.10 Size, memory and time

A contact solve needs more than a `structural` solve of the same mesh: what it keeps grows with the contact area, and
a flat contact in which everything presses is the costliest.

- The limits of elements and unknowns are those of a `structural` study, and so is the time limit of a run.
- **Its time before the run.** The estimate (version 12 section 8) takes a first-order structure that solves a pair in
  contact at 1.22 s per 1000 tetrahedra in place of the structure's 0.379, so that its time, and the warning over the
  time limit (version 14 section 9), count the contact. Its time grows faster than the mesh: two blocks held each at
  its own face took 0.40 s per 1000 tetrahedra at 32,425 to 0.75 at 279,296, about T^1.41, and the slope is where that
  trend meets the limit (about 742,000 tetrahedra), above every measured run
  (`tests/simcase/data/cad_time_contact.json`). At order 2 it takes 6.7 s per 1000 tetrahedra, with PyAMG or
  without: before meshing the route (the factor, or the iteration without it) is not known, so the slope is over the
  slower of the two at each measured size. On the two blocks the factor took 2.20 to 4.68 s per 1000 tetrahedra from
  12,060 to 40,909, growing as about T^1.62 (about 6.6 at 71,106), and the iteration 2.56 to 3.84; the engine's pair
  held by the contact alone took 447 s of solve at 71,106 tetrahedra. It is not measured above 71,106. The warning
  never refuses.
- **Held by the contact alone.** A first-order structure in which some group of bodies in a pair in contact has no
  face its own supports hold in all three components (a `fixed` face, or a `displacement` giving all of `dx`, `dy`
  and `dz`) is held in some direction by the contact alone, which the document tells before meshing; it takes 3.3 s
  per 1000 tetrahedra in place of 1.22. Its solve takes more active sets and grows faster: the engine measured a plate
  held so along its normal in 22, 99 and 1,461 s of solve at 71,106, 185,849 and 504,572 tetrahedra (63 active sets
  at the largest), about T^2.7, and with the rest of a run at the structure's slope the largest needs 3.27
  (`tests/simcase/data/cad_time_contact.json`). Where that trend meets the time limit (about 393,000 tetrahedra) the
  line is over the limit. A group held by `symmetry` faces alone counts as held by the contact, which can only
  overstate its time.
- **Its time in the run.** The run's time limit is that of a study run. The contact solve is given the time the run
  has left, and stops itself there between its solves, refused with `contact_time`, so that the refusal says how far it
  went; a factorization under way runs to its end, so the run's own timer stays and ends a run still over the limit
  with `CAD_RUN_TIMEOUT`, as today.
- Before the solve the memory is counted from the mesh and the contact areas, in a child with its own limit, as version
  16 section 15.4 does for a static solve. A count above the run's memory limit is refused with `contact_memory` and
  nothing is factored. The watchdog stays: a run the count lets through that still outgrows the limit ends with
  `CAD_RESULT_LIMIT` `memory`. At order 2, where PyAMG loads, such a run is solved once more without a factor (the
  second step below, counted first), as an order 2 solve without contact is solved again with the iteration alone
  (version 16 section 15.4), and never factored again; the record's `solver` then carries `memory_stop`. At order 1,
  or without PyAMG, the contact solve has no route without a factor, so its stop stands.
- **The count** (order 1). The engine factors one matrix that couples the two sides of each pair as a shared node
  would, so the count is that of section 6's modes count (`simcase.modes_factor_counts`) on the mesh with the two
  sides of each contact pair joined into one node, under the supports: what the run holds as it begins plus 11.0
  bytes per counted entry. A run of at most 10,000 unknowns is not counted. The refusal's `need_mb` is the count
  rounded up. The count runs at first within a share of the limit; stopped there, it is counted again with all the
  memory the run has left, and stopped there too it is over the limit (its `need_mb` then the compact bound, or the
  limit plus one where that bound is smaller). A count that fails for another reason refuses only where the compact
  bound is over the limit; otherwise the run starts and the watchdog stays. So every refusal's `need_mb` is over its
  `limit_mb`, at either order.
- **Its figures.** Measured on whole runs of two blocks and of two plates side by side, the pair in contact over its
  whole face (`tests/simcase/data/cad_memory_contact.json`): 11.46 to 16.4 bytes per entry on the blocks and 18.1 to
  28.9 on the plates, from 10.7 million to 626 million entries, falling as the mesh grows, toward the 8 of the
  factor's own numbers. 11.0 is under every measured run and under the 11.2 that the blocks' trend gives at
  1.1 billion entries (a run of about 12,800 MB), so that no run that fits is refused; the watchdog covers the rest.
  The iteration's vectors are inside what was measured.
- **At order 2, two steps.** First the factor's count, on the ten-node mesh with each pair's coincident vertices and
  edge nodes joined, at the same 11.0 bytes per entry (two order 2 runs of the two blocks, 56,000 and 103,000 unknowns,
  measured 16.2 and 14.2, over it): where it fits, the contact's matrix is factored. Where it does not, the engine
  solves without a factor, by iteration with the two-level cycle of the order 2 structure (PyAMG), and that solve's
  count is what the run holds plus a figure per scalar entry of the ten-node stiffness; where that fits, the run
  solves so, and where neither fits it is refused with `contact_memory`, its `need_mb` the smaller, the iteration's.
  Without PyAMG, a run whose factor does not fit is refused with `contact_memory` and a message that names PyAMG;
  first order and the factored route run without it. **The iteration's figure** is 95 bytes per entry: whole runs of
  the two blocks solved so (the route forced where the factor would fit), the engine holding one active set's system
  at a time, measured 86.8, 85.4 and 87.2 over what they held, at 55,911, 102,645 and 181,899 unknowns (4.5 to 15.0
  million entries, `tests/simcase/data/cad_memory_contact.json`), and the engine's own plates at 71,106 tetrahedra
  (about 26.1 million entries) about 92 counting the whole 2,291 MB peak of both held with what they held, and 90.2
  over what it held for the upper plate held along its normal by the contact alone (peak 2,403 MB).

### 11.11 Candidate cases

References are closed forms or an independent solve. The gates are left open here and are set by the acceptance part
before any code runs; this list says what each case measures.

| Case | What | Measured against |
|---|---|---|
| CT1 | two blocks, one on the other, their contact face coincident, sides held by `symmetry`, the bottom held, a uniform pressure on the top; at orders 1 and 2, slave and master swapped | a uniform `σ_zz = −p`: the displacement, the pressure `p` at every vertex, every vertex pressing, the two choices of slave alike |
| CT2 | CT1 pulled apart by a `displacement` of the top block | a force of exactly 0, no vertex pressing, `max_gap_mm` the imposed displacement, no stress |
| CT3 | two blocks of different materials in series, ν = 0, as CT1 | the approach `p (H₁/E₁ + H₂/E₂)` |
| CT4 | two equal cantilevers stacked in contact, clamped at one end, a force at the top one's tip, at order 2 | beam theory for two beams that slide: the tip deflection `F L³ / (6 E I)` (four times that of the same beams bonded) and the slip at the free end |
| CT5 | a solid cylinder in a tube, the contact coincident, a pressure on the tube's outside, a quarter with two `symmetry` planes, plane strain by `symmetry` ends; on an uneven mesh, the cylinder with nothing that stops it turning about its axis | Lamé's compound cylinder: the contact pressure and the radial displacement at both orders, with the true normal of the CAD face, and `W-CONTACT-P1-CURVED` at order 1; the turning: `contact_free` with the rotation about the axis |
| CT6 | an eccentric load on a block resting on a block, so that part of the contact lifts | an independent finite element code on the same mesh: the force, the area, the pressing vertices and `max_gap_mm` |
| CT7 | a block on a plate under a downward force, held only through the contact, with and without two `symmetry` planes | `contact_free` with the translations along x and y and the rotation about z, and solved with the planes |
| CT8 | a block held only through contact pulled upward | `contact_lifts` with the motion that lifts it |
| CT9a | steady heat, `transient_heat`, `electric` and `joule` runs of a document with a contact pair that carries heat or current across it | the records of the same document with the pair `bonded`, bit for bit but for the embedded document, the mesh key included, and the state named `bonded` |
| CT9b | a `modes` run of a document with a contact pair, each side with its own support; a `thermo_structural` study over a heat study of it, with and without `bodies` that leave out one side; a sweep of CT1's pressure | the `modes` record of the pair `separated`, bit for bit but for the embedded document; the heat study runs and the `thermo_structural` study is refused with `contact_kind`, and runs as today when its `bodies` leave out one side; each point as a single run |
| CT10 | the registered documents without a `contact` entry | their records bit for bit before and after this section |
| CT11 | an assembly of two instances of one part stacked in contact, qualified IDs, one instance turned | as CT1 |
| CT12 | the refusals of sections 11.2 and 11.9 | code, path and `params` |
| CT13 | an imported STEP assembly with a contact pair at order 2 | an independent finite element code on the same mesh |
| CT14 | CT1 and CT6 with every group also held by its own supports | the same displacement and pressure as a solve that counts only the supports (section 11.6) |
| CT15 | a block resting on a plate, held against sliding and against turning about the normal by supports that leave it free to tip, a downward force at a distance e from the middle of its base of half-width a, once with e inside the base and once outside | statics: inside, the run solves, part of the contact may lift, and the contact's total force is the load with its centre at e (from `field.contacts`); outside, no equilibrium exists and the run is refused with `contact_lifts` and the tipping rotation |
| CT16 | two blocks that touch, each held only by `symmetry` planes at its sides, no support along z; and three blocks stacked on a held floor, each held at its sides, a pressure on the top | the two: `contact_free` with one entry, both blocks moving along z; the three: solved, each contact's total force equal to the load on the top |
| CT17 | a block that fits between two held walls across x on a held floor, held along y by `symmetry` planes, pressed down only; the same block beside one wall only, with no sideways load, and with a sideways load away from the wall and toward it | between two walls: solved, the floor's total force equal to the load, the walls' forces zero or pressing; one wall: `contact_unfixed` with the translation across the wall and `one_way` true; a load away from it: `contact_lifts`; a load toward it: solved, the wall's force equal to that load |

### 11.12 Not in this version

Friction; large sliding; faces that do not touch at the start, and so a gap that closes under load; an interference
fit; contact of a body with itself; bolt preload; contact in `modes` (prestress) and in `thermo_structural`; a heat or
current conductance that depends on the pressure; dynamics.

### 11.13 Who changes what

| Part | Changes |
|---|---|
| Readers and editing | the value `contact` in Studio's reader and editor and in the worker's reader, with shared fixtures |
| Engine | second-order elements in the contact solve, and groups held by supports and contacts together (section 11.6) |
| Server | the meshing of a contact pair by study kind, the pairing from the mesh's coincident nodes, the holding check, the solve, the record, the summary, the memory count, the refusals, bonded and separated treatment in the other kinds |
| Studio | the state in the interface list, the notes before the run (how each kind treats the pair, that a contact's resistance is not counted), the contact results (forces, area, pressure on the faces) |
| Acceptance | the cases of section 11.11, with their gates, before the solve lands |

### 11.14 Decided and open

**Decided** (by a maintainer, 2027-01-01):

- contact in `thermo_structural` is refused in this version (section 11.4);
- heat and current pass through a contact pair as through a bonded pair, without a contact resistance (section 11.4);
- a contact pair in `modes` is separated, and Studio says so before the run (section 11.4);
- supports and contacts together hold a group (section 11.6), and both element orders are solved (section 11.7);
- the slave is the first body of the entry; the record keeps its result names and adds the keys of section 11.8 only
  when a contact pair is solved (such a record embeds a version 17 document, which only version 17 readers read); the
  memory count's form and figures come from the engine's measurements; a run's mesh key is that of the document with
  the pair in the state the run solves it as (section 11.2); the names are those of this section; a surface vertex on
  two contact areas takes the larger pressure; the warnings use the codes of `mechanics.contact3d`, and their counts are
  measured at order 2 before they are given there.

**Settled by the engine's measurements**: the true normal of the CAD face (section 11.5); at order 2 the quadratic
displacement with the pressure on the vertices (section 11.7); a step whose pressing contacts do not hold a group needs
no handling of its own (section 11.6); the warning `W-CONTACT-P1-CURVED` (section 11.9).

**Also settled by them**: the balance before the solve as a linear programme, and the floors of touching and pressing
(section 11.6).

**Settled by the server's measurements**: the memory count at both orders, and the time line of a first-order and of
an order 2 structure in contact (section 11.10).

## 12. The worker's reply: an assembly's display meshes shared (protocol 11)

This section changes no document: it changes the reply of the worker to a plain replay of an assembly, which Studio
reads, and so the reply protocol, from 10 to 11. A server and a worker of different protocols refuse each other with
`CAD_VERSION` (reason `worker`), as before.

**Before.** The worker made each part definition body's display mesh once and wrote on every body of every instance a
copy of it moved by the instance's placement, so the reply grew with the instances: 64 instances of a revolved part
(the repository's torus groove) gave a reply of 13.7 MB, almost all of it those copies.

**Protocol 11.** In an assembly's replay reply:

- `meshes` lists each part definition body's display mesh once, before any placement, as
  `{"part": <part definition id>, "body": <body id>, "mesh": {...}}`, in the order of the bodies that first use them.
  `mesh` has the keys and shapes a body's `mesh` had (`vertices_mm`, `triangles`, `owners`, `edges_mm`, `edge_faces`).
- Each body has no `mesh`; it has `mesh_of`, the place of its mesh in `meshes`, and `motion`, its instance's 4 × 4
  matrix as the worker holds it (the rotation in rows 0 to 2, the translation in row 3, in mm), or `null` for an
  instance that is not moved.
- A reader moves each point p of the mesh (vertices and edge points) to
  `m[0][i]·p.x + m[1][i]·p.y + m[2][i]·p.z + m[3][i] + 0` for i = 0, 1, 2, in that order, in binary64 arithmetic with
  no fused multiply-add (the `+ 0` writes a negative zero as zero). This is how the worker moves the body's face
  centroids and how it moved the copies, so each coordinate equals what the worker wrote before, to the bit.

Face tables, references, owners and edges are those of each body as before. A part document's reply is unchanged:
each body keeps its own `mesh`.

**Studio.** The server reads `meshes` once, moves each body's copy as above and builds the page's display as before,
so the display the page receives is the same bytes as with protocol 10: the picked faces, the face names and every
analysis are unchanged. The reply of the 64 instances is 0.36 MB, and the worker's peak memory falls from 152 to
73 MiB. The display the server sends the page is as large as before (8.6 MB for the 64 instances).

**Not shared.** The analysis meshes are not shared: each body is meshed in place, as before, since a shared analysis
mesh could change an answer.

## 13. Conductors that meet without an area

**Status: implemented; the gates were registered on 2027-01-01, before the code.** No document, command or version changes: a run's record gains an
optional note, as with `flat_maxima` ([version 16 section 22](cad_document_v16.md#22-a-largest-stress-in-a-near-flat-element)).

Two bodies that meet along an edge or at a point only have no area in common for a current. The mesher splits the nodes there
([version 6 section 8](cad_document_v6.md)), so across an empty space nothing passes, and the answer is right. Where another body
is bonded to both, an insulator or a much poorer conductor, the split leaves the node whole, and linear elements carry a current
across it that depends on the mesh. Two 1 mm squares that meet at a corner, the other two squares an insulator: 56, 50 and 43 mA at
0.5, 0.25 and 0.125 mm, and nothing in truth.

The judgement is that of `W-CONTACT-WITHOUT-AREA`
([electric.steady3d](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point)), unchanged: a factor of 20 and a share of 1 %.

### 13.1 The key

The record gains the optional top-level key `contacts_without_area`, the last of the notes after `versions` and before `transfers`:

`{"bodies": ["body3", "body6"], "at_mm": [1.0, 1.0, 0.125], "share": 0.98}`

| Key | Meaning |
|---|---|
| `bodies` | the two conductors, in the order of the values' `bodies`; one where two parts of one conductor meet, or a conductor and an electrode ([section 15](#15-a-current-that-the-mesh-does-not-hold-and-an-electrode-at-the-edge-of-a-conductor)) |
| `at_mm` | a place on the contact where the most current goes over |
| `share` | the current over such contacts as a share of the smallest current of an electrode that the two are joined with |

- It is written for `electric` and `joule` studies and for a `thermo_structural` study over a `joule` one. On several meshes it is
  of the electric part's. Every interval of a run whose conductivity follows the temperature is looked at, and the largest share is told.
- Without such a contact the record has no key and stays as it is to the byte. No value, field, limit or refusal changes.
- The summary (version 12 section 10) ends with `contact_without_area_share`. A sweep's points have that line and no place.
- Like `flat_maxima`, the key is not part of what the record means: comparison, reproduction and the reuse keys ignore it. Readers
  accept it or its absence, and refuse a malformed one or one in another place. A Studio from before this section does not read a
  record that has it.
- Such a current leaves a body where no interface gives it, so the body's `outward_a` and `interfaces` do not add up to 0. Studio's
  reader refused such a record before, and a project with the run was not saved. With the key it asks only that all the bodies together
  add up.

### 13.2 What Studio shows

Under the run, above its tables: *body3 and body6 touch only along an edge or at a point, near (1, 1, 0.125) mm, and a current passes
there. They have no area in common, so the currents and the heat of this run change with the mesh: do not use them. Let the two touch
over a face and bond them there, or leave a gap between them, and run again.* A sweep says at how many of its values there is one.

**No note is no proof.** The limits are those of the judgement: conductors that meet at a corner beside a body that conducts up to 20
times less are not told, and their current can be off by tens of percent on a coarse mesh. Compare two meshes there. An electrode
at the edge of a conductor is told since 2027-01-02 ([section 15](#15-a-current-that-the-mesh-does-not-hold-and-an-electrode-at-the-edge-of-a-conductor));
before, the nodes of an electrode were passed over.

### 13.3 Registered gates

| Gate | Registered | Result |
|---|---|---|
| S1 the answer | without such a contact the record and the result files are those of main to the byte, times apart; with one, all but the note | met: 150 records that hold an electric solve, from the repository's CAD tests, and 9 models of this section, 6 of them with a contact, are main's to the byte but for the note |
| S2 misses | the checkerboard at 0.5, 0.25 and 0.125 mm and small random assemblies: every contact that more than 1 % of a terminal's current crosses is told, as the document `electric.steady3d` tells it where bodies fill the space between | met: the checkerboard told at all three sizes. 96 random assemblies run as Studio runs them: none missed; the largest change of a current without a note, when such contacts are parted, is 0.07 %. 90 have the document's answer. In the other 6, which hold an empty space, the document tells and the CAD run, which passes nothing there, does not. Added on the same day, where the split does not reach: a body that comes back to its own corner with an insulator beside it is told (115 mA, 59 with the space empty, where nothing is told); so is a conductor beside two others, bonded to one and set apart from the other; with each filling bonded to one side only 0 A flow and nothing is told |
| S3 false notes | none for bodies that meet over an area, lie apart, or meet along an edge with no current over it, as across an empty space, where the document tells and the CAD answer is right; none new on the repository's CAD examples and fixtures | met: none on the random assemblies, on an area, an empty space or a filling that conducts a tenth, and none on the 150 records |
| S4 kept results | the note stays when the electric solve is reused, when a saved record is opened again, and in a coupled run | met: with the electric solve or the whole loop reused, in every coupled run, and after a project was saved and opened again. For that Studio's reader had to take records whose current goes over such a contact |
| S5 elements | second-order structures, and electric and heat parts on meshes of their own: measured | met where a current is solved: the electric part is always on four-node tetrahedra, as a second-order structure over a `joule` study is refused (`CAD_ELEMENT_ORDER`, version 16). Told with an electric, heat or structure mesh of its own, coupled or not |
| S6 the page | in a real browser, a model with such a contact shows the note once and one without shows none, on a small screen too | met: in Chromium at 1440 and 390 pixels, `electric`, `joule` and a sweep each show the note once with the contact and none without |
| S7 time | at most 5 % of the electric solve or 2 s; the default tests grow by at most 10 s | met: 0.16 s beside 1.9 s at 209,000 tetrahedra, 0.49 s beside 9.8 s at 870,000, 0.71 s beside 17 s at 701,000, and 0.86 s there with a cavity in the body. Only the tetrahedra by the sides of the bodies are looked at; on 140 random assemblies that gave the share of the whole mesh to the bit. The bodies are compared by their mean conductivity over all their tetrahedra, as one that follows the temperature can differ inside. The tests take 8 to 9 s |

## 14. What passes between bodies that meet three or more at an edge

**Status: implemented; the gates were registered on 2027-01-02, before the code.** No document, command, key or version changes.

Where three or more bonded bodies meet at an edge, a node there has several contacts. The rule of version 6 section 9 reads a contact
`a|b` from a's side alone and splits a's share at such a node among a's contacts, without asking what b says. So the contact
rates of a body need not add up to what goes through its outer faces. In a T of three blocks of 1 mm the body without an electrode took
0.0926 A and gave 0.1068 A at a mesh size of 0.5 mm, 6.7 % of the electrode current apart. Studio's reader asks that every body
balances within 1e-9, refuses such a record, and a project with the run is not saved. A run without a current was refused too: its
1e-16 A of rounding do not balance.

**What changed.** At such a node what leaves every body over its contacts is known, and the rates are taken so that each body's
add up. Around an edge where the bodies meet in a ring that leaves one rate open; it is taken as near as the sums allow to the flux
density each contact has beside the edge. Only contacts that meet others at an edge change.

Where held faces of several bodies reach such a node and a body without one meets them there, that body's share was in no rate at all: the
currents did not add up, and `power_w` was not the Joule heat. With 1 mV on the tops of two blocks of the T and 0 V under the
third, the electrode gave 3.395 A and the other took 3.437 A at 0.5 mm. That share now enters through the held faces there (3.437 A). In
these models alone `conditions`, `outward_a`, `balance_a` and `power_w`, and the same rates of heat, change: on the T by 1.2, 1.9,
0.7 and 0.2 % at 0.5, 0.25, 0.125 and 0.0625 mm, on the square by 2.5 % at 0.5 mm. A run of an older record gives the new values.

The reference for the T and for four blocks in a square is a finite-volume solve in the plane that shares no code with Studio, at 1/40
to 1/640 mm and extrapolated. T, 1 mV on its left side and 0 V on the lower right block, 250 S to a square: 0.11669 A from the left
body to the lower right, 0.08822 A to the upper right and 0.08822 A from there to the lower right. Square, from the left side of the
lower left block to the right side of the upper right one: 0.08508 A over each of the four contacts.

| Gate | Registered | Result |
|---|---|---|
| N1 every body balances | T, square and random assemblies, `electric` and `joule`, one way and coupled: what goes through a body's faces and contacts adds up to 0 within 1e-9 of its terms. Studio's reader keeps that limit for every body | met on the T and the square, to 1e-14 for currents and 1e-11 for heat, one way, coupled, transient and on meshes of their own. Of 193 random assemblies 191 are read. **Registered, not met** on the other two: two conductors touch there along an edge only, and a current passes that is under 1 % or beside an electrode, so that no note of section 13 and no contact tells of it |
| N2 two bodies | a contact that meets no other contact at an edge keeps its rate to the byte | met: of 124 contacts in 340 records of the repository's CAD tests the 68 that changed all meet others at an edge, in the checkerboards of section 13 |
| N3 all else | potentials, temperatures, currents of faces and conditions, powers and balances are those of main to the byte | met on those 340 records. Changed after registration, by the user's decision of 2027-01-02, for the models named under **What changed** only |
| N4 the rates are right | the contact currents of the T and the square against the reference at 0.5, 0.25 and 0.125 mm: the largest error falls at each step and is at most 3 % at 0.125 mm | met: T 5.1, 3.4 and 2.0 %, square 6.4, 4.1 and 2.3 %; the rates from one side were off by 21, 14 and 7.2 % and by 9.1, 5.5 and 3.0 %. The electrode on two blocks of the T: 3.437, 3.010, 2.476 and 2.155 A at 0.5 to 0.0625 mm, toward 1.926 A of a finite-volume solve in space |
| N5 saved records | the records kept in the repository are read as before | met: the readers only take more than before, and the 964 checks of Studio's CAD modules pass on the kept records |
| N6 no current | a run whose current is rounding is read; the floor is set by the conductivity, the voltage and the size, and an imbalance of 1e-9 of that size is refused | met: the floor is 1e-13 of the largest conductivity times the largest voltage times the cube root of the conductors' volume. Runs left up to 3e-15 of it, and 1e-9 of it is refused |
| N7 heat | the heat over contacts, steady, transient and at second order, straight and curved: measured, and N1 to N4 for it where it is off | it was off in the same way, 7.1 % on the T at first order and 2.4 % at second. Met now: the same errors as the currents at first order, and 1.6, 0.9 and 0.5 % on the T and 1.8, 1.1 and 0.6 % on the square at second; each body balances to 5e-13 on straight and curved elements |
| N8 the page | T, square and a run without a current are saved and opened again in a real browser | met in Chromium: T, square, no current and an electrode on two blocks, `electric` and `joule`, saved and opened again; main saves none of them |
| N9 time | at most 5 % of the solve or 1 s; the default tests grow by at most 10 s | met: 0.03 s beside a solve of 3.4 s at 209,000 tetrahedra, 0.02 s before. The tests take 8 s |

## 15. A current that the mesh does not hold, and an electrode at the edge of a conductor

**Status: implemented; the gates were registered on 2027-01-02, before the code.**

Two things are added. A finished `electric` or `joule` run is judged as the documents are by `W-CURRENT-RESOLUTION`
([electric.steady3d](electric_steady3d.md#a-mesh-too-coarse-for-the-current)), and Studio shows it beside the results, as the amounts of
version 16 section 16: worked out from the record's fields and never stored in it. And the judgement of section 13, which passed over the
nodes of an electrode, looks at them too, here and in the documents: a conductor that has no face on the electrode there, and that nothing
within a factor of 20 joins to one that has, takes its current through an edge or a point.

The model of the review: blocks 0.25 mm high, body3 x 0 to 2, y 0 to 2 mm at 1e4 S/m, body6 0 to 1, 2 to 3 at 1e7, body9 1 to 2, 2 to 3 an
insulator, body12 2 to 3, 0 to 2 at 1e5, body15 2 to 3, 2 to 3 at 1e7; 1 mV on the top of body3 and 0 V on the sides x = 3 of body12 and
body15. With all of them bonded Studio gives 0.793, 0.744 and 0.447 A at 0.5, 0.25 and 0.125 mm, with body12 and body15 apart 0.790, 0.740
and 0.442 A; a finite-volume solve of the reviewer tends to about 0.04 and 0.03 A.

### 15.1 The electrode at the edge of a conductor

It is told as section 13 tells of two bodies, with the same key and one body in it, since no record gains a new key: *body15 touches an
electrode, or another part of itself, only along an edge or at a point, near (2, 2, 0.25) mm, and a current passes there. They have no area in
common, so the currents and the heat of this run change with the mesh: do not use them. Give the electrode a face of body15 there, or keep the
two apart, and run again.* `share` is then what the body draws so, as a share of the electrode's current. What
several bodies draw so is added up, so it can be above 1.

### 15.2 The mesh of a current

A run's answer has `current_mesh` beside its record when the estimate is above 2.25 %, for `electric` and `joule` studies, and
`POST /api/model3d/cad/amounts` answers it for a record opened from a file. It is never in the record:

`{"error": 0.058, "body": "body3", "at_mm": [1.99, 0.79, 0.25], "size_mm": 0.18}`

| Key | Meaning |
|---|---|
| `error` | the estimated relative error of the resistance between the electrodes; above 1 Studio says "more than 100 %" |
| `body`, `at_mm` | where most of it arises |
| `size_mm` | the mesh size there that should bring the estimate below 2.25 %. Where an electrode ends at an inner corner the error falls more slowly, and the next run asks for a smaller one |

- Nothing is said beside a note of section 13, which spoils the same numbers, as in the documents.
- Of a run on several meshes the electric part's is judged; of a transient one whose conductivity follows the temperature, the last state.
  There the conductivity of each element is what the saved current and potential make of it.
- Not judged: a sweep's values and a `thermo_structural` run, whose records keep no current, and runs without saved fields.
- **No note is no proof.** The [limits of the documents' warning](electric_steady3d.md#a-mesh-too-coarse-for-the-current) hold: the current of a small
  electrode beside a large one can be further off than the estimate, which is that of the whole.

### 15.3 Registered gates

| Gate | Registered | Result |
|---|---|---|
| U1 the review's model | told at all three sizes, bonded and with the two apart | met: told of body15 at (2, 2, 0.25) mm in all six, 0.88 to 0.94 of the electrode's current going over the edge; at 0.0625 mm too. The note of the mesh, which then stays silent, would have said 61 to 63, 33 and 35 % |
| U2 misses and false warnings of contacts | random models really solved, in every kind of document that asks and as Studio runs them, against a solve of its own in which a conductor without a face on the electrode is parted from it: none missed above 1 %, none false | met: 2,820 documents of 16 kinds and 660 assemblies as Studio runs them, none missed and none false. In 1,314 documents and 82 assemblies a conductor met an electrode so. In 31 of the 1,748 told documents and 1 of the 139 told assemblies the electrode's current changed by less than 0.1 % when the contacts were parted, though more than 1 % of it went over one of them |
| U3 misses and false notes of the mesh in Studio | random assemblies against the same mesh made finer: 95 % or more of those more than 5 % off are told, 2 % or fewer of those less than 1 % off | met: of 660 assemblies, those without a note of section 13 against the same mesh split twice and extrapolated: 232 of 232 more than 5 % off told, 0 of 164 less than 1 % off; 67 of the 115 between |
| U4 answers and records | every array and value as before to the byte; a record gains nothing from the judgement of the mesh; records kept before are read | met: 129 random runs and documents, answers and records main's to the byte but for the note of section 13; `current_mesh` is in no record and no saved project. The readers did not change, so a project with the new notes opens in every Studio that reads section 13 |
| U5 what is new | the examples and the documents and models of the tests that get a warning they had not: each listed; no example's answer changes | met: none. The 30 examples that solve for a current and the test files that do (700 tests whose currents were judged) get no contact warning that they had not, and none of the 110 `electric` and `joule` runs judged in the existing tests of CAD studies gets the note of the mesh; only the models made for this section are told |
| U6 the page | in a real browser, in English and Korean, once to a run, on a small screen too, and again for a project opened from a file | met in Chromium: both notes in English and Korean, one to a run, at 1440 and 390 pixels, for `electric` and `joule`, and the same after the project was saved and opened again |
| U7 time | at most 5 % of the solve; the default tests grow by at most 10 s | met: both together 3.2 to 4.2 % of the electric solve at 66,000 to 206,000 tetrahedra. Two sorts into one made the judgement faster than it was where no electrode is so. The new tests take 8 s; they took 12 s at first and were cut after the review |

## 16. A separated pair the mesh does not part

A pair in contact or separated is split along its faces: each side takes nodes of its own there. A node held to both
bodies elsewhere, through a body bonded to both, cannot be split, so both sides keep it. Where all three nodes of one
of the pair's triangles are held so, both sides share that triangle whole: it is an inner face of the mesh. This
happens on a coarse mesh (two blocks between two neighbours bonded to both, at h 12 mm, every node of their 10 × 5 mm
face on a neighbour, whichever way the mesh's diagonals run), and at a corner where a neighbour bonded to both meets
the pair's face along two of its edges, wherever the mesh's diagonal there cuts off the corner (h 5, 4, 3, 2, 1.5 and
1 mm on one such corner, not 2.5). Such a triangle is not one of the pair's outer faces, in every study kind; the run no longer stops with
`CAD_HEAT` ("tetrahedral mesh contract violated").

- **What the solve is.** At order 1 it is the solve of the pair parted there: the triangle's three nodes are the same
  nodes on either side, held by the neighbour. At order 2 the middle node of the triangle's inner edge is also shared.
  The share of the pair's area on such triangles falls with the mesh size (the corner case above: 6.0 % at h 4 mm,
  1.4 % at 2, 0.23 % at 1, 0.068 % at 0.5), and answers at both orders meet as h falls (the same case under a load
  across the pair: the largest displacement 0.440, 0.544 and 0.599 µm at order 1 and 0.610, 0.634 and 0.645 µm at
  order 2 for h 2, 1 and 0.5 mm; a temperature 345.21, 345.81 and 346.14 K against 346.11, 346.28 and 346.38 K).
- **`W-SEPARATED-COARSE`.** Where that share of a separated pair's area is above 10 % on the mesh solved, the record's
  `values.warnings` carries `{"code": "W-SEPARATED-COARSE", "message", "params": {"pair", "share"}}` (the pair's tag
  and the share, 0 to 1), one per pair, after the run's other warnings. Each mesh a part of the run is solved on counts:
  in a listed study the listed mesh, and in a listed `thermo_structural` study also the whole mesh its heat is solved on
  (version 16 section 18.3); a pair on both takes one entry, with the larger share. The message says that the mesh is too coarse to
  show the two bodies apart on that share and to use a smaller mesh size. A pair solved in contact takes no warning: a
  listed study's node split parts it (version 16 section 18.2), and otherwise `contact_same_group` refuses it first; were
  one left unparted, the run is refused with `CAD_STRUCTURE` `reason` `internal`, `params` `{"reason", "pair"}`.
- **The record.** `values.warnings` is new in the records of heat, electric, Joule, thermo-structural and structural
  runs without contact, which had none, and there only when a warning is given; the runs that ran before are unchanged
  to the byte, since the warning comes only in runs that stopped. A modes or contact record appends it to its own.

## 17. Linear buckling

**Status: built in the readers and the server; Studio's panel and the acceptance cases of section 17.12 follow.** The
decisions of section 17.11 were taken by the user (2027-01-02). The worker's and Studio's readers read the kind and
`yield_strength`; the server checks, solves and records a study as this section says, with its memory and time figures
of section 17.10. The measurements this section cites are those of `studies/cad_buckling.py` (plain parts meshed by the CAD
worker and mesher, one process and one thread per solve), recorded in `studies/cad_buckling_results.jsonl`.

### 17.1 What it adds

A study of the load at which a part, loaded as a `structural` study loads it, stops being stable: the lowest **load
factors** λ at which `(K + λ K_σ(σ₀)) φ = 0` has a solution, and their shapes φ. σ₀ is the stress of the study's loads
solved as a `structural` study solves them (the prestress), K the stiffness of version 11 section 9 at element order 2,
and K_σ the geometric stiffness of σ₀. It is linear buckling: no imperfection, no path after buckling, σ₀ from linear
statics, and the loads keep their direction as the part moves.

**One factor for every load.** A factor multiplies every load of the study together: every `pressure` and `force` and the
weight of `acceleration_m_s2`. λ = 4 means the part buckles when every load is four times the value the document gives;
λ = 0.5, when every load is half of it. No load stays while another grows (section 17.11, decision 5). The sentence for
the page: "The factor multiplies every load of the study together, its weight included: the part buckles when all of
them reach that many times their values."

### 17.2 The study

```json
{"id": "study9", "name": "Buckling", "kind": "buckling", "count": 4, "element_order": 2}
```

| Key | Meaning |
|---|---|
| `count` | required, a whole number from 1 to 40: how many of the lowest positive factors are found |
| `element_order` | optional, 1 or 2, as version 16 section 15.1; a run solves order 2 only (section 17.4) |
| `bodies` | optional, as version 16 section 18.1 |
| `acceleration_m_s2` | optional, as version 16 section 19.1: the weight is part of the prestress and grows with λ like every other load |
| `mesh` | optional, as version 15 section 5 |

The keys come in this order after `id`, `name` and `kind`. `element_shape`, `heat`, `coupling` and `reference_kelvin`
are not keys of this kind: it has no curved elements (section 17.4) and no thermal strain (section 17.3).

Refusals in the reader, with S the path `/studies/<i>`, the same code and path from Studio, the worker and Python:

1. `CAD_SCHEMA` at `S/count`: absent, not a whole number, or out of order; `CAD_SCHEMA` at the kind on a document of
   version 16 or earlier; `CAD_SCHEMA` at `S/element_shape`, `S/heat`, `S/coupling` or `S/reference_kelvin`: not a key
   of this kind;
2. `CAD_RANGE` at `S/count`: below 1 or above 40;
3. for `element_order`, `bodies`, `acceleration_m_s2` and `mesh`, the refusals of their own sections.

A number without a fraction counts as whole (`4.0` is 4). An edit that changes a study's kind to `buckling` gives `count`
with it, or is refused as above. A change of kind between `structural`, `modes` and `buckling` keeps `element_order`,
`bodies` and `mesh`; `acceleration_m_s2` is kept between `structural` and `buckling`; the keys a kind does not take are
dropped. Studio writes a new `buckling` study with `count` 4 and `element_order` 2 (section 17.4). A sweep (version 12)
may name a `buckling` study.

### 17.3 The solve

1. **The prestress.** The study's loads are solved exactly as a `structural` study at element order 2 solves them
   (version 11 section 9, version 16 sections 15, 18 and 19): the same materials, supports, `pressure`, `force`,
   `acceleration_m_s2`, bonded and separated pairs, at straight edges. Its refusals are that study's, in its order.
2. **The buckling problem.** On the same mesh and supports, every held component held at zero, the lowest positive λ of
   `(K + λ K_σ(σ₀)) φ = 0` are found by galerkin's buckling solve (`galerkin.buckling3d`), reached through simcase's
   public API like the other solves. K_σ is integrated exactly for the quadratic prestress (the 14-point degree-5 rule on
   ten-node tetrahedra). Only positive factors are found; the factors of the reversed loads are not (section 17.11,
   decision 4).
3. **Materials.** `young_modulus` and `poisson_ratio` as a `structural` study; `density` with an acceleration (version 16
   section 19.2); `yield_strength` optional (section 17.6). A `young_modulus` table is refused as for `modes`
   (`CAD_MATERIAL_RANGE`, `reason` `no_temperature`). `thermal_expansion` is not read: the prestress takes no thermal
   strain, as a `structural` study's does not.
4. **Rigid motion.** As a `structural` study: every group of bonded bodies is held (`CAD_STRUCTURE_ANCHOR`).
5. **What is refused before the solve**, with a reason of its own (section 17.8): element order 1; a contact pair the
   study solves; a `displacement` support with a value other than 0; no load.

**Several materials.** Each body's stress is its own (bonded bodies share nodes, not stresses). Everything that reads
the stress reads it per body: the largest von Mises stress of the prestress is taken over each body's tetrahedra, and
the yield check of section 17.6 compares each body's stress with its own material's `yield_strength`, never the largest
stress of the part with one material's yield.

### 17.4 Element order and shape

**Order 2 only.** A run of a `buckling` study at element order 1, the key absent included (no key is order 1, version
16 section 15.1), is refused before meshing with `CAD_STRUCTURE` `reason` `buckling_order`, `params` `{"reason",
"element_order"}`, and the words: "Buckling is solved with second-order elements only: first-order elements are far too
stiff in bending, so their buckling loads are too high, by 4 % to more than four times on slender and thin parts. Set
the element order to 2." A new study starts at order 2 (Studio writes `"element_order": 2`). Measured (section 17.9):

| Part | Order 1 at the finest size measured | Order 2 at the coarsest |
|---|---|---|
| slender column, 10 × 10 × 200 mm, fixed-free | +3.7 % at 63,036 tetrahedra (+41 % at 1,947) | +0.25 % at 1,947 |
| plate 40 × 100 × 2 mm with a 10 mm hole, fixed-free | 2.09 times the order 2 factor at 30,246 tetrahedra (4.4 times at 3,093) | +0.42 % at 3,093 |
| angle 30 × 30 × 2 mm, 150 mm, fixed-free | 2.10 times at 64,851 tetrahedra (2.37 times at 3,927) | +1.17 % at 3,927 |
| tube, outer radius 10 mm, wall 1 mm, 200 mm, fixed-free | +0.32 % at 84,234 tetrahedra | −0.80 % at 11,742 (straight edges, below) |

(Errors against Euler's column with Timoshenko's shear correction for the column and the tube, and against the finest
second-order mesh for the plate and the angle.) A thin part needs no rule of its own at order 2: the 2 mm plate at a size
of 5 mm, 2.5 times its thickness, is within 0.42 % of its finest mesh.

**Straight edges.** The engine's buckling does not take curved ten-node elements, so a curved face is the mesh's polygon,
as for `modes` (section 3). Against the closed form of the round tube, the straight-sided tube is:

| Size asked (mm) | Tetrahedra | Segments round the outer circle | Factor against the round tube's closed form | Polygon's section alone, I/A against the circle's |
|---|---|---|---|---|
| 10, 5 or 3 (the same mesh) | 11,742 | 23 | −0.80 % | −1.24 % |
| 2 | 21,576 | | −0.56 % | |
| 1.5 | 37,422 | 42 | −0.36 % | −0.37 % |
| 1 | 84,234 | 63 | −0.21 % | −0.17 % |

The last column is the formula of regular polygons inscribed in both circles with the outer circle's segments, n of
them of circumradius R: area n R² sin(2π/n) / 2 and second moment n R⁴ sin(2π/n) (2 + cos(2π/n)) / 24, which tend to the
circle's π R² and π R⁴ / 4; the tube is the outer polygon less the inner. The factors are those of
`studies/cad_buckling_results.jsonl`.

At the usual sizes (3 to 10 mm for this tube the mesher makes the same mesh, its size set by the wall and the curve) the
factor is 0.8 % low, always below the round tube's. Most of it is the polygon's smaller section; the rest is the elements'
own error, which the column shows to be +0.2 %. A `structural` study of the same part with `element_shape: "curved"` has
the round section, so a user who compares a curved structural result with a buckling result compares two different
sections. Studio says beside the result that the edges are straight.

### 17.5 Pairs

| What | In this kind | Why |
|---|---|---|
| bonded bodies | share their nodes, as in a `structural` study | |
| separated bodies | transfer nothing, in the prestress and in the buckling problem; each side needs its own support | as in `structural` and `modes` |
| a `contact` pair (section 11) | refused before any solve: `CAD_STRUCTURE` `reason` `contact_kind`, as `thermo_structural` (section 11.4); a study whose `bodies` leave out a body of every contact pair runs, as there | the prestress needs the contact solve, and the buckling problem a rule for what holds across a pressing contact; neither is built |

Section 11.4's table says the same. The later option, not in this version:
the prestress is the contact solve of section 11.5, and in the buckling problem the pressing vertices are tied along the
normal only (frictionless, the tangents free) and the open ones free, linearized about the contact state. Treating the
pair as separated, as `modes` does, would be wrong here: a part held against a surface only by contact would be free in
the buckling problem, and a column standing on a block would lose its base.

### 17.6 The stress at a factor and the yield strength

**`yield_strength`** is an optional material property from version 17: a number in Pa, above 0 and at most 10¹⁰, after
`thermal_expansion` in the writers' order. Readers read and writers write it in a version 17 document; in an earlier
version it is an unknown key (`CAD_SCHEMA`). A temperature table is refused (`CAD_SCHEMA`: not a number), as for a
property that takes none. Only a `buckling` study reads it; every other kind gives the same record with or without it.
No kind lists unused material properties, so none lists it. Editing sets or clears it as it does the other elastic
properties (version 11 section 7), and a sweep (version 12) does not sweep it. A worker built before this section (the same
protocol 12) refuses a document that has it with its usual refusal, `CAD_SCHEMA` at `/materials/<i>/yield_strength`;
its replies are unchanged.

**The stress at a factor.** For each factor and each solved body, the largest von Mises stress of the prestress over the
body's tetrahedra (`max_von_mises_pa` of version 16 section 15.5, the volume mean in each tetrahedron) times the factor:
the stress the body would carry at that load. It is always recorded (section 17.7).

**A largest stress may have no final value.** The stress at a factor is the body's largest. On a face held in every
direction, at a sharp inner corner or in a flat element, the largest stress can go on growing as the mesh gets finer
(version 16 sections 22 and 26), so it can pass the yield strength at one place while the part as a whole is far from
yielding. The rule below is kept as decided; the record says where the largest stands and carries what the structural
record notes about that place. On the column (section 17.9), held on its whole base face, it rose from 104.6 MPa at
5 mm to 108.4 MPa at 2.5 mm and 139.4 MPa at 1.25 mm while the first factor moved by 0.06 %.

**`W-BUCKLING-ABOVE-YIELD`.** Where a body's material has a `yield_strength` and the body's stress at the first factor
is above it, the record's `values.warnings` carries `{"code": "W-BUCKLING-ABOVE-YIELD", "message", "params":
{"bodies": [{"body", "material", "stress_pa", "yield_strength_pa", "at_mm", "held_by"?}, ...]}}`, every such body in
the model's order, once. `at_mm` is the place `[x, y, z]` in mm of the body's largest stress: the prestress's
`max_von_mises_nodal_at_mm` (version 16 section 15.5), the largest nodal stress, within about an element of the
largest element stress that `stress_pa` is read from. `held_by` is written only where the prestress's
`held_edge_maxima` (version 16 section 26) names the body: its `conditions`, the supports holding the face at whose
edge the largest stands. The message: "At the first buckling load, body <b> is stressed above its material's yield
strength: its largest stress, which may sit at a sharp corner or a clamped edge, is <s> MPa against <y> MPa, near
(<x>, <y>, <z>) mm. It yields before it buckles, and the buckling factor is not its strength." Where `held_by` is
written, the message adds: "That place is at the edge of the face that <conditions> hold, where the stress may have no
final value; look at the stress a little away from it.", and its sentence before says "It may yield before it buckles"
in place of "It yields before it buckles": the stress there may have no final value. Each body is compared with its own
material, so a stiff steel body and a soft aluminium body bonded to it are each judged by their own yield. A body whose
material has no `yield_strength` is not judged. Measured (section 17.9): the column buckles at a pressure of about 103 MPa, where its largest stress is 105 to
139 MPa by the mesh size, below a
steel's yield; the tube at about 550 MPa, above a structural steel's 235 to 355 MPa, where linear buckling overstates
the load; the 20 mm cube at 23.6 GPa, which has no meaning.

**`W-BUCKLING-BELOW-LOAD`.** Where the first factor is below 1, the part buckles under less than the loads given:
`{"code": "W-BUCKLING-BELOW-LOAD", "message", "params": {"factor"}}`, with the message "The first buckling factor is
<λ>: the part buckles at <λ> times the loads given, below the loads themselves." It is a warning, not a refusal; the
answer is still the answer. The words give <λ> to four significant digits, or more where that would print it as 1; and
<s> and <y> above to a tenth of a MPa, or more where <s> would print as <y>. `params` hold the numbers unrounded.

### 17.7 The record

`{"result": "cad-buckling-v1", "run", "document", "study", "settings", "mesh_key", "mesh", "versions", "values", "maps",
"field", "surface"}`, as a `modes` record is written: version 11 section 10 with `maps` `"kept"`, no `solver` (the engine
factors; there is no iteration to describe), and these parts. The optional notes of the prestress, `flat_maxima`
(version 16 section 22) and `held_edge_maxima` (section 26), follow `versions` as in a structural record, each only
when present, and like there are not part of what the record means.

- `values` holds, in this order, `factors`, `bodies`, `prestress`, `unused_conditions` and `warnings` (the last only
  when there are any);
- `values.factors`: one entry per factor, rising: `load_factor`; `relative_residual` (the engine's residual of the pair,
  at most 10⁻⁶); `stress_at_factor_pa`, the largest over the solved bodies of each body's stress at that factor
  (section 17.6);
- `values.bodies`: per solved body, `volume_mm3`, `material`, `max_von_mises_pa` (of the prestress at the document's
  loads), `stress_at_factor_1_pa` (that times the first factor) and `yield_strength_pa` (its material's, or `null`);
- `values.prestress`: the `values` of the `structural` record of the same study at order 2 (version 11 section 10,
  version 16 sections 15.5 and 19.5), to the solver's precision (10⁻⁹ of each value's scale; the solve is the same, its
  path may differ). Today that is `reactions_n`, `loads_n`, `weight_n` (with an acceleration), `force_balance_n`,
  `overlaps`, `bodies` and `load_work_j`, `stress_work_j`; each body `volume_mm3`, `weight_n` (with an acceleration),
  `max_displacement_mm`, `max_von_mises_pa`, `max_von_mises_nodal_pa`, `max_von_mises_nodal_at_mm`,
  `min_principal_pa`, `max_principal_pa`, `min_principal_nodal_pa`, `max_principal_nodal_pa`, `strain_energy_j`.
  Whatever the structural record gains, this gains;
- `values.unused_conditions`: as version 16 section 18.5;
- `values.warnings`: `W-BUCKLING-BELOW-LOAD`, `W-BUCKLING-ABOVE-YIELD`, the engine's warnings on locking (worded and coded
  as for `modes`, section 4) and those the structural record of the same study gives, only when there are any, in that
  order;
- `field.buckling_shapes`: `count` arrays of three numbers per node, each scaled so that its largest displacement
  magnitude is 1, packed as `field.mode_shapes` of section 4 (64-bit floats); `surface.buckling_shapes` likewise (32-bit
  floats). A shape has no size of its own;
- `field` and `surface` also keep the prestress as the structural record keeps its solve, at the document's loads. The
  keys, in order: `field` `nodes_m`, `tetrahedra`, `regions`, `region_names`, `boundary_faces`, `displacement_m`,
  `von_mises_pa`, `principal_stress_pa`, `nodal_stress`, `buckling_shapes`, `quadratic_edges`; `surface` `origin_m`,
  `unit`, `faces`, `regions`, `counts`, `positions`, `indices`, `triangle_faces`, `displacement`, `stress_reading`,
  `von_mises`, `principal_max`, `principal_min`, `von_mises_min`, `von_mises_max`, `principal_min_min`,
  `principal_max_max`, `buckling_shapes`. The shapes stand where `mode_shapes` stands in a `modes` record (before
  `quadratic_edges`, and last on the surface); the rest is the structural record's, as it is.

**Export.** A record exports as a structural record of order 2 does (the prestress's displacement and stresses), and
each shape as the point vector `buckling_<n>`, from 1, dimensionless, with the factors as the field data `load_factor`
and a `reading` convention for `buckling_<n>`, as section 7 exports `mode_<n>` and `frequency_hz`.

**A shape's sign, and equal factors.** As for `modes` (section 4): the largest component positive, the first in node
order among equals. Where factors are equal (a square column's two directions, measured equal to 10⁻⁶), any mix of their
shapes is as good; a comparison compares factors and, for shapes, the space the equal ones span.

**Checks before a record is written.** Each `relative_residual` at most 10⁻⁶; the factors finite, positive and rising;
`values.prestress` passes the checks of a structural record. A record that fails one is refused with `CAD_STRUCTURE`,
`reason` `buckling`.

**Summary (version 12 section 8).** `factor_1` to `factor_<count>`, then `stress_at_factor_1_pa` (the first entry's
`stress_at_factor_pa`); before them `element_order`, where the study writes it. A sweep's table and chart follow each
factor by its place in the list; two factors that cross exchange places, and the page says so.

### 17.8 Refusals

In the order they are checked, after the reader's:

| Code | When |
|---|---|
| `CAD_STRUCTURE` `reason` `buckling_order` | element order 1 or absent (section 17.4), before meshing; `params` `{"reason", "element_order"}` |
| `CAD_STRUCTURE` `reason` `contact_kind` | a contact pair the study solves (section 17.5), before any solve; `params` as section 11.9 |
| `CAD_STRUCTURE` `reason` `buckling_displacement` | a `displacement` support of a solved body with a value other than 0, before meshing; `params` `{"reason", "conditions"}`, their IDs in the document's order. Words: "A buckling study multiplies every load by its factor, and a displacement held at a value other than 0 would be multiplied too. Hold it at 0, or use a force or a pressure." |
| the refusals of a `structural` study at order 2 | its materials, supports, rigid motion, limits and memory (version 16) |
| `CAD_STRUCTURE` `reason` `buckling_no_load` | no `pressure`, `force` or acceleration loads a solved body, before meshing; or the loads cancel (a prestress of zero), after the prestress |
| `CAD_STRUCTURE` `reason` `buckling_memory` | section 17.10, after meshing and before the prestress is solved (so before the structural solve's own refusals and loads that cancel); `params` `{"reason", "unknowns", "factor_mb", "limit_mb"}` |
| `CAD_STRUCTURE` `reason` `buckling_none` | no positive factor below the load at which the prestress reaches Young's modulus; `params` `{"reason", "limit"}`. Words: "The loads only pull the part, or press it too little to buckle it before its stress reaches Young's modulus: there is no buckling load. If the loads are meant to press the part, reverse them." |
| `CAD_STRUCTURE` `reason` `buckling_count` | fewer positive factors than `count`, or `count` above the free components; `params` `{"reason", "count", "found"}`. Rare: with `count` at most 40 it was not reached on any part tried, a 20 mm cube having 40 positive factors on the coarsest meshes; it is tested at the engine, and the server's reading of the engine's words by a unit test |
| `CAD_STRUCTURE` `reason` `buckling` | the engine's refusal of a residual, with its words; a record that fails its checks (section 17.7) |

Only the first factor is held to the load at which the prestress reaches Young's modulus (`buckling_none`). A later
factor beyond that load is returned as the engine finds it, without a refusal, and has no meaning as a buckling load.

A thermal strain has no way into this kind: `heat`, `coupling` and `reference_kelvin` are refused by the reader
(section 17.2) and `thermal_expansion` is not read (section 17.3).

### 17.9 Measurements

Steel (E 200 GPa, ν 0.3), each part held on its base face and pressed by 1 MPa on its top face, so that a factor is the
buckling pressure in MPa. First factor, time of the solve and peak memory of its process, one thread:

| Part | Order | Size (mm) | Tetrahedra | Unknowns | First factor | Against the reference | Solve (s) | Peak (MB) |
|---|---|---|---|---|---|---|---|---|
| column | 1 | 5 | 1,947 | 2,148 | 144.69 | +40.96 % | 0.2 | 143 |
| column | 1 | 2.5 | 10,506 | 9,099 | 114.96 | +12.00 % | 0.9 | 199 |
| column | 1 | 1.25 | 63,036 | 45,177 | 106.44 | +3.69 % | 8.4 | 701 |
| column | 2 | 5 | 1,947 | 12,072 | 102.90 | +0.25 % | 1.2 | 199 |
| column | 2 | 2.5 | 10,506 | 56,517 | 102.86 | +0.21 % | 11.8 | 746 |
| column | 2 | 1.25 | 63,036 | 304,563 | 102.84 | +0.19 % | 114 | 4,457 |
| tube | 1 | 5 | 11,742 | 11,721 | 557.59 | +1.24 % | 1.3 | 235 |
| tube | 1 | 2 | 21,576 | 21,576 | 553.93 | +0.58 % | 2.3 | 338 |
| tube | 1 | 1 | 84,234 | 84,225 | 552.51 | +0.32 % | 12.6 | 916 |
| tube | 2 | 5 | 11,742 | 70,389 | 546.37 | −0.80 % | 15.7 | 859 |
| tube | 2 | 2 | 21,576 | 129,456 | 547.66 | −0.56 % | 29.5 | 1,419 |
| tube | 2 | 1 | 84,234 | 505,368 | 549.60 | −0.21 % | 131.1 | 5,428 |
| plate | 1 | 5 | 3,093 | 3,312 | 71.83 | 4.42 times | 0.2 | 153 |
| plate | 1 | 2.5 | 6,626 | 6,924 | 57.97 | 3.57 times | 0.5 | 189 |
| plate | 1 | 1.25 | 30,246 | 27,438 | 34.03 | 2.09 times | 2.8 | 375 |
| plate | 2 | 5 | 3,093 | 19,224 | 16.31 | +0.42 % | 2.9 | 298 |
| plate | 2 | 2.5 | 6,626 | 40,593 | 16.29 | +0.29 % | 5.6 | 526 |
| plate | 2 | 1.25 | 30,246 | 169,452 | 16.26 | +0.08 % | 40.6 | 2,024 |
| plate | 2 | 0.8 | 98,204 | 509,649 | 16.24 | +0.01 % | 161.1 | 6,689 |
| plate | 2 | 0.7 | 152,651 | 765,693 | 16.24 | reference | 337.6 | 10,823 |
| bracket | 1 | 5 | 3,927 | 3,978 | 804.29 | 2.37 times | 0.5 | 163 |
| bracket | 1 | 2.5 | 14,103 | 14,403 | 745.33 | 2.20 times | 1.6 | 245 |
| bracket | 1 | 1.25 | 64,851 | 58,440 | 713.50 | 2.10 times | 10.5 | 717 |
| bracket | 2 | 5 | 3,927 | 23,541 | 343.05 | +1.17 % | 4.1 | 349 |
| bracket | 2 | 2.5 | 14,103 | 85,464 | 342.10 | +0.89 % | 15.7 | 1,016 |
| bracket | 2 | 1.25 | 64,851 | 363,120 | 339.08 | reference | 95.3 | 4,373 |
| stocky | 1 | 5 | 502 | 414 | 27,196.29 | none | 0.1 | 130 |
| stocky | 1 | 2.5 | 3,450 | 2,355 | 24,819.18 | none | 0.4 | 154 |
| stocky | 2 | 5 | 502 | 2,622 | 23,769.04 | none | 0.5 | 149 |
| stocky | 2 | 2.5 | 3,450 | 16,245 | 23,572.75 | none | 5.2 | 330 |

The parts: a column 10 × 10 × 200 mm; a tube of outer radius 10 mm, wall 1 mm, 200 mm long; a plate 40 × 100 × 2 mm with a
hole of 10 mm at its middle, pressed along its length; an angle 30 × 30 mm with walls 2 mm thick, 150 mm long (the
bracket); a cube 20 mm on a side (the stocky part). References: Euler's fixed-free column with Timoshenko's shear
correction for the column and the tube; the finest second-order mesh for the plate (0.7 mm, 765,693 unknowns) and the
bracket (1.25 mm). The bracket's second-order factor still moved by 0.89 % between its last two sizes, so its reference is
not converged to better than about 1 %; the bracket at 0.8 mm (about 1.4 million unknowns) was stopped before its solve,
as it would not fit in this machine's 15 GB.

What the numbers say:

- **Order 2 converges** within 0.25 % of the beam references on the column from 1,947 tetrahedra on; its last 0.19 % above
  the shear-corrected Euler load is the 3D clamped face (galerkin's buckling page, limits). The tube at order 2 converges
  from below as its polygon approaches the circle (h²).
- **Order 1 is unusable for slender and thin parts at CAD sizes**: the plate, 2 mm thick, with one or two elements
  through its thickness, is 2 to 4.4 times too stiff at every size measured.
- **Equal factors.** The square column's two directions come out equal to 2.4 × 10⁻⁴ at order 1 at best (106.43549 and
  106.46062 at 1.25 mm) and to 10⁻⁶ at order 2
  (102.84044 and 102.84058); the tube's to 10⁻⁵. The record must not rely on their order (section 17.7).
- **A stocky part.** A cube 20 mm on a side, held on its base and pressed on its top, is not refused: its first factor is
  23,573 at order 2 and 2.5 mm (27,196 at order 1 and 5 mm), so the study would say that it buckles at a pressure of
  23.6 GPa, about a ninth of Young's modulus and 20 to 100 times a steel's yield stress. The engine refuses only factors above
  the load at which the prestress reaches Young's modulus; below it, a factor far past yield is returned like any other.
  Such a part does not buckle: it yields first. The record gives the stress at the factor, and with a `yield_strength`
  warns (section 17.6).
- **The stress at the first factor moves with the mesh; the factor does not.** The column at order 2, held on its whole
  base face (section 17.6):

  | Size (mm) | Unknowns | First factor | Largest stress at 1 MPa (MPa) | Stress at the first factor (MPa) |
  |---|---|---|---|---|
  | 5 | 12,072 | 102.901 | 1.017 | 104.6 |
  | 2.5 | 56,517 | 102.860 | 1.054 | 108.4 |
  | 1.25 | 304,563 | 102.840 | 1.356 | 139.4 |

  From 5 to 1.25 mm the factor fell by 0.06 % and the stress rose by 33 %: the largest stress stands at the clamped edge
  of the base, where it has no final value. The mean stress, the pressure, is 1 MPa. A `yield_strength` of 120 MPa
  would be passed at 1.25 mm and not at 2.5 mm.
- **Tension, the reversed load.** The column pulled instead of pressed has no positive factor and is refused with the engine's words
  ("no positive load factor up to 2e+05, the load at which the prestress reaches Young's modulus: …") at both orders. The
  engine's words do not say that the load pulls; the run's words for `buckling_none` do (section 17.8). The refusal took 3.6 s
  and 32 s at 12,072 and 56,517 unknowns, three times the pressed column's solve, since the search runs to its end before
  it refuses. The factors of the reversed load (the negative ones) are not searched by the engine.

### 17.10 Size, memory and time

The engine factors the stiffness and searches the pencil with it; there is no iteration to fall back on, as for
`modes` (section 6). It also solves the prestress first. At order 2, one thread:

| Unknowns | Part | Solve (s) | Peak (MB) | MB per 1,000 unknowns |
|---|---|---|---|---|
| 304,563 | column | 114 | 4,457 | 14.6 |
| 363,120 | angle | 95 | 4,373 | 12.0 |
| 505,368 | tube | 131 | 5,428 | 10.7 |
| 509,649 | plate | 161 | 6,689 | 13.1 |
| 765,693 | plate | 338 | 10,823 | 14.1 |

For comparison, `modes` measured 592,977 unknowns at 9.6 GB and 175 s (section 6), so a buckling solve costs about what a
`modes` solve of the same mesh costs, with the prestress added. A refused part costs up to three times a solve (above).
simcase's own buckling route caps order 2 at 76,000 unknowns; that is not the CAD bound.

What refuses, and how it is counted, is section 6's machinery for `modes`, with buckling's own figures:

- the limits of elements and unknowns of a `structural` study at order 2;
- before meshing, the expected tetrahedra set a memory figure that refuses (`CAD_MESH_LIMIT` `reason` `memory`) and an
  advice and a time that refuse nothing, as section 6 says, with buckling's own coefficients;
- after meshing, the same line at the mesh's own tetrahedra (`CAD_RESULT_LIMIT` `reason` `memory`), then, before the
  prestress is solved, the count of the factor's entries (`simcase.modes_factor_counts`, the same factor) with
  buckling's own bytes per counted entry over what the run holds then, refused with `buckling_memory` above the run's
  memory limit, so that a part that cannot fit is refused at once and not after its prestress. The count's child may
  use what the run may still use (the limit less what it holds), not section 6's share of the limit: it ends before
  anything is factored, and the share stopped the count of parts that fit under small limits. The watchdog of the run
  stays;
- the record holds `count` shapes, so section 6's limit on a record's fields applies as it is.

Buckling's coefficients are fitted on its own runs by section 6's rules. The figures of `modes` are not changed and not
used for buckling. Fitted on the 16 second-order engine runs of more than 5,000 tetrahedra above (6,626 to 152,651
tetrahedra, one thread, the prestress solved in the engine): the memory line that refuses is 145 MB plus 57.205 MB for
every 1,000 tetrahedra (the smallest, the column at 2.5 mm), taken before meshing at 0.73 times the expected tetrahedra
as for `modes` (a figure of the mesher, not of the solve) and after meshing at the mesh's own; the advice 145 MB plus
81.028 MB (every run at or below 0.95 of it). The time is that of the order 2 structural study of the same part, the
prestress (version 16 section 15.6's line, with the structure's own preconditioner), plus 2.456 s for every 1,000 of 1.2
times the expected tetrahedra, the search: the largest search time per 1,000 tetrahedra of the nine whole runs below,
timed apart from their prestress (the 40 × 20 mm section at 2 mm, 262.8 s on 107,011 tetrahedra; not measured above
115,461). The search took 0.86 to 2.46 s per 1,000 tetrahedra, more on thick parts and larger meshes, about in proportion
to the factor's counted entries (0.23 to 0.45 s per million). The volume's share of the count (0.48 to 0.86) does not
tell the thick section (0.86) from the slender column (0.83), so the line has no thick term. The prestress follows the
structural line, which a slender part can pass: the column at 1.25 mm took 657 s against its 532 s in one run, and its
whole run another time 674.5 s, prestress and search together, against the 874.1 s this estimate gives; both are under
the run's 900 s limit. The count takes 10.6 bytes per counted entry over what the run holds
before the prestress: the smallest of nine whole runs of 28,137 to 537,585 unknowns (cubes of 20 mm at 2 and 1.5 mm,
columns 20 × 10 mm at 2.5, 1.5 and 1.25 mm, 200 and 300 mm long, a 40 × 20 mm and a 10 × 5 mm section, a 40 × 2 mm
plate; 10.69, the 40 × 20 mm section at 2 mm, 957,907,953 entries, peak 10,166 MB), rounded down, so that no part that
fits is refused. Their peaks, 534 to 10,166 MB, are at or above the count's figure; the 20 mm cube at 2 mm (534 MB) and
at 1.5 mm (1,156 MB) run under limits of 560 and 1,200 MB, and the column at 1.25 mm (9,553 MB) under the default
limit, where the count after the prestress with section 6's 13.4 bytes refused all three.

The estimate route answers a `buckling` study with the keys it answers a `modes` study with, under its own model
(`buckling_p2` beside `modes_p2` in `cad_limits`): the memory that refuses, the advice and the time, with the same
warnings and refusals. Studio shows them as it shows those of `modes`.

### 17.11 Decided

By the user, 2027-01-02:

1. **Order 2 only.** Order 1 is refused with words that say why (`buckling_order`); a new study starts at order 2.
2. **A lowest factor under 1** is a warning (`W-BUCKLING-BELOW-LOAD`), not a refusal.
3. **`yield_strength`**, an optional material property in Pa. Where it is given and a body's stress at the first factor
   exceeds its own material's, `W-BUCKLING-ABOVE-YIELD`. The stress at the factor is always recorded.
4. **A part the loads only pull** is refused (`buckling_none`) with words that say so and suggest reversing the loads.
   No factors of the reversed loads.
5. **One factor for every load**, the weight included, said on the page. A dead load that stays (the weight) while a live
   load grows is not in this version.
6. Also refused with a reason: a contact pair in the study, a `displacement` support with a value other than 0, a thermal
   strain.

By the coordinator: `count` required, 1 to 40; the size limit, the memory count and its refusal as for `modes`, with
buckling's own figures and those of `modes` unchanged; document version 17.

**Why one factor is safe or not.** Where the weight pushes the buckling mode the same way as the other loads, the
single factor is on the safe side when it is above 1 and on the unsafe side when it is below 1: above 1 it grows the
weight past its real value, below 1 it shrinks it. Checked on the column of section 17.9 at order 2 and 5 mm, its
weight made 20,000 m/s² so that it matters (the weight alone buckles it at 10.4):

| Top pressure (MPa) | Single factor | Live factor, weight held | Single against held |
|---|---|---|---|
| 20 | 3.487 | 4.676 | −25.4 % (safe) |
| 50 | 1.732 | 1.870 | −7.4 % (safe) |
| 80 | 1.151 | 1.169 | −1.5 % (safe) |
| 150 | 0.646 | 0.623 | +3.6 % (unsafe) |
| 300 | 0.333 | 0.312 | +6.7 % (unsafe) |

Where the weight pulls against the mode (a part hung from its top and pressed from below), the signs turn over. Under
Earth's gravity the difference is small for most machine parts: the same column's weight alone would buckle it at
about 21,000 times Earth's gravity, so near a factor of 1, where the difference matters, its weight moves the factor
by about 5 parts in 10⁵. It matters for tall or slender parts and for
parts whose weight is a large share of their load.

**The dead load that stays, for later.** The problem is `(K + K_σ(σ_dead) + λ K_σ(σ_live)) φ = 0`: the same search with K
replaced by `K + K_σ(σ_dead)`. The document says which conditions stay (a key on the study naming them, or the weight
alone as the dead load); the prestress is solved twice, once per set, on the same factorization; the engine takes a
second geometric stiffness and checks that `K + K_σ(σ_dead)` is positive definite (the dead load alone must not buckle
the part: a refusal of its own, with the factor of the dead load alone); the search and its refusals are unchanged. In
galerkin a new argument and a second prestress, in the server a key and its checks: a few days, no new method. It is the next
step, because of the weight. The check above is `studies/cad_buckling.py
deadlive` (it builds the two pencils from the engine's own parts; no engine change).

### 17.12 Cases

Registered by acceptance from this section before the solve lands, as section 8; references are closed forms or an
independent solve, and no gate is set from a result.

### 17.13 Who changes what, and not in this version

| Part | Changes |
|---|---|
| Readers and editing | the kind `buckling` and `yield_strength` in Studio's reader and editor and in the worker's reader |
| Server | the checks, the prestress, the solve, the record, the summary, the warnings, the memory count and estimate, the sweep's summary |
| Studio | the panel, the table of factors with the stress at each, the shapes, the prestress, the warnings |
| Acceptance | the cases of section 17.12 |

Not in this version: curved second-order elements; contact pairs; a thermal prestress; a dead load that stays while a
live load grows; the factors of the reversed loads; buckling after yield; imperfections.
