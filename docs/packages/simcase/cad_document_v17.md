# CAD document version 17: natural frequencies

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v17.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 16](cad_document_v16.md) · [Version 12](cad_document_v12.md) · [Version 11](cad_document_v11.md) · [Support](cad_support.md)

**Status: contract, implemented.** Studio and the CAD worker read and check version 17 and upgrade earlier versions to
it. This page says what version 17 adds: a study of the natural frequencies and mode shapes of a CAD part or assembly.
All 12 cases of section 8 are wired and run ([acceptance](cad_modes_acceptance.md)). Section 11, frictionless contact
between bodies, is a draft: nothing of it is implemented. A later change that corrects this
page updates it, its Korean page and the tests together.

**Why a new version.** The study kind `modes` is unknown to a version 16 reader (`CAD_SCHEMA`). A version 17 file is
refused by version 16 readers with `CAD_VERSION_NEWER`. The interface state `contact` of the draft section 11 is
unknown to a version 16 reader too (`CAD_SCHEMA`).

## 1. Document

The document shape of version 16 with `version` 17. A study may be of the kind `modes` (section 2), and, once the
draft section 11 is accepted and built, an interface may have the state `contact`. Nothing else changes. Readers accept versions 1 to 17; a version 16 file is checked against the version 16 grammar first, and then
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
  below 0.95 of it at its mesh's count). The time is 2.2 s plus 0.281 or 1.885 s for every 1,000 of 1.2 times them;
  over the study's time limit it gives the time warning and refuses nothing.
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

## 11. Frictionless contact between bodies (draft)

**Status: draft contract, not implemented.** Nothing in this section is read, checked or solved yet, and no case of
section 11.11 is registered. Sections 11.6 and 11.7 each give two options that the user is choosing between; the
questions still open are gathered in section 11.14.

### 11.1 What it adds

A pair of touching bodies may be in **contact**, a third interface state beside `bonded` and `separated` (version 6
section 5). Where the two bodies touch at the start, they press on each other and do not pass through each other; they
part freely where the load pulls them apart, and they slide over each other without friction. A `structural` study
solves this. Section 11.4 says what the other study kinds do with such a pair.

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
- **Meshing.** A contact pair is meshed as a separated one: the two sides of its contact area have coincident nodes that
  are not shared (version 6 section 8), at both element orders. The mesh, its key and the node split of a document are
  the same with the pair `contact` as with it `separated`.

### 11.3 What does not change

A document without a `contact` entry gives every record bit for bit as before this section, at every version and in
every study kind. A `contact` entry changes only what section 11.4 says about the pairs it names.

### 11.4 Each study kind

One recommendation per kind, with its reason. The alternatives are in section 11.14.

| Kind | A contact pair is | Why |
|---|---|---|
| `structural` | solved as contact (section 11.5) | what the state is for |
| the steady heat run (version 6) and `transient_heat` | separated: no heat passes | the heat through a contact depends on its pressure, which a heat solve does not have (version 14, Q2c). Bonded would claim full conduction over the whole area, also where the load parts the bodies; separated claims nothing |
| `electric` and `joule` | separated: no current passes | the same reason, for a contact resistance |
| `modes` | separated: each side needs its own support (section 3) | a contact without pressure opens in half a cycle of any vibration, so it has no linear modes. Holding it closed while letting it slide is the linear model of a contact pressed by a static load, which needs that load's solve first (prestress, section 10) |
| `thermo_structural` | refused, `CAD_STRUCTURE` `reason` `contact_kind` | the engine's contact solve takes no thermal strain, and treating the pair as separated would let heated bodies pass through each other, which is what contact is meant to stop |
| `sweep` | as in the study it names | each point is a single run of that study, bit for bit |

Where a pair is treated as separated, its record is that of the same document with the pair `separated`, apart from
the embedded document and the state that the record names (`contact`, where version 6's heat record names the state of
each contact tag). Studio says before the run which kind treats a contact pair as separated.

A study whose `bodies` (version 16 section 18.1) leave out one body of a contact pair treats the pair as version 16
section 18.2 treats a contact with a left-out body: its face is free.

### 11.5 The solve

The equation, materials, supports, loads and `acceleration_m_s2` are those of a `structural` study (version 11
section 9, version 16). The contact adds:

- **Small strain and small sliding.** The pairs are found once, on the unloaded shape. Each point of one side stays
  opposite the point of the other side it started at, to first order in the displacement.
- **No friction.** The pressure acts along the normal only; nothing resists sliding.
- **The contact area only.** The faces of a pair that touch at the start are paired, and their gap starts at zero: their
  nodes coincide (section 11.2). Faces that do not touch at the start never touch in this version, however the load
  moves them (section 11.12).
- **Slave and master.** The first body of the entry, as written, is the slave; the other is the master. On coincident
  meshes the two choices give the same answer up to rounding (case CT1).
- **The pressure.** `p_h = Σ λ_j φ_j` on the slave's contact area, with `φ_j` the linear hat function of the slave's
  vertex j on its flat vertex triangles and `λ_j` its multiplier in Pa, compressive positive.
- **The gap.** `g = (u_m − u_s) · n_s`, the master's displacement at the point opposite minus the slave's, along the slave's
  normal, and its weighted value `g_j = ∫ φ_j g dA` over the slave's contact area.
- **The conditions.** At every slave vertex j of a contact area: `g_j ≥ 0`, `λ_j ≥ 0` and `λ_j g_j = 0`. The pressure
  pushes the slave along `−n_s` and the master along `+n_s`, with equal and opposite total forces.
- **The normal.** `n_s` is the outward unit normal of the slave's flat vertex triangle (its three corner vertices),
  constant on it, at both element orders. On a curved face the two sides' faces are the same polygonal faces, so the
  gap still starts at exactly zero; the normal is the chord's and differs from the surface's by about the angle the
  triangle spans (h/(2R) on a radius R), and the pressure leans by that angle.
- **One load.** The load is applied at once, as in a `structural` study. The engine's active-set iteration (a
  semismooth Newton method, `galerkin.contact3d`) starts with every vertex of the contact area active, since their
  gaps are zero, and stops when the set repeats. It is refused when the set does not settle in 50 iterations or an
  earlier set comes back.
- **Supports on a contact area.** As for a separated pair, a condition cannot be put on a contact area (version 6);
  the covered parts carry no traction but the contact pressure.

The engine is `galerkin.contact3d.solve_frictionless_contact_3d`, reached through simcase's public API like the other
solves. Today it takes first-order tetrahedra only, holds every body by its own prescribed displacements and takes no
thermal strain. Sections 11.6 and 11.7 say what each option asks of it.

### 11.6 Holding the bodies: two options

Without friction, a body resting flat on another slides sideways under the smallest sideways load, and nothing in the
contact stops it turning about the normal. A `structural` study today refuses a group of bonded bodies that its
supports leave free (`CAD_STRUCTURE_ANCHOR`, version 11 section 9). Contact adds a way of being held, and the two options
differ in whether it counts.

**(a) Each group by its own supports.** Every group of bodies joined by bonded contacts must be held against its six
rigid motions by its own supports, as today; contact does not count. A group left free is refused with
`CAD_STRUCTURE_ANCHOR`, `reason` `none` or `rigid`, as today. This is the engine's rule now, so it needs no engine
work. A part pressed onto another is then loaded through a `displacement` support (the top of a punch moved down by
0.1 mm), not a force: a block that lies on a plate under a force is refused.

**(b) Supports and contact together.** A group is held when its supports together with the normals of its contact
pairs hold its six rigid motions. Before the solve, every vertex of the group's contact areas counts as pressing. What
they leave free is refused with `CAD_STRUCTURE_ANCHOR`, `reason` `contact_free`, `params.free` as version 11 section 9
(about the group's centroid): a block on a flat plate with only a downward force leaves `tx`, `ty` and the rotation
about z free and is refused; with two `symmetry` planes it is held. After the solve, the contacts that press must still
hold what the supports leave free. When the load lifts a group off instead, no equilibrium exists and the run is refused
with `CAD_STRUCTURE`, `reason` `contact_lifts`, `params` `{"reason", "bodies", "free"}`. The engine refuses such a group
today, so this option needs engine work: a solve in which the multipliers of the pressing contacts fix the rigid motions
of a group that the supports do not hold. Where every group is held by its own supports, the answer is that of option
(a), bit for bit.

The recommendation is (b): most real parts are held by what they rest on, and (a) makes the user replace a known load
by a guessed displacement. The user is being asked.

### 11.7 Element order: two options

**(1) Order 1 only.** The engine as it is. A `structural` study at `element_order` 2 with a contact pair that it solves
is refused with `CAD_STRUCTURE`, `reason` `contact_order`, `params` `{"reason", "element_order"}`, and Studio's rule
for a new study (version 16 section 29) starts it at order 1 when the model has a contact pair.

**(2) Orders 1 and 2.** At order 2 the displacement is that of the ten-node elements and the pressure stays on the
vertices: `φ_j` are the hat functions of the flat vertex triangles, as at order 1, and the gap takes the quadratic
displacement of both sides at the same points. The normal is that of section 11.5. Where a study's `element_shape`
curves the elements (version 16 section 17), the edge nodes of the two sides still coincide, so the gap starts at zero;
the normal stays the flat triangle's. This needs engine work: the pairing and the weighted gaps on six-node faces.

The recommendation is (2), since order 1 is far too stiff in bending (section 3) and the contacts of real parts bend.
The user is being asked.

### 11.8 The record

The record of a `structural` study, as its study gives it (`cad-structural-v1` to `v3`), with these additions, present
only when the study solves a contact pair:

- `values.contacts` (the structure part's `values`), after `overlaps`: per contact tag `"~a|b"` of each contact pair
  that touches, in the order of `overlaps`:
  - `slave`: the slave body's ID;
  - `force_n`: `[x, y, z]`, the total contact force on the slave body, `−∫ p_h n_s dA`; the master takes its opposite;
  - `normal_force_n`: `∫ p_h dA`, not negative;
  - `area_mm2`: the paired slave area where `p_h > 0`, as the engine measures it (it overestimates the true area by
    about one ring of triangles);
  - `paired_area_mm2`: the contact area at the start;
  - `max_pressure_pa`: the largest `λ_j`. Along the edge of a contact this is the force of a thin strip rather than a
    pressure, and it converges slowly (the engine's page): the force and the area are the measures to trust;
  - `max_gap_mm`: the largest `g_j / ∫ φ_j` after the solve, how far the pair opened;
  - `max_overlap_mm`: as `overlaps` measures it, over the pair's coincident vertices: a check that the contact held
    (zero up to rounding at the vertices; between them it can be slightly negative);
  - `active_vertices` and `vertices`: the counts of pressing and paired slave vertices;
  - `iterations`: the active-set iterations.
- `overlaps` keeps naming separated pairs only; a contact pair is never in it.
- `values.warnings`: `{"code", "message"}`, only when there are any, with the codes of `mechanics.contact3d`:
  `W-CONTACT-COARSE`, `W-CONTACT-PRESSURE`, `W-CONTACT-MISSED` (section 11.9).
- The works: `load_work_j` still equals `stress_work_j`, since `Σ λ_j g_j` is zero by the conditions; that sum is kept
  as `contact_work_j`, the check of complementarity.
- `field.contacts`: per contact tag, `{"nodes", "pressure_pa", "gap_m", "active"}`: the slave vertices of its contact
  area (32-bit integers), their `λ_j` and `g_j / ∫ φ_j` (64-bit floats) and whether each presses (8-bit), packed as the
  record's other fields.
- `surface.contact_pressure`: per surface vertex in Pa (32-bit floats), `λ_j` at a slave vertex and that of its
  coincident slave vertex at a master vertex, so both faces show it; 0 elsewhere. A vertex on the contact areas of two
  pairs takes the larger. With it `contact_pressure_max` (`{"value", "unit": "Pa"}`).
- **Checks before a record is written.** Every `λ_j ≥ 0`; `|Σ λ_j g_j|` and the largest overlap at the vertices are at
  rounding against the load's work and the largest displacement, as the engine checks; each pair's two forces are equal
  and opposite within 10⁻⁹ of the larger; each body balances its loads, reactions and contact forces. A failed check
  refuses the record with `CAD_STRUCTURE`, `reason` `contact`.
- **Summary (version 12 section 8).** After `overlaps_mm/<tag>`: `contacts/<tag>/normal_force_n`, `/area_mm2`,
  `/max_pressure_pa` and `/max_gap_mm`.

### 11.9 Refusals and warnings

| Code | When |
|---|---|
| `CAD_SCHEMA` at `/interfaces/<i>/state` | a value other than `separated` or `contact`; `contact` in version 16 or earlier |
| `CAD_STRUCTURE_ANCHOR` `reason` `none` or `rigid` | option (a): a group its supports leave free |
| `CAD_STRUCTURE_ANCHOR` `reason` `contact_free` | option (b): a group its supports and contacts leave free, with `free` |
| `CAD_STRUCTURE` `reason` `contact_lifts` | option (b): the load lifts a group held only through contact; `params` `{"reason", "bodies", "free"}` |
| `CAD_STRUCTURE` `reason` `contact_settle` | the active set does not settle in 50 iterations, or an earlier set comes back; `params` `{"reason", "iterations"}` |
| `CAD_STRUCTURE` `reason` `contact_missed` | a pair carries no force although the load presses its sides through each other between the vertices (the engine's `MissedContactError`); `params` `{"reason", "pair", "overlap_mm"}` |
| `CAD_STRUCTURE` `reason` `contact_kind` | a `thermo_structural` study with a contact pair it solves (section 11.4) |
| `CAD_STRUCTURE` `reason` `contact_order` | option (1): order 2 with a contact pair |
| `CAD_STRUCTURE` `reason` `contact_memory` | section 11.10; `params` `{"reason", "unknowns", "contact_vertices", "need_mb", "limit_mb"}` |
| `CAD_STRUCTURE` `reason` `contact` | a check of section 11.8 fails |

The order: the checks of a `structural` study (version 11 section 9) up to the supports, then the study kind, the order
and the holding of sections 11.4, 11.6 and 11.7, then the memory, then the solve.

**Warnings.** They are put in `values.warnings`, and Studio shows them with the result. They use the engine's tests, as
`mechanics.contact3d` words them:

- `W-CONTACT-COARSE`: a patch fewer than 3 slave vertices across, fewer than 3 elements from its middle to its edge, or
  less than 1 element below the surface to half the contact's width: the force itself can be off. This is where a
  contact area is small against the element size;
- `W-CONTACT-PRESSURE`: 3 to 6 elements to the edge, fewer than 2 below the surface, or a largest pressure more than 12 %
  above the mean around its vertex: the force is within about 5 %, the largest pressure is not right;
- `W-CONTACT-MISSED`: part of a contact found, or an overlap between the vertices that the load did not make.

A contact area in which every slave vertex presses gives none of these.

### 11.10 Size, memory and time

The engine factors the free stiffness once and adds one dense column and one stiffness solve for each multiplier that
becomes active. A flat contact in which every vertex presses is the costliest: its columns alone take
8 × (free unknowns) × (contact vertices) bytes, 1.6 GB at 100,000 unknowns and 2,000 vertices.

- The limits of elements and unknowns are those of a `structural` study.
- Before the solve the memory is counted from the mesh: the factor as a `structural` study counts it, plus the columns
  for every vertex of the contact areas. A count above the run's memory limit is refused with `contact_memory` and
  nothing is factored. The watchdog stays.
- The figures (bytes per entry, time per column) are measured before the limits are set, as section 6 did for modes.
  None is fixed here.

### 11.11 Candidate cases

References are closed forms or an independent solve. The gates are left open here and are set by the acceptance part
before any code runs; this list says what each case measures.

| Case | What | Measured against |
|---|---|---|
| CT1 | two blocks, one on the other, their contact face coincident, sides held by `symmetry`, the bottom held, a uniform pressure on the top; at orders 1 and 2 (option 2), slave and master swapped | a uniform `σ_zz = −p`: the displacement, every `λ_j = p`, every vertex active, the two choices of slave alike |
| CT2 | CT1 pulled apart by a `displacement` of the top block | a force of exactly 0, no active vertex, `max_gap_mm` the imposed displacement, no stress |
| CT3 | two blocks of different materials in series, ν = 0, as CT1 | the approach `p (H₁/E₁ + H₂/E₂)` |
| CT4 | two equal cantilevers stacked in contact, clamped at one end, a force at the top one's tip | beam theory for two beams that slide: the tip deflection `F L³ / (6 E I)` (four times that of the same beams bonded) and the slip at the free end |
| CT5 | a solid cylinder in a tube, the contact coincident, a pressure on the tube's outside, a quarter with two `symmetry` planes, plane strain by `symmetry` ends | Lamé's compound cylinder: the contact pressure and the radial displacement, on a curved contact at both orders |
| CT6 | an eccentric load on a block resting on a block, so that part of the contact lifts | an independent finite element code on the same mesh: the force, the area, the active vertices and `max_gap_mm` |
| CT7 | a block on a plate under a downward force, with and without two `symmetry` planes | option (a): refused without a support of its own; option (b): `contact_free` with `tx`, `ty` and the rotation about z, and solved with the planes |
| CT8 | option (b): a block held only through contact pulled upward | `contact_lifts` |
| CT9 | heat, electric, Joule and modes runs of a document with a contact pair; a `thermo_structural` study; a sweep of CT1's pressure | the records of the pair `separated`, bit for bit but for the embedded document and the state; `contact_kind`; each point as a single run |
| CT10 | the registered documents without a `contact` entry | their records bit for bit before and after this section |
| CT11 | an assembly of two instances of one part stacked in contact, qualified IDs, one instance turned | as CT1 |
| CT12 | the refusals of sections 11.2 and 11.9 | code, path and `params` |
| CT13 | an imported STEP assembly with a contact pair at the chosen order | an independent finite element code on the same mesh |

### 11.12 Not in this version

Friction; large sliding; faces that do not touch at the start, and so a gap that closes under load; an interference
fit; contact of a body with itself; bolt preload; contact in `modes` (prestress) and in `thermo_structural`; a heat or
current conductance that depends on the pressure; dynamics.

### 11.13 Who changes what

| Part | Changes |
|---|---|
| Readers and editing | the value `contact` in Studio's reader and editor and in the worker's reader, with shared fixtures |
| Engine | the work of options (b) and (2), where chosen |
| Server | the pairing from the mesh's coincident nodes, the solve, the record, the summary, the memory count, the refusals, separated treatment in the other kinds |
| Studio | the state in the interface list, the notes before the run, the contact results (forces, area, pressure on the faces) |
| Acceptance | the cases of section 11.11, with their gates, before the solve lands |

### 11.14 Open questions

**For the user** (they change defaults or what a study answers):

- **U1 Holding** (section 11.6): (a) or (b). Recommended (b).
- **U2 Element order** (section 11.7): (1) or (2). Recommended (2).
- **U3 Contact in `thermo_structural`**: refused in this version (recommended), or solved once the engine takes thermal
  strain in its contact solve. Two plates heating into each other are the obvious use.
- **U4 Heat and current through a contact pair**: none, as separated (recommended), or full, as bonded.
- **U5 Contact in `modes`**: separated (recommended), or held closed and free to slide, which is the right model only
  under a static load that presses it.

**For the coordinator** (they change no answer the user sees):

- **C1** The slave: the first body of the entry (proposed), or a rule from the geometry (the finer side, the smaller
  area).
- **C2** The record: the same result names with the keys of section 11.8 only when a contact pair is solved (proposed:
  such a record embeds a version 17 document, which only version 17 readers read), or new names.
- **C3** The memory count and its figures (section 11.10), to be measured by the server.
- **C4** The mesh key: the same as with the pair separated (proposed).
- **C5** The names of the summary keys and of the record's fields.
- **C6** A surface vertex on two contact areas: the larger pressure (proposed), or one value per pair.
- **C7** The warnings: the codes of `mechanics.contact3d` (proposed), or codes of the CAD records' own.
- **C8** Who does the engine work of options (b) and (2).
