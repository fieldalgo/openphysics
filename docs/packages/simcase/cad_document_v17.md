# CAD document version 17: natural frequencies

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v17.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 16](cad_document_v16.md) · [Version 12](cad_document_v12.md) · [Version 11](cad_document_v11.md) · [Support](cad_support.md)

**Status: contract, implemented.** Studio and the CAD worker read and check version 17 and upgrade earlier versions to
it. This page says what version 17 adds: a study of the natural frequencies and mode shapes of a CAD part or assembly.
All 12 cases of section 8 are wired and run ([acceptance](cad_modes_acceptance.md)). A later change that corrects this
page updates it, its Korean page and the tests together.

**Why a new version.** The study kind `modes` is unknown to a version 16 reader (`CAD_SCHEMA`). A version 17 file is
refused by version 16 readers with `CAD_VERSION_NEWER`.

## 1. Document

The document shape of version 16 with `version` 17. A study may be of the kind `modes` (section 2). Nothing else
changes. Readers accept versions 1 to 17; a version 16 file is checked against the version 16 grammar first, and then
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
