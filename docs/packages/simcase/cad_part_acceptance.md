# CAD part modelling and STEP acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_part_acceptance.md)

[CAD analysis meshes and steady heat acceptance](cad_analysis_acceptance.md) · [CAD document version 6](cad_document_v6.md) · [Stored reference values](../../stored-reference-values.md) · [Validation and benchmarks](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the first part of the fifth stage of
Studio CAD (5a): reading and writing STEP, fillets and chamfers of constant size, offsetting and
deleting faces of any body, planar faces on any plane, and imported and edited bodies through the
stage 4 meshing and steady heat. Shells, sweeps, lofts, patterns and drafts (5b) are out of scope.

The corpus was registered on 2026-12-10 against `main` at `34fa236` (CAD document version 6, stage 4
done) and the version 7 contract draft (`cad_document_v7.md` on the contract branch at `812f1c1`). No
stage 5 code existed. The fixtures are version 7 documents (and the stage 4 fixtures, which the
reader upgrades); a file entry of a fixture names its STEP file by `path` with the file's SHA-256 and
byte count, and the runner puts the file's text into the document. Writing the cases raised
twenty-one questions about the draft (**Q0** to **Q20** below). The contract's amendment
(`459e4fc`, [#681](https://github.com/fieldalgo/openphysics/pull/681)) answers them, and the corpus was
aligned with it the same day in a commit of its own, which also added the cases for what the amendment
added. Expected values are not weakened later.

The corpus is [`tests/simcase/cad_part_cases.json`](../../../tests/simcase/cad_part_cases.json). It
has 64 cases, each **registered** until it is wired to a runner and then **wired** (62 so far; still registered: U7, W3). The runner is
[`test_cad_part_runner.py`](../../../tests/simcase/test_cad_part_runner.py) (pytest, one `test_case[<ID>]` per
case), written by the acceptance track apart from the tracks that implement stage 5a: it drives Studio's
routes, its document code in Node and the worker, and reads expected values only from the corpus, its
oracle and the stored OCCT values. G1, which runs the stage 3 and 4 acceptance again, runs from
[`test_cad_part_regression.py`](../../../tests/simcase/test_cad_part_regression.py) with the same steps, so
that the test shards can place it apart. A case stays registered while a finding about it is open.
[`test_cad_part_corpus.py`](../../../tests/simcase/test_cad_part_corpus.py) (pytest) checks the corpus
itself: every measure expression against the closed forms of
[`cad_part_oracle.py`](../../../tests/simcase/cad_part_oracle.py) (and the hole fillet against direct
quadrature), every heat value against its formula, the STEP files against their recorded SHA-256 and
the hand-made ones against their generator, the identifiers and edge entries against sections 2 and 6
of the contract, the cost bounds, and both pages. It runs no Studio, worker, mesher or solver code.

## Acceptance criteria

1. Geometry: imported, exported, filleted, chamfered and edited bodies have the exact or independently stored volume, face areas, box and counts.
2. Files from other CAD systems and in other units and placements read as they should.
3. Fillets, chamfers and face edits name their edges and faces as section 6 says and refuse what they cannot do by name.
4. Conditions survive edits as version 5 section 7 says: kept on modified faces, never moved onto a new or neighbouring face, unresolved with a reason when their face is deleted.
5. Imported and edited bodies, and planar faces on any plane, mesh and solve steady heat against closed forms with heat balance.
6. Files that cannot be used are refused with CAD_IMPORT and their reason, and the document is unchanged.
7. Cost: the stage 4 open item on tetrahedron counts against a criterion registered before its fix.
8. Compatibility: version 6 documents, saved files and the earlier stages' corpora are unchanged.

## Independent values

- **Closed forms.** Volumes and face areas of boxes with rounded or bevelled edges, a rounded hole
  edge (Pappus), offset caps and a filled hole; plane-wall and cylindrical-wall heat rates. A
  rounded or bevelled edge along the heat flow keeps the field one-dimensional, so P1 carries it
  exactly.
- **Hand-made STEP files** (`tests/simcase/data/cad_step/`, written by
  [`studies/cad_part_step_fixtures.py`](../../../studies/cad_part_step_fixtures.py) from the Part 21
  and AP214 structure): boxes whose measures and placements are exact, in millimetres and inches,
  two solids in one part, an assembly that places one part twice, and the files of the refusals.
  OCCT reads the valid ones with exactly these volumes, areas and boxes (a check outside the
  repository, not stored).
- **STEP files from other CAD systems:** three NIST MBE PMI test parts (FTC-11, CTC-01, CTC-05, the
  AP203 geometry-only files of `NIST-PMI-STEP-Files.zip`, 2024-06-19). NIST's download page says the
  files "can be used without any restrictions" and asks for acknowledgement: *STEP files from the
  NIST MBE PMI Validation and Conformance Testing project, National Institute of Standards and
  Technology.* They are kept unmodified, byte for byte. Their volume, area, box and face count are
  stored from OCCT 8.0.1 (cadquery-ocp 8.0.1.1.0, LGPL-2.1 with the OCCT exception, run in its own
  environment and process; source not read) by
  [`studies/cad_part_reference_values.py`](../../../studies/cad_part_reference_values.py) in
  [`occt/cad_part_nist_step.json`](../../../tests/simcase/reference_values/occt/cad_part_nist_step.json),
  read by [`test_reference_cad_part.py`](../../../tests/simcase/test_reference_cad_part.py). On
  CTC-05, which carries its originating system's validation properties, OCCT and those properties
  differ by 5.6e-7 in volume and 3.4e-8 in area.

## Tolerances

- Planar faces and bodies: relative 1e-9; boxes 1e-9 mm. Curved faces of built bodies: the stage 4
  chord rule.
- Round trip: the original body's own measures (also for curved faces) within 1e-9, because the
  STEP writer prints every real in its shortest round-trip form; face counts exact.
- Contract limits: the files of a document hold at most 10 MiB together (J2).
- Files from other CAD systems: volume and area relative 1e-5, box 1e-3 mm, face and solid counts
  exact.
- Heat: linear fields 1e-8 relative on rates and 1e-6 K; the ring as stage 4 H2 (3e-3); balance
  max(1e-9 x the largest rate, 1e-11 W).
- Cost (K1): at most 1.5 times the independent Gmsh tetrahedron count on N1's ring at h = 1 and
  0.5 mm (6,765 and 46,875), registered before the stage 4 open item is fixed.

## Questions to the contract

- **Q0** Seam pieces of an imported face: a full cylinder written as one STEP face may be cut at its seam by the kernel; section 5 then makes the pieces unresolved, so a read-back hole wall takes no condition and its edge no fillet. Proposed: the pieces the reader makes of one STEP face share its reference. *Answer:* Section 5 (459e4fc): a closed STEP face such as a full cylinder stays one face with a seam edge; a source that a step gives to several faces at once (a STEP face split into bands, a round in pieces) is a group whose reference names all its faces, for conditions, PLC tags and edge lookup.
- **Q1** Files: is a file with ISO 8859-1 bytes refused (encoding) and never converted; are CR LF and a byte order mark kept in text and counted in bytes? *Answer:* Section 3: decoded strictly, a byte order mark and every carriage return kept and counted; a file that does not decode or holds a control character other than CR, LF and TAB is CAD_IMPORT encoding; nothing is converted.
- **Q2** Is a file name of 0 or 256 characters CAD_SCHEMA? *Answer:* Section 3: 1-255 code points, else CAD_SCHEMA.
- **Q3** Which entity number is the item of a FACETED_BREP or SHELL_BASED_SURFACE_MODEL solid? *Answer:* Section 4: the entity number of the representation item (MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS, FACETED_BREP); surface models read as open.
- **Q4** Occurrence by NAUO names: names are often empty or repeated in real files. Entity numbers, or a rule for repeated names? *Answer:* Section 4: occurrence is the path of 0-based child positions in the reader's product tree, from the list of root products; empty for a solid outside any product.
- **Q5** Units: is each solid converted by its own representation context's unit? *Answer:* Section 4: units are read per representation context.
- **Q6** The listed bounding box: the box of the exact solid, to what precision? *Answer:* Section 4: the exact axis-aligned box of the solid's faces, edges and vertices, in mm.
- **Q7** A CLOSED_SHELL that misses a face: open (left_out empty) or invalid? Is it listed with closed false? *Answer:* Section 4: the solid is listed with closed false; importing it is CAD_IMPORT open with faces, file_faces and message.
- **Q8** Repair: what do the default options do, with one input that gives a known repaired entry? *Answer:* Section 4: repair once with gap 0.001 mm, patch_holes off, heal_first on; reading heals tolerances first. The case U7 checks a vertex 0.0005 mm off its edges.
- **Q9** An edge entry's faces out of order: CAD_SCHEMA, or normalized? *Answer:* Section 6: writers order the pair; readers accept either order and keep it; the same reference twice is CAD_SCHEMA.
- **Q10** Two faces that share two edges (a D-shaft's flat and side): several, not supported in 5a? *Answer:* Section 6: faces sharing separate chains (the D-shaft) are CAD_EDGE several, count the chains, not supported in 5a.
- **Q11** How the kernel finds max_mm for too_large, and to what precision. *Answer:* Section 7: max_mm is the largest radius below the one asked, to 3 significant figures, within a fixed number of tries, or null.
- **Q12** A face moved through the body: empty, disconnected or kernel? *Answer:* Section 7: CAD_FACE_EDIT kernel (an offset that leaves no room inside the body).
- **Q13** Is the corner blend of three equal rounds a sphere? *Answer:* Section 7: a rolling ball where three rounds meet; the blend has no source.
- **Q14** offset_faces and delete_faces on built bodies, and offset of a curved face (a hole's radius)? *Answer:* Section 7: offset_faces and delete_faces apply to any body; a curved face moves too (a hole wall offset outward by d makes the radius d smaller).
- **Q15** Is a sampled planar face listed with its deviation_mm, so a case can tell the new path? *Answer:* Section 8: every sampled planar face is listed in curved with its deviation_mm, and --plc lists each sampled face's triangle count.
- **Q16** The tolerance of locked planar triangles on an inclined plane: the planar 1e-9? *Answer:* Section 8: the area and volume checks use the reported deviation as for a curved face; the deviation of an exact plane is rounding only.
- **Q17** Product structure of an export with several bodies: one product or one per body? *Answer:* Section 9: one product holding one MANIFOLD_SOLID_BREP per body.
- **Q18** Where read-back face names (the references written on export) are shown. *Answer:* Section 9: face names are written but not read back through the API; round trips compare measures only.
- **Q19** Export of an inch document in millimetres; does the export carry validation properties? *Answer:* Section 9: millimetres, no time stamp and no validation properties, so a model exports to the same bytes.
- **Q20** Is the mesh key the same across operating systems a checked claim? *Answer:* Section 8: keys are compared within one platform only; the cases compare two replays in one run.

## Cases

| ID | Status | Title | Expected |
|---|---|---|---|
| R1 | wired | A box exported and read back has the same measures | Export the 20 x 10 x 5 mm box to STEP (AP242, one MANIFOLD_SOLID_BREP named body3), list the file and import its one solid into a new document: one closed solid, six faces, 1,000 mm3, the face areas 200, 200, 100, 100, 50, 50 and the box [0, 0, 0, 20, 10, 5] within the round-trip tolerance. (Q18) |
| R2 | wired | A plate with a through hole read back keeps the hole | 40 x 20 x 6 mm with a hole of diameter 8: 4,800 - 96 pi mm3, seven faces, and among them one cylindrical face of 48 pi mm2 (the hole's diameter and depth), within the round-trip tolerance. (Q0) |
| R3 | wired | A revolved ring read back | The stage 4 ring (r 10-15 mm, height 2 mm, a full turn): its volume, its four faces (two cylinders, two annuli) and their areas as the kernel measures the built ring, within the round-trip tolerance. (Q0) |
| R4 | wired | Two bodies export as two solids | The two stacked 20 x 10 x 5 mm boxes: two solids in the file, in body order, 1,000 mm3 each, their boxes [0, 0, 0, 20, 10, 5] and [0, 0, 5, 20, 10, 10]; read back as two bodies. (Q17) |
| R5 | wired | A box with a closed cavity exports its void | The 20 mm cube with a closed 10 mm cubic cavity: one solid with an inner shell, 7,000 mm3 and twelve faces read back. |
| R6 | wired | A spherical shell read back | The stage 4 spherical shell (r 5 and 10 mm): 3,500 pi / 3 mm3 and its two spheres, within the round-trip tolerance of the built body's measures. |
| X1 | wired | An external STEP part: NIST FTC-11 | NIST FTC-11 (AP203, millimetres, 6 faces: planes, cylinders, tori). Listing gives one closed solid, item 189. Importing the closed solid gives a body whose volume, area, box and face count equal the stored OCCT values within the external tolerance (test_reference_cad_part.compare_run). (Q6) |
| X2 | wired | An external STEP part: NIST CTC-01 | NIST CTC-01 (AP203, millimetres, 139 faces: planes, cylinders, cones). Listing gives one closed solid, item 101. Importing the closed solid gives a body whose volume, area, box and face count equal the stored OCCT values within the external tolerance (test_reference_cad_part.compare_run). (Q6) |
| X3 | wired | An external STEP part: NIST CTC-05 | NIST CTC-05 (AP203, inches, 208 faces including B-spline surfaces; it carries its own validation properties). Listing gives two items in reader order: the file's SHELL_BASED_SURFACE_MODEL #6535 (the one-face 'surface data' of its validation properties), which section 4 reads as open (closed false), and the closed MANIFOLD_SOLID_BREP #6534. Importing the closed solid gives a body whose volume, area, box and face count equal the stored OCCT values within the external tolerance (test_reference_cad_part.compare_run). (Q6, Q3) |
| X4 | wired | An external part meshes within the chord bound and conserves heat | FTC-11 at h = 1 mm: \|V_mesh - V_OCCT\| <= 1e-5 V_OCCT + s A_OCCT, s the largest deviation_mm the worker reports and A_OCCT the stored area (the gap between a surface and its inscribed triangles is at most s thick); 350 K on its top planar face and 300 K on its bottom one solve with the heat balance. |
| U1 | wired | An inch file is read in millimetres | A 2 x 1 x 0.5 in box written with the conversion-based unit INCH: 16,387.064 mm3 (1 in3 exactly) and the box [0, 0, 0, 50.8, 25.4, 12.7] mm, in the listing and in the imported body. (Q5) |
| U2 | wired | The document unit does not change an imported body | The millimetre box imported into a document whose unit is inch measures the same 1,000 mm3 and the same faces (the file carries its own unit, section 3). |
| U3 | wired | An assembly places each occurrence | One 20 x 10 x 5 mm box part used twice by an assembly: moved by (30, 0, 0), and turned 90 degrees about z and moved by (0, 50, 10). The listing gives the same solid item twice, in reader order, told apart by occurrence, the child positions from the root product: [0, 0] for the first usage ('left', written first) and [0, 1] for the second, each with its placed box. (Q4) |
| U4 | wired | Importing one occurrence places that body | Importing item 168 with occurrence [0, 1], the second usage: 1,000 mm3 in the box [-10, 50, 10, 0, 70, 15]. (Q4) |
| U5 | wired | One of two solids in a part is chosen by its item | A part holding a 20 x 10 x 5 mm box (item 168) and an 8 mm cube at x = 40 (item 318): the listing names both; importing 318 gives 512 mm3 in [40, 0, 0, 48, 8, 8]. |
| U6 | wired | An imported box keeps the STEP face numbers as references | The millimetre box: six faces referenced body3/import2/face/<n> by the STEP entity numbers of its ADVANCED_FACEs (66, 98, 120, 142, 154, 166), with their areas. |
| F1 | wired | Rounding one box edge removes (1 - pi/4) r^2 L | The edge along z at (20, 10) of the 20 x 10 x 5 mm box, r = 2: 980 + 5 pi mm3; the round body3/fillet4/round/e5 is a quarter cylinder of 5 pi mm2; the two sides lose r L each (40 and 90), the caps (4 - pi) each. Meshed at h = 1 mm within the chord bounds. |
| F2 | wired | Bevelling one box edge removes c^2 L / 2 | The same edge, c = 2: 990 mm3; the bevel body3/chamfer4/bevel/e5 is 2 sqrt(2) x 5 = 10 sqrt(2) mm2; planar, so the planar tolerances. |
| F3 | wired | Rounding the four edges along z in one feature | Four rounds of r = 2 in one fillet: 920 + 20 pi mm3, caps 184 + 4 pi, sides 80, 80, 30, 30, four rounds of 5 pi. The edges end on the caps, so no corner blend. |
| F4 | wired | Rounding the edge of a hole (Pappus) | The edge where the hole of radius R = 4 meets the end cap of the 6 mm plate, r = 1: the removed ring of section (1 - pi/4) r^2 turns about the axis at R + (10 - 3 pi) r / (12 - 3 pi), so V = 4,800 - 96 pi - (29/3) pi + (5/2) pi^2 mm3; the end cap loses pi((R + r)^2 - R^2) = 9 pi; the wall keeps 2 pi R (t - r) = 40 pi; the round is 2 pi r ((R + r) pi/2 - r) = 5 pi^2 - 2 pi mm2. (Q0) |
| F5 | wired | A fillet keeps the conditions of the faces at its edge and gives its round none | 350 K on side right and 300 K on side top; rounding the edge between them keeps both conditions on the same references (the faces are modified, not replaced), adds no condition to the round, and moves nothing: zero misplaced conditions (the stage 2 Z1 guard). The heat run holds every node of each face at its temperature and balances. |
| F6 | wired | A radius that does not fit is refused with the largest that does | r = 11 on the edge between faces 10 and 20 mm wide: CAD_FILLET too_large; params.max_mm is null or a number of at most 3 significant figures within (0, 10] (no round wider than the narrower face); the model is the last valid one. (Q11) |
| F7 | wired | Faces that share no edge are refused | The opposite sides left and right share no edge: CAD_EDGE none at the edge entry. |
| F8 | wired | Faces that share two edges are refused | A cylinder of diameter 10 with a flat at x = 3: the flat meets the cylinder's one remaining side face along two straight edges, so the pair names two edges: CAD_EDGE several, count 2. (Q10) |
| F9 | wired | An edge of another body is refused | A fillet of body3 naming an edge of body7: CAD_EDGE body. |
| F10 | wired | An edge face that does not resolve is refused | A chamfer edge naming a face that does not exist: CAD_REF_UNRESOLVED at that face of the edge entry. |
| E1 | wired | Offsetting the end cap outward adds A delta | The end cap of the 20 x 10 x 5 mm box moved by +1 mm: 1,200 mm3, sides 120, 120, 60, 60, box to z = 6. |
| E2 | wired | Offsetting inward removes A delta | The same cap moved by -1 mm: 800 mm3, sides 80, 80, 40, 40, box to z = 4. |
| E3 | wired | Deleting a hole's wall fills the hole and unresolves its condition | Deleting the wall of the through hole: the plate is whole, 4,800 mm3 (pi r^2 t = 96 pi more), the caps 800 each; the condition on the wall becomes unresolved with reason deleted and moves to no neighbour. |
| E4 | wired | Offsetting a face of an imported body | The imported box's face 166 (z = 5) moved by +1 mm: 1,200 mm3; the four side faces 60, 60, 120, 120 keep their STEP references. |
| E5 | wired | Offsetting a face through the body is refused | The 5 mm box's end cap moved by -5 mm leaves no room inside the body: CAD_FACE_EDIT kernel (with the kernel's message), the model unchanged. (Q12) |
| P1 | wired | A box on an inclined plane meshes and carries the exact linear field | The 20 x 10 x 5 mm box on a workplane turned 30 degrees about x, normal (0, -1/2, sqrt(3)/2): its corners are irrational, so the points of four of its faces are not exactly coplanar in doubles, which version 6 refuses as surface. Version 7 samples the four inclined faces on a lattice, locks them and lists them in the PLC's curved list with deviation_mm at most 1e-9 mm (rounding only), while the two faces at x = 0 and 20 stay one facet each; it meshes with the planar tolerances (1,000 mm3, faces 200, 200, 100, 100, 50, 50, box [0, -5/2, 0, 20, 5 sqrt(3), 5 + 5 sqrt(3)/2]) and P1 carries the linear field exactly: 8 W through each cap (k A dT / L = 10 x 2e-4 x 20 / 0.005). (Q15, Q16) |
| P2 | wired | Convection on an inclined face | 320 K on the start cap and convection h = 500 W/(m2 K) to 300 K on the end cap: Q = (T1 - T_amb) / (L/(kA) + 1/(hA)) = 20 / (2.5 + 10) = 1.6 W, linear in the normal coordinate, so exact. |
| H1 | wired | An imported box with its four edges along z bevelled carries the exact slab field | The imported 20 x 10 x 5 mm box, its four edges along z bevelled with c = 2 in one chamfer (edges named by pairs of STEP faces): 960 mm3, caps 192 mm2. The bevels run along the heat flow, so the field stays linear in z: 7.68 W between 320 K and 300 K (k A dT / L = 10 x 1.92e-4 x 20 / 0.005), exact for P1. |
| H2 | wired | A round-tripped ring takes conditions on its cylindrical walls | The stage 4 ring exported and read back: each cylindrical wall of the read-back body is one face with a reference (a full cylinder written as one STEP face must not become unresolved seam pieces), so 350 K on r = 10 and 300 K on r = 15 can be set; Q = 2 pi k L dT / ln 1.5 = 15.496 W within stage 4's H2 tolerance 3e-3. (Q0) |
| H3 | wired | A round-tripped plate's hole edge can be rounded and its wall heated | The plate with a hole, exported and read back, then its hole's top edge rounded with r = 1 (the edge named by the read-back top face and hole wall): the volume of F4 within the round-trip and kernel measures; 350 K on the hole wall and 300 K on x = 0 solve with the heat balance. The whole stage 5a path in one case: export, import, fillet, mesh, heat. (Q0) |
| H4 | wired | Convergence on a round-tripped ring | The read-back ring at h = 2, 1, 0.5 mm: the RMS error over 50 K decreases and is at most 2e-3 at 0.5 mm, stage 4 N1's bound at that size (the order is judged by N1 itself). (Q0) |
| J1 | wired | A file that is not UTF-8 is refused on adding | A box file whose description holds the byte 0xE9 (ISO 8859-1): CAD_IMPORT encoding; no file is added. (Q1) |
| J2 | wired | Files over 10 MiB together are refused on adding | The files of a document hold at most 10 MiB together. A document already holding the 7,634-byte FTC-11 file and a box file padded with a comment to 10,478,127 bytes: together 10,485,761, CAD_IMPORT size with bytes the total 10,485,761 and limit 10,485,760. A document already holding the 7,634-byte FTC-11 file takes a padded box of 10,485,760 - 7,634 bytes, exactly the limit. |
| J3 | wired | A document whose file text does not match its hash is refused | A wrong SHA-256, and a wrong byte count, of the embedded file: CAD_IMPORT hash at /files/0 on reading, params.field sha256 and bytes. |
| J4 | wired | A file the reader rejects | A file that is not Part 21: CAD_IMPORT read with the reader's message. |
| J5 | wired | A file without a solid | A valid file whose part has only a placement: CAD_IMPORT empty. |
| J6 | wired | An item that names no solid | Importing item 66 of the box file, which is a face: CAD_IMPORT item with item and occurrence. |
| J7 | wired | A solid whose shell misses a face | The box with its top face left out of the CLOSED_SHELL: listed with closed false; importing it is CAD_IMPORT open, faces 5 read of the 5 in the file (with the reader's message). (Q7) |
| K1 | wired | Tetrahedra on N1's ring stay near the independent count | N1's ring meshed at h = 1 and 0.5 mm: at most 1.5 times the independent Gmsh count at the same size (6,765 and 46,875; on main 34fa236 the product gives 20,906 and 80,217), and N1 itself still passes. The time of each mesh is recorded, and, as numbers to read and not bounds, each sampled face's triangle count against area / (0.433 h^2) and the share of tetrahedra within 1 mm of the walls (on main 34fa236: 6.5 and 4.95 times on the walls, 80 % within 1 mm at h = 1, as the mesh track measured; the cause, walls sampled finer than the size, is what the lattice of section 8 changes). |
| V1 | wired | A version 6 document reads as the current version unchanged | The stage 4 plate with a hole saved as version 6 (here version 5, upgraded through 6): read as version 8 through version 7: files [] inserted after next_id, the version 8, nothing else changed; on the same worker it replays with the same measures and the same mesh key at h = 2 mm as the original read without upgrading (the lattice changes keys against version 6 builds, which this case does not compare). |
| V2 | wired | Embedded file text is saved byte for byte | A document holding the NIST FTC-11 file, whose lines end in CR LF: saved and read again, its text has the same SHA-256 and byte count (7,634) as the file. (Q1) |
| G1 | wired | Stage 3 and 4 acceptance and the version 4 plate stay green | The 44 stage 4 cases (among them H1, the version 4 plate), the 100 stage 3 cases and their runners pass unchanged on the version 7 path, and since stage 5b on the version 8 path. |
| U7 | registered | A box whose vertex lies just off its edges reads as a valid solid | The box file with its vertex at (20, 10, 5) written 0.0005 mm off its three edges, inside the 0.001 mm gap of the worker's repair: listed as one closed solid, item 164; the import is accepted (healed on reading or repaired; the reply's repaired list is printed), one closed solid of six faces whose volume is within the area times the gap (700 x 0.001 = 0.7 mm3) of 1,000 mm3 and whose box is within 0.001 mm of [0, 0, 0, 20, 10, 5]. (Q8) |
| U8 | wired | A box whose vertex lies 0.00005 mm off its edges is repaired | The same box as U7 with the vertex at (20, 10, 5) written 0.00005 mm off its three edges, a tenth of U7's offset: the import is accepted, and the reply's repaired list moves at least one vertex (section 4); one closed solid of six faces whose volume is within the area times the offset (700 x 0.00005 = 0.035 mm3) of 1,000 mm3 and whose box is within the offset (and the 1e-9 mm rounding of a box) of [0, 0, 0, 20, 10, 5]. Added beside U7, which stays registered with its open finding (the pinned kernel leaves U7's 0.0005 mm offset invalid after repair, inside the contract's 0.001 mm gap); U8 does not replace it. (Q8) |
| W1 | wired | One STEP face in two bands is one group with one reference | A cylinder r = 5 mm, z 0-10, with a ring groove r 3-5, z 4-6, written with its outer wall as one ADVANCED_FACE (#102) on the cylinder with four circular bounds: the reader splits it into two bands, one group (section 5). The body: 218 pi mm3, seven faces; body3/import2/face/102 names both bands, 40 pi mm2 each, and the other five faces keep their own references (25 pi, 25 pi, 16 pi, 16 pi, 12 pi). (Q0) |
| W2 | wired | A condition on a group holds on all its faces | 350 K on the group body3/import2/face/102 and 300 K on the groove's core: every node of both bands is at 350 K (the PLC tags both with the group's reference), and the run balances. (Q0) |
| W3 | registered | A group keeps its reference through an offset of a neighbour | The top disc (#84) moved up by 1 mm: 243 pi mm3; the upper band grows to 50 pi, the lower stays 40 pi, and both are still body3/import2/face/102 (each band kept one to one). (Q0) |
| W4 | wired | An edge named by a group and a face rounds one chain, and the group keeps its reference | The edge between the group face/102 and the top disc face/84 is one chain, the circle at z = 10. Rounded with r = 0.5: the removed ring by Pappus, V = 218 pi - (55/24) pi + (9/16) pi^2 mm3; the top disc pi 4.5^2 = (81/4) pi; the upper band 35 pi, the lower 40 pi, still the group face/102; the round 2 pi r ((R - r) pi/2 + r) = (9/4) pi^2 + pi/2 mm2. (Q0) |
| J8 | wired | A file with a control character is refused on adding | Valid UTF-8 holding U+0001 in its description: CAD_IMPORT encoding (only CR, LF and TAB are allowed among control characters); nothing is converted. (Q1) |
| J9 | wired | A file name of 0 or 256 code points is refused | A file entry's name of 0 or 256 code points is CAD_SCHEMA; 255 reads. (Q2) |
| F11 | wired | An edge entry naming one face twice is refused | The same reference twice: CAD_SCHEMA at the entry's faces. The two faces in the other order are accepted and kept as written (readers take either order), and give F1's body. (Q9) |
| F12 | wired | Rounding all twelve edges blends the corners with rolling balls | All twelve edges of the 20 x 10 x 5 mm box rounded with r = 1 in one fillet: the core 18 x 8 x 3 grown by 1 mm, V = 876 + (91/3) pi mm3; caps 144, sides 54 and 24; each round a quarter cylinder over its edge less 2 r (9 pi, 4 pi, 3/2 pi); the eight corners are rolling-ball sphere octants, 4 pi mm2 together, with no source and so no reference. The corner octants are doubly curved: their chord bound leaves a margin of about 1.5, not 3 (tolerances.chord); measured 0.91 of it at h = 1 mm. (Q13) |
| F13 | wired | Sizes out of range are refused | An offset of 0, a radius of 0.0005 mm and a distance of 1,001 mm (outside 1e-3 to 1e3 mm): CAD_RANGE. |
| E6 | wired | Offsetting a hole wall outward makes the hole smaller | The wall of the hole of radius 4 moved by +1 mm along its outward normal (into the hole): radius 3, V = 4,800 - 54 pi mm3, caps 800 - 9 pi, wall 36 pi, the wall keeping its reference. (Q14) |
| V3 | wired | Adding the same file twice keeps one entry | Adding a file whose SHA-256 equals an existing entry's reuses that entry: still one file. |
| V4 | wired | A heat result of an imported model recomputes without the STEP file | H1's run saves a cad-steady-heat-v3 record whose embedded current-version document (version 7 in stage 5a, 8 since 5b) holds the file's text (same SHA-256), and recomputing from the record alone gives the same values. |
| J10 | wired | A model without bodies is not exported | A version 7 document with no commands: --step-export refuses with CAD_EXPORT empty, and the document is unchanged. |
| K2 | wired | No mesh of the stage 4 and 5 cases collapses below a fixed sliver ratio | Every meshed run of the stage 4 and stage 5 corpora keeps its smallest V / h_loc^3 at or above 1e-6. A regression guard, not an accuracy criterion (the cases' own rates, temperatures and orders judge accuracy): registered on 2026-12-10 after the worker track's lattice build gave 5.4e-5 (plate_hole, h = 2 mm), 1.9e-5 (sector_on_cap, h = 2) and 7.0e-6 (cylinder on a plate, h = 1), where version 6 gave 9.7e-4, 5.9e-4 and 9.9e-5; so the bound, about a seventh of the worst value seen, was chosen knowing them, and it catches a further collapse toward the 1e-12 refusal. For scale, an independent Gmsh mesh (default 3D Delaunay with its optimisation, -clmax h) of the plate with a hole at h = 2 and 1 mm, the ring at 1 and 0.5 mm and a cylinder on a plate at 1 mm has its smallest ratio between 0.050 and 0.070. |
