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
twenty-one questions about the draft (**Q0** to **Q20** below); a case that depends on an open
question says so, and its expectation is registered or completed when the contract answers it, in a
commit of its own. Expected values are not weakened later.

The corpus is [`tests/simcase/cad_part_cases.json`](../../../tests/simcase/cad_part_cases.json). It
has 48 cases, all **registered** until a stage 5 track wires them to a runner.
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
- Files from other CAD systems: volume and area relative 1e-5, box 1e-3 mm, face and solid counts
  exact.
- Heat: linear fields 1e-8 relative on rates and 1e-6 K; the ring as stage 4 H2 (3e-3); balance
  max(1e-9 x the largest rate, 1e-11 W).
- Cost (K1): at most 1.5 times the independent Gmsh tetrahedron count on N1's ring at h = 1 and
  0.5 mm (6,765 and 46,875), registered before the stage 4 open item is fixed.

## Questions to the contract

- **Q0** Seam pieces of an imported face: a full cylinder written as one STEP face may be cut at its seam by the kernel; section 5 then makes the pieces unresolved, so a read-back hole wall takes no condition and its edge no fillet. Proposed: the pieces the reader makes of one STEP face share its reference. *Answer:* open.
- **Q1** Files: is a file with ISO 8859-1 bytes refused (encoding) and never converted; are CR LF and a byte order mark kept in text and counted in bytes? *Answer:* open.
- **Q2** Is a file name of 0 or 256 characters CAD_SCHEMA? *Answer:* open.
- **Q3** Which entity number is the item of a FACETED_BREP or SHELL_BASED_SURFACE_MODEL solid? *Answer:* open.
- **Q4** Occurrence by NAUO names: names are often empty or repeated in real files. Entity numbers, or a rule for repeated names? *Answer:* open.
- **Q5** Units: is each solid converted by its own representation context's unit? *Answer:* open.
- **Q6** The listed bounding box: the box of the exact solid, to what precision? *Answer:* open.
- **Q7** A CLOSED_SHELL that misses a face: open (left_out empty) or invalid? Is it listed with closed false? *Answer:* open.
- **Q8** Repair: what do the default options do, with one input that gives a known repaired entry? *Answer:* open.
- **Q9** An edge entry's faces out of order: CAD_SCHEMA, or normalized? *Answer:* open.
- **Q10** Two faces that share two edges (a D-shaft's flat and side): several, not supported in 5a? *Answer:* open.
- **Q11** How the kernel finds max_mm for too_large, and to what precision. *Answer:* open.
- **Q12** A face moved through the body: empty, disconnected or kernel? *Answer:* open.
- **Q13** Is the corner blend of three equal rounds a sphere? *Answer:* open.
- **Q14** offset_faces and delete_faces on built bodies, and offset of a curved face (a hole's radius)? *Answer:* open.
- **Q15** Is a sampled planar face listed with its deviation_mm, so a case can tell the new path? *Answer:* open.
- **Q16** The tolerance of locked planar triangles on an inclined plane: the planar 1e-9? *Answer:* open.
- **Q17** Product structure of an export with several bodies: one product or one per body? *Answer:* open.
- **Q18** Where read-back face names (the references written on export) are shown. *Answer:* open.
- **Q19** Export of an inch document in millimetres; does the export carry validation properties? *Answer:* open.
- **Q20** Is the mesh key the same across operating systems a checked claim? *Answer:* open.

## Cases

| ID | Status | Title | Expected |
|---|---|---|---|
| R1 | registered | A box exported and read back has the same measures | Export the 20 x 10 x 5 mm box to STEP (AP242, one MANIFOLD_SOLID_BREP named body3), list the file and import its one solid into a new document: one closed solid, six faces, 1,000 mm3, the face areas 200, 200, 100, 100, 50, 50 and the box [0, 0, 0, 20, 10, 5] within the round-trip tolerance. (Q18) |
| R2 | registered | A plate with a through hole read back keeps the hole | 40 x 20 x 6 mm with a hole of diameter 8: 4,800 - 96 pi mm3, seven faces, and among them one cylindrical face of 48 pi mm2 (the hole's diameter and depth), within the round-trip tolerance. (Q0) |
| R3 | registered | A revolved ring read back | The stage 4 ring (r 10-15 mm, height 2 mm, a full turn): its volume, its four faces (two cylinders, two annuli) and their areas as the kernel measures the built ring, within the round-trip tolerance. (Q0) |
| R4 | registered | Two bodies export as two solids | The two stacked 20 x 10 x 5 mm boxes: two solids in the file, in body order, 1,000 mm3 each, their boxes [0, 0, 0, 20, 10, 5] and [0, 0, 5, 20, 10, 10]; read back as two bodies. (Q17) |
| R5 | registered | A box with a closed cavity exports its void | The 20 mm cube with a closed 10 mm cubic cavity: one solid with an inner shell, 7,000 mm3 and twelve faces read back. |
| R6 | registered | A spherical shell read back | The stage 4 spherical shell (r 5 and 10 mm): 3,500 pi / 3 mm3 and its two spheres, within the round-trip tolerance of the built body's measures. |
| X1 | registered | An external STEP part: NIST FTC-11 | NIST FTC-11 (AP203, millimetres, 6 faces: planes, cylinders, tori). Listing gives one closed solid; importing it gives a body whose volume, area, box and face count equal the stored OCCT values within the external tolerance (test_reference_cad_part.compare_run). (Q6) |
| X2 | registered | An external STEP part: NIST CTC-01 | NIST CTC-01 (AP203, millimetres, 139 faces: planes, cylinders, cones). Listing gives one closed solid; importing it gives a body whose volume, area, box and face count equal the stored OCCT values within the external tolerance (test_reference_cad_part.compare_run). (Q6) |
| X3 | registered | An external STEP part: NIST CTC-05 | NIST CTC-05 (AP203, inches, 208 faces including B-spline surfaces; it carries its own validation properties). Listing gives one closed solid; importing it gives a body whose volume, area, box and face count equal the stored OCCT values within the external tolerance (test_reference_cad_part.compare_run). (Q6) |
| X4 | registered | An external part meshes within the chord bound and conserves heat | FTC-11 at h = 1 mm: \|V_mesh - V_OCCT\| <= 1e-5 V_OCCT + s A_OCCT, s the largest deviation_mm the worker reports and A_OCCT the stored area (the gap between a surface and its inscribed triangles is at most s thick); 350 K on its top planar face and 300 K on its bottom one solve with the heat balance. |
| U1 | registered | An inch file is read in millimetres | A 2 x 1 x 0.5 in box written with the conversion-based unit INCH: 16,387.064 mm3 (1 in3 exactly) and the box [0, 0, 0, 50.8, 25.4, 12.7] mm, in the listing and in the imported body. (Q5) |
| U2 | registered | The document unit does not change an imported body | The millimetre box imported into a document whose unit is inch measures the same 1,000 mm3 and the same faces (the file carries its own unit, section 3). |
| U3 | registered | An assembly places each occurrence | One 20 x 10 x 5 mm box part used twice by an assembly: moved by (30, 0, 0), and turned 90 degrees about z and moved by (0, 50, 10). The listing gives the same solid item twice, told apart by occurrence, each with its placed box. (Q4) |
| U4 | registered | Importing one occurrence places that body | Importing item 168 with occurrence ['right']: 1,000 mm3 in the box [-10, 50, 10, 0, 70, 15]. (Q4) |
| U5 | registered | One of two solids in a part is chosen by its item | A part holding a 20 x 10 x 5 mm box (item 168) and an 8 mm cube at x = 40 (item 318): the listing names both; importing 318 gives 512 mm3 in [40, 0, 0, 48, 8, 8]. |
| U6 | registered | An imported box keeps the STEP face numbers as references | The millimetre box: six faces referenced body3/import2/face/<n> by the STEP entity numbers of its ADVANCED_FACEs (66, 98, 120, 142, 154, 166), with their areas. |
| F1 | registered | Rounding one box edge removes (1 - pi/4) r^2 L | The edge along z at (20, 10) of the 20 x 10 x 5 mm box, r = 2: 980 + 5 pi mm3; the round body3/fillet4/round/e5 is a quarter cylinder of 5 pi mm2; the two sides lose r L each (40 and 90), the caps (4 - pi) each. Meshed at h = 1 mm within the chord bounds. |
| F2 | registered | Bevelling one box edge removes c^2 L / 2 | The same edge, c = 2: 990 mm3; the bevel body3/chamfer4/bevel/e5 is 2 sqrt(2) x 5 = 10 sqrt(2) mm2; planar, so the planar tolerances. |
| F3 | registered | Rounding the four edges along z in one feature | Four rounds of r = 2 in one fillet: 920 + 20 pi mm3, caps 184 + 4 pi, sides 80, 80, 30, 30, four rounds of 5 pi. The edges end on the caps, so no corner blend. |
| F4 | registered | Rounding the edge of a hole (Pappus) | The edge where the hole of radius R = 4 meets the end cap of the 6 mm plate, r = 1: the removed ring of section (1 - pi/4) r^2 turns about the axis at R + (10 - 3 pi) r / (12 - 3 pi), so V = 4,800 - 96 pi - (29/3) pi + (5/2) pi^2 mm3; the end cap loses pi((R + r)^2 - R^2) = 9 pi; the wall keeps 2 pi R (t - r) = 40 pi; the round is 2 pi r ((R + r) pi/2 - r) = 5 pi^2 - 2 pi mm2. (Q0) |
| F5 | registered | A fillet keeps the conditions of the faces at its edge and gives its round none | 350 K on side right and 300 K on side top; rounding the edge between them keeps both conditions on the same references (the faces are modified, not replaced), adds no condition to the round, and moves nothing: zero misplaced conditions (the stage 2 Z1 guard). The heat run holds every node of each face at its temperature and balances. |
| F6 | registered | A radius that does not fit is refused with the largest that does | r = 11 on the edge between faces 10 and 20 mm wide: CAD_FILLET too_large; params.max_mm is null or within (0, 10] (no round wider than the narrower face); the model is the last valid one. (Q11) |
| F7 | registered | Faces that share no edge are refused | The opposite sides left and right share no edge: CAD_EDGE none at the edge entry. |
| F8 | registered | Faces that share two edges are refused | A cylinder of diameter 10 with a flat at x = 3: the flat meets the cylinder's one remaining side face along two straight edges, so the pair names two edges: CAD_EDGE several, count 2. (Q10) |
| F9 | registered | An edge of another body is refused | A fillet of body3 naming an edge of body7: CAD_EDGE body. |
| F10 | registered | An edge face that does not resolve is refused | A chamfer edge naming a face that does not exist: CAD_REF_UNRESOLVED at that face of the edge entry. |
| E1 | registered | Offsetting the end cap outward adds A delta | The end cap of the 20 x 10 x 5 mm box moved by +1 mm: 1,200 mm3, sides 120, 120, 60, 60, box to z = 6. |
| E2 | registered | Offsetting inward removes A delta | The same cap moved by -1 mm: 800 mm3, sides 80, 80, 40, 40, box to z = 4. |
| E3 | registered | Deleting a hole's wall fills the hole and unresolves its condition | Deleting the wall of the through hole: the plate is whole, 4,800 mm3 (pi r^2 t = 96 pi more), the caps 800 each; the condition on the wall becomes unresolved with reason deleted and moves to no neighbour. |
| E4 | registered | Offsetting a face of an imported body | The imported box's face 166 (z = 5) moved by +1 mm: 1,200 mm3; the four side faces 60, 60, 120, 120 keep their STEP references. |
| E5 | registered | Offsetting a face through the body is refused | The 5 mm box's end cap moved by -5 mm leaves no solid: CAD_FACE_EDIT, the model unchanged. Its reason is registered when the contract names one (question Q12). (Q12) |
| P1 | registered | A box on an inclined plane meshes and carries the exact linear field | The 20 x 10 x 5 mm box on a workplane with normal (0, -0.6, 0.8): its corners are not exactly coplanar in doubles, which version 6 refuses as surface. Version 7 meshes it with the planar tolerances (1,000 mm3, faces 200, 200, 100, 100, 50, 50, box [0, -3, 0, 20, 8, 10]) and P1 carries the linear field exactly: 8 W through each cap (k A dT / L = 10 x 2e-4 x 20 / 0.005). (Q15, Q16) |
| P2 | registered | Convection on an inclined face | 320 K on the start cap and convection h = 500 W/(m2 K) to 300 K on the end cap: Q = (T1 - T_amb) / (L/(kA) + 1/(hA)) = 20 / (2.5 + 10) = 1.6 W, linear in the normal coordinate, so exact. |
| H1 | registered | An imported box with its four edges along z bevelled carries the exact slab field | The imported 20 x 10 x 5 mm box, its four edges along z bevelled with c = 2 in one chamfer (edges named by pairs of STEP faces): 960 mm3, caps 192 mm2. The bevels run along the heat flow, so the field stays linear in z: 7.68 W between 320 K and 300 K (k A dT / L = 10 x 1.92e-4 x 20 / 0.005), exact for P1. |
| H2 | registered | A round-tripped ring takes conditions on its cylindrical walls | The stage 4 ring exported and read back: each cylindrical wall of the read-back body is one face with a reference (a full cylinder written as one STEP face must not become unresolved seam pieces), so 350 K on r = 10 and 300 K on r = 15 can be set; Q = 2 pi k L dT / ln 1.5 = 15.496 W within stage 4's H2 tolerance 3e-3. (Q0) |
| H3 | registered | A round-tripped plate's hole edge can be rounded and its wall heated | The plate with a hole, exported and read back, then its hole's top edge rounded with r = 1 (the edge named by the read-back top face and hole wall): the volume of F4 within the round-trip and kernel measures; 350 K on the hole wall and 300 K on x = 0 solve with the heat balance. The whole stage 5a path in one case: export, import, fillet, mesh, heat. (Q0) |
| H4 | registered | Convergence on a round-tripped ring | The read-back ring at h = 2, 1, 0.5 mm: the RMS error over 50 K decreases and is at most 2e-3 at 0.5 mm, stage 4 N1's bound at that size (the order is judged by N1 itself). (Q0) |
| J1 | registered | A file that is not UTF-8 is refused on adding | A box file whose description holds the byte 0xE9 (ISO 8859-1): CAD_IMPORT encoding; no file is added. (Q1) |
| J2 | registered | A file over 20 MiB is refused on adding | The box file padded with a comment to 20,971,521 bytes, one over the limit: CAD_IMPORT size with bytes and limit. |
| J3 | registered | A document whose file text does not match its hash is refused | A wrong SHA-256, and a wrong byte count, of the embedded file: CAD_IMPORT hash at /files/0 on reading. |
| J4 | registered | A file the reader rejects | A file that is not Part 21: CAD_IMPORT read with the reader's message. |
| J5 | registered | A file without a solid | A valid file whose part has only a placement: CAD_IMPORT empty. |
| J6 | registered | An item that names no solid | Importing item 66 of the box file, which is a face: CAD_IMPORT item with item and occurrence. |
| J7 | registered | A solid whose shell misses a face | The box with its top face left out of the CLOSED_SHELL: not importable as a solid. Which of CAD_IMPORT open (left_out) or invalid it is, and whether the listing shows it with closed false, is registered when the contract answers question Q7. (Q7) |
| K1 | registered | Tetrahedra on N1's ring stay near the independent count | N1's ring meshed at h = 1 and 0.5 mm: at most 1.5 times the independent Gmsh count at the same size (6,765 and 46,875; on main 34fa236 the product gives 20,906 and 80,217), and N1 itself still passes. The time of each mesh is recorded. |
| V1 | registered | A version 6 document reads as version 7 unchanged | The stage 4 plate with a hole saved as version 6 (here version 5, upgraded through 6): version 7 with files [] inserted after next_id, nothing else changed; it replays with the same measures and the same mesh key at h = 2 mm. |
| V2 | registered | Embedded file text is saved byte for byte | A document holding the NIST FTC-11 file, whose lines end in CR LF: saved and read again, its text has the same SHA-256 and byte count (7,634) as the file. (Q1) |
| G1 | registered | Stage 3 and 4 acceptance and the version 4 plate stay green | The 44 stage 4 cases (among them H1, the version 4 plate), the 100 stage 3 cases and their runners pass unchanged on the version 7 path. |
