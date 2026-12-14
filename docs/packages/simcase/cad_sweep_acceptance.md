# CAD parameter sweeps, comparison and export acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_sweep_acceptance.md)

[CAD linear structures and thermal stress acceptance](cad_structure_acceptance.md) · [CAD transient heat and Joule heating acceptance](cad_physics_acceptance.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the third part of Studio CAD's sixth stage
(6c): sweeping a study over one parameter of the model, comparing runs, exporting meshes and results,
size limits and measured cost, reruns, and the notices of the worker, as the draft of contract version 12
(`claude/cad6c-contract` at `a9b6071d3`) states.

The corpus was registered on 2026-12-14, before any stage 6c code. Expected values are not weakened later.
It is [`tests/simcase/cad_sweep_cases.json`](../../../tests/simcase/cad_sweep_cases.json) with 17 cases. A case
stays **registered** until a runner runs it through Studio's runs and it passes; it is then **wired** (0
wired, 17 registered). [`test_cad_sweep_corpus.py`](../../../tests/simcase/test_cad_sweep_corpus.py)
recomputes its values from their closed forms. The VTU export (EX3), the reproduction bundle (EX5), the sweep
reader's refusals (SW6) and the memory estimate (LM1, LM4) are registered once the contract fixes their array
names, encodings, hashes, refusal codes and memory model.

## Independent values

- **Closed forms where P1 is exact.** A bar's resistance and extension swept over its length, the heat
  through a slab swept over its thickness, and scaling with a material property, a condition value and a
  held temperature (a linear problem scales exactly).
- **Ordinary runs.** A sweep point must be an ordinary run of the point's document: its summary, or its
  refusal, is compared bit for bit with one, so a sweep adds nothing of its own to a point.
- **Independent readers.** [`cad_export_readers.py`](../../../tests/simcase/cad_export_readers.py) reads MSH
  4.1 ASCII, VTU, PVD and CSV from the formats' own specifications with the standard library and numpy,
  importing none of the writers it checks; [`test_cad_export_readers.py`](../../../tests/simcase/test_cad_export_readers.py)
  checks it on files written by hand, in every inline VTU encoding.
- **Comparisons the contract refuses**, including two given to the comparison function directly: a record
  against a copy with a node removed (the same mesh key, another mesh, as a different processor can give)
  and a copy without maps.
- **One environment for reruns.** The mesh's dependence on the processor (stage 6b TE4) is an open item, so
  reruns are registered in one environment.

**Criteria.**

1. A sweep point's results meet the closed form of its own model, exactly where P1 holds the solution.
2. A sweep point is an ordinary run: its summary equals, bit for bit, the summary of an ordinary run of the point's document.
3. A sweep over a material or a condition keeps the geometry: one mesh key, one mesh.
4. A refused point does not stop a sweep; it is recorded with the refusal an ordinary run of its document gives.
5. Limits are known before meshing and every record carries its measured cost outside what it means.
6. Two records compare by summary, and by field only on the same mesh; other comparisons are refused with the contract's codes.
7. Exports read back by independent readers to the record's numbers, bit for bit.
8. A rerun in the same environment gives the same record.
9. The distributed worker lists the notices of what it links.

## Cases

| ID | Status | Title | Expected |
|---|---|---|---|
| SW1 | registered | A bar's resistance swept over its length: R = L / (sigma A) at every point | The plate (k 10 W/(m K), sigma 1e5 S/m) as a conductor along x between 0.1 V on side/left and 0 V on side/right, an electric study swept over the sketch dimension width (the bar's length L) at 10, 20 and 40 mm, h = 2 mm. The potential is linear, exact in P1, so at every point resistance_ohm = L / (sigma A) = 2, 4 and 8 milliohm (A = 50 mm2), the current into side/left V / R = 50, 25 and 12.5 A and out of side/right the same, and power_w V^2 / R = 5, 2.5 and 1.25 W, each within 1e-9 relative; every point done; the three mesh keys differ; and each point's summary equals, bit for bit, the summary of an ordinary run of that point's document (cadSweepPoint). |
| SW2 | registered | Heat through a slab swept over its thickness: k A dT / t, the steady heat run swept | The plate held at 400 K on start (z = 0) and 300 K on end, every other face insulated: the steady heat run (the sweep without a study) swept over the extrusion's depth t = 2, 5 and 10 mm at h = 2 mm. The temperature is linear in z, exact in P1, so the heat rate out of the solid (conditions_w, version 6) is -k A dT / t = -100, -40 and -20 W on start and +100, 40, 20 W on end (A = 200 mm2), within 1e-9 relative, and balance_w within 1e-9 of the rate; the mesh keys differ; each summary equals an ordinary run's bit for bit. |
| SW3 | registered | A bar's extension swept over its length: delta = F L / (E A) | Stage 6b's EL1 (the plate, E 2e11 Pa, nu 0.3, held normal on x = 0, y = 0, z = 0, 10 kN along x on side/right) as a structural study swept over width L = 10, 20, 40 mm at h = 2 mm. Exact in P1: the largest nodal displacement is the far corner's, |(F/(EA)) (L, -nu W, -nu H)| with W = 10 and H = 5 mm (0.010548, 0.020279 and 0.040140 mm), load_work_j = F delta = F^2 L / (E A) (0.1, 0.2, 0.4 J), von Mises F / A = 200 MPa, each within 1e-9 relative; the reaction of side/left -10 kN and the load of side/right 10 kN in x within 1e-9 of 10 kN; each summary equals an ordinary run's bit for bit. |
| SW4 | registered | A material sweep keeps the mesh: delta proportional to 1 / E, one mesh key | SW3's bar at L = 20 mm swept over the material's young_modulus 5e10, 1e11 and 2e11 Pa: the geometry does not change, so every point has the same mesh key (contract version 12 section 8) and the same mesh (node and tetrahedron counts equal); the extension scales as 1 / E exactly: load_work_j 0.8, 0.4 and 0.2 J and the corner displacement 0.081117, 0.040559 and 0.020279 mm within 1e-9 relative; summaries equal ordinary runs'. |
| SW8 | registered | A condition sweep: current proportional to the applied potential, one mesh key | SW1's bar at L = 20 mm swept over the volts of the side/left potential condition, 0.05, 0.1 and 0.2 V: one mesh key; resistance_ohm 4 milliohm at every point, the current 12.5, 25 and 50 A and the power 0.625, 2.5 and 10 W, within 1e-9 relative; summaries equal ordinary runs'. |
| SW7 | registered | A transient study swept over a held temperature scales exactly with it | TH1d's slab (the plate from 300 K, start held from t0, every other face insulated) as a transient study to 0.5 s in 20 steps, swept over the start face's held kelvin 350, 400 and 500 K at h = 2 mm. The problem is linear in T1 - T0, so the last interval's heat rate through start (the transient summary's conditions_w) at each point equals (T1 - 300) / 50 times the first point's within 1e-9 relative; one mesh key; every point done; summaries equal ordinary runs' bit for bit (a sweep point is an ordinary transient run). |
| SW5 | registered | A sweep with refused points goes on: each refusal recorded as an ordinary run gives it | The 40 x 20 x 6 mm plate with a through hole of diameter 8 mm, held at 400 K on side/left and 300 K on side/right: the steady heat run swept over the hole centre's x coordinate (sketch5's p6-x) at 2, 20, 30 and 60 mm, h = 2 mm. At x = 2 mm the hole cuts side/left in two, so the condition's face does not resolve to one face; at 60 mm the hole misses the plate. On the route of claude/cad6b-batch b96a8a37d an ordinary run of these documents is refused with CAD_REF_UNRESOLVED (no path or params) and CAD_HOLE at /commands/3 with {reason: apart}. The sweep records both points as refused with the code, path and params an ordinary run of the point's document gives, and still runs the points after the first refusal: 20 and 30 mm done, each summary equal to an ordinary run's bit for bit, its balance_w within 1e-9 of its conditions' rate and the two conditions' rates opposite within 1e-9. |
| LM2 | registered | A sweep point over the element limit is refused alone | SW2's slab (5 mm) swept over width 20 and 4000 mm at h = 0.5 mm: the first point meshes (about 43,000 tetrahedra on the stage 6b route), the second is estimated at about 200 times that, beyond the element limit, so it is refused before meshing with CAD_MESH_LIMIT and params whose estimate exceeds the limit, the same refusal an ordinary run of its document gives; the first point is done and equals an ordinary run. |
| CP1 | registered | A model compared with itself: every difference is exactly 0 | SW3's bar at L = 20 mm run twice with the same document and settings, then compareCadRecords(a, b, fields: true): every summary entry has both values and difference exactly 0.0, and every field array difference (displacement per node, von Mises and principal stresses per tetrahedron) is exactly 0.0 everywhere. |
| CP2 | registered | Two runs that differ only in stiffness compare by the closed form, on one mesh | SW3's bar at L = 20 mm run with E 2e11 Pa (a), then with E 1e11 Pa (b): the mesh key is the same, so the fields compare. Every displacement doubles, so the summary differences b - a are the corner displacement 0.020279 mm and the load work 0.2 J (1e-9 relative), the loads 0 exactly, the reactions and von Mises 0 within 1e-9 of 10 kN and of 200 MPa; the displacement field's difference equals record a's displacement within 1e-12 of its largest value. |
| CP3 | registered | Comparisons the contract refuses: another kind, another mesh, no maps | SW3's bar run at L = 20 and 40 mm: with fields, compareCadRecords refuses them with CAD_COMPARE {reason: mesh} (different mesh keys); without fields it gives the summary differences. Two inputs given to the comparison function directly, not produced by the route: record a against a copy of itself with the last node removed from its field (the same mesh key, a different mesh, which a different processor can give, see stage 6b TE4) is refused with {reason: mesh}; a copy without maps is refused with {reason: maps}. A structural record against an electric one of the same document is refused with {reason: kind}. |
| EX1 | registered | The MSH export read by an independent parser is the record's mesh, bit for bit | SW3's bar at L = 20 mm, h = 2 mm: the mesh export (POST /api/model3d/cad/export/msh, MSH 4.1 ASCII) read by cad_export_readers.read_msh (written from the Gmsh 4.1 format description; it imports no writer or reader it checks): its nodes, in node-tag order, are the record's nodes_m bit for bit (coordinates in metres written so that they read back to the same doubles); its tetrahedra are the record's, in order; each tetrahedron's volume physical group is named by its body ID; and for every face reference the triangles of the surface physical group of that name are the record's boundary_faces entry (as sets of node triples). |
| EX2 | registered | The MSH export reads back through gmshio to the same mesh | EX1's export read back by gmshio.read_msh, as contract version 12 section 10 states: the same nodes (bit for bit), tetrahedra, regions and boundary faces as the record, and the same as EX1's hand reader gives. |
| EX4 | registered | The summary and sweep CSV read back to the records' numbers | SW5's sweep: cadSweepCsv read by cad_export_readers.read_csv (UTF-8 without a byte order mark, \n line ends, RFC 4180) has the header value, status, code and then every summary name in first-seen order; one row per point in order, each value cell reading back to the same double as the record's value; the refused rows have status refused, their code and empty summary cells; the done rows' cells read back to their summary's doubles. cadSummaryCsv of the first done point's ordinary run record has the header name, value and one row per summary entry, in order, reading back to the same doubles. The text itself is the contract's: every number cell is exactly the ECMAScript Number::toString of the record's double (cad_export_readers.js_number, checked against Node), a row ends with \n after every row, and the server's CSV export gives the same bytes as cadSummaryCsv and cadSweepCsv. |
| LM3 | registered | Every record carries its measured cost, outside what it means | SW3's bar run once and swept at two lengths: each record's measured has elapsed_s > 0, every phase's seconds >= 0 with their sum at most elapsed_s (plus 1e-6 s), and max_rss_mb null or > 0; the sweep's measured has one such entry per point. The run's record without measured passes the record reader as well. |
| RP1 | registered | A rerun in the same environment gives the same record | SW3's bar run twice in one process on one machine: the two records are equal as JSON apart from run and measured (contract version 12 section 10), field arrays included byte for byte. Registered for one environment (one processor): the mesh's dependence on the processor is an open item (stage 6b TE4). |
| PK1 | registered | The worker's notices list every crate it links, with its license | The worker built by tools/studio_cad/build.py: notices.txt beside the binary and its --notices output are the same text; every crate in the build's normal dependency graph for the target (from cargo metadata and the lock file, read by the test itself) and every standard-library crate the binary links (std, core, alloc and the rest that rustc reports) appears with its version and its license expression; and the solidcore NOTICE text is included. The installed wheel's check (contract version 12 section 12) waits for the decision to distribute the binary. *Notes:* PK2, the installed wheel's check, is left until the binary is distributed (a decision for the user). |
