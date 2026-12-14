# CAD analysis meshes and steady heat acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_analysis_acceptance.md)

[CAD parametric modelling acceptance](cad_parametric_acceptance.md) · [CAD document version 6](cad_document_v6.md) · [Stored reference values](../../stored-reference-values.md) · [Validation and benchmarks](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the fourth stage of Studio CAD:
meshes for analysis and steady heat on them. Stage 4 meshes the single and multi-body solids of
CAD version 5, curved faces and faces with holes included, and solves steady conduction on them.
It adds convection (h, T∞), heat flux and a volumetric source per body to the fixed temperature,
and joins coincident faces of two bodies in one of two ways: **bonded** (perfect contact, shared
nodes) or **separated** (both sides insulated). Contact resistance is out of scope. The document
becomes version 6, which reads version 5.

The corpus was registered on 2026-12-09 against `main` at `0f53d77`, which meshes one planar
body only, and the [version 6 contract](cad_document_v6.md) as proposed in
[#664](https://github.com/fieldalgo/openphysics/pull/664), which landed unchanged as `0d7117a`. No
stage 4 code existed. The fixtures are version 4 and 5 documents with geometry only, which the
version 6 reader upgrades; the steps name the contract's fields (materials, body settings,
interfaces, condition kinds, `mesh_size`) and its refusal codes, and the result values are read from
the `cad-steady-heat-v4` record (`cad-steady-heat-v3` before contract version 13). Writing the cases raised ten questions (**Q1** to **Q10** below),
which the contract answers. When the contract lands, its encoding may change, but the expected
values, refusal codes and their order do not.

The corpus is [`tests/simcase/cad_analysis_cases.json`](../../../tests/simcase/cad_analysis_cases.json).
It has 44 cases. A case is **registered** until a stage 4 track connects it to a runner; it is then
**wired** and the corpus names that runner. The wired cases run in
[`test_cad_analysis_runner.py`](../../../tests/simcase/test_cad_analysis_runner.py) (pytest, one
`test_case[<ID>]` per case); a case stays registered while a finding about it is open, and the status column below says which.
[`test_cad_analysis_corpus.py`](../../../tests/simcase/test_cad_analysis_corpus.py) (pytest) checks
the corpus itself: every expected value against its formula, the parameters against the geometry,
the measures and chord bounds against exact closed forms, the fixtures, the tolerances against the
calibration rule, the bookkeeping and both
pages. It runs no Studio, worker, mesher or solver code, and prints how many cases are registered
and not run.

## Acceptance criteria

1. Each body's mesh volume and each face's mesh area equal the CAD values: within rounding for
   planar faces, within a bound set by the sag of the curved-face sampling otherwise, for one body
   and several, and after a unit change.
2. Steady conduction on one body, curved or with holes, agrees with closed forms: the cylindrical
   and spherical walls, the solid cylinder with a source and the plane wall.
3. Bonded interfaces share nodes and carry heat with a continuous temperature; separated ones
   carry none. A body that nothing anchors is refused by name.
4. Convection, heat flux and body sources give their closed-form rates and temperatures, and
   values out of range are refused by name.
5. P1 converges at the expected order on curved bodies, and every run conserves heat.
6. Global and face-local sizes act as written; a mesh that fails the quality check, overlapping
   bodies and a size beyond the count limit are refused by name, and the model stays editable.
7. A shape change makes a new mesh key and leaves earlier results distinguishable; a material or
   condition change reuses the mesh and makes a new result.
8. Version 4 and 5 documents and saved results stay readable with the same values; the stage 3
   guards hold.
9. A case without a closed form agrees with a stored independent reference.

## Fixtures and face names

Fixtures are complete version 5 documents. `plate`, `v4_plate_caps`, `plate_hole`, `cylinder`,
`tube`, `joined`, `hole_pair`, `two_boxes` and `v5_plate_caps` are the stage 3 fixtures unchanged.
New ones: `v4_plate_caps_d8` (the version 4 plate 8 mm deep), `disc` (the cylinder 2 mm deep),
`ring` (the tube 2 mm high: r = 10 to 15 mm), `plate_offset_hole` (the hole moved to (12, 8) mm), `stacked_bond` (a second
20 × 10 × 5 mm body, `body7`, drawn on the plate's end cap), `concentric` (a second ring,
`body6`, r = 15 to 20 mm, around the first) and `shell` (a half annulus of radii 5 and 10 mm
revolved about the y axis). Faces are named by their references as in stage 3, for example
`body3/revolve2/sketch1/side/inner` or `body7/extrude6/sketch5/start`. Point seeds are off the
solution, and every sketch a feature uses has zero degrees of freedom by the stage 3 count.

## Independent expected values

Measures are exact closed forms in the stage 3 number form, checked by
[`cad_parametric_oracle.py`](../../../tests/simcase/cad_parametric_oracle.py), with the spherical
shell added in [`cad_analysis_oracle.py`](../../../tests/simcase/cad_analysis_oracle.py). Heat
rates and temperatures are written as numbers beside their formula's name and SI parameters, and
the oracle re-evaluates every one from one-dimensional conduction: the plane wall
Q = kAΔT/L; walls in series; a convective face Q = AΔT/(L/k + 1/h); a flux face; the cylindrical
wall Q = 2πkLΔT/ln(r2/r1) with T(r) = T1 − ΔT ln(r/r1)/ln(r2/r1), alone, with an outer
convective face and in series; the spherical wall Q = 4πkΔT/(1/r1 − 1/r2); and the solid cylinder
with a source, T(r) = Ts + q(R² − r²)/(4k). The bookkeeping test also checks a few values worked
by hand (8 and 5 W, 6.4 W and 304 K, 4 W and 310 K, 2π/ln 1.5 W, 20π W, 306.25 K, 328.125 K,
1/3 W), and that every area and radius parameter is a face of the case's geometry. Rates are
positive leaving the body.

## Tolerances

- **Planar measures:** relative 1e-9, as in stage 3.
- **Curved measures:** with d_f the `deviation_mm` the worker reports for a curved tag (**Q1**) and
  s the largest d_f of the body, |A_mesh − A_CAD| ≤ 10⁻⁶ A_CAD + s × `chord_area_per_sag_mm` for each
  face (d_f for a curved face) and |V_mesh − V_CAD| ≤ 10⁻⁶ V_CAD + s × `chord_volume_per_sag_mm2` for
  each body. A face's mesh area is its exposed part's plus the contact facets on it. A curved face's factor is A/ρ, with ρ its smallest
  radius of curvature: three times the first-order deficit s/(3ρ) of an inscribed polygon's
  perimeter. A planar face's factor is the length of its curved edges, since the sliver between an
  edge and its chords is at most s wide. A body's is the sum of its curved areas, since the gap
  between a surface and its inscribed triangles is at most s thick. With nodes on the surface, signs are
  expected only where geometry makes them certain: a disc cap's area and a convex body's volume are
  at most their CAD values, a cap around a hole and a plate with holes at least, and an annulus or a
  body with curved faces of both kinds (a ring, a shell) unsigned. A curved face's area carries no
  sign: a triangulation with every vertex on a curved surface can have more area than the surface
  (Schwarz's lantern), so the chord bound alone holds it. This was corrected on 2026-12-09, before
  any curved case ran: the registered text also signed curved face areas, and the runner measured
  +5.0e-5 relative on the ring's cylinders at h = 1 mm, within the chord bound. The contract's checks after meshing are bounds for accepting a mesh
  (tag area against the PLC, body volume); these are the cases' accuracy targets against the exact
  CAD values, and agree with the contract's volume bound.
- **Solutions linear in space** (A7, H1, B1, B3, C1–C3, C6, C7, K1, K2, V3, V5): P1 reproduces them, so
  only the linear solve and rounding remain: 1e-8 relative on rates and 1e-6 K on temperatures.
- **Heat balance:** |Σ outward rates − generated| ≤ max(1e-9 × the largest of each |rate| and the
  generated heat, 1e-11 W) in every run (N3). The absolute floor was added on 2026-12-09, before any
  case ran: in runs without heat flow (B3, B4 once bonded, C7 at 300/300 K) every rate is rounding
  (≤ 1.7e-14 W) and nothing is generated, so a purely relative bound compared rounding with rounding.
  1e-11 W is about 600 times that rounding and below 1e-9 times the smallest nonzero expected rate
  (V3, 1/3 W), so the bound is unchanged in every run with heat flow; the bookkeeping test checks it.
- **Curved bodies:** three times the error of an independent P1 solve at the same h, rounded up to
  one significant figure; where that error is not monotone in h, the coarser level's. The
  independent solve was scikit-fem 12.0.2 (BSD-3-Clause) on Gmsh 4.15.2 (GPL-2.0-or-later, run as
  a separate program) meshes with `-clmax h` and curvature sizing off, on the same geometry and
  conditions, measured on 2026-12-09 (Linux x86_64). It is not a reference for any value; it sets
  how far a correct P1 path can be from the closed form:

| Quantity | h = 2 mm | 1 mm | 0.5 mm | 0.25 mm |
|---|---|---|---|---|
| Ring (H2, N1): relative error of Q | 0.00127 | 0.000693 | 0.000216 | 6.98e-05 |
| Ring: RMS error / 50 K | 0.00272 | 0.00143 | 0.000394 | 0.000117 |
| Ring: largest nodal error (K) | 0.453 | 0.192 | 0.0723 | 0.0247 |
| Ring with convection (C5): Q |  | 0.000168 | 6.1e-05 |  |
| Disc (H3, N2): generated heat against q V_CAD |  | -0.00474 | -0.00125 | -0.000314 |
| Disc: maximum temperature rise |  | -0.00834 | 0.000633 | 0.00032 |
| Disc: RMS error / 6.25 K |  | 0.0111 | 0.00294 | 0.000792 |
| Disc: heat balance |  | 2.8e-14 | 1.1e-13 | 3.2e-13 |
| Concentric rings (B2): Q |  | 0.000618 | 0.000199 |  |
| Concentric rings: interface temperature (K) |  | 0.0248 | 0.00726 |  |
| Spherical shell (H4): Q | 0.0343 | 0.0132 |  |  |
| Source in the top body (B5): top temperature (K) | 0.0715 | 0.0344 |  |  |
| Source in the top body: interface temperature (K) | 0.0772 | 0.0263 |  |  |

- **Convergence order:** P1 converges at order 2 in the L2 norm and in a reaction heat rate, and
  inscribed sampling adds an O(h²) geometric error when the sag follows h (**Q1**). The
  independent runs show 1.68 (Q) and 1.86 (RMS) between 1 and 0.5 mm on the ring and 1.89 to 1.99
  on the disc, but below 1 on the coarse pair. So N1 and N2 require every error to decrease and an
  order of at least 1.5 on the finest pair only. N1 was registered with h = 2, 1 and 0.5 mm; its pair
  between 1 and 0.5 mm gave 1.44 on a mesh denser than its nominal size at 1 mm, so the registered
  criterion was not met, and on 2026-12-09, after the result, the user moved its finest pair to
  0.5 and 0.25 mm (independent 1.75). The threshold 1.5 and the finest bounds are unchanged; the
  bounds now apply at 0.25 mm. The ring's 0.25 mm column above and its levels 0.7071 and 0.35 mm in
  the corpus come from a second independent run on that day.
- **Mesh sizes** keep each run within the CI budget of one to two minutes a case: the finest are
  about 63,000 tetrahedra on the disc at 0.25 mm and 40,000 on the ring at 0.5 mm by Studio's
  estimate of 6.3 V/h³; N1's level at 0.25 mm, added after its result, is about 317,000 by that
  estimate and took about 90 s to mesh and solve in the mesh track's run; the whole case, four
  levels, took 133 s in a second run (Linux x86_64).

## Stored reference (X1)

X1 has no closed form: the 40 × 20 × 6 mm plate with a Ø8 mm through hole at (12, 8) mm,
k = 15 W/(m K), 300 K on the face x = 0, 350 K on the hole wall, convection h = 200 W/(m² K) to
290 K on the top face (z = 6 mm), other faces insulated. The reference is
[`cad_plate_offset_hole.json`](../../../tests/simcase/reference_values/skfem/cad_plate_offset_hole.json)
(`openphysics.reference-values/1`), written by
[`studies/cad_analysis_reference_values.py`](../../../studies/cad_analysis_reference_values.py):
Gmsh 4.15.2 meshes made by a separate process and read by gmshio's parser, and scikit-fem 12.0.2
quadratic elements at h = 2, 1 and 0.5 mm, extrapolated by the Richardson rule of the stage 5
stored references (ratio 2, trusted order 1.0 to 4.5). The Dirichlet rates are the consistent
reactions, convection included, so the three rates balance at every level (within 1e-12 W). The
threshold for our P1 path at h = 1 mm is τ = max(3 e_R, τ_design), with τ_design three times the
reference's own P1 error at 1 mm against q*, rounded up to one significant figure (a rate relative
to |q*|, a temperature to its rise |q* − 300 K|). Q_end's differences change sign, so it is not
extrapolated: q* is the finest value and e_R = 3|q3 − q2|/|q3|. The generator regenerates the
record bit for bit in its compare mode (run once, Linux).

| Quantity | h = 2 mm | 1 mm | 0.5 mm | q* | e_R | P1 at 1 mm | τ_design | τ |
|---|---|---|---|---|---|---|---|---|
| Q_wall (W) | -13.481274 | -13.525283 | -13.539188 | -13.545609 | 4.74e-04 | -13.585905 | 0.009 | 0.009 |
| Q_left (W) | 7.977246 | 8.022583 | 8.036037 | 8.041714 | 7.06e-04 | 8.064318 | 0.009 | 0.009 |
| Q_end (W) | 5.504028 | 5.502700 | 5.503150 | 5.503150 | 2.46e-04 | 5.521587 | 0.02 | 0.02 |
| T_mean_right (K) | 320.950840 | 321.031109 | 321.055632 | 321.066420 | 3.36e-05 | 321.095872 | 0.005 | 0.005 |

No reference tool is imported by product code, conftest files or shared helpers.
[`test_reference_cad_analysis.py`](../../../tests/simcase/test_reference_cad_analysis.py), the record's
consumer, reads it with the unshipped loader and checks its provenance, the threshold rule and the
balance; the track that wires X1 adds the comparison of our run there.

## Contract questions and answers

Writing the cases raised ten questions about the draft. The [version 6 contract](cad_document_v6.md)
(landed in [#664](https://github.com/fieldalgo/openphysics/pull/664), main `0d7117a`) answers them, and
the cases follow the answers.

- **Q1** Curved faces: are mesh nodes on the exact surface, what is the largest sag, and does it follow h so that the geometric error is O(h^2)? *Answer:* Yes: curved faces are sampled on the exact surface and locked; with no curve_tolerance_mm the sag is about size^2/(8 rho), so it follows h; the worker reports deviation_mm per curved tag (contract section 8).
- **Q2** Two bodies that overlap in volume, and bodies that touch: how are they meshed or refused? *Answer:* Overlap above 1e-9 of the smaller volume: CAD_MESH_UNSUPPORTED, reason overlap, params.bodies. Touching bodies: protocol 5 contacts with an exact area; bonded by default (shared nodes), separated by an interfaces entry (section 5, 8).
- **Q3** A body with nothing that anchors its temperature: which code and params, and when? *Answer:* CAD_HEAT_ANCHOR with params.bodies, the thermal group (bodies joined by bonded contacts), checked before meshing; convection anchors, heat flux does not (section 9).
- **Q4** Which quality checks refuse a mesh, and by which code? *Answer:* CAD_MESH_QUALITY with params {reason, body, face} for orientation, missing, area (tag against PLC, 1e-6 A) and volume (1e-6 V + sum A_f d_f). No case can force one from a valid model, so the successor of stage 3 M5 is a guaranteed refusal (L2, L3) (section 8). Since the contract amendment that landed with #678 (main d1305b7), two more reasons: sliver (params adds min_ratio, the smallest V / h_loc^3, refused below 1e-12) and mesher (params {stage, body}; stages recovery, insertion, rounding, plc, regions, internal); and a solve refused at its heat balance is CAD_HEAT with params {reason: balance, error_rel}, the last refusal of a run (sections 8-10). No case of this corpus expects any of them: a case that meets one at its own size fails.
- **Q5** Face-local size: its field, and what does it bound? *Answer:* A mesh_size condition {size} on faces; size(x) = min(h, mesh_size(b), size_f + d(x, f)/2), read at the circumcentre with ALPHA (section 8).
- **Q6** Does a revolved arc centred on the axis make a face of kind sphere? *Answer:* Yes (version 5 surface kinds; meshed by sampling, section 8).
- **Q7** Field names and range codes for conductivity, source, convection and heat flux. *Answer:* materials[].thermal_conductivity, bodies[].heat_source_density, convection {coefficient, ambient_kelvin}, heat_flux {flux} positive into the solid; out of range is CAD_RANGE at its path (sections 3, 4, 6).
- **Q8** Does a result report the heat rate across a bonded interface? *Answer:* Yes: values.interfaces per contact tag ~<a>|<b>: {w, area_mm2, state}, w from a to b, 0 when separated (section 9).
- **Q9** How do run-level conductivity and source of version 1-5 runs map to version 6, and in which unit is h? *Answer:* A run of a version 1-5 document upgrades it in memory and adds the run material mat<next_id> named Material with the request's conductivity, one bodies entry per body in new-feature order; a version 6 run with a conductivity in the request is CAD_SCHEMA; h_mm is in millimetres (section 9, 11).
- **Q10** How is a result made from an earlier model shown? *Answer:* A record is current when its document (without names) and settings equal the current ones; otherwise it is history, listed under earlier runs with what differs (section 9).

## Stage 3 cases this stage replaces

Stage 4 removes refusals that five wired stage 3 cases expect. This corpus does not change the
stage 3 corpus: the track that widens meshing updates those cases in a commit of its own that names
the reason and the stage 4 cases below (contract section 12), and every other stage 3 case must keep
passing (V4).

| Stage 3 | It expected | Replaced by |
|---|---|---|
| M1 | two bodies refused with reason bodies | A5, L3 |
| M2 | a curved face refused with reason curved | A3 |
| M3 | a face with a hole refused with reason inner_loop | A2 |
| M5 | the curved cylinder's meshing refusal is not a model error | L2, L3 |
| M6 | the first of bodies, curved, inner_loop | L3, L6 |

## Cases

### 1. Geometry of the mesh

| ID | Status | Case | Expected |
|---|---|---|---|
| A1 | wired | A planar plate meshes with its exact volume and face areas | Mesh volume 1,000 mm³ and the six face areas equal the CAD values within the planar tolerances; one region, body3. |
| A2 | wired | A plate with a through hole meshes: a curved wall and two caps with an inner loop | Volume 4800 − 96π mm³ and wall 48π mm² within the chord bounds of the sag s; the caps' mesh areas and the volume are at least the CAD values (inscribed hole polygons leave more material); the wall's area is unsigned. (Q1) |
| A3 | wired | A cylinder meshes: one curved side and two discs | Volume 250π mm³ and the side 100π mm² within the chord bounds; the volume and the two discs' mesh areas are at most the CAD values; the side's area is unsigned. (Q1) |
| A4 | wired | A revolved ring meshes: two cylinders and two annuli | Volume 250π mm³, outer side 60π and inner side 40π mm² within the chord bounds; no sign (the ring has curved faces of both kinds and annular caps). (Q1) |
| A5 | wired | Two stacked bodies mesh as two regions that share the nodes of their bonded contact | Two regions of 1,000 mm³ each (planar tolerance); the worker reports one contact ~body3|body7 of 200 mm² covering body3's end cap and body7's start cap; its facets carry one node set for both bodies; no tetrahedron belongs to both. (Q2) |
| A6 | wired | Concentric rings mesh as two regions bonded along a cylinder | Body volumes 250π and 350π mm³ within the chord bounds; one contact of 60π mm² on the r = 15 mm cylinder, locked and sampled once, with one node set. (Q1, Q2) |
| A7 | wired | A unit change mm → m → mm leaves the mesh measures and the heat rate | The run size h_mm stays in millimetres; 8 W leaves the 300 K face both times and the mesh volume is the same within 1e-12. Back in mm the measures are the plate's. (Q9) |
| A8 | wired | A revolved half annulus meshes as a spherical shell | Volume 3500π/3 mm³; spheres of 400π and 100π mm² within the chord bounds; the lines on the axis sweep no face. (Q1, Q6) |
| A9 | wired | A box with a closed cavity meshes the solid only | A 20 mm cube with a closed 10 mm cubic cavity cut from inside (z 5–15): the mesh fills only the solid, 7,000 mm³ within the planar tolerance (a meshed cavity would give 8,000), one region body3 with the twelve planar faces; 350 K on the six cavity walls and 300 K outside solve with the heat balance. Planar on purpose, so the cavity's handling (the PLC's hole points, contract section 8) is tested apart from curved sampling. Registered 2026-12-09, after the spherical shell (A8) stopped on main with a region without a seed. Measured on main 5551de9 (worker and mesher built from main, 2026-12-09): the replay gives exactly the twelve faces of the measures and 7,000 mm³; meshing stops at h = 2 and 1 mm with CAD_MESH "a region has no seed", the cavity. |
| A10 | wired | A closed cavity enclosed by two bonded bodies meshes the solid only and carries the series field exactly | Two 20 x 20 x 10 mm boxes stacked at z = 10, each with a 10 x 10 x 5 mm pocket open towards the other: bonded, they enclose a closed 10 mm cubic cavity (z 5-15) whose walls belong to both bodies. The mesh fills only the solid, 3,500 mm³ per body (a meshed cavity would add 1,000), with a 300 mm² contact ring whose nodes are shared. With k = 10 and 40 W/(m K), 320 K at z = 0 and 300 K at z = 20 the field is the series wall's, T = 320 - 1.6 z below z = 10 and 304 - 0.4 z' above (z, z' in mm from z = 0 and 10), flux 16,000 W/m² everywhere in the solid, because the cavity floor and ceiling are held at that field's 312 K and 302 K and every vertical wall is insulated: 6.4 W through each outer cap, 1.6 W out through the floor and in through the ceiling, 4.8 W across the ring, 304 K on every ring node. P1 reproduces this piecewise linear field with its kink on the interface, so the linear tolerances apply. Registered 2026-12-09, when the PLC's hole points were extended to cavities enclosed by several bodies (no new refusal reason: a cavity whose hole point is not found stays a mesher refusal at stage regions); planar so that the oracle is exact. Measured on main e5f4134 (worker and mesher built from main, 2026-12-09): the replay gives two bodies of 3,500 mm³ with the eleven faces each of the measures and one contact of 300 mm²; meshing stops at h = 2 and 1 mm with CAD_MESH_QUALITY mesher, stage regions (a region has no seed: the cavity). |

### 2. One body against closed forms

| ID | Status | Case | Expected |
|---|---|---|---|
| H1 | wired | Version 4 plates keep their rates (5 mm → 8 W, 8 mm → 5 W) and get the pinned run material | Run on the version 4 files with a conductivity of 10 in the request: +8/−8 W, then +5/−5 W at 8 mm, as the stage 2 records do. The saved cad-steady-heat-v4 record (cad-steady-heat-v3 before contract version 13) embeds the upgraded document with exactly the run material {id mat6, name Material, thermal_conductivity 10}, one body entry and next_id 7. A version 6 document with a conductivity in the request is CAD_SCHEMA at that field. (Q9) |
| H2 | wired | Hollow cylinder: Q = 2πkLΔT/ln(r2/r1) and the logarithmic profile | Q = 2π/ln 1.5 ≈ 15.496 W flows from the inner wall to the outer one within 3e-3 (outward rates −Q on the inner wall, +Q on the outer); every node within 0.6 K of T(r) = 350 − 50 ln(r/r1)/ln 1.5 (r from the y axis). (Q1) |
| H3 | wired | Solid cylinder with a body source: T(r) = Ts + q(R² − r²)/(4k), generated = outflow | Generated 0.5π ≈ 1.5708 W within 4e-3 of the CAD volume's value and equal to q times the mesh volume within 1e-9; it all leaves through the side; the maximum 306.25 K within 0.2 K. (Q1, Q7) |
| H4 | wired | Spherical shell: Q = 4πkΔT/(1/r1 − 1/r2) | Q = 20π ≈ 62.832 W enters through the inner sphere within 4e-2 (outward rate −Q there). (Q1, Q6) |

### 3. Bodies and interfaces

| ID | Status | Case | Expected |
|---|---|---|---|
| B1 | wired | Series walls bonded (k1 ≠ k2): one heat rate, interface temperature and flux continuous | 6.4 W from body3 to body7: R = L1/(k1A) + L2/(k2A) = 2.5 + 0.625 K/W for 20 K; every interface node at 304 K; the rate across the interface equals the rate through either fixed face. (Q8) |
| B2 | wired | Concentric cylindrical walls bonded | Q = 2πLΔT/(ln 1.5/k1 + ln(4/3)/k2) ≈ 13.162 W within 2e-3; interface nodes within 0.08 K of 307.533 K. (Q1) |
| B3 | wired | Separated interface with both bodies anchored: no heat crosses it | Both sides of the contact are insulated and its nodes are split: body3 is uniformly 300 K and body7 320 K, every face rate is zero within 1e-9 W and the interface reports 0 W, state separated. (Q3, Q8) |
| B4 | wired | Separated interface with one body unanchored is refused by name; bonding it solves | body7 has no temperature, convection or flux of its own and no bonded neighbour: its thermal group is refused naming [body7], before meshing. The model stays editable and saves; bonded, both bodies sit at 300 K. (Q3) |
| B5 | wired | A source in one bonded body leaves through the other | 10 W generated in body7 (1,000 mm³ × 10⁷ W/m³) leaves through body3's start face within 1e-9; the interface near 325 K (0.08 K) and the top near 328.125 K (0.2 K). (Q7) |

### 4. Condition kinds

| ID | Status | Case | Expected |
|---|---|---|---|
| C1 | wired | Convection on one face: Q = AΔT/(L/k + 1/h) | 4 W from the 350 K fluid through h = 500 W/(m² K) and 5 mm of k = 10; the convective face at 310 K. (Q7) |
| C2 | wired | Prescribed inward flux on one face | 2 W enters through the 10⁴ W/m² face and leaves through the 300 K face; the flux face at 305 K. (Q7) |
| C3 | wired | Flux in and convection out, no fixed temperature: convection anchors the solve | No CAD_HEAT_ANCHOR: the convective face anchors the temperature. 2 W leaves by convection; faces at 320 K and 325 K. (Q7) |
| C4 | wired | Flux and insulation only: refused by name, model editable | Without a fixed temperature or a convective face no steady solution exists: CAD_HEAT_ANCHOR before meshing. The model saves and reopens unchanged. (Q3, Q7) |
| C5 | wired | Convection on a curved face | Q = 2πL(T1 − T∞)/(ln(r2/r1)/k + 1/(h r2)) ≈ 5.860 W within 6e-4. (Q1, Q7) |
| C6 | wired | Condition values out of range are refused by name | h ≤ 0, an ambient temperature ≤ 0 K, a negative source and a conductivity ≤ 0 are each refused with the contract's range code and change nothing; a negative inward flux is heat leaving (2 W enters through the 300 K face). (Q7) |
| C7 | wired | Two fixed temperatures that meet at an edge do not solve, but mesh | 300 K on the start cap and 320 K on the left side meet along their edge: the mesh route does not check values and meshes; the solve refuses with CAD_CONDITION_CONFLICT naming both faces. With 300 K on both, the plate is 300 K. |

### 5. Convergence and conservation

| ID | Status | Case | Expected |
|---|---|---|---|
| N1 | wired | P1 convergence on the hollow cylinder at h = 2, 1, 0.5 and 0.25 mm | RMS error over the volume, divided by ΔT = 50 K: decreasing, observed order ≥ 1.5 between h = 0.5 and 0.25 mm, at most 2e-3 at 0.25 mm. Relative error of Q: decreasing, at most 7e-4 at 0.25 mm. Registered with h = 2, 1 and 0.5 mm and the order between 1 and 0.5 mm. Result, decided after the result by the user on 2026-12-09: the registered criterion was not met. On the mesh bundle at 3c579c2 (meshloom guard, Lawson flips on curved faces before they are locked), the RMS error over ΔT was 2.356e-3, 1.067e-3, 3.940e-4 and 1.136e-4 at h = 2, 1, 0.5 and 0.25 mm: decreasing, and at independent levels from h = 0.5 mm on (scikit-fem P1 on Gmsh: 3.944e-4, 1.174e-4). Its order between h = 1 and 0.5 was 1.44, below the registered 1.5. The run at h = 1 mm is better than the independent one (1.067e-3 against 1.432e-3) because its mesh is denser than the nominal size gives: 20,906 tetrahedra against 4,510, 80,217 against 31,250 at h = 0.5 and 331,196 against 237,360 at 0.25. Against the effective size (V/N)^(1/3) the orders are 2.22 and 2.63, so the low nominal order is a pre-asymptotic mesh-density effect, not a geometric floor: the sag followed h^2 (inner wall 4.437e-2, 1.110e-2, 2.940e-3 mm at h = 2, 1, 0.5 mm, measured on main e5f4134 with the guard) and the largest nodal error at h = 0.5 mm was 0.0501 K, near the inner wall (independent 0.0723 K). Before the Lawson flips, a cluster of points on the top cap gave a largest nodal error of 0.2303 K at h = 0.25 mm; after them, 0.0171 K (independent 0.0247 K). The threshold 1.5, the decreasing condition and both finest bounds are unchanged; the judged pair moved to h = 0.5 and 0.25 mm (order 1.79 there, independent 1.75), and the finest bounds now apply at 0.25 mm, which is stricter. Q there: 1.67e-4 and 6.72e-5 at h = 0.5 and 0.25 mm. (Q1) From stage 5c each level carries its curve tolerance, h^2 / (16 rho_min) with rho_min = 10 mm the inner wall's radius (0.025, 0.00625, 0.0015625 and 0.000390625 mm): the worker's default of 0.1 mm (contract version 9 section 7) does not shrink with h, so without it the study's geometric error would not fall with h; half the deviation the size alone allows (h^2 / (8 rho_min)), the tolerance binds on both walls at every level and the deviation falls as h^2. Measured on the stage 5b worker and on the mesh track's branch (7b647ef), the same on both: RMS over dT 2.479e-3, 1.247e-3, 4.245e-4, 1.163e-4 (order 1.87 on the finest pair), rate 1.845e-3, 8.490e-4, 2.940e-4, 8.259e-5; the bounds unchanged. |
| N2 | wired | P1 convergence of the source cylinder at h, h/2, h/4 | RMS error over 6.25 K and the generated heat's error against q times the CAD volume: decreasing, order ≥ 1.5 between 0.5 and 0.25 mm, at most 3e-3 and 1e-3 at 0.25 mm. (Q1) |
| N3 | wired | Every heat run of this corpus conserves heat | In every heat step: |Σ outward face rates − generated| ≤ max(1e-9 × the largest of |each rate| and the generated heat, 1e-11 W). Convective and flux faces count as faces. The absolute floor only acts in runs without heat flow (B3, B4, C7), where every rate is rounding. |

### 6. Mesh control and refusals

| ID | Status | Case | Expected |
|---|---|---|---|
| L1 | wired | A face-local size refines that face only | With 0.5 mm on the end cap the cap has at least four times its triangles at 2 mm (sixteen by area), each with a circumradius ≤ 1 mm: a tetrahedron on the face has R ≤ ALPHA·(0.5 + R/2) with ALPHA = 1, so R ≤ 2 × 0.5 mm, and a face's circumcircle lies on its tetrahedron's circumsphere. The bound rests on meshloom.generate3d's documented rule (a tetrahedron whose circumradius exceeds alpha times the size read at its circumcentre is split) on an unlocked planar face; measures unchanged. (Q5) |
| L2 | wired | A thermal condition on a covered face is refused by name; the model stays editable | body3's end cap lies wholly under body7, so 320 K there names a face with no exposed part: meshing and solving refuse with CAD_CONDITION_INTERFACE and params.face. It is not a model error: the document saves and reopens; moved to body7's end cap, it solves. (Q4) |
| L3 | wired | Overlapping bodies are refused for meshing by name | body3 and body6 overlap in 5 × 5 × 10 mm: a volume cannot belong to two bodies, so meshing is refused with CAD_MESH_UNSUPPORTED, reason overlap, params.bodies [body3, body6]; the document saves and reopens unchanged. (Q2) |
| L4 | wired | The tetrahedron count limit still refuses before meshing | 2,000 mm³ at 0.01 mm is about 1.3e10 tetrahedra: CAD_MESH_LIMIT before meshing, counted over all bodies. |
| L5 | wired | A body without a material meshes but does not solve | body7 has no material: the document reads, saves and meshes, and the heat solve refuses with CAD_MATERIAL_MISSING and params.body body7. (Q7) |
| L6 | wired | Refusals come in the contract's order | Overlapping bodies without materials or anchors: overlap first, whatever the size. Two touching bodies: a condition on the covered cap before the missing materials, the materials before the missing anchor (the bonded group [body3, body7]), the anchor before the element limit. (Q3) |

### 7. Mesh and result identity

| ID | Status | Case | Expected |
|---|---|---|---|
| K1 | wired | A material change reuses the mesh and makes a new result | Same mesh key and reused: true; a new run ID; the heat rate exactly doubles (16 W, relative 1e-12 to twice the first run's value). |
| K2 | wired | A shape change makes a new mesh key; the earlier result stays as it was | The depth edit gives a new mesh key. The 8 W record keeps its own key and its embedded 5 mm document, so it is history (listed under earlier runs, geometry differs); the 5 W record is current. (Q10) |
| K3 | wired | A condition-only change reuses the mesh | Same mesh; ΔT doubles from 50 to 100 K, so the inner wall's rate doubles exactly on the same mesh (relative 1e-9). (Q1) |

### 8. Documents and stage 3 regressions

| ID | Status | Case | Expected |
|---|---|---|---|
| V1 | wired | Version 5 documents open as version 6 with the same measures and conditions | Every version 5 fixture of the stage 3 corpus reads, converts to version 6 and replays with the same measures, references and conditions; saving writes version 6 and reopening is byte-identical. (Q9) |
| V2 | wired | An unresolved condition is still reported first (stage 3 M7) | The curved holes now mesh, but the deleted wall's condition still gives CAD_UNRESOLVED before meshing and solving. |
| V3 | wired | Faces without a reference are insulated and never saved (stage 3 M8) | The joined box (30 × 10 × 5 mm) conducts end to end: 1/3 W ≈ 0.3333 W; the merged faces are insulated; the saved record names references only. |
| V4 | wired | The stage 3 corpus keeps passing (S17, Z1) | S17 (every measure's faces and surface kinds) and Z1 (no condition on a face the transfer rule does not give it) hold on the stage 4 build; M1, M2, M3, M5 and M6 expected refusals that stage 4 removes and are replaced as `superseded` says. |
| V5 | wired | Saved heat results of version 5 documents stay readable and recompute | A cad-steady-heat-v1 record of the version 5 plate (300/320 K, k = 10) opens with its values and embedded version 5 document unchanged. Recomputing it upgrades the document in memory with the run material of the saved conductivity and gives the same 8 W in a -v3 record. (Q9) |

### 9. Stored independent reference

| ID | Status | Case | Expected |
|---|---|---|---|
| X1 | wired | Plate with an off-centre hole, convection on top: against a stored independent reference | No closed form. Q into the hole wall, Q out of the left face, Q out by convection and the mean temperature of the right face against the stored scikit-fem P2 reference on Gmsh meshes (Richardson over three levels); each within τ = max(3 e_R, τ_design) of the record. |

## Run at registration

`python -m pytest -q tests/simcase/test_cad_analysis_corpus.py tests/simcase/test_reference_cad_analysis.py`
passed on 2026-12-09 (Linux, Python 3.12) with every case registered. They check the corpus and the
reference record only.
