# CAD contact acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_contact_acceptance.md)

[CAD document version 17](cad_document_v17.md) · [CAD natural frequency acceptance](cad_modes_acceptance.md) · [CAD linear structures and thermal stress acceptance](cad_structure_acceptance.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for frictionless contact between CAD bodies, the interface
state `contact` of the draft section 11 of [contract version 17](cad_document_v17.md) (`claude/cad17-contact-contract`
at `bf847f0e00`), before any code of its solve exists. It registers the candidates CT1 to CT15 of section 11.11 with
dimensions, materials, mesh sizes, references and gates. CT9 (what a contact pair means in the other study kinds) is
left empty until the user answers section 11.14's questions U1 to U3. Expected values are not weakened later.

The corpus is [`tests/simcase/cad_contact_cases.json`](../../../tests/simcase/cad_contact_cases.json), written by
[`cad_contact_values.py`](../../../tests/simcase/cad_contact_values.py). A case stays **registered** until a runner runs
it through Studio's operations and the server's routes and it passes; it is then **wired** (0 wired, 15 registered).
[`test_cad_contact_corpus.py`](../../../tests/simcase/test_cad_contact_corpus.py) checks that the file is what its
builder writes, recomputes every closed-form value from
[`cad_contact_oracle.py`](../../../tests/simcase/cad_contact_oracle.py), checks the oracle against independent
computations, and checks that the independent contact code passes CT1's and CT3's uniform states. Every fixture was
replayed by the CAD worker before registration, and the worker reported its contact patch (100, 1000, 100, 200 and
157.08 mm2).

## Independent values

- **Closed forms and statics** ([`cad_contact_oracle.py`](../../../tests/simcase/cad_contact_oracle.py), scalar
  arithmetic only, so that no BLAS kernel moves a reference): uniaxial strain in a stack (CT1, CT3, CT11, CT14), beam
  theory for two cantilevers that slide (CT4), Lame's compound cylinder in plane strain (CT5), the resultant of a
  tipping block (CT15). The compound cylinder is also solved as a 3 x 3 linear system of its conditions in the corpus
  test, and each closed form meets its limit of equal materials.
- **An independent contact code** ([`cad_contact_reference.py`](../../../tests/simcase/cad_contact_reference.py)):
  scikit-fem 12.0.2 (BSD-3-Clause) linear elasticity at order 1 or 2, contact between coincident node pairs (node to
  node, each pair's gap along the slave's area-weighted nodal normal), solved by a primal-dual active set. It passes
  CT1's and CT3's uniform states within 3.3e-11 at both orders and gives the total force exactly. It is a
  discretization of the contact of its own, not necessarily the engine's, so the corpus compares the two only through
  measures a discretization moves by a known amount (the total force, which statics fixes; the area, the pressing
  vertices and the gap at tolerances taken from this code's own convergence).
- **The 3D gap of the beam and cylinder cases** (CT4, CT5) was measured with that code before the gates were set,
  [`studies/cad_contact_gate_measurements.py`](../../../studies/cad_contact_gate_measurements.py), on the CAD worker's own
  meshes of the fixtures and on structured meshes; the cases' texts give the numbers and the reasons.

## Criteria

1. A contact passes a uniform state exactly, at both orders, whichever body is the slave.
2. The record's contact values (force, area, pressing vertices, pressure, gap, overlap, work) are consistent with the solve.
3. Sliding and curved contacts meet beam theory and Lame's compound cylinder within their 3D gap.
4. A partly lifting contact agrees with an independent code on the same mesh at the discretization's tolerances.
5. Supports and contacts together hold a group, as section 11.6 says before and after the solve.
6. Nothing changes without a contact entry; the other study kinds treat a pair as the user decides.
7. An assembly's instance bodies are paired as a part's bodies.
8. The refusals of sections 11.2 and 11.9 give their code, path and params.

## Tolerances

- 1e-9 where the elements represent the state exactly (a uniform stack at either order): of the largest displacement
  for displacements, gaps and overlaps, of the load's work for `contact_work_j`, relative for forces, areas and the
  pressure.
- Statics is exact at rounding: the contact's total force is the load's within 1e-9 wherever only the contact holds a
  body along the load.
- Against theory with a 3D gap (CT4, CT5): about three times what the independent code misses on the worker's own mesh
  at the case's size.
- Against the independent code on the same mesh (CT6, CT13, CT14): the area within one ring of slave triangles along
  the boundary of the pressing part (section 11.8 says the record's area can overestimate by about that), the pressing
  vertices differing only next to that boundary, the largest gap within twice the code's own change between the mesh
  and the same model at half the size (at least 5 %), and where every vertex presses the largest displacement within
  1e-3. A record whose mesh cannot be read whole is reported as not compared, never as passed.

## Points the contract does not settle yet

These were met while writing the cases; each case that depends on one says so, and the contract's side decides.

1. **CT1 at order 2, "the pressure p at every vertex, every vertex pressing".** With a node-based method at order 2 the
   consistent load of a uniform traction on a quadratic triangle has no share at its corners, so a solve on nodes
   carries no force at the face's vertices (the independent code: 8 of 81 pairs at zero in CT1, 49 of 228 in CT5).
   Section 11.7 says the record gives the pressure at the vertices at both orders but not how it is taken from a
   second-order solve. The cases gate p at every vertex at both orders.
2. **`contact_lifts`'s `free`**: section 11.6 writes a rotation's point as the group's centroid for `contact_free` only.
   CT15's tipping rotation is gated on its kind and axis; its point is not gated until the contract says which.
3. **CT10's "registered documents"** are not listed; the case takes the wired cases of the structural, physics, assembly,
   coupling and modes corpora.
4. **`contact_memory`'s figures** are not fixed (section 11.10); CT12 sets the limit below the count the refusal itself
   reports.
5. **Warnings at order 2** (section 11.9 says the counts were measured at order 1): no case gates a warning at order 2
   except "none" where every vertex presses (CT1, CT3, CT11).
6. **CT13's supports and load** are not in section 11.11; the case chooses them (symmetry planes, the post held, a
   pressure on the upper layer).
7. **The centre of pressure from `field.contacts`** (CT15) needs the weight of each vertex; the cases take a third of
   the area of each slave triangle it is a corner of, which gives the statics exactly when the vertex pressures are
   nodal forces over those weights.

## Limits

No case makes the engine fail to settle (`contact_settle`), miss a contact (`contact_missed`) or fail a record check
(reason `contact`): those are the engine's and the server's own failures and their tests are theirs. The independent
code is node to node on coincident nodes; it is not a reference for pressures point by point, and no case uses it so.

## Cases

| Case | Status | What | Expected |
|---|---|---|---|
| CT1 | registered | Two blocks pressed through a contact: a uniform sigma_zz = -p, p at every vertex, either slave | Two 10 x 10 x 5 mm steel blocks (E 200 GPa, nu 0.3), body7 on body3, in contact over 100 mm2; the eight side faces held by symmetry, body3's bottom held, 10 MPa on body7's top; order 1 and order 2 at h 2.5 mm, with body3 and then body7 as the slave (the first body of the entry). Every layer is in uniaxial strain, sigma_zz = -p: u_z = -p z / E_oed, E_oed = E (1 - nu) / ((1 + nu)(1 - 2 nu)) = 269.2 GPa, -0.18571 um at the contact and -0.37143 um at the top; u_x = u_y = 0. The pressure is 10 MPa at every slave vertex, every vertex presses, normal_force_n is 1000 N and force_n is (0, 0, -1000) N on body3 as slave and (0, 0, +1000) N on body7; area_mm2 = paired_area_mm2 = 100. Each is exact in both element orders, so each is gated at 1e-9 (of the largest displacement for displacements, gaps and overlaps, of the load's work for contact_work_j, relative otherwise), and the two slaves give the same displacement within 1e-9 of the largest. No warning. |
| CT2 | registered | CT1 pulled apart by a displacement of the top block: no force, no vertex pressing, the gap imposed | CT1's blocks and supports with body7's top moved up by dz = 0.01 mm instead of the pressure (held by its own supports: the side symmetry and the displacement), order 1 and 2 at h 2.5 mm. body7 translates rigidly: normal_force_n, force_n and area_mm2 are exactly 0 and no vertex presses (an open contact carries nothing, not a small force); max_gap_mm is 0.01 within 1e-9; no stress anywhere (von Mises at most 1e-9 of E d / H = 0.4 Pa) and body3 does not move (1e-9 of d). |
| CT3 | registered | Steel and aluminium blocks in series, nu 0: the approach p (H1 / E1 + H2 / E2) | CT1's blocks with body3 steel (E 200 GPa) and body7 aluminium (E 70 GPa), both nu 0, 10 MPa on the top, order 1 and 2 at h 2.5 mm. u_z = -0.25000 um at the contact (p H1 / E1) and -0.96429 um at the top (p (H1 / E1 + H2 / E2)), linear in each block; 10 MPa at every vertex; 1000 N. Exact at both orders: gated at 1e-9 as CT1. |
| CT4 | registered | Two stacked cantilevers that slide: the tip deflection F L^3 / (6 E I), four times the bonded one | Two steel cantilevers 100 x 10 x 5 mm (E 200 GPa, nu 0.3), body7 on body3, in contact over their 1000 mm2; both clamped at x = 0 (side/left), 10 N down spread over body7's tip face; order 2 at h 2.5 mm. Beam theory for two beams that slide without friction: both take the same curvature, so each carries half the moment and the contact passes F / 2 at the tip; the tip deflection is F L^3 / (6 E I) = 0.0800 mm (I = 10 x 5^3 / 12 mm4 of one beam) and the faces slide at the free end by t times the slope there, F L^2 t / (4 E I) = 6.00 um (the master's u_x minus the slave's, negative). Bonded (no interface entry), the pair has 8 I and a quarter of the deflection, 0.0200 mm. Measured beforehand with the independent code: on the worker's own mesh of this fixture at h 2.5 mm the 3D tip is 0.58 % and the slip 0.49 % below beam theory, and on structured meshes refined to 80 x 4 x 2 and 40 x 8 x 4 elements per beam the difference settles near 0.5 % and 0.4 %: that is three-dimensional (the load reaches the lower beam as a strip near the tip, and the section is only twice as wide as deep), not discretization. Bonded, the 3D tip is 0.01 % from F L^3 / (24 E I), and the ratio of the two is 3.974. Gates: the tip and the slip within 2 %, the bonded tip within 1 %, the ratio within 2 % of 4. |
| CT5 | registered | A solid aluminium cylinder in a steel tube under outer pressure: Lame's compound cylinder | A quarter of a solid aluminium cylinder (radius 10 mm; E 70 GPa, nu 0.33; body3) in a steel tube (10 to 20 mm; E 200 GPa, nu 0.3; body6), 10 mm long along y, both revolved by 90 degrees, their touching cylindrical faces in contact (the core the slave); the two cut planes and both ends held by symmetry (the ends make it plane strain), 10 MPa on the tube's outside; order 1 and order 2 at h 2.5 mm. Lame's compound cylinder in plane strain, the contact pressure q the unknown that makes the radial displacements equal at r = a: q = 7.5865 MPa (less than the 10 MPa outside: the core is softer), u_r(b) = -0.66642 um. Plane strain by the symmetry ends makes Lame exact for this part: there is no thin-wall or beam assumption to leave out, and what a solve misses is its discretization and the faceting of the curved contact (the chord normal of section 11.5). Measured beforehand with the independent code on the worker's own meshes of this fixture: force over paired area -1.02 % (order 1) and -0.19 % (order 2) at h 2.5 mm, -0.28 % and -0.05 % at h 1.25 mm; u_r(b) -0.22 % and -0.10 %, then -0.06 % and -0.04 %; the paired mesh area 0.125 % under pi a L / 2 at h 2.5 mm. Gates: the contact pressure (normal_force_n over paired_area_mm2) within 3 % at order 1 and 1 % at order 2, u_r(b) within 1 % and 0.5 %, every vertex pressing, paired_area_mm2 at most pi a L / 2 = 157.08 mm2 and within 1 % of it. |
| CT6 | registered | An eccentric load on a T standing on a plate, part of the contact lifting: against an independent code on the same mesh | A steel plate 40 x 20 x 5 mm (body3, bottom held) with a steel T standing on it (body7): a stem 20 x 10 x 10 mm centred on the plate (its base, 200 mm2, the contact), a cap 40 x 10 x 5 mm on the stem and a boss 4 x 4 x 2 mm on the cap. The cap's top is held by dx = dy = 0, which holds the T against sliding and turning about z but leaves it free to tip about an axis in that face: only the contact holds it down and against tipping (section 11.6). 1000 N down on the boss's top, its centre at x = 26 mm, 6 mm from the middle of the 20 mm base (beyond a third of the half-width, where a rigid block would start to lift); order 1 and 2 at h 2 mm. Statics: the contact's total force is 1000 N (1e-9) centred at x = 26 mm, nothing horizontal acting on the T. The record's mesh is solved again by cad_contact_reference.py (scikit-fem at the same order, node to node on the coincident contact nodes, a primal-dual active set), a discretization of the contact that need not be the engine's; so the area, the pressing vertices and the gap are compared at tolerances of the discretization, set here: the area within one ring of slave triangles along the 10 mm lift line (the record's area can overestimate by about that, section 11.8), the pressing vertices differing only next to the boundary of the reference's pressing set, max_gap_mm within twice the reference's own change between the run's mesh and the same model meshed at half the size (and at least 5 %), the centre of the vertex pressures within one edge of 26 mm. A record whose mesh cannot be read whole is reported as not compared, never as passed. |
| CT7 | registered | A block on a plate held only through the contact: contact_free without planes, solved with two | A steel block 10 x 10 x 10 mm (body7) on a steel plate 30 x 30 x 5 mm (body3, bottom held) at the plate's corner, 1000 N down on the block's top, contact. Without more supports the block's translations along x and y and its rotation about z are free whatever the load (section 11.6, the check looks at supports and contacts only): refused before meshing with CAD_STRUCTURE_ANCHOR, reason contact_free, bodies [body7], free those three, the rotation about the block's centroid (5, 5, 10) mm as version 11 section 9 writes it. With symmetry on the two planes x = 0 and y = 0 (both bodies' faces there) it is held and solves: normal_force_n 1000 N and force_n (0, 0, -1000) N on body3 (1e-9). |
| CT8 | registered | A block held only through the contact, pulled up: contact_lifts with the translation along z | CT7's block held by the two symmetry planes, 1000 N up on its top. The check before the solve passes (every contact point counted as pressing holds z); after the solve no point presses and nothing holds the block along z: refused with CAD_STRUCTURE, reason contact_lifts, bodies [body7], free the translation along z (the planes hold the rest). |
| CT9 | registered | Other study kinds with a contact pair | Left empty until the user decides what a contact pair means in heat, electric, Joule, modes and thermo_structural studies (section 11.14); registered then, before the solve of those kinds. |
| CT10 | registered | Documents without a contact entry give every record bit for bit as before section 11 | Every wired case of the structural, physics, assembly, coupling and modes corpora is run on the main commit the contact solve starts from and on the contact build, with the same worker and mesher; every record's values, field and surface are equal bit for bit (section 11.3), the run ID and times excluded. |
| CT11 | registered | Two instances of one block stacked in contact in an assembly, the upper turned: as CT1 | An assembly of one part, a 10 x 10 x 5 mm steel block, placed twice: inst1 at the origin and inst2 turned 90 degrees about z and moved by (10, 0, 5) mm, so that it lies exactly on inst1 with its faces renamed by the turn. A contact between inst1:body3 and inst2:body3 (instance-qualified IDs, section 11.2), the side faces of both held by symmetry, inst1's bottom held, 10 MPa on inst2's top: CT1's values at both orders, gated at 1e-9, with the tag of the qualified IDs. |
| CT12 | registered | The refusals of sections 11.2 and 11.9: code, path and params | On CT1's document: a state 'sliding' is refused with CAD_SCHEMA at /interfaces/0/state; so is 'contact' in a version 16 document; a thermo_structural study with the contact pair with CAD_STRUCTURE, reason contact_kind; a run whose memory count is above its limit with contact_memory and its params, the limit set below the count the refusal itself reports (section 11.10 fixes no figure yet). contact_free and contact_lifts are CT7's and CT8's. contact_settle, contact_missed and the record check (reason contact) are the engine's and the server's own failures and are not made to happen here; their tests are theirs. |
| CT13 | registered | An imported two-layer strip with its layers in contact at order 2: against the independent code | tests/simcase/data/cad_step/truck_two_layer_strip.step imported (a quarter strip 20 x 2.5 mm, two 1 mm layers on a post), all steel, the layers in contact (lower the slave), symmetry on x = 0 and y = 0, the post's bottom held in z, 1 MPa on the upper layer's top; order 2 at h 0.5 mm. The contact's force is the pressure's (1e-9). The record's mesh solved again by cad_contact_reference.py: the largest displacement within 1e-3 (two discretizations of the same constraint on coincident nodes, which a pressed flat contact leaves nearly alike; 1e-3 leaves the engine its own pressure space), the area within one ring and the pressing vertices differing only next to the reference's boundary. Faces are named in words and found on the replayed model by the runner (the imported faces have no sketch names). |
| CT14 | registered | Every group also held by its own supports: the answer of a solve that counts only the supports | CT1's stack with body7's top moved by dz = -0.37143 um (CT1's top displacement) instead of the pressure, so that each body is held by its own supports: the pressure is then 10 MPa, everything as CT1 (1e-9). And CT6's T with its boss's top moved by dz = -0.001 mm besides dx = dy = 0 on the cap: held by its own supports, it is compared with the independent code on the same mesh (the largest displacement and the force within 1e-3, the area within one ring): section 11.6's same answer where the supports hold every group. |
| CT15 | registered | A vertical force at e from the base's middle: statics inside the base, contact_lifts outside | A steel plate 40 x 20 x 5 mm (body3, bottom held) with a steel T standing on it (body7): a stem 20 x 10 x 10 mm centred on the plate (its base, 200 mm2, the contact), a cap 40 x 10 x 5 mm on the stem and a boss 4 x 4 x 2 mm on the cap. The cap's top is held by dx = dy = 0, which holds the T against sliding and turning about z but leaves it free to tip about an axis in that face: only the contact holds it down and against tipping (section 11.6). 1000 N down on the boss, once with its centre at e = 6 mm from the middle of the base (half-width a = 10 mm) and once at e = 12 mm, beyond the base. Inside: the run solves, the contact's force is 1000 N (1e-9) with its centre at e (from field.contacts, within one edge), part of the contact may lift (reported). Outside: no equilibrium, refused with CAD_STRUCTURE, reason contact_lifts, bodies [body7] and the tipping rotation about y; the point of that rotation is not gated until the contract says which point it is. |
