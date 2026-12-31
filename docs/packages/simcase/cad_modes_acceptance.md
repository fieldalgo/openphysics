# CAD natural frequency acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_modes_acceptance.md)

[CAD document version 17](cad_document_v17.md) · [CAD linear structures and thermal stress acceptance](cad_structure_acceptance.md) · [CAD coupled physics acceptance](cad_coupling_acceptance.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the natural frequencies and mode shapes of a CAD
part (the study kind `modes`), as the draft of [contract version 17](cad_document_v17.md)
(`claude/cad17-base` at `51534d69b8`, section 8 as made precise in `0bd25c05bd` and `96c97c3c27`) states in its section 8.

The corpus was registered on 2026-12-31, before any code of version 17's solve. Expected values are not weakened
later. It is [`tests/simcase/cad_modes_cases.json`](../../../tests/simcase/cad_modes_cases.json) with 12 cases,
written by [`cad_modes_values.py`](../../../tests/simcase/cad_modes_values.py). A case stays **registered** until a
runner runs it through Studio's operations and the server's routes and it passes; it is then **wired**
(12 wired, 0 registered). [`test_cad_modes_corpus.py`](../../../tests/simcase/test_cad_modes_corpus.py) checks that
the file is what its builder writes, recomputes every expected value from
[`cad_modes_oracle.py`](../../../tests/simcase/cad_modes_oracle.py), independently of any implementation of
version 17 and of `galerkin.structural_modes3d`, and checks the oracle against independent computations.

## Independent values

- **Axial modes of a bar (MO1, MO4, MO6, MO11): closed forms.** With Poisson's ratio 0 and its four sides held by
  symmetry, a bar has exactly the one-dimensional axial modes: `f_n = (2n − 1) c / (4L)` held at one end,
  `n c / (2L)` held at both, `c = √(E/ρ)`. Every other mode varies across the section and lies above
  `c_s / (2b)`, far above the compared ones, so the lowest modes of the list are the axial ones. Two bonded bars in
  series solve `Z₁ cos(k₁L₁) cos(k₂L₂) = Z₂ sin(k₁L₁) sin(k₂L₂)`, `Z = A√(Eρ)`, which gives MO1's bar for equal
  materials. Two separated bars, each held (MO11), have the two lists together. The held-free bar's effective mass along it is `8 / ((2n − 1)² π²)` of its mass, which the corpus
  test also integrates numerically.
- **Bending (MO2, MO3, MO12): Timoshenko's beam.** The roots of Huang's closed frequency equation of the
  clamped-free Timoshenko beam, with Cowper's shear coefficient `10(1 + ν)/(12 + 11ν)`, found by Brent's method in
  scalar arithmetic, so that they do not depend on the BLAS kernel. A 4 × 4 boundary determinant derived on its own
  in the corpus test has the same roots (within 7.7·10⁻¹⁴ in floats, to every digit at 50 digits), and a
  one-dimensional quadratic element solve of the beam's two equations is within 8.8·10⁻⁸ of them at 200 to 800
  elements. The beam approaches Euler–Bernoulli for a slender beam. Until 2026-12-31 the references came from that
  element solve, whose shift-invert rounding differs between BLAS kernels (8.1·10⁻⁸ on MO2's first mode).
- **The clamp in three dimensions (MO2, MO5).** The beam leaves out how a held face holds the section's Poisson
  contraction. [`studies/cad_modes_reference_values.py`](../../../studies/cad_modes_reference_values.py) measures
  it on MO2's cantilever with scikit-fem 12.0.2 (BSD-3-Clause) straight ten-node tetrahedra on its own structured
  meshes. The extrapolated three-dimensional frequencies are 0.14 % to 0.23 % above the beam's, and at most 0.54 %
  at 5 mm, so MO2's 1 % leaves room for the route's own error. The record is
  [`cad_modes_cantilever3d.json`](../../../tests/simcase/reference_values/skfem/cad_modes_cantilever3d.json): tool
  version, generator hash, mesh hashes and values. Near MO5's size its own error is at most 3.6·10⁻⁴.
- **The same mesh (MO8).** [`cad_modes_reference.py`](../../../tests/simcase/cad_modes_reference.py) solves a
  record's own mesh again with scikit-fem's `ElementTetP2` on its tetrahedra: the stiffness with an order 2 rule,
  the consistent mass with an order 4 rule (both exact), every node of a held face's triangles held. The mesh is
  the run's, so nothing of it is stored. [`test_crosscheck_skfem_cad_modes.py`](../../../tests/simcase/test_crosscheck_skfem_cad_modes.py)
  checks this solve against MO1's frequencies, its mass `ρV` exactly and MO6's effective masses, and checks MO5's
  premise that half the cantilever with a symmetry plane finds the whole's bending modes in z.

**Criteria.**

1. Axial modes of a bar meet their closed forms and converge at the element order.
2. Supports act as section 3 says: symmetry keeps the symmetric modes, held faces hold every node.
3. Bending meets Timoshenko's beam; equal frequencies of a symmetric section stay equal.
4. Bonded bodies of different materials, effective masses and masses meet their closed forms.
5. Loads take no part, and a run repeats bit for bit.
6. An imported part agrees with an independent code on the same mesh.
7. A model that cannot be solved is refused with the contract's code, path and params.
8. A sweep's points are single runs.

**Before the solve.** The gates are those of section 8, with these readings fixed on 2026-12-31 before any run:
MO1, MO4 and MO11 hold the bars' sides by symmetry with ν = 0, since otherwise the one-dimensional forms do not
hold. MO1 gates each mode's order on its own "at sizes where rounding does not reach it": where the mode's error at
both sizes of the last pair is above 100 times that run's `relative_rounding` for it. The third mode, expected near
10⁻⁵ at the finest order 2 size, must be so gated. The first, expected near 10⁻⁸ there, may fall under that floor and
is then reported. MO6 reads the effective mass with e moving every node, held ones included, as section 4 says.

**Limits.** MO9 does not make the engine refuse on its own (section 5's `CAD_STRUCTURE` `reason` `modes`: a
residual, rounding above 10 % or modes it cannot separate): no registered part is known to cause it, and the engine's
own tests cover it. The refusal of a version 17 file by a version 16 reader is in the readers' shared fixtures
(section 9). MO9's document checks give the same code and path as those fixtures (`tests/simcase/cad_v17_modes.json`
of the readers' part). MO8 compares only what it can read: a record whose mesh it cannot read whole is reported as
not compared.

## First run

The runner [`test_cad_modes_runner.py`](../../../tests/simcase/test_cad_modes_runner.py) ran the 12 cases on
2026-12-31 on a merge of the contract base (`96c97c3c27`) with the solve and the readers of version 17, not yet on
main. Eight met every gate and are wired: MO2, MO3, MO4, MO5, MO6, MO7, MO11 and MO12. Their largest measured
errors were 2.67e-3 against the beam's 1 % (MO2), a pair split of 7.8e-6 against 1e-3 (MO3), 7.7e-6 (MO4),
2.1e-5 (MO5), 1.8e-5 (MO6) and 4.9e-5 (MO11) against 1e-3; MO7's frequencies were the same bit for bit, and
MO12's first frequency was 125.16 Hz with W-P1-LOCKING. Four did not pass. MO8, MO9 and MO10 were changed as
below, each in its own commit, ran again and passed, and are wired; MO1 stays registered with its gates unchanged:

- MO1: on the held-free bar each mode's error fell at order 1.01 to 1.06 at order 1 (gate 1.7) and 3.05 to 3.10
  at order 2 (gate 3.4) between the last two sizes, and lower on the held-held bar;
  the errors at 5 mm at order 2 were within 1e-4. The meshes at these sizes do not
  halve their edge with h (102, 962 and 5307 tetrahedra at h 10, 5 and 2.5 mm), and on the measured mean edge
  the held-free orders are 1.22 to 1.28 and 2.83 to 2.88, still under the gates.
- MO8: the part has two planar faces at the least z, and the case's words named one. With both held, the six
  frequencies agree with scikit-fem on the same mesh within 5.2e-15 (run on the final engine of the
  solve). The case now holds every planar face at the
  least z (a coordinator decision; the gate is unchanged), and passed when run again.
- MO9: the studies of the memory and record-size items left the order out, so they ran at order 1: the memory
  check gave element_order 1 where the item expects 2, and the record (14721 nodes, 120 x nodes = 1.8e6) was
  under the 5e6 limit and was not refused. Both studies now set element_order 2, with the expectations unchanged
  (a coordinator decision). Run again, all 16 items are refused as registered: the memory item with 292746
  unknowns and 53871 MB against 200 MB, the record item with 11755080 values against 5e6.
  On the solve's final engine section 6's estimate before meshing has its coefficients (they were 0 when the
  items were registered, so the order of the two memory refusals could not be seen), and at 200 MB it refuses
  first, with `CAD_MESH_LIMIT` `memory` (estimate 2,735 MB). That item now expects this refusal. The count after
  meshing is reached by a blunt block instead, whose count is above the estimate after meshing: 30 x 30 x 30 mm,
  steel, its start held, order 2 at h 2 mm (19,249 tetrahedra), at 1,650 MB, refused with `modes_memory`,
  85,668 unknowns and 2,064 MB counted, against 1,245 MB by the estimate after meshing. MO9's cantilever cannot
  reach it: its count is under that estimate at every size tried (h 2, 1.5 and 1 mm). The codes, the gates and
  every other item are unchanged (a coordinator decision).
- MO10: the sweep's summary has an element_order column before mode_1_hz, which section 4 did not list. The rule
  is version 16 section 15.5's (first, where the study writes it); the contract now says so (`3d8441fdae`) and the
  case expects it (a coordinator decision). Run again, each of the three points equals its single run bit
  for bit.

### MO1's order after the first run

MO1's misses were checked three ways before its expectation changed; the verdicts were fixed before the checks
ran, and [`studies/cad_modes_convergence_causes.py`](../../../studies/cad_modes_convergence_causes.py) runs them.

- (a) Each of the twelve runs (two end conditions, two element orders, three sizes) solved again by scikit-fem
  12.0.2 on the record's own mesh: the frequencies agree within 1.85e-13 (verdict 1e-9). The solve is right.
- (b) The mesher's coarsest mesh split evenly, each tetrahedron into eight, and solved by the engine and by
  scikit-fem on every level (they agree within 8.8e-13). Between the first and second divisions the orders are
  1.750 to 1.771 at order 1 (gate 1.7) and 3.688 to 3.738 at order 2 (gate 3.4), both ends; between the second and
  third, 1.79 to 1.80 and 3.60 to 3.63. The gates hold, so the shortfall comes from the mesher's family of meshes.
- (c) The mesher's next finer pair: at order 1, h 2.5 to 1.25 mm, the orders are 1.71 to 1.75 held-free and 1.66
  to 1.75 held-held; at order 2, h 5 to 2.5 mm, 2.44 to 2.54 held-free and 2.68 to 3.02 held-held, every error
  above 100 times its rounding.

Halving the mesher's size gives 5.5 to 6.1 times the tetrahedra rather than 8, with other shapes, so the
mesher's sizes do not show the order. From 2026-12-31 (a maintainer decision) MO1 reads the order on the even
divisions of its coarsest mesh, with the same gates (1.7 and 3.4, the rounding floor of 100 times), and at the
mesher's sizes requires that the error falls at every step and, at order 2, ends within 1e-4. The decision applies
to MO1 alone. Run so, MO1 met every gate and is wired. **Limitation:** at order 2 the error on the mesher's own meshes falls at an order of 2.4 to 3.0
between h 5 and 2.5 mm, not 4; the frequencies there are still within 1.3e-6 of the closed forms.

## Cases

| ID | Status | Title | Expected |
|---|---|---|---|
| MO1 | wired | A bar's axial frequencies converge at the element order to (2n - 1) c / 4L and n c / 2L | A 10 x 10 x 100 mm bar along z, E 200 GPa, nu 0, rho 7850 kg/m3, its four sides held by symmetry, first start held (held-free), then start and end held (held-held). With nu 0 and the sides held the three-dimensional bar has the one-dimensional axial modes f_n = (2n - 1) c / (4 L) and n c / (2 L), c = sqrt(E / rho) = 5047.5 m/s: 12618.86, 37856.58, 63094.31 Hz and 25237.72, 50475.45, 75713.17 Hz. Every other mode varies across the section and lies above c_s / (2 b) = 178458 Hz, so the three lowest modes of the list are the axial ones and are compared by rank, each on its own. The mesher's sizes, order 1 at h 10, 5, 2.5 mm and order 2 at h 20, 10, 5 mm: each mode's relative error falls at every step, and at order 2 all three are within 1e-4 at 5 mm. The order is read on even divisions, because the mesher does not divide a mesh evenly when the size is halved: the mesher's coarsest mesh (h 10 mm at order 1, h 20 mm at order 2) and that mesh split twice, each tetrahedron into eight (scikit-fem's MeshTet.refined; the supports chosen on the box's planes), solved by simcase.solve_structural_modes3d. On the last pair of these three levels each mode's error falls at order at least 1.7 at order 1 and 3.4 at order 2 (a frequency's error goes as h^2 at order 1, h^4 at order 2). Section 8 gates the order where rounding does not reach it: a mode's order is gated where its error at both levels of the pair is above 100 times that solve's relative_rounding for the mode, and the third mode must be so gated (the first may fall under the floor and is then reported). Until 2026-12-31 the order was read between the last two of the mesher's sizes; the first run missed it there, as the acceptance page reports. The sizes were chosen from the closed form's expected error (one-dimensional quadratic elements, relative error near (k h)^4 / 2880, checked on scikit-fem's structured meshes in test_crosscheck_skfem_cad_modes.py), not from any run of the engine. values.mass_kg is rho V = 0.0785 kg. |
| MO2 | wired | A slender cantilever's first two bending pairs at order 2 are within 1 % of Timoshenko's beam | A 200 x 10 x 5 mm steel cantilever (x along it, 10 mm in y, 5 mm in z; E 200 GPa, nu 0.3, rho 7850), side/left held, order 2 at h 2.5 mm, count 4. Timoshenko's beam with Cowper's shear coefficient 10 (1 + nu) / (12 + 11 nu) gives bending in z 101.8725 and 636.5606 Hz and in y 203.4459 and 1260.3364 Hz (cad_modes_oracle.py, Huang's closed frequency equation, to rounding). The four lowest modes are these two pairs in the order z, y, z, y; each mode's axis is the axis of its largest effective mass, and each frequency is within 1 % of the beam's. The beam leaves out the clamp's hold on the section's Poisson contraction: an independent three-dimensional solve of the same part (scikit-fem P2 on structured meshes, reference_values/skfem/cad_modes_cantilever3d.json) is above the beam by 0.23 %, 0.14 %, 0.23 %, 0.15 % (z, y, z, y, extrapolated), and by at most 0.54 % at 5 mm, so the gate holds that difference with room for the route's own discretization. |
| MO3 | wired | A square cantilever's two bending modes of a pair are equal within 1e-3, and a repeated run repeats | A 200 x 10 x 10 mm steel cantilever, side/left held, order 2, count 4, at h 5 then 2.5 mm. A square section bends alike in y and z, so modes 1 and 2, and 3 and 4, are pairs; on an unstructured mesh they split a little. At 2.5 mm \|f2 - f1\| / f1 and \|f4 - f3\| / f3 are at most 1e-3 (the 5 mm run is reported only). The run at 2.5 mm repeated on the same document gives the same frequencies bit for bit (section 4: the record fixes a mode's sign so that a run repeats; equal frequencies are compared as frequencies). Timoshenko's beam is reported beside them, 203.4459 and 1260.3364 Hz, not gated. |
| MO4 | wired | Two bonded bars of steel and aluminium in series: the roots of tan(k1 L1) tan(k2 L2) = Z1 / Z2 | A 10 x 10 mm steel bar 60 mm long (body3, start held) with an aluminium bar 40 mm long bonded on its end (body7, free end), both nu 0 and all eight sides held by symmetry, order 2 at h 5 mm, count 3. The one-dimensional modes: u = sin(k1 z) in the steel, cos(k2 (L - z)) in the aluminium, equal displacement and force at the joint, so tan(k1 L1) tan(k2 L2) = Z1 / Z2 (section 8; the oracle solves it as Z1 cos(k1 L1) cos(k2 L2) = Z2 sin(k1 L1) sin(k2 L2), with no poles) with Z = A sqrt(E rho), body 1 the held steel: 16369.28, 35519.54, 63197.39 Hz, each within 1e-3. Both bodies' other modes lie above 178 kHz (MO1's bound). With equal materials the equation gives MO1's held-free bar exactly, which the corpus test checks. Each body's mass_kg is rho V. |
| MO5 | wired | Half the cantilever with a symmetry plane finds the whole's symmetric modes within 1e-3 | MO2's cantilever whole (y from 0 to 10 mm) and its half (y from 0 to 5 mm, side/top at y = 5 held by symmetry), both order 2 at h 2 mm. The half keeps only the modes symmetric about y = 5: bending in z (the three lowest, 102, 638 and 1779 Hz in the independent solve), not bending in y or torsion, whose motion crosses the plane. Each of the half's three frequencies has a frequency in the whole's list of six within 1e-3, and each of the half's modes has its largest effective mass along z. The two runs are on different meshes, so the gate holds their two discretization errors; the size is chosen so that the independent solve's own error there is at most 3.6e-04 (the stored record's 100 x 5 x 3 level). |
| MO6 | wired | The held-free bar's effective masses along it are 8 / ((2n - 1)^2 pi^2) of its mass | MO1's held-free bar at order 2 and h 5 mm. Section 4's effective mass (phi^T M e)^2 / (phi^T M phi), e the unit motion of every node along z, over values.mass_kg is 8 / ((2n - 1)^2 pi^2) for mode n: 0.810569, 0.090063, 0.032423, each within 1e-3; along x and y at most 1e-6 of the mass (7.85e-8 kg, an absolute bound); and the shares along each axis sum to at most 1 (section 4's check). The continuum share counts the held nodes in e, as section 4 says (every node); an e over the free nodes alone differs near the support by about (h / L)^2. |
| MO7 | wired | A pressure takes no part in a modes study: the frequencies are those without it, bit for bit | MO2's cantilever, side/left held, a 1 MPa pressure on side/top, a structural study and a modes study (count 4, order 2) on one document, h 2.5 mm. The structural study runs. The modes record lists the pressure's ID in values.unused_loads. With the pressure removed, the modes study runs again on the same mesh (its mesh_key is the same) and gives the same frequencies bit for bit, with no unused_loads key (section 4: only when there are any), and values.mass_kg is rho V = 0.0785 kg. Then side/left is held by a displacement support instead, all three components, first with dx = dy = dz = 0 and then with dx = 0.1 mm: the body vibrates about the displaced position, and in this linear study the frequencies are those with the value 0, bit for bit (section 3). |
| MO8 | wired | An imported STEP part at order 2 agrees with scikit-fem on the same ten-node mesh within 1e-6 | tests/simcase/data/cad_step/truck_quarter_tube.step (one solid, 15 x 15 x 8 mm, a quarter of a tube) imported, steel, every planar face whose points all have the least z held (the file splits that plane into two faces, and both are held), order 2 at h 2 mm, count 6. The record's mesh is solved again by cad_modes_reference.py: scikit-fem 12.0.2 ElementTetP2 on the record's tetrahedra with straight edges (section 3), the stiffness with an order 2 rule and the consistent mass with an order 4 rule (both exact), every node of the held faces' triangles held (vertices and edge midpoints), and the six lowest frequencies by shift-invert. Each of the record's six frequencies is within 1e-6 of the reference's; the two codes solve the same algebraic problem, so they differ by rounding only. The mesh is the run's, not stored: a change of the mesher (or of its kernel or platform) changes both sides alike. The runner writes the SHA-256 of the mesh it solved; if the record's mesh cannot be read whole (its nodes, its tetrahedra and the held faces' triangles), the case is reported as not compared, never as passed. |
| MO9 | wired | The refusals of sections 2, 3 and 5: code, path and params | Each item starts from MO2's cantilever (steel, side/left held) unless it names another start, changes what it lists, and is refused with exactly that code and path (document checks) or params (run checks); a params value written as a phrase is computed by the runner as it says. Section 5's CAD_STRUCTURE reason modes (the engine's own refusals) is not made to happen here: the engine's tests cover it. The refusal of a version 17 file by a version 16 reader belongs to the readers' shared fixtures (section 9). |
| MO10 | wired | A sweep of the cantilever's thickness: each point's frequencies are those of a single run, bit for bit | MO2's cantilever with its thickness (extrude2 depth) swept over 4, 5 and 6 mm, the modes study of count 4 at order 2, h 2.5 mm. Each point's values.modes equal, bit for bit, those of a single run of the document with that depth, and the sweep's summary has the columns element_order (the study writes it; version 16 section 15.5), mode_1_hz to mode_4_hz, then mass_kg (section 4). |
| MO11 | wired | Two separated bars of different length, each held: the list is both bars' frequencies together | MO4's two bars (steel 60 mm, body3; aluminium 40 mm, body7; 10 x 10 mm, nu 0, all eight sides held by symmetry) with their touching faces separated, body3 held at its start and body7 at its end, so each is held at one end and free where they touch (section 3: a separated contact transfers nothing). The list is the two bars' held-free frequencies together: steel (2n - 1) c / (4 L), c = 5047.5 m/s, L 60 mm, and aluminium, c = 5091.8 m/s, L 40 mm; the four lowest are 21031.44, 31823.44, 63094.31, 95470.33 Hz, each within 1e-3 at order 2, h 5 mm, count 4. Every other mode lies above 178 kHz. |
| MO12 | wired | The slender cantilever at order 1 carries W-P1-LOCKING, and its first frequency is too high | MO2's cantilever (200 x 10 x 5 mm steel, side/left held) at order 1, h 2.5 mm, count 2. Four-node tetrahedra are far too stiff in bending (section 3), so values.warnings has an entry with the code W-P1-LOCKING (section 4), and the first frequency is above MO2's beam reference, 101.8725 Hz (Timoshenko, bending in z). |
