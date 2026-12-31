# CAD natural frequency acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_modes_acceptance.md)

[CAD document version 17](cad_document_v17.md) · [CAD linear structures and thermal stress acceptance](cad_structure_acceptance.md) · [CAD coupled physics acceptance](cad_coupling_acceptance.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the natural frequencies and mode shapes of a CAD
part (the study kind `modes`), as the draft of [contract version 17](cad_document_v17.md)
(`claude/cad17-base` at `51534d69b8`) states in its section 8.

The corpus was registered on 2026-12-31, before any code of version 17's solve. Expected values are not weakened
later. It is [`tests/simcase/cad_modes_cases.json`](../../../tests/simcase/cad_modes_cases.json) with 10 cases,
written by [`cad_modes_values.py`](../../../tests/simcase/cad_modes_values.py). A case stays **registered** until a
runner runs it through Studio's operations and the server's routes and it passes; it is then **wired**
(0 wired, 10 registered). [`test_cad_modes_corpus.py`](../../../tests/simcase/test_cad_modes_corpus.py) checks that
the file is what its builder writes, recomputes every expected value from
[`cad_modes_oracle.py`](../../../tests/simcase/cad_modes_oracle.py), independently of any implementation of
version 17 and of `galerkin.structural_modes3d`, and checks the oracle against independent computations.

## Independent values

- **Axial modes of a bar (MO1, MO4, MO6): closed forms.** With Poisson's ratio 0 and its four sides held by
  symmetry, a bar has exactly the one-dimensional axial modes: `f_n = (2n − 1) c / (4L)` held at one end,
  `n c / (2L)` held at both, `c = √(E/ρ)`. Every other mode varies across the section and lies above
  `c_s / (2b)`, far above the compared ones, so the lowest modes of the list are the axial ones. Two bonded bars in
  series solve `Z₁ cos(k₁L₁) cos(k₂L₂) = Z₂ sin(k₁L₁) sin(k₂L₂)`, `Z = A√(Eρ)`, which gives MO1's bar for equal
  materials. The held-free bar's effective mass along it is `8 / ((2n − 1)² π²)` of its mass, which the corpus
  test also integrates numerically.
- **Bending (MO2, MO3): Timoshenko's beam.** A one-dimensional quadratic element solve of Timoshenko's two
  equations with Cowper's shear coefficient `10(1 + ν)/(12 + 11ν)`. It agrees with itself from 200 to 1600 elements
  within 3·10⁻⁷ (its rounding) and approaches Euler–Bernoulli for a slender beam.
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
MO1 and MO4 hold the bars' sides by symmetry with ν = 0, since otherwise the one-dimensional forms do not hold.
MO1's order gate at order 2 is read on the third mode only, whose finest error is expected near 10⁻⁵, while the
first two are expected near 10⁻⁸, where the engine's rounding can be of the same size. MO6 reads the effective mass
with e moving every node, held ones included, as section 4 says.

## Cases

| ID | Status | Title | Expected |
|---|---|---|---|
| MO1 | registered | A bar's axial frequencies converge at the element order to (2n - 1) c / 4L and n c / 2L | A 10 x 10 x 100 mm bar along z, E 200 GPa, nu 0, rho 7850 kg/m3, its four sides held by symmetry, first start held (held-free), then start and end held (held-held). With nu 0 and the sides held the three-dimensional bar has the one-dimensional axial modes f_n = (2n - 1) c / (4 L) and n c / (2 L), c = sqrt(E / rho) = 5047.5 m/s: 12618.86, 37856.58, 63094.31 Hz and 25237.72, 50475.45, 75713.17 Hz. Every other mode varies across the section and lies above c_s / (2 b) = 178458 Hz, so the three lowest modes of the list are the axial ones and are compared by rank. Order 1 at h 10, 5, 2.5 mm: each mode's relative error falls at order at least 1.7 between 5 and 2.5 (a frequency's error goes as h^2 at order 1, h^4 at order 2). Order 2 at h 20, 10, 5 mm: the third mode's error falls at order at least 3.4 between 10 and 5, and all three are within 1e-4 at 5 mm. The order of the first two modes at order 2 is not gated: their error at 5 mm is expected near 1e-8, where the engine's own rounding (relative_rounding) can be of the same size. values.mass_kg is rho V = 0.0785 kg. |
| MO2 | registered | A slender cantilever's first two bending pairs at order 2 are within 1 % of Timoshenko's beam | A 200 x 10 x 5 mm steel cantilever (x along it, 10 mm in y, 5 mm in z; E 200 GPa, nu 0.3, rho 7850), side/left held, order 2 at h 2.5 mm, count 4. Timoshenko's beam with Cowper's shear coefficient 10 (1 + nu) / (12 + 11 nu) gives bending in z 101.8725 and 636.5606 Hz and in y 203.4459 and 1260.3364 Hz (cad_modes_oracle.py, to within 3e-7). The four lowest modes are these two pairs in the order z, y, z, y; each mode's axis is the axis of its largest effective mass, and each frequency is within 1 % of the beam's. The beam leaves out the clamp's hold on the section's Poisson contraction: an independent three-dimensional solve of the same part (scikit-fem P2 on structured meshes, reference_values/skfem/cad_modes_cantilever3d.json) is above the beam by 0.23 %, 0.14 %, 0.23 %, 0.15 % (z, y, z, y, extrapolated), and by at most 0.54 % at 5 mm, so the gate holds that difference with room for the route's own discretization. |
| MO3 | registered | A square cantilever's two bending modes of a pair are equal within 1e-3, and a repeated run repeats | A 200 x 10 x 10 mm steel cantilever, side/left held, order 2, count 4, at h 5 then 2.5 mm. A square section bends alike in y and z, so modes 1 and 2, and 3 and 4, are pairs; on an unstructured mesh they split a little. At 2.5 mm \|f2 - f1\| / f1 and \|f4 - f3\| / f3 are at most 1e-3 (the 5 mm run is reported only). The run at 2.5 mm repeated on the same document gives the same frequencies bit for bit (section 4: the record fixes a mode's sign so that a run repeats; equal frequencies are compared as frequencies). Timoshenko's beam is reported beside them, 203.4459 and 1260.3364 Hz, not gated. |
| MO4 | registered | Two bonded bars of steel and aluminium in series: the roots of Z1 cos a cos b = Z2 sin a sin b | A 10 x 10 mm steel bar 60 mm long (body3, start held) with an aluminium bar 40 mm long bonded on its end (body7, free end), both nu 0 and all eight sides held by symmetry, order 2 at h 5 mm, count 3. The one-dimensional modes: u = sin(k1 z) in the steel, cos(k2 (L - z)) in the aluminium, equal displacement and force at the joint, so Z1 cos(k1 L1) cos(k2 L2) = Z2 sin(k1 L1) sin(k2 L2) with Z = A sqrt(E rho): 16369.28, 35519.54, 63197.39 Hz, each within 1e-3. Both bodies' other modes lie above 178 kHz (MO1's bound). With equal materials the equation gives MO1's held-free bar exactly, which the corpus test checks. Each body's mass_kg is rho V. |
| MO5 | registered | Half the cantilever with a symmetry plane finds the whole's symmetric modes within 1e-3 | MO2's cantilever whole (y from 0 to 10 mm) and its half (y from 0 to 5 mm, side/top at y = 5 held by symmetry), both order 2 at h 2 mm. The half keeps only the modes symmetric about y = 5: bending in z (the three lowest, 102, 638 and 1779 Hz in the independent solve), not bending in y or torsion, whose motion crosses the plane. Each of the half's three frequencies has a frequency in the whole's list of six within 1e-3, and each of the half's modes has its largest effective mass along z. The two runs are on different meshes, so the gate holds their two discretization errors; the size is chosen so that the independent solve's own error there is at most 3.6e-04 (the stored record's 100 x 5 x 3 level). |
| MO6 | registered | The held-free bar's effective masses along it are 8 / ((2n - 1)^2 pi^2) of its mass | MO1's held-free bar at order 2 and h 5 mm. Section 4's effective mass (phi^T M e)^2 / (phi^T M phi), e the unit motion of every node along z, over values.mass_kg is 8 / ((2n - 1)^2 pi^2) for mode n: 0.810569, 0.090063, 0.032423, each within 1e-3; along x and y at most 1e-6 of the mass; and the shares along each axis sum to at most 1 (section 4's check). The continuum share counts the held nodes in e, as section 4 says (every node); an e over the free nodes alone differs near the support by about (h / L)^2. |
| MO7 | registered | A pressure takes no part in a modes study: the frequencies are those without it, bit for bit | MO2's cantilever, side/left held, a 1 MPa pressure on side/top, a structural study and a modes study (count 4, order 2) on one document, h 2.5 mm. The structural study runs. The modes record lists the pressure's ID in values.unused_loads. With the pressure removed, the modes study runs again on the same mesh (its mesh_key is the same) and gives the same frequencies bit for bit, with no unused_loads key (section 4: only when there are any). |
| MO8 | registered | An imported STEP part at order 2 agrees with scikit-fem on the same ten-node mesh within 1e-6 | tests/simcase/data/cad_step/truck_quarter_tube.step (one solid, 15 x 15 x 8 mm, a quarter of a tube) imported, steel, its planar face at the least z held, order 2 at h 2 mm, count 6. The record's mesh is solved again by cad_modes_reference.py: scikit-fem 12.0.2 ElementTetP2 on the record's tetrahedra with straight edges (section 3), the stiffness with an order 2 rule and the consistent mass with an order 4 rule (both exact), every node of the held face's triangles held (vertices and edge midpoints), and the six lowest frequencies by shift-invert. Each of the record's six frequencies is within 1e-6 of the reference's; the two codes solve the same algebraic problem, so they differ by rounding only. The mesh is the run's, not stored: a change of the mesher changes both sides alike. |
| MO9 | registered | The refusals of sections 2, 3 and 5: code, path and params | Each item starts from MO2's cantilever (steel, side/left held) unless it names another start, changes what it lists, and is refused with exactly that code and path (document checks) or params (run checks); a params value written as a phrase is computed by the runner as it says. Section 5's CAD_STRUCTURE reason modes (the engine's own refusals) is not made to happen here: the engine's tests cover it. The refusal of a version 17 file by a version 16 reader belongs to the readers' shared fixtures (section 9). |
| MO10 | registered | A sweep of the cantilever's thickness: each point's frequencies are those of a single run, bit for bit | MO2's cantilever with its thickness (extrude2 depth) swept over 4, 5 and 6 mm, the modes study of count 4 at order 2, h 2.5 mm. Each point's values.modes equal, bit for bit, those of a single run of the document with that depth, and the sweep's summary has the columns mode_1_hz to mode_4_hz then mass_kg (section 4). |
