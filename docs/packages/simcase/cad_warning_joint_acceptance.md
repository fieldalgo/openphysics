# CAD warned import and joint stress acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_warning_joint_acceptance.md)

[CAD document version 16](cad_document_v16.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes cases for two changes decided on 2026-12-23, registered before the contract text and before any
implementation:

- **Warned import (WR):** a solid that passes the product's own checks and fails only kernel tests the contract lists
  opens with a warning naming those tests, when the document records acceptance. Every other case stays refused: no
  acceptance recorded, a test outside the list, or a kernel volume that disagrees with an independent one.
- **Joint stress (JS):** the surface stress of bonded bodies is kept per body instead of averaged across their joint;
  one-body records stay the same to the bit, and only the changed records carry `analysis_adapter` 3.

The corpus is [`tests/simcase/cad_warning_joint_cases.json`](../../../tests/simcase/cad_warning_joint_cases.json).
[`test_cad_warning_joint_corpus.py`](../../../tests/simcase/test_cad_warning_joint_corpus.py) recomputes the exact
stresses, the bounds and the mesh numbers without an implementation. The command syntax follows the contract once
it is written; the cases fix behaviour and numbers only.

## Two bonded tubes

Radii 10, 12.5 and 15 mm, Young's moduli 200 and 70 GPa, Poisson's ratio 0.3, 100 MPa inside, plane strain. With
u = A r + B / r in each tube, the radial stress −p at the bore and 0 outside, and displacement and radial stress
continuous at the joint, the von Mises stress is 403.84 MPa at the bore and, at the joint, 261.58 MPa inside and
96.30 MPa outside. Averaging across the joint shows about 180 MPa on both sides, whatever the mesh.

The bounds at the joint run from 0.85 times the exact joint value to 1.15 times the exact value one h inside the
body (order 1), and 0.95 to 1.05 times at order 2: a linear element's mean stands for a point within h of the
vertex, and 15 % and 5 % are the bounds registered beforehand in the stress-reading study for the joint. The mesh
is h = diagonal / 20 = 1.0794 mm with 16 pieces on the bore.

## Cases

| Case | Status | Title | Expected |
|---|---|---|---|
| WR1 | registered | A box failing only a listed kernel test opens with a warning when acceptance is recorded | fixture `s8_box_vertex_gap.step` (fails SmBrep tests #0 to #3 only); opens; the warning names every failed test in the import reply and in every run's record; volume 1000 mm³ (1e-6); closed |
| WR2 | registered | The same box, the document not recording acceptance: refused as today | `CAD_IMPORT` `invalid`, naming the failed tests |
| WR3 | registered | A closed solid failing a kernel test the contract does not list stays refused | `CAD_IMPORT` `invalid`, also with acceptance recorded; fixture `s8_box_vertex_gap_wide.step`, which also fails SmVertex test #1, failed by none of the six NIST files |
| WR4 | registered | A closed solid whose kernel volume disagrees with an independent volume stays refused | `CAD_IMPORT` `invalid`, also with acceptance recorded; fixture `s8_box_face_off.step` (fails SmBrep tests #0 to #3 only; kernel 1015.0 against display 1000.04 mm³, \|ΔV\| / (A c) = 2.49 against version 16 section 4.9's bound of 1) |
| WR5 | registered | A closed solid that passes every kernel test while its kernel volume disagrees with its display volume | decided (the user's decision, version 16 section 4.10): opens with and without acceptance recorded, accepts nothing, is not refused, and warns through the import entry's `volume_check` with `exceeds` true. Fixture `s8_box_face_lift.step`, top plane 0.15 mm above its edges: no kernel test fails; kernel 1015.0 mm³, display 1000.0 mm³, \|ΔV\| / (A c) = 2.5. Registered undecided on 2026-12-23 |
| JS1 | registered | Two bonded tubes at order 1: each body's surface stress at the joint, and no averaging across it | a value per body at every joint vertex; inner mean 222.35–358.16 MPa, outer 69.70–110.75 MPa; inner above outer at every joint vertex; per-body largest values unchanged |
| JS2 | registered | The same tubes at order 2 | inner mean 248.50–327.02 MPa, outer 77.90–101.12 MPa; separated as JS1 |
| JS3 | registered | One body: the record is the same to the bit as before the change | the inner tube alone equals main `35c223929`'s record to the bit |
| JS4 | registered | Only the changed records carry `analysis_adapter` 3 | 3 on JS1's record; JS3's unchanged |

## Runner and results on main

[`test_cad_warning_joint_runner.py`](../../../tests/simcase/test_cad_warning_joint_runner.py) runs every case on
Studio's server and the CAD worker, with the expectations above unchanged. WR documents are version 16 and record
acceptance with the import key `"accept": "kernel_check"` (version 16 section 4.9). The tests a refusal names are
read from its message and matched by class, number and name. WR1's accepted box is then run twice, once as steady
heat and once as a structural study, and both records must end with `accepted_bodies`. JS documents are built with
the stage 6b structure runner's builder. Each surface vertex belongs to the bodies of its triangles, and the joint
vertices are those at radius 12.5 mm. JS1's largest values per body and JS3's record are held as main `35c223929`'s,
measured on 2026-12-23. JS3's record is kept as its mesh digest plus numbers
([`cad_warning_joint_js3_record.json`](../../../tests/simcase/cad_warning_joint_js3_record.json)): every float of its
values and surface, and each solved array of the field and surface summarized by its largest magnitude, norm, sum and
values at eight indices. The mesh is compared to the bit. The solve's numbers are compared within rounding, 1e-10 of
each value, or of the largest load for loads, reactions and the force balance, and 1e-6 for the surface's 32-bit
arrays. The reason is that OpenBLAS picks a kernel per processor. Solved with the SkylakeX, Haswell, Zen and Nehalem
kernels, the same document and mesh differ by at most 3.3e-13 of a field's largest value and 5e-14 of a value, and the
force balance by about 1e-15 of the loads. A stiffness of condition near 1e6 rounds to about 1e-10. The stored
numbers are those of main `382636c12a` with the SkylakeX kernel, whose record has the same SHA-256 for `field`,
`values`, `surface` and `mesh` as main `35c223929`'s. WR5 must open
with the section 4.10 warning. The file is registered with the CAD worker files; it takes about 11 s, so no test
is on the slow list.

Measured on main `382636c12a` with its own worker, 2027-01-01 (all 9 pass):

| Case | Got |
|---|---|
| WR1 | opens with `accepted` SmBrep #0–#3, the same tests the refusal without the key names; volume 1000.0 mm³; both records end with `accepted_bodies` |
| WR2 | `CAD_IMPORT` `invalid`, naming SmBrep #0–#3 |
| WR3 | `CAD_IMPORT` `invalid` with and without the key, naming SmBrep #0–#3 and SmVertex #1 "Bad Vertex Gap" (not listed); the listing gives `acceptable` null |
| WR4 | `CAD_IMPORT` `invalid` with and without the key; the listing's `volume_check` ratio 2.493 (1015.0 against 1000.04 mm³) |
| WR5 | opens with and without the key, with no `accepted` and no refusal; `volume_check` ratio 2.500, `exceeds` true (kernel 1015.0 mm³, display 1000.0 mm³), in the listing and the import entry |
| JS1 | 57 joint positions, each with a value per body: inner mean 269.04 MPa, outer 91.52 MPa, inner above outer everywhere (by 161.95 MPa at least); largest values per body equal to main `35c223929`'s; `analysis_adapter` 3 |
| JS2 | 57 positions: inner mean 260.72 MPa, outer 95.98 MPa, inner above outer everywhere (by 163.07 MPa at least) |
| JS3 | with the SkylakeX kernel, `field`, `values`, `surface` and `mesh` equal to main `35c223929`'s to the bit; with Haswell, Zen and Nehalem the mesh is equal and the solve within rounding (at most 5.7 % of the gate); `analysis_adapter` 2 |
| JS4 | JS1 3, JS3 2 |

JS2's values differ from those the acceptance track measured on main `f9f85c7f9` (inner 272.22, outer 91.97 MPa). The
order 2 surface has since gained a `stress_reading` key, and its `field`, `values` and `surface` digests changed,
while its mesh did not. This is probably the later decision to read the order 2 surface stress as nodal values (`stress_reading`); that was not checked apart, before and after that change. Both sets of values are inside the registered bounds, so JS2's expectation is unchanged. JS1's and JS3's digests equal those of
`f9f85c7f9`.
