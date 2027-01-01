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
| WR5 | registered | A closed solid that passes every kernel test while its kernel volume disagrees with its display volume (no warning path) | undecided: a maintainer decision. Now (fixture `s8_box_face_lift.step`, top plane 0.15 mm above its edges): no kernel test fails; opens without a warning; kernel and mesh volume 1015.0 mm³, display 1000.0 mm³, bounding box and area of the edges; \|ΔV\| / (A c) = 2.5 |
| JS1 | registered | Two bonded tubes at order 1: each body's surface stress at the joint, and no averaging across it | a value per body at every joint vertex; inner mean 222.35–358.16 MPa, outer 69.70–110.75 MPa; inner above outer at every joint vertex; per-body largest values unchanged |
| JS2 | registered | The same tubes at order 2 | inner mean 248.50–327.02 MPa, outer 77.90–101.12 MPa; separated as JS1 |
| JS3 | registered | One body: the record is the same to the bit as before the change | the inner tube alone equals main `35c223929`'s record to the bit |
| JS4 | registered | Only the changed records carry `analysis_adapter` 3 | 3 on JS1's record; JS3's unchanged |
