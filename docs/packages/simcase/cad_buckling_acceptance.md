# CAD linear buckling acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_buckling_acceptance.md)

[CAD document version 17](cad_document_v17.md) · [CAD natural frequency acceptance](cad_modes_acceptance.md) · [CAD linear structures and thermal stress acceptance](cad_structure_acceptance.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the linear buckling of CAD parts (the study kind
`buckling`), as contract version 17 section 17 states it (claude/cad26-buckling `ff54121912`): the load factors
at which the loads, all multiplied by one factor, the weight included, make the part buckle, their shapes, the stress
at each factor against each body's own yield strength, and the refusals.

The corpus was registered on 2027-01-02, before any code of the solve, and expected values are not weakened later. It
is [`tests/simcase/cad_buckling_cases.json`](../../../tests/simcase/cad_buckling_cases.json) with 11 cases, written by
[`cad_buckling_values.py`](../../../tests/simcase/cad_buckling_values.py). All 11 are **wired**: they passed on the
solve (claude/cad26-buckling `90d5be7b3e`) on 2027-01-02, see [the run on the solve](#the-run-on-the-solve).
[`test_cad_buckling_corpus.py`](../../../tests/simcase/test_cad_buckling_corpus.py) checks that the file is what its
builder writes, that every gate is the rule below, that the one-dimensional column reproduces Euler's and Greenhill's
loads, and that every closed form fits its part (the independent solve on a structured mesh stands within half the cap
of it). The runner [`test_cad_buckling_runner.py`](../../../tests/simcase/test_cad_buckling_runner.py) has one
`test_case[<ID>]` per case and prints every value it judges. Like the other CAD runners it is skipped without the pinned
CAD worker and the compiled mesher, and a skip is not a pass; registered cases run only with
`OPENPHYSICS_BUCKLING_RUN_REGISTERED=1` (none is registered now).

## References

- **The independent solve on the record's own mesh**,
  [`cad_buckling_reference.py`](../../../tests/simcase/cad_buckling_reference.py): scikit-fem, quadratic tetrahedra on
  the record's vertices and tetrahedra, the prestress of the document's loads, the geometric stiffness of that
  prestress, and the generalized eigenproblem solved by ARPACK from a fixed start vector. It imports nothing of the
  solvers it checks. The supports and loads are the document's: fixed holds every component, symmetry the component
  normal to its face, a displacement the components it gives; pressures, forces and the weight of the study's
  acceleration with each material's density.
- **Closed forms**: Euler's fixed-free load with Timoshenko's shear correction (Cowper's coefficient of a rectangle,
  `10(1+ν)/(12+11ν)`, and of a thin tube, `2(1+ν)/(4+3ν)`); the wide plate in plane strain, `E/(1-ν²)` in bending;
  Greenhill's standing column, `q L³ = 7.837347 E I`.
- **The one-dimensional column**: Euler-Bernoulli with Hermite elements, fixed at the foot, for a stepped column and
  for a column under its weight and a top load. It gives Euler's load within 1e-9 and Greenhill's within 1e-6.

No gate is set from a result of the solve under test, and the server's own measurements (section 17.9) are not used.

## Gates

Fixed before any run:

| What | Gate |
|---|---|
| Each factor against the same-mesh independent solve | within 1e-6 (the two solve one matrix problem; the rest is the eigensolvers' tolerance) |
| The shapes of a group of equal factors against its | their spaces within 1e-4 rad (the largest principal angle, at the vertices) |
| A factor against a closed form or the one-dimensional column | twice the independent solve's own difference from it on the run's mesh, at least 0.1 % and at most 1 % |
| The two equal factors of a symmetric part | apart by at most twice the independent solve's own split on the run's mesh, at least 2e-4 and at most 1e-3 |
| Separated bodies against the runs listing each alone | each factor within 1e-6 (separate eigensolves) |
| `stress_at_factor_1_pa`, `stress_at_factor_pa` | `max_von_mises_pa` times the factor within 1e-12 (section 17.6) |
| `prestress` | the structural record of the same study at order 2 within 1e-9 of each value's scale (section 17.7) |

The floor keeps a mesh that happens to land on a closed form from gating at zero. The cap keeps a part the closed form
does not fit from passing: the corpus test checks, for each closed form, that the independent solve on a structured
mesh of the part stands within half the cap. If a mesh needs more than the cap, the case changes, not the gate.

The pair's floor, 2e-4, is twice the 8.4e-5 the independent solve split on one structured square column. On skfem's
2 x 2 x 40 tensor mesh it splits by 2.27e-4, and on Studio's h 5 mm tube mesh by 2.82e-4: a symmetric part's pair
splits with the mesh, not only with the solve. So the gate follows the independent solve's split on the run's mesh,
capped at 1e-3, and the corpus test checks the tensor mesh's split against half the cap.

## The closed forms against the independent solve

Measured by the independent solve before registration (2027-01-02):

| Part | Mesh | Against |
|---|---|---|
| Column fixed-free, 10 x 10 x 200 mm | structured 2 x 2 x 40, 3 x 3 x 60 | +0.314 %, +0.245 % from Euler with shear |
| | Studio h 5, 2.5 mm (1,947, 10,506 tetrahedra) | +0.248 %, +0.207 % |
| Wide plate in plane strain, 2 x 20 x 100 mm | structured 1,920, 6,480, 15,360 tetrahedra | +0.18 %, +0.11 %, +0.09 % |
| | Studio h 5, 2 mm | +0.339 %, +0.156 % |
| Stepped column, steel and aluminium | Studio h 5, 2.5 mm | -0.067 %, -0.117 % from the one-dimensional column (which leaves shear out) |
| Under its weight alone | structured 2 x 2 x 40, 3 x 3 x 60 | +0.18 %, +0.08 % from Greenhill |
| | Studio h 5 mm | +0.083 % |
| Weight and 50 MPa on top | structured 2 x 2 x 40, 3 x 3 x 60; Studio h 5 mm | +0.17 %, +0.09 %; +0.096 % from the one-dimensional column |
| Tube, the section its mesh has | Studio h 5, 2 mm | +0.171 %, -0.037 % |

## What is not registered, and why

- **`buckling_count`** (fewer positive factors than `count`) was not reached with `count` at most 40: a 20 mm cube,
  the stockiest part tried, already has 40 positive factors on structured meshes of 2 x 2 x 2 and 4 x 4 x 4 cells, and
  the number of positive factors grows with the mesh wherever a part is compressed.
- **A column pinned at both ends and a plate simply supported on its edges**: their closed forms need a loaded face that
  is also held, and version 11 allows one structural condition per face. The wide plate held normal on its sides
  (BU2) stands in for the second support; the thin plate (BU7) is judged against the independent solve on its own mesh
  only. An end plate on the plate could give a reference value, never a gate, and is not used.
- **`buckling_memory`**: the limit is the server's; no case sits near it.

## First run

On claude/cad26-listed-split-ls10 `60914573a6` (no buckling solve), every buckling run is refused `CAD_SCHEMA` at
`/studies/0/kind` (unknown study kind), and BU8 at `/materials/0/yield_strength` (unknown key): 11 cases fail, as
expected.

A dry run of the runner, in which a buckling study became an order-2 structural run plus a record made from the
independent solve, exercised every check on Studio's meshes: BU1 to BU9 passed every check; BU10 and BU11 need the
server's refusals. It says nothing about the solve under test. It did change two things before registration. BU6 first
compared the listed runs at 1e-8, now 1e-6, as separate eigensolves. BU8 first set steel beside aluminium, both
pressed, with strengths from a closed-form estimate of the mean stresses. The aluminium's largest stress at the first
factor (74.7 MPa at h 5 mm, 85.2 at 2.5 mm, at the bonded foot) stood within 1.6 times the steel's (119.4 and
123.6 MPa), so no one strength sat far from both.

## The run on the solve

On claude/cad26-buckling `90d5be7b3e` with the worker built from it, 2027-01-02: the runner and the corpus test gave 23
passed in 343.9 s, peak 3.6 GB, every check of BU1 to BU11 passed. Against the independent solve on the record's own
mesh, the 54 factors compared stood within 4.1e-9 of it (gate 1e-6) and the 33 shape spaces within 9.2e-8 rad (gate
1e-4); against the closed forms each factor stood where the independent solve did, to the digits printed (for example
BU1 +0.248 % and +0.207 %, BU3 +0.171 % and -0.037 %); `values.prestress` was the structural record's values exactly.
BU6's pair gave the listed runs' factors within 4.4e-11 of each other. BU8 warned for body3 only, with steel at 50 MPa,
and not at all with 400 and 20 MPa. Every refusal came with the code and params expected. BU3 took 141.9 s, BU1
52.9 s, BU4 43.4 s; the others 31 s or less.

## Cases

| ID | What |
|---|---|
| BU1 | A steel column 10 x 10 x 200 mm, fixed at its foot, 1 MPa on its top, at h 5 and 2.5 mm: the first two factors against Euler with shear (102.647); the two directions as a pair; the prestress as the structural record; the stress at each factor; against the independent solve, shapes of factors 1–2 and 3–4. |
| BU2 | A steel plate 2 x 20 x 100 mm standing as a column, its side faces held normal (symmetry): plane strain, Euler with `E/(1-ν²)` and shear (18.0711), at h 5 and 2 mm. |
| BU3 | A steel tube, outer radius 10 mm, wall 1 mm, 200 mm long: Euler with shear on the area and second moment of area measured from the record's tetrahedra (the straight-edged mesh's polygon), at h 5 and 2 mm. |
| BU4 | Steel and aluminium halves bonded in series: the stepped one-dimensional column (74.816). |
| BU5 | The column under its weight alone, acceleration 10,000 m/s² (Greenhill, 20.7998), then with 50 MPa on its top as well, every load growing with the factor (1.87977). |
| BU6 | Two separated steel columns, 200 and 150 mm: the pair's eight factors are the factors of the two runs listing each alone. |
| BU7 | A plate 40 x 100 x 2 mm pressed along its length: the independent solve on its own mesh only. |
| BU8 | Steel and a polymer (3 GPa) bonded side by side, only the steel pressed. Strengths set far from the independent solve's largest stresses at the first factor (steel 109.9 MPa, polymer 2.3 MPa at h 5 mm; 116.4 and 2.8 MPa at 2.5 mm). Steel 400 MPa and polymer 20 MPa give no warning; a check against the part's largest stress would warn. Steel 50 MPa gives a warning naming body3 only. |
| BU9 | The column under 200 MPa: first factor about 0.51, `W-BUCKLING-BELOW-LOAD` with the factor, and the answer stands. |
| BU10 | `CAD_STRUCTURE` refusals: order 1 and no order (`buckling_order`), a load that only pulls (`buckling_none`, `{reason, limit}`), no load (`buckling_no_load`), a displacement other than 0 (`buckling_displacement`, its condition ID), a contact pair (`contact_kind`). |
| BU11 | The reader: `element_shape` and `reference_kelvin` refused (`CAD_SCHEMA` at the key), `count` 0 and 41 (`CAD_RANGE`), `count` absent (`CAD_SCHEMA`). |

Each case's full expectation is its `expect_text` in the corpus.
