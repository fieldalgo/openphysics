# Delamination of a 3D interface (`mechanics.cohesive3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_cohesive3d.md)

[Documentation home](../../README.md)

`mechanics.cohesive3d` follows the delamination of the interface between two layers of one `3d` component along a path
of controlled displacements. It calls
[`galerkin.cohesive_zone3d.solve_cohesive_zone_3d`](../galerkin/cohesive_zone3d.md) on ten-node tetrahedra: linear
elastic regions and a bilinear mixed-mode cohesive law with irreversible damage on every mesh face the two layers share.
It runs from Python and the command line; Studio does not open it. The keys follow
[`mechanics.cohesive2d`](mechanics_cohesive2d.md).

| Example | Load | Size | Result |
|---|---|---|---|
| [`cohesive3d_double_cantilever_beam.json`](../../../examples/simcase/cohesive3d_double_cantilever_beam.json) | opening (mode I), 16 steps to 0.5 mm, back to 0 and up to 0.55 mm | 16 × 3 × 3 mm, 3,924 unknowns, about 12 s | peak 25.2 N, the crack grows by 5.1 to 5.4 mm |
| [`cohesive3d_end_loaded_split.json`](../../../examples/simcase/cohesive3d_end_loaded_split.json) | shear (mode II), 13 steps to 1.45 mm | 24 × 3 × 3 mm, 5,337 unknowns, about 16 s | the crack grows by 3.5 to 3.7 mm |

Both have a coarse mesh and a weak interface (15 MPa) to stay short, and model half of the width with a roller on the
middle plane: the force of the whole beam is twice the result.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/cohesive3d_double_cantilever_beam.json"))
result.solution.force                                  # (S,) N, one value per step
result.arrays()["delaminated_length_increase"]     # (S, 4) m, from the middle plane to the free edge
```

## Keys

`materials.<m>` gives `youngs_modulus` and `poisson_ratio` for each region. `mesh.element_size` is required.
`physics.<n>`:

| Key | Meaning |
|---|---|
| `interface` | required: `lower_regions` and `upper_regions` (lists of regions), `cohesive_stiffness` (such as `"1e7 MPa/mm"`), `cohesive_normal_strength`, `cohesive_shear_strength`, `mode_i_fracture_energy`, `mode_ii_fracture_energy` and `mixed_mode_exponent` (default 2) |
| `initial_cracks` | pairs `{"lower_region": .., "upper_region": ..}`: the whole surface the two regions share is fully damaged at the start |
| `supports`, `prescribed_displacement` | `fixed` or `roller` by boundary, or components, every value zero |
| `load_pattern` | required: `{boundary: {"x": weight, "y": weight, "z": weight}}`. The force P is a result; a boundary's share is P times its weight, spread evenly over it |
| `control_pattern` | required, the same form: the controlled displacement is the weighted sum of the boundaries' mean displacements |
| `control_displacement` | required: 1 to 500 lengths, one per step; they may rise, fall and rise again |
| `front` | optional: `growth_axis` (`"x"`, `"y"` or `"z"`) and `strip_count` (default 5, at most 50) |
| `relative_tolerance`, `iteration_limit` | Newton's method; defaults 1e-8 and 30 |

**Draw the crack as a region.** The interface is every face where a lower region meets an upper one; regions of the same
side stay joined. Draw a layer in two pieces, `cracked` and `bonded` in the examples, and name the pair that starts
separated. The crack front is then the edge between the pieces, and the mesh follows it. Name the two arms of an open end
with `boundary_tags`, such as `{"boundary": "cracked.x0"}`.

Tractions, body forces, load factors, imposed motion, contact and heat keys are refused by name, as are layers that do not
touch, a third region at the interface, and a crack that covers all of it.

**Size.** The mesh may have 100,000 displacement unknowns; a larger one is refused before the solve. The time grows fast:
30,800 unknowns and 25 steps took 12 minutes, 80,500 unknowns and 25 steps took 2 hours, each run on one core beside others.

**A path that stops.** When the engine finds no equilibrium for a step, the run fails with `E-PATH-STOPPED` at
`control_displacement`. The error carries the converged steps (`error.partial`), and `simcase run` saves them with
`complete` false and `stopped` in the summary. The message says how much of the interface
still holds in the last of them. Refine the interface or give smaller steps, or end the path before the interface comes apart.

The path also stops with `E-PATH-STOPPED` where the layers come apart completely and no support holds one of them, because the position of
that layer is then undetermined. End the path before that displacement, or give both layers a support.

**On a kept mesh.** `simcase.solve_cohesive3d(document, mesh)` solves on the mesh of `simcase.build_thermal3d_mesh`, with the same bits as
`simcase.run`. Its `on_step(done, count)` is called after each converged step; an exception it raises cancels the run.

## Results

`fields.npz` holds the mesh with the interface nodes twice, `interface_lower_faces` and `interface_upper_faces`,
`interface_axes`, `initial_damage`, and the engine's arrays: per step `control_displacement`, `force`,
`load_point_displacement`, `damage` at the three points of each interface face, `delaminated_area`, `process_zone_area`,
the dissipated, external and strain energies, `softening_zone_element_count` and the iteration counts; at the last step `displacement`,
`interface_separation` and `interface_traction`, each as [sliding_1, sliding_2, opening] in `interface_axes`.
`summary.json` repeats the histories and adds `delaminated_area_increase`, the area less the initial crack.

With `front`, the interface must be a plane parallel to a coordinate plane. Its width is divided into equal strips, and
each step gives `delaminated_length`, the area with damage 1 in a strip over the strip's width, its growth from the
initial crack, `process_zone_length`, and `front_spread`, the largest less the smallest length.

**Read these three with care.**

- *The delaminated area and length are not the position of the crack front.* They count damage 1 only. The process zone
  ahead of it (damage between 0 and 1) is not in them; it is about 3.5 mm long in the first example and 6.3 mm in the
  second.
- *A strip gives a mean over its width*, not the front at a point.
- *`relative_energy_imbalance` does not show that a result stayed on the loading path.* It is (external work − strain
  energy − dissipated energy) / external work after each step. A solution that moved to another equilibrium can balance.
  Compare the force and the area with a run in smaller steps.

`warnings` repeats the engine's warnings: of a step that breaks the energy balance, of [a crack that should have grown while nothing
softened](../galerkin/cohesive_zone2d.md#a-crack-that-the-mesh-cannot-show), as with elements far longer than the softening zone, and of an interface with fewer than
about two elements across the zone where the traction falls to zero, where the force can depend on the element size and
on the steps. That number is `softening_zone_element_count`, per step (`null` in the summary while nothing softens) ([engine page](../galerkin/cohesive_zone3d.md)). A first step that already damages the interface leaves out all it
dissipates, because the work of a step is a trapezoid; begin with a step that stays elastic when you need the work.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

Registered before the implementation (2026-12-23); tests in `tests/simcase/test_mechanics_cohesive3d.py`, and
for D1 and D3 at 1.5 mm in `test_mechanics_cohesive3d_propagation.py`, marked slow. The propagation
runs D1 to D4 use the engine page's material and arms (E = 70 GPa, ν = 0.3, H = 2 mm, width 20 mm, half of it modelled,
G_Ic = 300 N/m, G_IIc = 600 N/m, N = 30 MPa, S = 42.4 MPa, K = 1e16 Pa/m) on a 45 mm beam; D1 at 1 mm, D4
and the two runs of D2 with the load on the upper arm were run once, outside the test suite. Their reference is 3D linear elastic fracture mechanics solved with scikit-fem, with the crack front moved
until the energy release rate is uniform along it; the results of the engine on regular meshes were known when the
thresholds of D1 and D4 were set. Measured on Linux, Python 3.12.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| C1 | `simcase.run`, the command line's `fields.npz` and the engine called by the test on the saved mesh | SHA-256 of every array identical | identical |
| C2 | twice in one process and once in a new one | bit-identical | identical |
| C3 | refusals by code and path, before any solve | all | all |
| C4 | the same mesh 100 mm further along each axis | force and damage within 1e-9 | holds |
| C5, C7, C8 | names, units and components of the arrays; the engine's warnings passed on; the strips and their growth | all | all |
| C6 | splitting the mesh: volume and area; node count | 1e-12; exact | holds |
| D1 | double cantilever beam (20 mm crack), load for openings of 0.97 to 1.6 mm, element size 1.5 mm | error ≤ 8 % | 1.48 % |
| D1 | the same, 1 mm | error ≤ 5 % | 0.76 % |
| D1 | the same, both sizes | the error at 1 mm no larger than at 1.5 mm | 0.76 % against 1.48 % |
| D2 | external work − strain energy = dissipated energy at the last step, load on both arms, 1.5 mm | ≤ 1 % of the external work | 0.06 % |
| D2 | the same, load on the upper arm only | ≤ 1 % of the external work | 0.42 % |
| D2 | the upper arm only, against steps of half the size | force and area within 1 % | force within 4e-9 %, area equal |
| D3 | end-loaded split (26 mm crack), 1.5 mm: compliance of the first step (1 µm, no damage) | ≤ 5 % | 0.47 % |
| D3 | the same, load for displacements of 1.95 to 2.1 mm | ≤ 5 % | 0.72 % |
| D4 | front of the double cantilever beam, 1 mm, 5 strips, at two openings: each strip less the mean of all, against the reference | ≤ 1 mm, the middle ahead of the edge | 0.07 mm at 1.05 mm, 0.12 mm at 1.30 mm; the middle ahead at both |
| D4 | ν = 0: `front_spread` | ≤ 1 mm | 0.33 mm |
| D5 | the first example: damage never falls; the force back at 0.5 mm | ≤ 1e-6 relative | holds |
| D6 | the document in metres and in millimetres | arrays within 1e-9 | holds |

All registered criteria are met. With ν = 0 the arms do not curve across the width, so the front should be nearly
straight; the `front_spread` of 0.33 mm (0.44 mm at 1.5 mm) is about what the mesh alone adds. Do not read smaller
differences between strips as the shape of the front. In D4 the strips are those of the load step nearest to the opening at
which the reference crack has a mean length of 24 mm and 27 mm.

The document changes none of this: it returns the engine's arrays bit for bit (C1). See also the engine's
[validation results](../galerkin/cohesive_zone3d.md#validation).

## Limitations

- One interface with one law, small displacements, isotropic linear elastic regions, zero supports.
- Supports and loads act on whole boundaries, not on lines or points, and the control cannot be the opening at the crack
  mouth. An end-notched flexure test, with its three rollers, cannot be written; the end-loaded split is the mode II case.
- A path past the complete separation needs supports that hold both layers on their own.
- The interface must resolve the process zone: use at least four elements along the direction of growth and compare two
  sizes. The summary gives the longest interface edge; the warning above comes only below about two elements.
- Only cracks with straight edges drawn with boxes were tested.
- No independent tool with this cohesive formulation was compared.
- Not run on macOS or Windows.
