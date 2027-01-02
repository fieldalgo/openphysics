# Delamination of a 2D interface (`mechanics.cohesive2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_cohesive2d.md)

[Documentation home](../../README.md)

`mechanics.cohesive2d` follows the delamination of the interface between two regions of one `2d` component along a path
of controlled displacements, in plane stress or plane strain, per metre of depth. It calls
[`galerkin.cohesive_zone2d.solve_cohesive_zone_2d`](../galerkin/cohesive_zone2d.md) on P1 triangles: linear elastic
regions and a bilinear mixed-mode cohesive law with irreversible damage on every mesh edge the two regions share. It
runs from Python and the command line; Studio does not open it.

The example [`cohesive_double_cantilever_beam.json`](../../../examples/simcase/cohesive_double_cantilever_beam.json)
is an aluminium double cantilever beam 30 × 4 × 10 mm with a 10 mm crack, opened to 0.36 mm, closed to 0.12 mm and opened
to 0.4 mm in 24 steps (5,342 triangles, about 3 s). The force peaks at 9,609 N per metre of depth, and the crack grows
to 12.73 mm; on 0.125 mm elements instead of 0.3 mm, 9,568 N and 12.70 mm.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/cohesive_double_cantilever_beam.json"))
result.solution.force_per_depth        # (S,) N/m, one value per step
result.solution.delaminated_length     # (S,) m, the initial crack included
```

## Keys

`materials.<m>` gives `youngs_modulus` and `poisson_ratio` for each region. `mesh.element_size` is required;
`mesh.controls` can refine the interface. `physics.<n>`:

| Key | Meaning |
|---|---|
| `plane` | required: `"stress"` or `"strain"` |
| `interface` | required: `lower_region`, `upper_region`, `cohesive_stiffness` (such as `"1e7 MPa/mm"`), `cohesive_normal_strength`, `cohesive_shear_strength`, `mode_i_fracture_energy`, `mode_ii_fracture_energy` and `mixed_mode_exponent` (default 2) |
| `initial_cracks` | up to 20 segments `{"from": [x, y], "to": [x, y]}` along the interface, fully damaged at the start |
| `prescribed_displacement` | required: the supports, by component, every value zero |
| `load_pattern` | required: `{boundary: {"x": weight, "y": weight}}`. The force per depth P is a result; a boundary's share is P times its weight, spread evenly along it |
| `control_pattern` | required, the same form: the controlled displacement is the weighted sum of the boundaries' mean displacements |
| `control_displacement` | required: 1 to 500 lengths, one per step; they may rise, fall and rise again |
| `relative_tolerance`, `iteration_limit` | Newton's method; defaults 1e-8 and 30 |

The two arms of an open end are two boundaries. Name them with `boundary_tags`, as the example does with
`{"boundary": "upper.free_end"}` and `{"boundary": "lower.left"}`.

**A crack ends at a mesh node.** A crack end that is not on an interface node is refused (`E-DOMAIN`, with the nearest
node), because moving it would change the crack length. Draw a vertex at the tip: the example gives the upper region as a
polygon with a corner point at (10, 2) on its straight lower side.

Tractions, body forces, load factors, imposed motion and heat keys are refused by name, as are an interface without a
shared edge and a third region that touches it. The mesh may have 100,000 triangles.

**A path that stops.** When the engine finds no equilibrium for a step, the run fails with `E-PATH-STOPPED` at
`control_displacement`. The error carries the converged steps (`error.partial`), and `simcase run` saves them with
`complete` false and `stopped` in the summary. The message says how much of the interface
still holds in the last of them. Refine the interface or give smaller steps, or end the path before the interface comes apart.

The path also stops with `E-PATH-STOPPED` where the layers come apart completely and no support holds one of them, because the position of
that layer is then undetermined. End the path before that displacement, or give both layers a support.

## Results

`fields.npz` holds the mesh with the interface nodes twice, `interface_lower_edges` and `interface_upper_edges`,
`initial_damage`, and the engine's arrays: per step `control_displacement`, `force_per_depth`, `load_point_displacement`,
`damage` at both ends of each interface edge, `delaminated_length`, `process_zone_length`, the dissipated, external and
strain energies per depth and the iteration counts; at the last step `displacement`, `interface_separation` and
`interface_traction`, each as [sliding, opening]. `delaminated_length` is the summed length of the interface
edges' fully damaged parts, initial cracks included: not the position of a crack tip, and without the process zone ahead of it.
`summary.json` repeats the histories and gives `delaminated_length_increase`, what the last step adds to the initial cracks; with a component `depth` it adds
the totals in N and J. It also gives `relative_energy_imbalance`, (external work − strain energy − dissipated energy) /
external work after each step, and `warnings`, the engine's warnings: of a step that moves that balance by more than 5 % of the external work, of fewer than
two interface elements across the softening zone, and of [a crack that should have grown while nothing softened](../galerkin/cohesive_zone2d.md#a-crack-that-the-mesh-cannot-show),
as with elements far longer than that zone. Each is also a `W-ENGINE` in `diagnostics`, which `--strict` counts. The energy balance does not show a jump to another
equilibrium, whose energies balance too ([a run that does](../galerkin/cohesive_zone2d.md)): compare with a run in smaller
steps, above all where `delaminated_length` jumps in one step. A first step that already damages
the interface leaves out all it dissipates, because the work of a step is a trapezoid, which from the origin equals the
strain energy. The force and the damage are not affected; begin with a step that stays elastic when you need the work.

## Validation

Registered before the implementation (2026-12-23); tests in `tests/simcase/test_mechanics_cohesive2d.py`. The beam has
the engine page's material and arms (E = 70 GPa, ν = 0.3, plane strain, H = 2 mm, G_Ic = 300 N/m, G_IIc = 600 N/m,
N = 30 MPa, S = 42.4 MPa, K = 1e16 Pa/m); unless stated it is 60 mm long with a 20 mm crack. Measured on Linux, Python
3.12.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| C1 | the example: `simcase.run`, the command line's `fields.npz` and the engine called by the test on the saved mesh and interface | SHA-256 of every array identical | identical |
| C2 | the example twice in one process and once in a new one | bit-identical | identical |
| C3 | refusals by code and path, before any solve | all | all |
| D1 | propagation curve against beam theory P = [2(G_Ic E′I)^{3/2}/(3E′Iδ)]^{1/2}, δ = 0.8 to 1.2 mm, element size 0.25 and 0.125 mm | largest error ≤ 5 % | 4.03 %, 4.74 % |
| D1 | the same, both sizes | the error at 0.125 mm no larger than at 0.25 mm | **registered, not met**: 4.74 % > 4.03 % |
| D2 | external work − strain energy = dissipated energy at the last step, load on both arms: the example, and to 1 mm at 0.5 mm | ≤ 1 % of the external work | 0.07 %, 0.08 % |
| D2 | the same, load on the upper arm only | ≤ 1 % of the external work | 0.83 % at 3 mm (element size 0.25 mm), 0.90 % (0.5 mm) |
| D3 | end-loaded split (mode II), first step (1 µm, no damage), against C = (3a³ + L³)/(2E′H³) | ≤ 5 % | 0.12 % |
| D4 | the example: damage never falls; the force back at 0.36 mm against the force before unloading | ≤ 1e-6 relative | holds; 1.6e-12 |
| D5 | the first step's fully damaged length against the drawn 20 mm | ≤ 1e-9 m | 0 |

**D1.** Both largest errors are at the first compared step, 0.8 mm, where the crack has only begun to grow. From 0.9 mm
on the error falls with the mesh, from 0.65 % to 0.16 %; that reading was made after the result and does not change the
verdict. Next: compare the sizes from 0.9 mm on under a criterion registered before a new run, with 0.0625 mm as a third size.

**D2, one arm: two judgements.** The path fixed beforehand, to 1 mm, ends before the crack grows (imbalance 5e-5, little
evidence). A path to 3 mm, added after that result, lets it grow from 2.2 mm on:

| Element size, step | First judgement, engine before its correction | Second judgement, corrected engine: at the end, largest |
|---|---|---|
| 0.25 mm, 0.1 mm | 3.5 % at 3 mm, above the 1 % | −0.83 %, −0.83 %: met |
| 0.25 mm, 0.2 mm | 4.1 % at 3.1 mm, above the 1 % | −0.67 %, −0.67 %: met |
| 0.5 mm, 0.1 mm | stopped at 2.2 mm (steps of 0.05 and 0.2 mm) | −0.90 %, −0.97 %: met |

The threshold is unchanged. The engine had taken each substep's dissipated energy at its last mode mixity only, and its
snap-back control could leave the loading path; both were corrected between the two judgements
([engine page](../galerkin/cohesive_zone2d.md)). The other checks were run again on the corrected engine with the same
verdicts; D1's largest errors kept their printed digits.

The document changes none of this: it returns the engine's arrays bit for bit (C1). See also the engine's
[validation results](../galerkin/cohesive_zone2d.md#validation-results).

## Warning: arms that are too stiff

Linear triangles are too stiff in bending, and the arms of a delamination bend. With few of them through an arm the force comes out too large and the crack grows by another length. After the solve the document asks the
[stiffness estimate](../galerkin/stress_recovery.md#in-documents) for the arms at the last step and gives `W-P1-LOCKING` at `mesh.element_size` when its ratio is below 0.93. It names the way out: at least 8 triangles through an arm. A path that ends with less than 1 % of its largest force is not judged.

The shipped example has a ratio of 0.934 and no warning. Its errors against elements of 0.125 mm:

| Element size | Largest force | Force along the path, of the peak | Time |
|---|---|---|---|
| 0.5 mm, as shipped | +2.8 % | 4.0 % | 2 s |
| 0.25 mm | +0.4 % | 0.7 % | 3 s |
| 0.167 mm | +0.1 % | 0.3 % | 10 s |

The limit was set on 72 random documents (double cantilever beams, one arm loaded, end-loaded splits; 1 to 8 elements through the thinner arm): 1 of the 42 wrong ones has a larger ratio, 3 of the 30 others a smaller one. *Wrong* is a force more than 5 % of the peak off, or a growth more than 10 % and one element off,
against elements a quarter as long. It was then judged once on 80 new documents by criteria registered before. 67 could be judged; for the others the finer run took over 15 minutes, had too many triangles or too few elements in the softening zone.

| Check | Threshold | Measured |
|---|---|---|
| C1 wrong and without a warning of the mesh | ≤ 5 % | 0 of 44; 33 of them have no other warning of the mesh |
| C2 told although within 1 % in force and 3 % in growth | ≤ 10 % | **not decidable**: no document was that close; of the 23 that are not wrong, 1 is told (3.8 % off) |
| C3 the advised mesh is not wrong | ≥ 80 % | 42 of 44; one more took over 15 minutes |
| C4 time of the estimate over the solve | ≤ 2 % | 0.3 % in the median, 2.2 % in 1 of 67 (6 ms of 0.25 s): **registered, not met** |
| C4 the arrays with and without the estimate, the example at 0.5 and 1 mm | same bits | same |

For C2 a sample of finer meshes is needed; for C4 nothing is planned, as the excess is a millisecond. The two that the advice left wrong have 1.5 and 1.6 elements in the softening zone, which the engine's own warning tells.
In 3D the elements are quadratic: of 22 random documents 3 were wrong, all told by the engine's warning of the softening zone already, so `mechanics.cohesive3d` has no such warning.

## Limitations

- Look at `relative_energy_imbalance` before using a result: a large value means steps too large for the work integral or a
  solution that left the loading path. A small value does not show that the path was followed; a run in smaller steps does. A mixed-mode load, such as one arm alone, leaves up to 1 % here (D2).
- One interface, straight edges, small displacements, isotropic linear elastic regions, P1 triangles, zero supports.
- The interface must resolve the process zone; the summary gives the longest interface edge and the process zone length. With few
  elements across the softening zone the force saws and the run can stop ([engine limits](../galerkin/cohesive_zone2d.md#limits)): divide the path into
  more load steps to get past a stop, and use smaller interface elements for the accuracy.
- D1's finer level and D2's 1 mm paths take minutes and run only with `OPENPHYSICS_COHESIVE2D_FULL=1`; of the
  paths to 3 mm only the one at 0.5 mm is a test (slow).
- No independent tool was compared: none with this cohesive formulation under a permissive license was found for the
  engine either.
- Not run on macOS or Windows.
