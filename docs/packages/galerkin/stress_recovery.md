# Too stiff linear cells (stress recovery)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/stress_recovery.md)

Linear triangles and tetrahedra are too stiff in bending and in nearly incompressible materials: deflections come out too
small, by up to 80 %, on a mesh that looks fine. `galerkin.stress_recovery` estimates by how much, from the stress of the
solution itself. It changes no result, and the solvers do not call it.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.mesh import rectangle_mesh
from galerkin.stress_recovery import linear_cell_stiffness

mesh = rectangle_mesh(10.0, 1.0, 20, 2)                                     # 2 cells through the height
held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["left"]) for c in (0, 1)}
result = solve_elasticity(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="stress",
                          prescribed_displacement=held, traction={"right": (0.0, -1e6)})
stiffest = linear_cell_stiffness(mesh, stress=result.stress, youngs_modulus=200e9, poisson_ratio=0.3, plane="stress")[0]
stiffest.deflection_ratio                                                   # 0.51: about half the true deflection
```

On a `Mesh3D` give the (T, 3, 3) stress and no `plane`. Isotropic materials as numbers or `{region name: value}`;
on a `Mesh3D` an `elasticity_tensor`, a (6, 6) matrix or `{region name: matrix}`, takes the place of the two constants.
Every connected body gets its own `LinearCellStiffness` (ratio, cells, root mean square stress, largest Poisson ratio, held
share and
[uneven ratio](#an-even-strain-that-hides-the-rest)), the stiffest first. Pass the `displacement` too when a body may move without strain: its stress is then only rounding, and
its ratio 1.

Give `held_nodes`, a boolean per node, where nodes have every displacement component prescribed. The strain of a cell with only such
nodes is given, not solved for: one layer of cells between two held faces has a uniform stress and a ratio of 1 however wrong it is.
Those cells are left out of the ratio, and `held_share` is their part of the body's elastic energy, 1 when all its cells are.

## The estimate

The stress σ of a linear cell is constant. It is averaged to the nodes by volume, within each material, and interpolated
back linearly to σ* (Zienkiewicz and Zhu, 1987). With U the elastic energy of σ and e that of σ* − σ,

```
ratio = 1 − e/U   (not below 0)
```

It has no fitted constant. What it is a ratio of depends on what drives the solution:

| Driven by | `ratio` estimates |
|---|---|
| loads | computed / true deflection at the loads |
| prescribed displacements only | true / computed reaction, so the reaction is 1/ratio times too large |
| thermal strain | true / computed elastic energy of the stress; the deflection is usually closer |

### An even strain that hides the rest

A voltage stretches a piezoelectric layer evenly, with 95 to 99 % of the energy of a strip whose passive plate is soft. The bending that
matters is in the rest, and the `ratio` stays above 0.98 with a deflection 0.6 of the true one. `uneven_ratio` leaves the even part out: it is
1 − e/(U − Ū), with Ū the energy of each region's mean stress. A pull hides the bending of a structure in the same way: with 60 MPa along a
strip two cells thick and 1 MPa across it, `ratio` is 0.98 and `uneven_ratio` 0.53, where the strip bends 0.55 of the true amount.

It sees one more error. **A strip that should only stretch turns sideways** on linear tetrahedra, from its clamped end on, most of all where every
cell is cut in the same direction. On such a mesh a bar
8 × 1 × 1 mm of PZT-4 under 100 V gets 96 nm longer, and its end moves 132, 72, 28 and 9 nm sideways with 1, 2, 4 and 8 elements through the
thickness; on the mirrored mesh it moves the other way. The piezoelectric kinds use the number with a limit of 0.86
([what was measured](../simcase/piezoelectric_static3d.md#limits)), the static documents of structures with [0.92](#in-documents).

## Validation

True values are from second-order cells, on the same or a finer mesh, or from Timoshenko's beam. The formula was chosen
after seeing these cases.

| Case | True | Estimate |
|---|---|---|
| 2D cantilever, 1 / 2 / 4 / 8 cells through | 0.23 / 0.54 / 0.82 / 0.95 | 0.24 / 0.51 / 0.82 / 0.95 |
| the same, end pushed down: true / computed reaction | 0.23 / 0.54 / 0.82 / 0.95 | 0.24 / 0.51 / 0.82 / 0.95 |
| 3D bar, 1 / 2 / 4 cells through | 0.35 / 0.55 / 0.83 | 0.46 / 0.63 / 0.85 |
| 3D wide arm on a block, L bracket, portal, 1 cell | 0.31 / 0.33 / 0.41 | 0.33 / 0.31 / 0.57 |
| 3D block bonded below, ν 0.3 / 0.49 / 0.499 / 0.4999 | 0.95 / 0.78 / 0.46 / 0.19 | 0.95 / 0.80 / 0.46 / 0.21 |
| plane strain cantilever, 8 cells, ν 0.49 / 0.4999 | 0.61 / 0.03 | 0.63 / 0.46 |
| layer 100 times stiffer in mid-body, 2 / 4 cells in it | 0.71 / 0.91 | 0.69 / 0.91 |
| L-shaped domain pulled, 4 / 8 / 16 cells per leg | 0.85 / 0.95 / 0.99 | 0.87 / 0.96 / 0.99 |
| plate with a notch 1/4 / 1/16 of a unit wide and 1 deep | 0.95 / 0.99 | 0.96 / 0.99 |
| block on a support patch 2 / 8 cells wide | 0.91 / 0.98 | 0.95 / 0.98 |
| bimetal strip heated, 1 / 2 / 4 cells per metal: stress energy (deflection 0.61 / 0.94 / 0.98) | 0.52 / 0.83 / 0.94 | 0.74 / 0.88 / 0.95 |

Tests: `tests/galerkin/test_stress_recovery.py`, `tests/simcase/test_stiff_cells_diagnostic.py`. The estimate takes 1.1 to
1.4 % of the solve on 10,000 to 160,000 triangles and about 2.5 to 3 % on 25,000 to 64,000 tetrahedra.

## A design of varying stiffness

In a design of topology optimization the stiffness changes from cell to cell, and the stress with it, so its jumps say nothing. `design_stiffness(mesh,
displacement=…, youngs_modulus=…, poisson_ratio=…)` takes the jumps of the strain instead, averaged at the nodes with the stiffness as the weight. On
a body of one stiffness it is the ratio above. It gave about half of the true error on random designs (0.95 for a true 0.88 in 2D; 0.77, 0.89 and 0.46 for 0.68,
0.80 and 0.34 in 3D), so [topology documents](../simcase/mechanics_topology2d.md#what-a-run-says-about-its-design) warn below 0.9625.

## A periodic cell

`recovered_cell_tensor(mesh, result, …)` takes the result of [`homogenize_elasticity` or `homogenize_conductivity`](homogenization.md) and the material
values of that call, and gives the effective tensor with the estimated error taken off. The energy of the jumps is taken for every pair of unit loads,
with averages across the sides of the cell, so the inverse, with the engineering constants, can be read from it too.
`recovered_cell_expansion(mesh, result, …)`, with the pair of `homogenize_elasticity_and_expansion`, does the same for the linear expansion of a 3D cell: the jumps of the unit loads are paired with
those of the free heated cell.
[Homogenization documents](../simcase/homogenization.md#the-mesh-warning) use it; the check on random cells is there.

## In documents

A static `mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d` or `mechanics.thermoelastic3d`
document on linear cells reports `W-P1-LOCKING` after the solve when the ratio of a connected body is below 0.96. For thermal stress, swelling and `mechanics.contact2d` the limit is 0.9, and 0.95 from a Poisson ratio of 0.45 on, where the estimate is too mild. The message
gives the percentage and names second-order cells or a finer mesh as the remedy; for a Poisson ratio of 0.45 or more it adds
that the material is nearly incompressible. `mechanics.contact2d` does the same for each of its bodies, at the step with the largest stress;
there only a finer mesh helps. So does [`mechanics.cohesive2d`](../simcase/mechanics_cohesive2d.md#warning-arms-that-are-too-stiff), at its last step. `mechanics.hyperelasticity3d` at `element_order` 1 is judged by its second Piola–Kirchhoff stress. `"accept": {"W-P1-LOCKING": "reason"}` in the physics entry acknowledges it. A body
that expands freely (stress below 1e-3 of E α ΔT) or moves without strain is not judged, nor are ten-node tetrahedra.

**A bending or a weak section hidden in an even strain** is reported from the same solution: a body is told as well when its `uneven_ratio` is below 0.92
and the jumps hold more than 0.5 % of its whole energy. The message gives the share: the bending can be that much too small, while the largest deflection, where the even strain makes it, can be much less wrong. Without that floor a bar pulled between held ends, which is right, would be
told too. The rule holds for triangles and tetrahedra, isotropic and orthotropic, and not for thermal stress or swelling, where it was not measured. The limits, 0.96 as well, were chosen on
earlier samples and judged on new ones (2026-12-24), against second-order cells on the same mesh, by the largest difference at any node over the largest
displacement: bars pulled, bent, pressed and held on rollers, steps, holes, notches, L-shapes, blocks loaded on a patch, solids of a thin and a thick part, all in `mechanics.elasticity2d` and `mechanics.elasticity3d`. In
`mechanics.hyperelasticity3d` an independent review had 15 bodies more than 10 % off, and by its stored ratios none stays silent. In `mechanics.contact2d`, 157 beams and blocks
pressed by a cylinder, against finer meshes: all 36 whose force was more than 10 % off were told, and 9 of the 74 within 2 %, mostly beams that bend too little while the
cylinder's lowest point lies between two nodes. The limit 0.96 told 21 of them and missed no fewer, so it is not used there.

| Criterion | 3D | 2D |
|---|---|---|
| more than 10 % off without a word: at most 8 % | 6 of 173 | 3 of 82 |
| the same by the ratio alone with the limits before, 0.9 and 0.95 | 75 of 173 | 28 of 82 |
| within 2 % and told: at most 5 % | 3 of 45: **registered, not met** | 0 of 176 |
| shipped examples with a new warning: none | none | none |

The three are steps pulled at the thin end, 1.6 to 2.0 % off, told for their `uneven_ratio`; the limit 0.96 added none. Next: nothing is planned; on the sample before it was 1 of 44.
With 0.9 in place of 0.96, 17 of the 173 were silent, 14 of them ribbed plates, of which now 3 of 33 are. A ratio from 0.9 to 0.96 names the deflection along the loads only: a plate with ribs at 0.945, pushed in its plane,
moved 54 % too little out of it. Between 2 and 10 % off, 53 of 110 and 45 of 98 are told.

Cells with every node held are left out. `W-P1-LOCKING` says that they cannot be judged when they hold more of a body's energy than
the limit of thermal stress allows as an error (0.1 or 0.05), or when a body has no stress at all because only held nodes take its loads. It asks for at
least 4 cells between the held faces. `mechanics.contact2d` and the dynamic solves do not look for such cells.

| Judged on new samples, criteria fixed before (2026-12-24) | Measured |
|---|---|
| one layer of tetrahedra between held faces, pressed or sheared, isotropic and orthotropic: more than 10 % wrong without a word: none | 0 of 111; the largest error is 98 % |
| of the one-layer bodies told, at most 10 % are within 2 % | 14 of 160, all pressed: a uniformly strained pad is right and is told as well |
| a block with a one-layer flange: more than 10 % wrong without a word: at most 5 % | 1 of 67 |
| no new warning on the shipped examples and the pages' own | none |
| documents with one layer: warned; displacement and stress unchanged | 68 of 68, bit for bit |

The second-order cells of the same one layer were still more than 10 % wrong in 22 of 60 bodies. The sample of the third row was
redrawn once because its fine mesh held another face, and the rule on loads that only held nodes take was added after a first run of
the last row, which was then judged on new documents.

A 3D document with an orthotropic material takes the stricter limit, 0.95, for thermal stress and swelling throughout. `mechanics.hygrothermal3d` on linear cells
is judged at the study time with the largest stress among those whose [moisture uptake](../simcase/moisture3d.md#keys) the mesh
resolves; at the others `W-EXPOSURE-MESH` says that a bending can come out too small.

The orthotropic rule was chosen on 40 random blocks and 24 bars. Criteria were then fixed and judged on others (2026-12-24): 80 blocks with
turned material axes, pressed, sheared or heated between held faces, 2 to 5 cells along the shortest side, against cells a third as
long; 54 bars, 1 to 6 cells through, against ten-node tetrahedra on the same mesh (6 more were too large for that); 60 swelling
strips, isotropic and orthotropic, against `element_order` 2.

| Criterion | Measured |
|---|---|
| more than 10 % off without a word: at most 2 %, none above 20 % | 2 of 127, 10.0 and 11.9 %, sheared blocks with `poisson_ratio` near its bound. In 22 of the 60 swelling strips only `W-EXPOSURE-MESH` speaks |
| more than 5 % off without a word: at most 15 % | 6 of 154 |
| a warning where the error is below 2 %: at most 5 % | 0 of 23 |
| the stated shortfall is within 0.5 to 2 times the true one in at least 85 % (blocks under load and bars) | 62 of 64 |
| no warning on uniform strain | 0 of 60 documents, `poisson_ratio` up to 1e-6 of its bound |
| isotropic documents: estimates and warnings; all arrays and summaries | unchanged, bit for bit in 48 documents |
| no new warning on the shipped examples and the pages' own | none |
| at most 5 % more solve time | 0.5 to 1.3 % (8,000 to 26,000 nodes) |

Blocks are judged against finer linear cells, which are too stiff themselves, so their true errors are larger. Near the bound of
`poisson_ratio` linear cells stay too stiff on much finer meshes, and the message says so.

## Limits

- **Two or three layers between held faces are judged too mildly.** Of 78 such bodies 38 were more than 10 % wrong, up to 54 %, and 20 of
  these, up to 24 % wrong, had no warning; the estimate is about 0.4 of the error. With four layers 16 of 60 were more than 10 % wrong, and all were told.
- **Two numbers per connected body.** Where most of the uneven energy too sits in a part that is well resolved, a badly resolved one
  goes unnoticed: a plate with a rib, held at both ends and pushed in its plane, was 30 % off without a word at a ratio of 0.99.
- **Too mild where it matters most.** Below 0.8 the ratio can be up to 0.2 too high, and more when a nearly incompressible
  body bends (0.46 for a true 0.03). A block pressed over half its top at ν = 0.499 has a true 0.78 and gets 0.91.
- It judges the energy, not the stress at a point: peak stresses at corners and notches need their own mesh study.
- Around 0.96 it can go either way: the answer is then about 4 % off, or more where the load does not point along the movement.
- Pressure, traction and body force count alike; transient, modal, 3D contact and explicit solves are not judged.
