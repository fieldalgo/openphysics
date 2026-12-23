# Effective properties of a periodic unit cell (homogenization documents)

**English** | [한국어](../../locales/ko/pages/packages/simcase/homogenization.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](homogenization_tutorial.md).

Four document types compute the effective stiffness or thermal conductivity of a periodic microstructure from one unit
cell: fibres, vias, layers, filled composites. They call
[`galerkin.homogenization`](../galerkin/homogenization.md) on P1 triangles or tetrahedra. They run from Python and the
command line; Studio opens the 2D ones on its [2D physics page](workspace.md#2d-physics-topology-optimization-and-periodic-cells) and
the 3D ones on the [3D model page](studio_3d.md#periodic-cells).

| Type | Component | Result |
|---|---|---|
| `mechanics.homogenization2d` | `2d` | plane stiffness (3 × 3) in Pa on [xx, yy, xy] |
| `thermal.homogenization2d` | `2d` | in-plane conductivity (2 × 2) in W/(m K) |
| `mechanics.homogenization3d` | `3d` | stiffness (6 × 6) in Pa on [xx, yy, zz, yz, xz, xy] |
| `thermal.homogenization3d` | `3d` | conductivity (3 × 3) in W/(m K) |

Shear strains are engineering strains (γ = 2ε).

```sh
python -m simcase example homogenization_fiber_composite -o fiber.json
python -m simcase run fiber.json -o fiber
```

```python
from simcase import Document, run

result = run(Document.load("fiber.json"))
result.tensor                 # (3, 3) Pa
result.solution.stress        # (3, T, 3) Pa, one row per unit strain
```

The other examples are [`homogenization_via_sheet.json`](../../../examples/simcase/homogenization_via_sheet.json)
(`thermal.homogenization2d`) and
[`homogenization_layer_stack.json`](../../../examples/simcase/homogenization_layer_stack.json)
(`mechanics.homogenization3d`).

## Keys

The document has a version 1 geometry block with one component. `materials.<m>` gives `youngs_modulus` and
`poisson_ratio`, or one constant isotropic `thermal_conductivity`. In a `mechanics.homogenization3d` document the
materials may also give `linear_expansion_coefficient` and `thermal_conductivity`: a property that every material of the cell
gives has its effective value in the result, and one that only some give is noted (`I-UNUSED-PROPERTY`). `mesh.element_size` is required. `physics.<n>`:

| Key | Meaning |
|---|---|
| `cell` | required. `"whole"`: the component's domain is the cell. `"mirrored_quarter"` (2D) or `"mirrored_octant"` (3D): the domain is reflected about its upper sides, and the result is the cell |
| `plane` | required by `mechanics.homogenization2d` only: `"strain"` or `"stress"` |

The entry takes no loads, supports or temperatures: the solver applies the unit macroscopic strains or temperature
gradients itself. Such keys are refused by name.

## Which cell to draw

The solver ties each boundary node to the node opposite it, so opposite sides need matching nodes:

- **A whole 2D cell gets them**, with one exception below. Where the sides come out alike, that mesh is used. Where they do not, the cell is
  meshed again with [paired sides](../meshine/overview.md#paired-sides). The log says so, and `cell_sides.mesh` in the
  summary is `paired` instead of `as_meshed`. The same drawing can go either way at different element sizes.
- **The exception: parts drawn a hair apart.** Where the two parts of an inclusion meet opposite sides between about 3e-9
  and 2e-6 of the cell's size apart, the mesh often cannot be made, and the cell is refused. Give both the same coordinate,
  to the last digit.
- **An inclusion that crosses a side needs its other part at the opposite side.** The cell is repeated as drawn. A circle
  on the left side alone is solved with a material boundary where the copies meet. It is not refused, because layers
  drawn across the cell meet the same way and are correct. `cell_sides.material_change_share` gives the share of the
  sides normal to x and to y where the two materials that meet differ: 0 for a drawing that continues, 1 for layers
  along that axis. The log warns of a share above 0 only when the cell was meshed again; look at the summary otherwise.
- **3D stacks of layers** (one `layers` feature) matched on every mesh tried.
- **A whole 3D cell with an inclusion** (cylinder, sphere, box) did not match on any mesh tried.
- **A mirrored cell always matches.** It needs a microstructure symmetric about the cell's mid lines or planes. Draw the
  lower quarter or octant, or keep the whole symmetric cell as the domain: its reflection is then 2 × 2 or 2 × 2 × 2
  cells of the same lattice, with the same effective tensor at four or eight times the size. The second way also takes
  cylinders and spheres, which a 3D octant would have to cut.

A refusal (`E-CONTRACT` at `physics.<n>.cell`) states how many nodes have no partner. In 2D it is left for a cell that
cannot be meshed with paired sides either. In 3D the boundary triangles of
opposite faces are compared as well; the engine alone checks only the nodes.

The cell must be filled: a void region, or a domain the features do not fill, is refused. Give a void a material of
small stiffness or conductivity. The full cell may have 500,000 unknowns in 2D and 110,000 in 3D (`E-MESH-COUNT`).

## Results

`fields.npz` holds the full cell's mesh and

- `elasticity_tensor`, `displacement` (one periodic fluctuation per unit strain, zero mean) and `stress` per element, or
- `thermal_conductivity`, `temperature` (one fluctuation per unit gradient) and `heat_flux` per element.

A 3D stiffness result whose materials give the thermal properties also has `linear_expansion_coefficient` (six components in
1/K, engineering shear), `free_expansion_displacement` and `free_expansion_stress` (the cell heated by 1 K without mean
stress), and `thermal_conductivity` (3 × 3). The rest of the result does not change.

`summary.json` adds the tensor by rows, `component_order`, the cell's size, each region's material and fraction, and
`relative_asymmetry`, max |C − Cᵀ| / max |C|. The exact tensor is symmetric, so this shows rounding: it is below
1e-12 in the checks below and grows with a very large contrast between the materials (1.2e-5 was seen at 1e10:1).

**A mesh that is too coarse** makes the tensor's diagonal entries and the moduli in its inverse too large, or, where flat faces cut off a stiff curved
inclusion, too small. The run estimates by how much and warns with `W-CELL-MESH` above 3 %, with an element size to try
([how, and how well](#the-mesh-warning)). It also warns where curved
inclusions, all much stiffer or all much softer than the matrix, reach the next cell through gaps that the flat faces widen by a
tenth or so: such a row can carry or block most of the load. Spheres suffer most: at four elements across
the cell some are drawn with 12 to 42 points and lose up to 40 % of their volume. `accept` acknowledges the warning.

**Engineering constants.** The run gives the tensor, not Young's moduli. For a 3D cell they are in its inverse, the
compliance; here for the layer stack, run with `-o stack`:

```python
import json
import numpy as np

s = json.load(open("stack/summary.json"))
C = np.array([row["values"] for row in s["elasticity_tensor"]])
S = np.linalg.inv(C)
print("E_x, E_y, E_z", 1 / np.diag(S)[:3] / 1e9, "GPa")
print("nu_xy, nu_xz", -S[1, 0] / S[0, 0], -S[2, 0] / S[0, 0])
print("G_yz, G_xz, G_xy", 1 / np.diag(S)[3:] / 1e9, "GPa")
```

It prints 33.0, 33.0 and 8.67 GPa, Poisson ratios 0.344 and 0.386, and 1.91, 1.91 and 12.3 GPa. All of them, E_z and
ν_xz included, are those of the exact laminate. A cell that is not orthotropic along the axes has more
constants than these. On a 2D cell the inverse of the 3 × 3 tensor gives E_x, E_y and G_xy of the sheet in plane stress; in
plane strain it gives the constrained moduli, not the material's.

## Use the result as a material

The result of a 3D cell can stand for the microstructure in another document. `simcase material` prints it as an entry of
`materials`, or writes a copy of a document with the entry added:

Save this as `board.json`, a board whose upper layer is of the core's material for now:

```json
{
  "openphysics": "0.3",
  "name": "Board of build-up on a core, pulled",
  "geometry": {"version": 1, "components": {"board": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 2},
    "background": {"material": null},
    "features": [
      {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "core", "thickness": 1, "material": "core"},
        {"name": "build_up", "thickness": 1, "material": "core"}]}]}}},
  "materials": {
    "core": {"youngs_modulus": "24 GPa", "poisson_ratio": 0.2}},
  "physics": {"load": {"type": "mechanics.elasticity3d",
    "supports": {"left": "fixed"},
    "traction": {"right": ["1 MPa", "0 MPa", "0 MPa"]}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

```sh
python -m simcase run examples/simcase/homogenization_layer_stack.json -o stack
python -m simcase material stack
python -m simcase material stack --into board.json --name build_up -o board_with_stack.json
```

The last command adds the material; no region uses it yet. In `board_with_stack.json`, change the `material` of the layer
`build_up` from `core` to `build_up`, and solve:

```sh
python -m simcase run board_with_stack.json -o board
```

The largest displacement is 0.572 µm. If a copy is refused as it stands, `simcase material` writes it all the same and
says why.

From Python, `simcase.homogenized_material("stack")`, or of a run result, gives an object with `material` (the entry),
`physics_type` and `deviation`. The entry holds the numbers, and its `source` names the cell; documents do not refer to
results folders. An existing file is never overwritten. `simcase.material_of_files(summary, fields)` reads the folder's two
files instead, the bytes of `summary.json` and an open `fields.npz`, and `simcase.add_material(document, name, material)`
gives `(copy, omitted)`: the authored document (a dict) with the entry added, and why three conductivities were left out of
it, or `None`.

- **A stiffness** becomes an [`orthotropic`](mechanics_thermoelastic3d.md#orthotropic-materials) record along the cell's
  x, y, z, for `mechanics.elasticity3d`. Where the part's axes differ, give `material_axes`.
- **Thermal stress.** If the cell's materials gave `linear_expansion_coefficient` and `thermal_conductivity`, the entry has
  them too and works in `mechanics.thermoelastic3d` as it is. The record has no shear expansion: a cell is refused when that
  loses more than 1 % of the thermal stress of a held body.
- **A conductivity** becomes one number, a third of the trace, where that is within 1 % in every direction. Otherwise it
  becomes [three values](thermal_steady3d.md#conductivity-along-the-material-axes) along the cell's x, y, z, as for a laminate;
  `material_axes` turns them with the record. A cell that also couples these axes by more than 1 % gives none: a
  conductivity result is refused, and a stiffness result leaves it out, with the reason in `source` and on the error stream.
- **Documents that read one value.** Three values are read by `thermal.steady3d`, `thermal.transient3d` and
  `mechanics.thermoelastic3d`. Added to a document of another type (`--into`, or in Studio), the material has no
  `thermal_conductivity`, and the reason is given in the same places; give one yourself if the document needs it. A
  conductivity result has nothing else to add and is refused there. A stiffness
  result goes into `mechanics.elasticity3d`, `mechanics.thermoelastic3d` and `mechanics.hygrothermal3d` documents only: its
  record is that of a 3D solid. Any other type is refused before anything is written, the plates and shells too, whose
  plies take two moduli. For a heat document, run the cell as `thermal.homogenization3d`.
- **In Studio**, a 3D run is [kept as a material](studio_3d.md#periodic-cells) and added to the document opened next.
- **How well it fits** is stated in `source`. The number is the largest relative error of the strain energy that any strain
  can meet with the record instead of the cell's tensor (for a conductivity, of ∇T·K∇T). Above 1 % the cell is refused. The
  message names the largest coupling, and gives the turned axes along which the cell is orthotropic, in the digits `material_axes` takes. If
  a search over directions finds none, it says so, with the smallest deviation found; that is not a proof that none exist.

This is meaningful only where the part is much larger than the cell and its fields change little across one cell. Nothing
checks that. The record gives average stress and strain, not the stress at a fibre or a via.

## Validation

Registered before the implementation (2026-12-23); tests in `tests/simcase/test_homogenization_documents.py` and
`tests/simcase/test_crosscheck_skfem_homogenization_documents.py`. Measured on Linux, Python 3.12.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| C1 | every example: `simcase.run`, the command line's `fields.npz` and the engine called by the test on the saved mesh | SHA-256 of every array identical | identical |
| C2 | every example twice in one process and once in a new one | bit-identical | identical |
| C3 | refusals by code and path, before any solve | all | all |
| H1 | three layers along x and y: conductivity, plane strain, plane stress, against the exact laminate | ≤ 1e-10 | 6.4e-15 |
| H2 | circle of fraction 0.3, k 10:1, `mirrored_quarter`, h = 0.04, 0.02, 0.01 of the cell, against Rayleigh's solution | finest ≤ 1e-3, decreasing, slope 1.6 to 2.4 | 3.7e-4, 1.1e-4, 2.8e-5; slope 1.85 |
| H3 | the same circle centred and shifted by half a period, both `whole` | difference ≤ the sum of the two errors against Rayleigh + 1e-12 | 2.3e-5 against 7.0e-4 (h = 0.04) |
| H4 | equal shear moduli (Hill's exact result), h = 0.01 | shear parts ≤ 1e-10, bulk part ≤ 1e-3 | 6.4e-14; 4.7e-6 (strain), 3.1e-6 (stress) |
| H5 | 3D layers along z, whole and mirrored, against the exact laminate | ≤ 1e-10 | 5.5e-15 |
| H6 | H1 to H5: symmetry; mean stress or flux against the energy tensor; Voigt–Reuss or Wiener bounds | ≤ 1e-12; ≤ 1e-10; inside | holds |
| H7 | the two 2D examples against scikit-fem 12.0.2 on the saved mesh (its own assembly, a separately written tie, the tensor from the mean stress) | ≤ 1e-9 | 4.5e-14 (stiffness), 2.3e-13 (conductivity) |

H3 was registered without an element size. The first size tried, 0.02, was refused because the shifted cell's sides did
not match; 0.04 was chosen afterwards. A sphere cell in 3D (refused whole, solved mirrored) was added afterwards and is
not a registered check. H7 has no 3D case.

### Paired sides

Criteria PM1 to PM10, fixed on 2026-12-23 before the implementation; tests in `tests/simcase/test_periodic_cells.py` and
`tests/meshine/test_periodic.py`. PM2, PM3, PM4, PM8 and PM9 are about the mesh: see
[meshine](../meshine/overview.md#paired-sides).

| Check | Case | Threshold | Measured |
|---|---|---|---|
| PM5 | an asymmetric cell (two circles, a triangle) and three moved drawings of it, all on paired meshes; conductivity and plane-strain stiffness, h = 0.04, 0.02, 0.01 | the difference falls each time; ≤ 1e-3 at 0.01 | falls in 6 of 6; at most 2.2e-5 |
| PM5 | the same six between runs, where the unmoved cell pairs by itself and keeps its own mesh | the same | **not met in one of 6**: 8.3e-5, 8.9e-5, 2.0e-5; at most 2.0e-5 at 0.01 |
| PM6 | an off-centre circle, k 10:1, against Rayleigh's solution, same sizes | ≤ 1e-3 at 0.01, falling, slope 1.6 to 2.4 | 4.0e-4, 1.0e-4, 2.7e-5; slope 1.93 |
| PM7 | the 46 of 64 cells that were solved before, and the 2D examples: arrays, summary without times and `cell_sides`, log | bit-identical | identical; the other 18 are now solved |

In the comparison that does not fall, the two cells' own errors do (against h = 0.005: 2.2e-3, 7e-4, 2e-4). The
difference is what is left when errors 8 to 27 times larger cancel.
### The mesh warning

Two parts are estimated for each pair of macroscopic loads, each a matrix like the tensor ([`recovered_cell_tensor`](../galerkin/stress_recovery.md#a-periodic-cell) gives the first). The energy of the difference between each element's stress (or flux)
and its nodal average, region by region, over the energy: for a diagonal entry the energy of the error is its relative
error. And the slivers between flat faces and the circles, cylinders and spheres of the drawing, with the strains on both
sides. Both are taken off the tensor. A 3D elastic cell
whose materials have a conductivity or an expansion is judged by those as well: by its conductivity in the same way, and by its three expansions through
[`recovered_cell_expansion`](../galerkin/stress_recovery.md#a-periodic-cell), and the same slivers, of which the wrong expansion counts as well: a sphere of 4.6 um in a cell of 10 um on elements of 2.5 um loses 13 % of its volume. `W-CELL-MESH` appears when a diagonal entry, or in elasticity a modulus from the inverse, changes by more than 3 %, or when curved surfaces whose materials differ ten times or more
from their surroundings, in the same sense, reach the next cell through gaps below a tenth of their radius and flat faces lie 0.07 or
more of such a gap away from the curves. The rule was chosen on 152 random cells. The
criteria were then fixed and judged on others (2026-12-24): circles, rectangles and layers in 2D, layers, boxes and spheres in 3D,
contrasts 1e-6 to 1e6, `poisson_ratio` 0 to 0.499, 4 to 30 elements across, against exact laminates or meshes 2 to 4 times
finer. Tests: `tests/simcase/test_homogenization_mesh_warning.py`.

| Criterion | Measured |
|---|---|
| an entry more than 5 % off without the warning: at most 5 %, none above 20 % | first **registered, not met**: 2 of 35, both near 7 % with almost touching circles. The gap's share was then lowered from 0.15 to 0.07, and after an independent review the row was required to reach the next cell; on new 2D documents (153, and 93 with two circles) none of 33. None of the 19 in 3D |
| at most 5 % warnings where the error is below 2 % | 8 of 192 (2D, 7 of them rows of two circles), 0 of 24 (3D) |
| the stated size of the error is within 0.5 to 2 times the true one in at least 85 % | **registered, not met** on the last documents: 15 of 18 where no gap is named (83.3 %), the three misses with a `poisson_ratio` of 0.499, where the error is up to five times the stated one. 87.5 % on each of the two earlier sets. Where the message names a gap it can be far too small |
| the named element size gives at most 5 % in every one of 40 cells | **registered, not met**: at first 3 of 31, 6.2 to 6.4 % off. The size is now smaller (it aims at 1.5 %, not 2.5); on 29 new cells 22 were within 5 %, and 7, all with a `poisson_ratio` of 0.45 or more, 5.2 to 31 % off. All of those warned again |
| arrays and summary unchanged | bit for bit in 33 documents |
| no warning on the shipped examples | none |
| at most 5 % more solve time | **registered, not met** in 2D conductivity: 0.1 s, 5.3 and 9.3 % of a solve of 1.2 to 2.4 s (54,000 nodes); 2.7 % in 2D stiffness (78,000 nodes). Not measured in 3D |

These numbers are of the first rule, which took the diagonal entries alone and averaged without the pairs of loads. It was joined on 2026-12-24 with
another estimate that saw the moduli but not the flat faces, because the joined one was better than either on 438 cells. Its criteria were
fixed before new cells were drawn from the same ranges, with walls and cylinders too, against second-order elements on finer meshes:

| Criterion of the joined rule | 2D, 120 cells | 3D, 40 cells |
|---|---|---|
| a value more than 10 % off is told: at least 95 % | 3 of 3 | 6 of 6 |
| a value more than 5 % off is told: at least 95 % | 5 of 5 | 17 of 17 |
| at most 5 % warnings where the error is below 2 % | 0 of 103 | 0 of 16 |
| the stated size is within 0.5 to 2 times the true one in at least 85 %, where no gap is named: 29 of 32 (91 %) | 11 of 11 | 18 of 21; the first rule 27 of 32 in all |
| arrays unchanged | bit for bit | bit for bit |
| at most 5 % of the time of runs of over 1 s | none that long; 3 to 5 % of 0.4 to 0.9 s | 0.6 to 4.4 % |

Of 50 cells in 3D, 8 are left out because their two reference meshes differ by more than 1.5 % (all 8 are more than 5 % off and told) and 2 because they
have no reference. The size is stated too small beside cylinders on 4 to 6 elements: 11 % for a true 27 %.

The conductivity and the expansion of 3D elastic cells were judged on 40 more cells (criteria first, 2026-12-24): materials up to 1,000 times apart in
conductivity and 100 times in expansion, 3 to 7 elements across, references extrapolated from finer meshes. That left 18, of which 14 are boxes and
layers: for 21 round cells and one box the references did not agree within 2 %. A review then found a sphere whose expansion was 10.9 % off without the warning.
The slivers were added to the expansion after that (post hoc) and judged on 60 new cells with one or two spheres or cylinders, both materials of one stiffness, where the expansion is known exactly:

| Criterion | 18 cells, before | 60 round cells, after |
|---|---|---|
| more than 10 % off is told: at least 95 % | 1 of 1 | 3 of 3 |
| at most 10 % warnings where the error is below 2 % | 0 of 7 | 0 of 28 |
| the estimate is 0.5 to 2 times an error of over 3 % | not a criterion | 1.0 to 1.4 times |
| arrays unchanged | not measured | bit for bit in 3 |
| at most 5 % of the time of runs of over 1 s | not measured | **registered, not met**: 0.4 s of runs of 2.2 and 2.4 s, 15 and 16 %; 6 % of 13 s |

With stiffnesses 0.01 to 100 times apart an independent review judged 106 round cells (one sphere, two spheres or a cylinder) against second-order elements whose edge nodes lie on the surfaces: of 44 more than 10 %
off 43 were told, of 38 between 5 and 10 % 36. One warning came at an error below 2 %, but only 6 cells had one. Shear stiffness was not compared.
**The two parts can cancel**: too few elements make a cell too stiff, and the flat faces of a stiff sphere too soft. The warning therefore also comes when either part is above 10 % although both together stay
within 3 %. Of 400 random round cells this adds 3 warnings, and of 300 with stiff spheres on few elements 20. In the 22 of them with a reference the largest error was 3 to 21 %, never within 2 %; for two small spheres the reference is rough, and one error grew from 4 to 10 % on a finer one.
The time goes to three estimates, one each for the stiffness, the conductivity and the expansion: their averages of stress and flux are nearly half of it. Next is to average once and to look for the faces once.

The references of spheres are themselves drawn with flat faces, so the true errors there are somewhat larger than judged.

### As a material

Criteria HM1 to HM11, fixed on 2026-12-23 before the implementation; tests in `tests/simcase/test_effective_material.py`.
All met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| HM1 | two layers (70 GPa, 0.2), (3.5 GPa, 0.4) along x, y and z: the nine constants against thickness averages written in the test | ≤ 1e-9 | 2.4e-14 |
| HM2 | a cell of one material: its E, ν and E/2(1 + ν) | ≤ 1e-10 | 8.9e-16 |
| HM3 | a document's record gives back the part of the stiffness it can hold; cells with a stiff and a nearly empty inclusion, and a ply | ≤ 1e-12 of the largest entry | 3.0e-16 (the two cells) |
| HM4 | the deviation against the energy of 10,000 random strains, for each of the twelve couplings | never exceeded; reached within 1e-10 | holds |
| HM5 | a deviation of 0.99 % and of 1.01 %, each coupling | taken; refused | holds |
| HM6 | a coupling of two soft shears, 5e-6 of the largest entry | refused | refused, 50 % |
| HM7 | a stack drawn layer by layer and one block of the record, pressed across the layers between held sides, against the closed form and each other | ≤ 1e-9 | 3.1e-14, 2.1e-14 |
| HM8 | the reactions of an octant with an inclusion in galerkin's elastic solve, without a periodic tie | ≤ 1e-8 of the largest entry | 9.0e-15 |
| HM9 | a record turned by `material_axes` against galerkin given the turned tensor | bit-identical | identical |
| HM10 | folder and run result, command line and Python, `--into` and by hand | identical | identical |
| HM11 | 100 random turns of a ply; a stiffness without axes; a tetragonal one turned by 30° | turned axes named (1e-6 rad); never otherwise | 1.7e-15 rad; none found; found (see below) |

An independent review after the results changed the refusal's words (2026-12-23, post hoc). The axes were printed with six
digits, which `material_axes` refuses. They came from two contractions of the tensor alone, whose axes a small coupling
turns where two principal values are close: cells within the limit along some axes were told that turning does not help.
The axes now come from a search, printed in full. Of 1,200 randomly turned cells made with a deviation of 0 to 0.9 %
along known axes (a ply, a nearly tetragonal, a cubic and a nearly cubic one), none was missed. The tetragonal cell of
HM11, "undecided" before, is now given its axes.

### As a material for thermal stress

Criteria HT1 to HT10, fixed on 2026-12-23 before the implementation; tests in `tests/simcase/test_effective_thermoelastic.py`.
All met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| HT1 | the three examples and a mirrored sphere cell, without the thermal properties, before and after the change | arrays, summary and log identical | identical |
| HT2 | the new arrays against the engine's public functions; the stiffness against a run without the properties | bit-identical | identical |
| HT3 | the three expansions of a two-layer cell along x, y and z against the closed form | ≤ 1e-9 | 9.0e-15 |
| HT4 | an expansion whose shear costs 0.99 % and 1.01 %, each shear | taken; refused | holds |
| HT5 | a conductivity 0.99 % and 1.01 % from isotropic | taken; left out alone | held; since HK1 to HK10 the second is three values |
| HT6 | a six-layer stack drawn and as one block of the record, by the command line, between rollers and heated by 100 K: rise and side forces against the closed form | ≤ 1e-9 | 9.4e-15 |
| HT7 | a cell with a cube in it, held on six faces and heated by 100 K: reactions of the drawn octant and of the record, nothing added by hand | ≤ 1e-8 | 1.1e-15 |
| HT8 | a free 2 × 2 × 1 mm laminate of 2, 4 and 8 periods: its mean in-plane expansion against the record's | falls; 8 periods ≤ 0.7 of 4 | 41 %, 8.2 %, 2.1 % |
| HT9 | a property missing in one material; a table of temperature; a conductivity ≤ 0 | noted; refused; refused, with the place | holds |
| HT10 | seven injected faults (axes swapped, shear ignored, largest conductivity, a missing expansion as 0, …) | each caught | caught |

HT8 shows what the record leaves out: near the free edges the layers do not share their strain. With two periods in the
thickness the part expands 41 % differently from its material.

### As three conductivities

Criteria HK1 to HK10, fixed on 2026-12-23 before the implementation; tests in `tests/simcase/test_effective_conductivity.py`
and, for Studio, `test_studio_homogenized_material.py`. The layers are those of HT3 (1.5 and 0.3 W/(m K)).

| Check | Case | Threshold | Measured |
|---|---|---|---|
| HK1 | seven results within 1 % of isotropic, printed and added to two documents, before and after the change: output, error stream, written file | byte-identical | identical |
| HK2 | two stiffness results without a conductivity | byte-identical | identical |
| HK3 | a two-layer cell along x, y and z against the parallel and the series rule | ≤ 1e-9 | holds |
| HK4 | each coupling 0.99 % and 1.01 % from three values | taken; left out or refused, with the coupling | holds |
| HK5 | layers across x and across z, heat flowing along x and along z: a stack drawn layer by layer, a block of the material by the command line, the closed form | ≤ 1e-9 | 2.4e-15 |
| HK6 | the block on a held base under 4 kW/m², between rollers, nothing added by hand: rise of its top against the closed form | ≤ 1e-9 | 6.7e-16 |
| HK6b | the same rise of 2, 4 and 8 drawn periods against the block | falls; 8 periods ≤ 0.7 of 4 | 0.14 %, 0.068 %, 0.034 % |
| HK7 | values turned by 30° with `material_axes` against galerkin given the turned tensor | bit-identical | identical |
| HK8 | a laminate added to a document of each of the 42 other 3D types with a document at hand: no conductivity, the reason and the values stated, the document's own materials unchanged | all | all |
| HK8 | the written document is valid, or refused for the missing conductivity | all | **not met in 40 of 42**: they refuse the `orthotropic` record instead |
| HK9 | the command line and Studio (two files, a run); the MCP tool runs the command line | same letters | same |
| HK10 | five injected faults (values in another order, couplings ignored, three values of an isotropic cell, type not looked at, reason hidden) | each caught | caught |

The 40 types do not read an orthotropic record at all, and refused the entry for that before there were three values.
Since then (post hoc) a stiffness result is refused for every type but the three that read a 3D solid's record, before a
document is written. That includes the shell among the other two, whose document was valid only while no layer used the material.

## Limitations

- Box cells, P1 elements, isotropic constant materials, no voids, no piezoelectric coupling; thermal expansion in 3D cells only.
- In 3D the mesher does not pair opposite faces: an unsymmetric whole cell has worked for layer stacks only.
- The 3D direct solve grows quickly: 107,811 elastic unknowns took about 21 minutes and 6 GB on one thread
  ([engine page](../galerkin/homogenization.md)).
- Not run on macOS or Windows.
