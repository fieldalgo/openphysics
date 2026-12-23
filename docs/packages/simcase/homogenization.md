# Effective properties of a periodic unit cell (homogenization documents)

**English** | [한국어](../../locales/ko/pages/packages/simcase/homogenization.md)

[Documentation home](../../README.md)

Four document types compute the effective stiffness or thermal conductivity of a periodic microstructure from one unit
cell: fibres, vias, layers, filled composites. They call
[`galerkin.homogenization`](../galerkin/homogenization.md) on P1 triangles or tetrahedra. They run from Python and the
command line; Studio opens the 2D ones on its [2D physics page](workspace.md#2d-physics-topology-optimization-and-periodic-cells).

| Type | Component | Result |
|---|---|---|
| `mechanics.homogenization2d` | `2d` | plane stiffness (3 × 3) in Pa on [xx, yy, xy] |
| `thermal.homogenization2d` | `2d` | in-plane conductivity (2 × 2) in W/(m K) |
| `mechanics.homogenization3d` | `3d` | stiffness (6 × 6) in Pa on [xx, yy, zz, yz, xz, xy] |
| `thermal.homogenization3d` | `3d` | conductivity (3 × 3) in W/(m K) |

Shear strains are engineering strains (γ = 2ε).

```sh
python -m simcase example homogenization_fiber_composite > fiber.json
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
`poisson_ratio`, or one constant isotropic `thermal_conductivity`. `mesh.element_size` is required. `physics.<n>`:

| Key | Meaning |
|---|---|
| `cell` | required. `"whole"`: the component's domain is the cell. `"mirrored_quarter"` (2D) or `"mirrored_octant"` (3D): the domain is reflected about its upper sides, and the result is the cell |
| `plane` | required by `mechanics.homogenization2d` only: `"strain"` or `"stress"` |

The entry takes no loads, supports or temperatures: the solver applies the unit macroscopic strains or temperature
gradients itself. Such keys are refused by name.

## Which cell to draw

The solver ties each boundary node to the node opposite it, so opposite sides need matching nodes. The mesher does not
force that:

- **A whole 2D cell often matches, and is refused when it does not.** Eight drawings (plain, one centred, off-centre or
  near-side circle, two circles, circles cut by the corners or by two sides, layers) at fifteen element sizes from 0.2 to
  0.01 of the cell matched in 88 of 120 runs. Another `mesh.element_size` usually helps.
- **3D stacks of layers** (one `layers` feature) matched on every mesh tried.
- **A whole 3D cell with an inclusion** (cylinder, sphere, box) did not match on any mesh tried.
- **A mirrored cell always matches.** It needs a microstructure symmetric about the cell's mid lines or planes. Draw the
  lower quarter or octant, or keep the whole symmetric cell as the domain: its reflection is then 2 × 2 or 2 × 2 × 2
  cells of the same lattice, with the same effective tensor at four or eight times the size. The second way also takes
  cylinders and spheres, which a 3D octant would have to cut.

A refusal (`E-CONTRACT` at `physics.<n>.cell`) states how many nodes have no partner. In 3D the boundary triangles of
opposite faces are compared as well; the engine alone checks only the nodes.

The cell must be filled: a void region, or a domain the features do not fill, is refused. Give a void a material of
small stiffness or conductivity. The full cell may have 500,000 unknowns in 2D and 110,000 in 3D (`E-MESH-COUNT`).

## Results

`fields.npz` holds the full cell's mesh and

- `elasticity_tensor`, `displacement` (one periodic fluctuation per unit strain, zero mean) and `stress` per element, or
- `thermal_conductivity`, `temperature` (one fluctuation per unit gradient) and `heat_flux` per element.

`summary.json` adds the tensor by rows, `component_order`, the cell's size, each region's material and fraction, and
`relative_asymmetry`, max |C − Cᵀ| / max |C|. The exact tensor is symmetric, so this shows rounding: it is below
1e-12 in the checks below and grows with a very large contrast between the materials (1.2e-5 was seen at 1e10:1).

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

It prints 33.0, 33.0 and 8.67 GPa, Poisson ratios 0.344 and 0.386, and 1.91, 1.91 and 12.3 GPa; the in-plane modulus,
ν_xy and the three shear moduli are those of the exact laminate. A cell that is not orthotropic along the axes has more
constants than these. On a 2D cell the inverse of the 3 × 3 tensor gives E_x, E_y and G_xy of the sheet in plane stress; in
plane strain it gives the constrained moduli, not the material's.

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

## Limitations

- Box cells, P1 elements, isotropic constant materials, no voids, no thermal expansion or piezoelectric coupling.
- The mesher has no periodic option, so an unsymmetric cell can need several element sizes, and in 3D has worked for
  layer stacks only.
- The 3D direct solve grows quickly: 107,811 elastic unknowns took about 21 minutes and 6 GB on one thread
  ([engine page](../galerkin/homogenization.md)).
- Not run on macOS or Windows.
