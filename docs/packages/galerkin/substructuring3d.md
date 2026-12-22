# Modes of an assembly of reduced 3D parts

[한국어](../../locales/ko/pages/packages/galerkin/substructuring3d.md)

`galerkin.substructuring3d` finds the undamped natural frequencies and mode shapes of a structure from its
parts. Each part is reduced once to its interface nodes and a few of its own modes (Craig–Bampton). The
reduced parts are then placed and joined. One reduced part can be used several times, and changing one part
leaves the others as they are.

```python
from galerkin.mesh3d import box_mesh
from galerkin.substructuring3d import reduce_substructure_3d, solve_assembled_modes_3d

bar = box_mesh(0.10, 0.04, 0.02, 20, 8, 4)
block = box_mesh(0.06, 0.04, 0.02, 12, 8, 4)
clamp = {(n, a): 0.0 for n in bar.boundary["x0"] for a in range(3)}

reduced_bar = reduce_substructure_3d(
    bar, youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0,
    interface_nodes={"joint": bar.boundary["x1"]}, mode_count=20, prescribed_displacement=clamp,
)
reduced_block = reduce_substructure_3d(
    block, youngs_modulus=200e9, poisson_ratio=0.29, mass_density=7850.0,
    interface_nodes={"joint": block.boundary["x0"]}, mode_count=20,
)
no_rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
modes = solve_assembled_modes_3d(
    [reduced_bar, reduced_block], connections=[((0, "joint"), (1, "joint"))],
    placements=[None, (no_rotation, [0.10, 0.0, 0.0])], mode_count=6,
)
print(modes.frequency, modes.retained_frequency_limit)
```

## Reducing a part

The displacement of a part is written as $u=\Psi u_b+\Phi q$. The columns of $\Psi$ are the static shapes for
a unit displacement of one interface component with the others held. The columns of $\Phi$ are the lowest
`mode_count` mass-normalized modes with the whole interface held.

- `interface_nodes` maps interface names to node indices. Interfaces may share nodes. An interface that is not
  connected later stays free, which is also a way to keep nodes of interest.
- Materials are scalars or region mappings, in SI units. `prescribed_displacement` gives zero supports, as in
  [`solve_structural_modes_3d`](structural_modes3d.md).
- `mode_count` runs from 0 (static condensation) to the number of free interior components, where nothing is
  lost any more.
- With the interface and supports held, no rigid motion may remain. An interface of one node or of nodes on one
  line is refused unless supports hold the rest. So is a mesh in which one solid hangs on another by a single node or
  edge and is not held itself. A singular interior stiffness of any other origin is refused as well.

| Field of `ReducedSubstructure3D` | Meaning | Unit |
|---|---|---|
| `interface_component` | retained (node, axis) pairs, the order of the interface rows below | |
| `interface_stiffness`, `interface_mass` | condensed stiffness and mass of the interface components | N/m, kg |
| `modal_coupling` | mass coupling between interface components and modes | kg¹ᐟ² |
| `fixed_interface_frequency` | frequencies of the kept modes | Hz |
| `constraint_modes`, `fixed_interface_modes` | $\Psi$ (node, xyz, interface component) and $\Phi$ (node, xyz, mode) | 1, kg⁻¹ᐟ² |

In the coordinates $(u_b, q)$ the stiffness is block diagonal, `interface_stiffness` and $(2\pi f)^2$, and the
mass has the blocks `interface_mass`, `modal_coupling` and the identity. A static load on the interface alone is
solved exactly by `interface_stiffness`.

## Joining parts

- `placements` gives each part `None` or a (rotation, translation) pair. A point $x$ of the part goes to
  $Rx+t$. Supports turn with their part.
- `connections` lists the joined interfaces, each end a part position in the list and an interface name.
  Every node of one end needs exactly one coincident node of the other, within 1e−6 of the smallest node
  spacing of the two interfaces. Anything else is an error, so parts are never left unjoined by accident.
- `mode_count` is the number of elastic modes. Motions without strain come before them, with a frequency of
  exactly 0: six for a free structure, and more when parts can turn about a shared edge. They are counted from
  the geometry, not from small eigenvalues, and `rigid_mode_count` reports them.
- `mass_normalized_displacement` has one (mode, node, xyz) array per part, in the axes of the assembly. The
  component of largest magnitude is positive.

## How many modes to keep

Frequencies of the assembly are never below those of the full mesh and fall towards them as modes are added.
`retained_frequency_limit` is the lowest, over the parts, of the highest kept fixed-interface frequency: 0 when a part
keeps no mode (`mode_count=0`), and a part that keeps every mode does not limit it. In the
three cases measured here, every mode up to a third of that limit was within 0.53% of the full mesh. This is a
measured guide, not a bound: at half the limit one mode was 3.1% off. Repeat with more modes to check.

Largest frequency error against the full mesh over the first six elastic modes, for an aluminium bar
(100 × 40 × 20 mm) joined to a steel block (60 × 40 × 20 mm), 4,455 displacement components:

| Modes kept per part | 5 | 10 | 20 | 40 | 80 |
|---|---:|---:|---:|---:|---:|
| Free | 4.3e−1 | 1.6e−3 | 3.4e−4 | 8.9e−5 | 2.5e−5 |
| One end clamped | 5.3e−3 | 4.9e−4 | 1.0e−4 | 3.4e−5 | 1.3e−5 |

These are errors of the reduction. The mesh adds its own, as in the [supported solid](structural_modes3d.md).

## Verification

- Reduced matrices and assembled frequencies agree with a separate dense reduction of scikit-fem matrices to
  1.7e−12 and 2.6e−11.
- With every mode kept, the frequencies equal those of the full scikit-fem model and of
  `solve_structural_modes_3d` to 3.4e−12.
- An axial rod in two parts converges, with order 2.02 to 2.06, to the exact Craig–Bampton frequencies of a
  uniform rod, truncation included. At 40 divisions the first three elastic modes are within 0.19%.
- Rigid motions carry no interface force (2.5e−15) and give the scikit-fem mass and inertia (2.6e−14).
- Zero-energy modes: 6 for a free pair, 0 clamped, 3 on a roller face, 7 for two blocks sharing an edge, 12 for
  two unjoined parts.
- A part reduced once and placed twice equals parts meshed in place to 1.8e−12. Turning the whole assembly by
  37° about (1, 2, 3) and moving it changes the frequencies by 4.6e−13.
- Size does not matter: a bar 1 µm, 0.1 mm, 1 mm or 1 km long has the same dimensionless frequencies as one of 1 m, to
  1e−10, free or clamped, alone or joined to a second one.
- One mesh of two solids that share only an edge: refused with one end as the interface; with both ends it has 7
  zero-energy modes, and every elastic frequency equals the full scikit-fem model to 1e−9.

## Limits

- Linear tetrahedra only, small strain, no damping, prestress or forced response.
- Interfaces need matching nodes.
- The static shapes are stored as a dense array of all displacement components times the interface components,
  and the reduced problem is solved densely. Keep interfaces small. On one core, a part with 18,360 interior and
  459 interface components took 5.1 s and 0.48 GB with 20 modes; 34,650 and 693 took 21.4 s and 1.15 GB. Larger
  parts were not measured.
- If the last kept mode splits a pair of equal fixed-interface frequencies, the direction kept within the pair is
  arbitrary and the assembled frequencies can depend on it. Keep one mode more or fewer.
- A rotated part may not have an interface node supported in only one or two directions.
- Not available from simcase documents or Studio. Verified on Linux.

[Runnable frame with one arm used twice](../../../examples/galerkin/substructured_frame_3d.py) ·
[Closed-form, placement and refusal tests](../../../tests/galerkin/test_substructuring3d.py) ·
[Comparison with scikit-fem](../../../tests/galerkin/test_crosscheck_skfem_substructuring3d.py)
