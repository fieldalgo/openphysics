# Cell diagonals of the structured meshes

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mesh_diagonals.md)

[Documentation home](../../README.md)

The structured mesh functions cut every cell of a regular grid into triangles or tetrahedra. By default all cells are cut
the same way. The mesh then has a handedness, and a symmetric problem gives a slightly asymmetric answer. With
`diagonals="alternating"` neighbouring cells are cut opposite ways, and the asymmetry is gone.

```python
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(1.0, 1.0, 16, 16, diagonals="alternating")
```

| Function | `diagonals` | For exact symmetry |
|---|---|---|
| `rectangle_mesh`, `layered_rectangle_mesh` | `"uniform"` (default) or `"alternating"` | an even number of cells along the mirrored direction |
| `annulus_mesh`, `disk_mesh`, `layered_annulus_mesh` | the same | an even `n_theta`; an odd one is refused |
| `galerkin.mesh3d.box_mesh` | the same | an even number of cells along each mirrored direction |
| `parametric_shell_mesh`, the box cavity solvers | always alternating | an even number of cells |

The nodes, boundary tags and regions are the same either way. The defaults have not changed.

## When to use which

- **Alternating** when a value should be zero, or two values equal, by symmetry: a torque at an aligned position, the
  sliding part of a crack's load, a pair of equal frequencies, a symmetric design. For the torque of a rotating machine
  see [there](rotating_machine.md#validation).
- **Uniform** where the full rotational symmetry of a disk matters: alternating diagonals halve it, from C_n to C_(n/2).
- **Uniform** for [`galerkin.adaptive3d`](adaptive3d.md), which refines only the plain Kuhn mesh.
- **Corner triangles.** `"alternating"` leaves no triangle of `rectangle_mesh` with all three vertices on the boundary only when `nx`
  and `ny` are both even; otherwise two corners have one, as with `"uniform"` ([Stokes flow](stokes.md) refuses them on a wall).
- **Alternating is not more accurate in general.** It removes the asymmetry; the rest of the discretization error stays and
  can be a little larger or smaller. Refine the mesh to reduce it.
- A steady heat or electric problem on a rectangle without sources gives the same nodal values with both, because the two
  cuts give the same P1 matrix there.

## Measured asymmetry on the default meshes

Every case is symmetric, so the exact value of each number is zero. The asymmetry is half the largest difference between a
field and its mirror image, over the field's largest value. With alternating diagonals every one of them is at most
4e-11. `studies/mesh_diagonals.py` repeats the table in about ten seconds (Linux, 2026-12-23).

| Case | Mesh | What should be zero | Default diagonals |
|---|---|---|---|
| Block pressed on top, plane strain | `rectangle_mesh`, 8², 16², 32² | asymmetry of the displacement | 1.9e-2, 6.9e-3, 3.0e-3 |
| Two-layer ring under inner pressure | `layered_annulus_mesh`, `n_theta` 24, 48, 96 | turning, over the radial displacement | 5.8e-2, 1.5e-2, 3.9e-3 |
| Stokes flow under a symmetric lid | `rectangle_mesh`, 8², 16² | asymmetry of the velocity | 1.2e-3, 2.7e-4 |
| Waveguide with a square core | `rectangle_mesh`, 16², 32² | effective-index difference of the lowest pair | 2.3e-3, 6.0e-4 |
| Cantilever, topology optimization | `rectangle_mesh`, 40 × 20, 80 × 40 | density difference, top to bottom | 4.6e-2, 2.2e-2 |
| Plane wave on a cylinder | `annulus_mesh`, 24 × 128, 48 × 256 | asymmetry of the scattered field | 2.0e-2, 5.2e-3 |
| Cube pressed on top | `box_mesh`, 4³, 8³ | asymmetry of the displacement | 4.1e-2, 1.6e-2 |
| Square cantilever, length/width 10 | `box_mesh`, 16 × 2 × 2, 32 × 4 × 4 | relative difference of the first two frequencies | 1.7e-1, 7.0e-2 |

In the scattering case the error against the series falls from 2.50 % to 2.25 % and from 1.31 % to 1.26 %: most of it is
not the asymmetry. The square cantilever's frequencies are still far from converged on
both meshes: the first one is 108 Hz and then 89 Hz with alternating diagonals.

Two examples changed to alternating diagonals on 2026-12-23, and their printed values with them. In
[`cantilever_random_vibration_3d.py`](../../../examples/galerkin/cantilever_random_vibration_3d.py) the two sideways modes
took 0.0060 and 0.0021 of the mass under a vertical shake; they now take none. In
[`substructured_frame_3d.py`](../../../examples/galerkin/substructured_frame_3d.py) the first elastic frequency was 2694 Hz and
is 2462 Hz. With twice the cells it is 2202 and 2105 Hz, so that example's mesh is coarse in both cases.

Documents: [`mechanics.elasticity2d`](../simcase/mechanics2d.md#cell-diagonals) rectangles choose with `mesh.cell_diagonals`.

Not measured: meshes made by extrusion and the image ball of the open-boundary solvers, which split prisms by the order of
their nodes.

[Tests](../../../tests/galerkin/test_mesh_diagonals.py)
