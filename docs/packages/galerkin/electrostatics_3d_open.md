# 3D electrostatics in open space

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_3d_open.md)

`galerkin.electrostatics3d_open` solves the [3D electrostatic problem](electrostatics_3d.md) with
`V -> 0` at infinity. The mesh ends on a sphere, and the space outside it is carried exactly by a
Kelvin-transformed copy. A grounded or insulated box at a finite distance is no longer needed, and its
truncation error disappears: an isolated sphere of radius `a` inside a grounded sphere `R` has
`C = 4 pi eps a R / (R - a)`, 50 % high at `R = 3a/2`, while the open solve leaves only the
discretisation error.

```python
import numpy as np
from galerkin.electrostatics3d_open import capacitance_matrix_3d_open
from galerkin.mesh3d import Mesh3D, box_mesh, tag_faces_by_node_sets

cube = box_mesh(2.0, 2.0, 2.0, 12, 12, 12)                 # pressed into a ball of radius 1 m
corner = cube.nodes - 1.0
size = np.abs(corner).max(axis=1)
nodes = corner * (size / np.maximum(np.linalg.norm(corner, axis=1), 1e-300))[:, None]
outside = size[cube.tets].min(axis=1) > 0.4                # leave out the conductor, radius 0.5 m
used, tets = np.unique(cube.tets[outside], return_inverse=True)
nodes, size = nodes[used], size[used]
bare = Mesh3D(nodes, tets.reshape(-1, 4))
sphere, shell = np.flatnonzero(size < 0.6), np.flatnonzero(size > 0.99)
mesh = Mesh3D(nodes, bare.tets, tagged_faces=tag_faces_by_node_sets(bare, {"ball": sphere, "outer": shell}))
C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors={"ball": sphere},
                               open_boundary="outer")
```

The arguments:

```text
from galerkin.electrostatics3d_open import (solve_electrostatics_3d_open, capacitance_matrix_3d_open,
                                            kelvin_image_mesh)

solve_electrostatics_3d_open(mesh, *, relative_permittivity, conductors, open_boundary, ground=None,
                             free_charge_density=None, image_layers=None, plane=None, plane_condition=None)
capacitance_matrix_3d_open(mesh, *, relative_permittivity, conductors, open_boundary, ground=None,
                           image_layers=None, plane=None, plane_condition=None)
kelvin_image_mesh(mesh, open_boundary, *, plane=None, image_layers=None)
```

`relative_permittivity`, `conductors`, `ground` and `free_charge_density` are those of
`solve_electrostatics_3d`. galerkin.electrostatics3d itself is unchanged.

## The boundary

`open_boundary` is a face tag of the mesh (`mesh.tagged_faces`, or a node set of `mesh.boundary`
whose exterior faces are used). Its faces must form one closed surface whose nodes lie on one
sphere `|x - c| = R` to `1e-8 R`; the centre and radius are fitted. Beyond it space must be
homogeneous and free of charge, with the permittivity of the tetrahedra along the sphere (one
value, real or lossy complex). No conductor or ground node may lie on the sphere, and a conductor
may not be named `"infinity"`. Inside, the mesh is arbitrary: dielectrics, conductors as node sets
(solid or zero-thickness), free charge. Every connected part of the mesh must reach the sphere or
hold a conductor; no reference potential is needed, because infinity is the reference.

## Method

For `u` harmonic outside the sphere with `u -> 0` at infinity, the Kelvin image

```text
w(y) = (R / |y - c|) u(c + R^2 (y - c) / |y - c|^2),   |y - c| < R
```

is harmonic and regular in the whole ball (its centre stands for infinity), equals `u` on the
sphere, and

```text
int_{|x-c|>R} |grad u|^2 dx = int_{|y-c|<R} |grad w|^2 dy + (1/R) int_S w^2 dS.
```

The exterior energy is therefore a second P1 stiffness on an image ball plus a surface mass term on
the sphere, scaled by `eps0 eps_out`. Both are sparse and symmetric, and the image ball shares the
sphere's nodes with the mesh, so the problem stays one sparse symmetric system.

- **Image mesh.** `kelvin_image_mesh` copies the sphere's triangles at radii `R (1 - k/L)`,
  `k = 0 .. L-1`, splits each prism between copies into three tetrahedra by the global vertex
  order (neighbouring prisms then agree on every quadrilateral face) and joins the innermost copy
  to a centre node. `L` is `image_layers`, by default `ceil(R / mean edge of the sphere)`. It
  returns the image `Mesh3D`, the fitted centre and radius, the sphere's faces, the map from image
  nodes to the unknowns of the combined system, the centre node and the largest dihedral angle.
- **Charge at infinity.** `charge["infinity"]` is `-(eps0 eps_out / R) int_S V`, minus the flux
  through the sphere, so that the conductor, free and infinity charges sum to zero (checked to
  `1e-10`, ValueError otherwise). `4 pi eps0 eps_out R w(c)` is an independent estimate of the net
  charge, limited by the discretisation.
- **Charge check.** As in [the enclosed solve](electrostatics_3d.md), each conductor charge must agree with the flux
  of the element fields, exterior included, to `1e-10` of the summed magnitudes (ValueError otherwise). The check
  uses the solve's own gradients, volumes and boundary term, so an error in those is not seen.
- **Energy.** `stored_energy` is the energy of all space, exterior included.
- **Capacitance matrix.** Conductors against infinity (and the optional ground), every other
  conductor at 0 V. As in `capacitance_matrix_3d`, the charge route must agree with the energy
  `int E_i . D_j` of the element fields, exterior included, to `1e-10` of the largest entry; the matrix
  is then symmetrised.
- **Large permittivity ratios.** The volume's share of `K V` is formed from potential differences and the solve is
  corrected once with its own factor, as in [the enclosed solve](electrostatics_3d.md). Valid problems used to be
  refused from a ratio of about `1e5`; none of 72 with ratios from `1e4` to `1e6` is now.
- **Solve.** The free block is factored once per set of held nodes with SuperLU in its symmetric
  mode (minimum-degree ordering of `A^T + A`, no row pivoting) and reused for every column.

The alternatives were weighed before this one. A first-order Robin condition `dV/dn = -V/R` is
exact only for a centred monopole. A spherical-harmonic Dirichlet-to-Neumann map, which the
[axisymmetric open boundary](electrostatics_open_boundary.md) uses, is exact but couples every pair
of sphere nodes: a dense block of thousands of rows in 3D. Infinite elements need special shape
functions. A coupled boundary-element exterior would allow a non-spherical boundary and a layered
exterior, at the price of a dense block and singular quadrature; it is not offered.

## Example: two spheres

```python
import numpy as np
from galerkin.electrostatics3d_open import capacitance_matrix_3d_open

# mesh: the ball |x| < 1.6 with two spherical holes (radius 0.5 at z = -0.75 and z = 0.75);
# its outer faces tagged "outer"; a, b: the node ids of the two hole surfaces
C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, open_boundary="outer",
                               conductors={"a": a, "b": b})
# C / (4 pi eps0) at h = 0.1: [[0.5761, -0.1965], [-0.1965, 0.5761]]; the series gives
# [[0.5731, -0.1945], [-0.1945, 0.5731]]
```

## Validation

```sh
python -m pytest -q tests/galerkin/test_electrostatics3d_open.py \
  tests/galerkin/test_electrostatics3d_open_meshloom.py tests/galerkin/test_electrostatics3d_open_heavy.py
OPENPHYSICS_OPEN3D_HEAVY=1 python -m pytest -q tests/galerkin/test_electrostatics3d_open_heavy.py
```

The criteria were registered before the first engine run and are not relaxed. References are
independent of the engine: closed forms (`refsol.electrostatics.open_shell_capacitance_matrix` for the
concentric pair), refsol's two-sphere bispherical series (`two_sphere_capacitance_matrix`, checked against
the image-charge recursion to `1e-12`), and for the unit cube a stored Bempp-cl 0.4.2 value (P0
single layer on cube surfaces of 8, 16 and 32 squares per edge, Richardson extrapolated:
`C / (4 pi eps0 L) = 0.660685`; Bempp-cl is MIT-licensed and is not imported by any test). The
Bempp-cl values of the two-sphere cases agree with the series to `2.1e-4`. Errors are relative to
the reference (matrix entries: to the largest diagonal reference entry). Structured meshes are
geodesic spheres of frequency `n` copied at geometric radii; unstructured ones come from meshloom.
Measured on Linux, Python 3.12.

| Id | Case | Criterion | Measured | Verdict |
|---|---|---|---|---|
| K0b | every solve | conductor + free + infinity charge = 0 to 1e-10 | at most 9e-14 | met |
| K0c | every image ball | valid mesh bounded by the sphere's faces, dihedral < 170 deg | valid, largest 126 deg | met |
| K0d | off-centre sphere, h = 0.2 | moving and rotating the mesh changes C < 1e-10 | 2.2e-15 | met |
| K1 | isolated sphere a = 0.5, eps 2, structured, R = 0.75, 1, 1.5, n = 4, 8, 16 | order > 1.8 (8 to 16), n = 16 < 2e-3, spread over R < 1e-3 | n = 16: -3.7e-4, 7.9e-5, 4.9e-4; orders 2.00, 1.96, 1.99 | met |
| K2 | same meshes, the sphere grounded instead | open error < 0.05 of the grounded error | grounded +200 %, +100 %, +50 % at n = 16 | met |
| K3 | inner sphere 0.5, gap eps 3 to 0.75, conducting shell to 1, eps 2 to R = 1.5 | C12 = -C11 to 1e-10; n = 16 < 2e-3; order > 1.8 | 3e-16; 8.9e-4; 2.00 | met |
| K4 | sphere 0.5 at z = 0.4 in R = 1.2, h = 0.2, 0.1, 0.07 | h = 0.1 < 1.5e-2, decreasing, < 0.1 of grounded | 1.31e-2, 3.22e-3, 1.22e-3; grounded +92 % | met |
| K5 | spheres 0.5 at z = ±0.75 in R = 1.6, h = 0.2, 0.1, 0.07 | h = 0.1 < 1.5e-2, decreasing, symmetric to 5e-3, C12 < 0, positive definite | 2.00e-2, 5.23e-3, 2.18e-3; 4.1e-5 | met |
| K6 | spheres 0.5 at z = -0.4 and 0.25 at z = 0.6 in R = 1.3, h = 0.1, 0.07 | h = 0.1 < 2e-2, decreasing | 9.88e-3, 4.85e-3 | met |
| K7 | disk a = 0.5 (zero thickness) in R = 1, h = 0.1, 0.07, 0.05, vs 8 eps0 a | h = 0.1 < 5e-2; decreasing; order > 0.5 | 7.26e-2, 4.96e-2, 3.50e-2; order 1.04 (0.07 to 0.05) | h = 0.1: registered, not met; decreasing and order: met |
| K8 | net charge from the image centre | < 1e-2 (K1 n = 16, K4 h = 0.1) | 1.2e-3, 1.8e-3 | met |
| K9 | eps 2 (1 + 0.1 i), homogeneous | C scales by eps to 1e-12, Im C >= 0 | 2.0e-15 | met |
| K10 | unit cube in R = 1.2, h = 0.1, 0.07, vs Bempp-cl | h = 0.1 < 3e-2, decreasing | 1.38e-2, 9.60e-3 | met |

The disk's gate was registered low on purpose: the charge density of a thin disk is singular at its
rim (like `r^-1/2` in the distance to the edge), so on a uniform mesh the energy, and with it the
capacitance, converges at about first order in `h` instead of second.

The default test files run the structural rows, K2 at n = 4 and 8, K4, K6, K7 (recorded, not
gated) and K10; the n = 16 shells, K5 and the finer meshloom rows need `OPENPHYSICS_OPEN3D_HEAVY=1`.

## Cost and the number of image layers

With the default `image_layers` the image ball has more nodes than many interior meshes (the
two-sphere mesh at h = 0.1: 14857 interior nodes and about 40000 image nodes in 15 layers), and the sparse
factor's fill grows with it. Measured afterwards (not a registered criterion), on the same meshes:

| Case | Layers | Error | Seconds |
|---|---|---|---|
| K5 h = 0.1 | 15 (default), 7, 3, 1 | 5.23e-3, 5.29e-3, 5.56e-3, 6.77e-3 | 149, 42, 12, 2 |
| K4 h = 0.1 | 11 (default), 5, 2, 1 | 3.22e-3, 3.25e-3, 3.39e-3, 3.66e-3 | 20, 6, 1, 1 |
| K1 R = 1.5 n = 16 | 14 (default), 7, 3, 1 | 4.867e-4 in every case (a centred monopole's image is constant) | 101, 99, 29, 19 |

Halving `image_layers` costs about 1 % of the error and saves most of the time; pass it when speed
matters. The default is unchanged.

## Half space over a plane

With `plane` (a face tag of the mesh on one plane) and `plane_condition`, the open space is the half space above
an infinite plane, which is either grounded everywhere (`"ground"`) or insulated everywhere (`"insulated"`, zero
normal D: a mirror plane). The mesh stands on the plane and ends on a hemisphere `open_boundary` centred on it.

```python
C = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors={"pad": pad_nodes},
                               open_boundary="outer", plane="plane", plane_condition="ground")
```

- **Method.** Reflection in the plane turns the half space into all space, with the reflected potential odd
  (grounded plane) or even (insulated). A Kelvin transform centred on the plane keeps the plane and the parity, so
  the energy identity above holds half by half: the image is a half ball built from the hemisphere's triangles,
  its flat faces (tagged `"plane"`, `KelvinImage.plane_nodes`, `plane_normal`) lying on the plane. A grounded
  plane holds the mesh's plane nodes and the image's at 0 V; an insulated plane adds nothing (natural condition).
- **Checks on input.** The plane's nodes lie on one plane, the sphere's centre on it, the hemisphere on one side
  with its rim on the plane, all to `1e-8 R`; no conductor node on a grounded plane.
- **Charges.** `charge["ground"]` sums the reactions of every held plane node, the mesh's and the image's, and
  `charge["ground"]`, the conductor and free charges and `charge["infinity"]` sum to zero. Over a grounded plane
  only the mesh part of `charge["ground"]` is a physical charge (on the plane inside the hemisphere): the image's
  reactions and the infinity term are Kelvin-weighted (an image charge is the physical one times `R / |x - c|`),
  so they do not split the far plane charge physically. The physical charge of the whole grounded plane is minus
  the conductor and free charges. Over an insulated plane the infinity charge is, as in all space, minus the net
  charge.

### Validation (half space)

Criteria registered before the first run of this stage; references independent of the engine: refsol's image
series for a sphere over a grounded plane (`sphere_over_ground_plane_capacitance`, checked against the two-sphere
series), `C_aa + C_ab` of the two-sphere series for an insulated plane, Love's integral equation for a disk over a
grounded plane (`disk_over_ground_plane_capacitance`; Bempp-cl image screens agree to 1.5e-4), and stored
Bempp-cl 0.4.2 values for two spheres over a grounded plane (P0 single layer on the spheres and their images,
Richardson extrapolated: `C / (4 pi eps0) = [[0.421025, -0.074207], [-0.074207, 0.421025]]`).

| Id | Case | Criterion | Measured | Verdict |
|---|---|---|---|---|
| H0 | every solve and image half ball | balance to 1e-10; valid half ball bounded by the hemisphere and the plane | balance at most 4e-15; valid, plane nodes within 9e-16 R, dihedral at most 135 deg | met |
| H1 | half mesh vs its mirrored full mesh (C21) | insulated `C = C_full / 2`, grounded `C` = full-space charge with the mirror at -1 V, to 1e-10 | equal to the last bit (potentials within 2.4e-15) | met |
| H2 | sphere a = 0.5 at height 0.75 over a grounded plane, R = 1.5, h = 0.2, 0.1, 0.07 | h = 0.1 < 1.5e-2, decreasing, order (0.1 to 0.07) > 1.2 | 2.48e-2, 6.58e-3, 2.75e-3; order 2.45 | met |
| H3 | the same over an insulated plane | h = 0.1 < 1.5e-2, decreasing | 9.04e-3, 2.43e-3, 1.01e-3 | met |
| H4 | sphere a = 0.5 at height 1.0, R = 1.6, h = 0.1, grounded | < 1.5e-2; `|charge["infinity"]| < 2e-2 |C|` | 4.75e-3; 0.279 | first met; second registered, not met (wrong premise: the infinity term is not a physical charge over a grounded plane, see above) |
| H5 | H2 meshes with the hemisphere grounded too | open error < 0.1 of the truncated error | truncated +39 %, +35 %, +35 % | met |
| H6 | two spheres a = 0.3 at (±0.45, 0, 0.6) over a grounded plane, R = 1.5, h = 0.1, 0.07, vs Bempp-cl | h = 0.1 each entry < 2e-2; symmetric to 5e-3; C12 < 0; positive definite; decreasing | 2.03e-2, 8.01e-3; 6.1e-4 | level at h = 0.1: registered, not met; the rest met |
| H7 | disk a = 0.5 at height 0.25 over a grounded plane, R = 1.2, h = 0.1, 0.07, 0.05, vs Love | decreasing, order (0.07 to 0.05) > 0.5, h = 0.05 < 5e-2 (h = 0.1 recorded only) | 1.12e-1, 7.46e-2, 5.18e-2; order 1.08 | level at h = 0.05: registered, not met; decreasing and order met |
| H8 | complex permittivity 2 (1 + 0.1 i), grounded | C scales by eps to 1e-12, Im C >= 0 | 1.4e-17 | met |
| H9 | the full-sphere path | outputs bit-identical to before this change, per OpenBLAS kernel | identical (SkylakeX and Haswell) | met |
| H10 | refusals | each raises | yes | met |

`tests/galerkin/test_electrostatics3d_halfspace.py` runs H0–H3, H5, H8 and H10 by default (about 40 s);
`test_electrostatics3d_halfspace_heavy.py` holds H2's order, H4, H6 and H7 under `OPENPHYSICS_OPEN3D_HEAVY=1`.

## Limitations

- The open boundary must be a sphere or, over a plane, a hemisphere, with a homogeneous, charge-free exterior.
  A layered exterior (a substrate reaching infinity) is not offered, and the plane must be entirely grounded or
  entirely insulated.
- The potential outside the sphere is not evaluated; the image function `w` on the image mesh is
  returned (`image_potential`, with `image.mesh`), from which `u` follows by the transform above.
- P1 only; the sphere and curved conductors are faceted, which adds an `O(h^2)` geometric error.
- A direct sparse factor: memory and time grow quickly with the mesh (K5 at h = 0.07 is the largest
  case run here). No iterative solver is offered.
- NumPy and SciPy only: no JAX or PyTorch derivatives; no anisotropic permittivity.
