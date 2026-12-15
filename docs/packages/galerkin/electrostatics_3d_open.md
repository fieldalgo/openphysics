# 3D electrostatics in open space

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_3d_open.md)

`galerkin.electrostatics3d_open` solves the [3D electrostatic problem](electrostatics_3d.md) with
`V -> 0` at infinity. The mesh ends on a sphere, and the space outside it is carried exactly by a
Kelvin-transformed copy. A grounded or insulated box at a finite distance is no longer needed, and its
truncation error disappears: an isolated sphere of radius `a` inside a grounded sphere `R` has
`C = 4 pi eps a R / (R - a)`, 50 % high at `R = 3a/2`, while the open solve leaves only the
discretisation error.

```python
from galerkin.electrostatics3d_open import (solve_electrostatics_3d_open, capacitance_matrix_3d_open,
                                            kelvin_image_mesh)

solve_electrostatics_3d_open(mesh, *, relative_permittivity, conductors, open_boundary, ground=None,
                             free_charge_density=None, image_layers=None)
capacitance_matrix_3d_open(mesh, *, relative_permittivity, conductors, open_boundary, ground=None,
                           image_layers=None)
kelvin_image_mesh(mesh, open_boundary, *, image_layers=None)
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
- **Energy.** `stored_energy` is the energy of all space, exterior included.
- **Capacitance matrix.** Conductors against infinity (and the optional ground), every other
  conductor at 0 V. As in `capacitance_matrix_3d`, the charge route and the energy route
  `V_i^T K V_j` must agree to `1e-10` of the largest entry; the matrix is then symmetrised.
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
| K10 | unit cube in R = 1.2, h = 0.1, 0.07, vs Bempp-cl | h = 0.1 < 3e-2, decreasing | K10_VALUES | K10_VERDICT |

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

## Limitations

- The open boundary must be a sphere, with a homogeneous, charge-free exterior. A layered exterior
  (a substrate reaching infinity) or a ground plane through the exterior (the half-space forms of
  the axisymmetric solver) are not offered.
- The potential outside the sphere is not evaluated; the image function `w` on the image mesh is
  returned (`image_potential`, with `image.mesh`), from which `u` follows by the transform above.
- P1 only; the sphere and curved conductors are faceted, which adds an `O(h^2)` geometric error.
- A direct sparse factor: memory and time grow quickly with the mesh (K5 at h = 0.07 is the largest
  case run here). No iterative solver is offered.
- NumPy and SciPy only: no JAX or PyTorch derivatives; no anisotropic permittivity.
