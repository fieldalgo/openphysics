# Axisymmetric electrostatics in open space

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_open_boundary.md)

`open_boundary` lets an [axisymmetric electrostatic](electrostatics_axisymmetric.md)
solve, or its capacitance matrix, extend to infinity. The (r, z) mesh ends on a
sphere around the structure, and the exterior is accounted for exactly. A
grounded wall at a finite distance is no longer needed.

```python
import numpy as np
from galerkin.electrostatics import capacitance_matrix, solve_electrostatics
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(1.0, np.pi, 8, 24)                   # bent into the (r, z) half plane between two spheres
radius, angle = 1.0 + grid.nodes[:, 0], grid.nodes[:, 1]
nodes = np.column_stack([radius*np.sin(angle), -radius*np.cos(angle)])
nodes[np.isin(angle, (0.0, np.pi)), 0] = 0.0               # the axis r = 0 exactly
tags = {"sphere": "left", "outer": "right"}                # a conductor of radius 1 m; the mesh ends at 2 m
mesh = Mesh(nodes, grid.triangles, {new: grid.boundary[old] for new, old in tags.items()},
            {new: grid.boundary_edges[old] for new, old in tags.items()}, grid.regions, grid.region_names)
sphere = mesh.boundary["sphere"]
result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"ball": (sphere, 1.0)},
                              coordinate_system="axisymmetric", open_boundary="outer")
C = capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"ball": sphere},
                       coordinate_system="axisymmetric", open_boundary="outer")
```

The arguments:

```text
solve_electrostatics(mesh, *, relative_permittivity, conductors, ground=None, ...,
                     coordinate_system="axisymmetric", open_boundary="outer")
capacitance_matrix(mesh, *, relative_permittivity, conductors, ground=None,
                   coordinate_system="axisymmetric", open_boundary="outer")
```

## The boundary

`open_boundary` is a tag of `mesh.boundary_edges`. Its edges must lie on one
circle `r^2 + (z - c)^2 = R^2` centred on the axis, to `1e-8 R`, and form one
connected arc in one of these shapes:

| Arc | Exterior | Legendre degrees |
|---|---|---|
| axis to axis (`theta` 0 to `pi`) | all space outside the sphere | all `n >= 0` |
| axis to the plane `z = c` (a hemisphere, either side) with the arc's node on the plane free | a half space whose plane `z = c` is insulated (a mirror plane) beyond `R` | even `n` |
| as above with that node in `ground` (0 V) | a half space whose plane `z = c` is grounded beyond `R` (a ground plane) | odd `n` |

Outside the sphere, space must be homogeneous and free of charge. Its permittivity
is that of the triangles along the arc, which must all share one value; it may be
real, complex (NumPy) or a live JAX or PyTorch value. `V -> 0` at infinity is the
reference. Arc nodes must not be held at a potential, except the plane node of a
grounded plane. Inside the sphere the mesh is arbitrary, with dielectrics,
conductors, free charge and the axis as in the axisymmetric contract.

## Method and choice

In the homogeneous exterior, `V = sum_n a_n (R/rho)^(n+1) P_n(cos theta)` and
`-dV/drho = (n+1)/R V_n` on the sphere, mode by mode. This exact
Dirichlet-to-Neumann (DtN) map enters the weak form as the boundary term

```text
eps0 eps_out sum_n (n+1)(2n+1) / (4 pi R^3 f) c_n c_n^T,   c_n,i = int phi_i P_n(cos theta) 2 pi r ds
```

with `f = 1` on a sphere and `1/2` on a hemisphere. It is symmetric and positive
definite on the boundary trace, and it is a dense block over the arc's nodes. The
projections `c_n` are computed with 8 Gauss points per straight edge. Degrees up to
the number of arc edges are kept (one degree per edge on a hemisphere). The
stiffness `K` then includes this term:

- `V^T K V / 2` is the energy of all space, exterior included.
- The charge route and the energy route of the capacitance matrix still agree.
  Both, and the charge check of a solve, use this same term, so an error in it is not seen.
- `charge["infinity"]` is the charge at infinity: minus the flux through the
  sphere, so that it balances the conductor and free charges.

The alternatives were compared before this one was chosen.

- **First-order Robin** `dV/dn = -V/R` is a sparse, local condition. It is exact
  only for the monopole, so a sphere off the boundary's centre carries a
  truncation error. Measured for a sphere `a = 1` at `z = 0.8` on the same
  Delaunay meshes (h = 0.08):

  | R / a | DtN | Robin |
  |---|---|---|
  | 2.5 | 6.8e-4 | -2.1e-2 |
  | 3.5 | 8.1e-4 | -7.0e-3 |
  | 6 | 8.5e-4 | -6.6e-4 |

  DtN leaves only the discretisation error. A second-order Robin condition
  removes the dipole term but not the higher ones.
- **Kelvin transform** and **infinite elements** are also exact or high order. They
  need a second mapped mesh or special elements, and give no more accuracy than
  DtN for a spherical boundary.

The cost of DtN is a dense `B x B` block for `B` arc nodes. That is small for an
axisymmetric meridian, whose arc has tens to hundreds of nodes.

## Example: an isolated disk

```python
# mesh: the quarter disk rho <= 2 a, z >= 0 in (r, z); disk nodes on z = 0, r <= a; arc tagged "outer"
result = solve_electrostatics(mesh, relative_permittivity=1.0, coordinate_system="axisymmetric",
                              open_boundary="outer", conductors={"disk": (disk_nodes, 1.0)})
C = 2 * result.charge["disk"]   # both faces: the mesh is the upper half; exact 8 eps0 a
```

The plane `z = 0` beyond the disk is insulated (the mirror plane, even degrees).
Put the plane nodes and the arc's plane node in `ground` for a disk above a ground
plane instead.

## Validation

```sh
python -m pytest -q tests/galerkin/test_electrostatics_open_boundary.py
```

References are closed forms written in the test, independent of the engine.
Measured on Linux, Python 3.13.18, NumPy 2.5.4, SciPy 1.18.1. The gates on the
coarsest boundary-radius case and the Delaunay cases were set after a first run of
the measurement script. They are marked "after".

| Case | Gate | Measured |
|---|---|---|
| Isolated sphere `a = 1`, `eps_r = 2`, structured shell to `R = 1.5, 2, 4`, three refinements | order > 1.9, finest < 5e-4 (after); charge C = energy C to 1e-12; sphere + infinity charge 0 to 1e-10 | R = 1.5: 5.23e-3, 1.30e-3, 3.25e-4; R = 2: 3.01e-4, 7.77e-5, 1.96e-5; R = 4: 1.63e-3, 4.10e-4, 1.03e-4 (orders 2.0) |
| Sphere `a = 1` at `z = 0.8`, Delaunay h = 0.1, `R = 2.5, 3.5, 6` | each < 2e-3, spread < 1e-3 (after) | 1.16e-3, 1.33e-3, 1.40e-3 |
| Hemisphere with an insulated plane (even degrees), `R = 2`: twice the half | order > 1.9, finest < 1e-4 | 3.01e-4, 7.77e-5, 1.96e-5 |
| Sphere `a = 1` centred at `h = 1.5` above a grounded plane (odd degrees) vs the image series `4 pi eps a sinh(alpha) sum 1/sinh(n alpha)` (C = 1.5354 × 4 pi eps a) | (R 3, h 0.1) vs (R 5, h 0.1) within 1e-3; (R 3, h 0.05) < 2e-3 and smaller (after); charges balance with infinity to 1e-10 | 2.29e-3, 2.44e-3, 5.90e-4 |
| Isolated thin disk vs `8 eps0 a`, quarter domain `R = 2 a`, rings graded at the rim, h = 0.2, 0.1, 0.05 | decreasing, finest < 6e-3 (after) | 5.97e-3, 3.48e-3, 1.85e-3 (rim singularity: order about 0.8) |
| Two spheres `a = 0.5` at `z = ±1`, `eps_r = 3`: capacitance matrix | symmetric, positive definite, equal diagonal to 2e-3, negative mutual | C / (4 pi eps a) = [[1.0784, -0.2726], [-0.2726, 1.0784]] |
| JAX permittivity: `dC/d eps_r = C / eps_r` | 1e-12 | passes |

The test file also checks that `open_boundary=None` leaves the Cartesian and
axisymmetric results unchanged. It checks the refusals: Cartesian coordinates, an
unknown tag, an arc not on an axis-centred circle, a potential held on the arc, a
conductor named `"infinity"`, an inhomogeneous exterior, a plane node at a nonzero
potential, and `capacitance_matrix` with neither ground nor open boundary.

## Limitations

- Axisymmetric only. The planar problem has no zero potential at infinity (the
  potential of a net line charge grows like `ln rho`) and is not offered.
- The exterior must be homogeneous and charge-free. A layered exterior, such as a
  substrate that reaches infinity, needs the boundary placed where only one
  medium remains, or a ground plane through the half-space form.
- A hemisphere's plane must be entirely insulated or entirely grounded beyond `R`.
- The arc is polygonal, which adds an `O(h^2)` geometric error.
