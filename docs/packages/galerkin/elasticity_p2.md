# Quadratic (P2) plane elasticity, straight-sided or curved

**English** | [한국어](../../locales/ko/pages/packages/galerkin/elasticity_p2.md)

`element_order=2` solves [plane elasticity](elasticity2d.md) (plane strain or plane
stress) with quadratic Lagrange triangles. `curved_edges` makes the triangles along
circular boundaries isoparametric, with the same contract as
[curved P2 electrostatics](electrostatics_p2.md#curved-edges). The default
`element_order=1` is the linear P1 solve and is unchanged bit for bit.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(1.0, np.pi/2, 4, 8)                  # bent into a quarter of a ring, radii 1 m and 2 m
radius, angle = 1.0 + grid.nodes[:, 0], grid.nodes[:, 1]
tags = {"inner": "left", "outer": "right", "bottom": "bottom", "left": "top"}
mesh = Mesh(np.column_stack([radius*np.cos(angle), radius*np.sin(angle)]), grid.triangles,
            {new: grid.boundary[old] for new, old in tags.items()},
            {new: grid.boundary_edges[old] for new, old in tags.items()}, grid.regions, grid.region_names)
result = solve_elasticity(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
    prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0},   # (boundary tag, component)
    traction={"inner": lambda points, normals: -1e8*normals},            # pressure on the hole
    element_order=2,
    curved_edges={"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 2.0)},
)
```

## Scope

| | P2 (`element_order=2`) |
|---|---|
| Planes | `"strain"` and `"stress"` |
| Material | scalar or `{region name: value}` `youngs_modulus` and `poisson_ratio` |
| Body force | constant `(2,)` or a callback evaluated at the 36 mapped quadrature points of every triangle |
| Boundary data | `prescribed_displacement`, `traction` (`(2,)` or callback `(points, outward_normals) -> (Q, 2)`) |
| Refused | `motion` and JAX or PyTorch values |

## Discretisation

- **Unknowns.** Two displacement components at the mesh nodes and at one point per mesh edge (its
  midpoint, on the circle for a curved edge).
- **Elements.** Every triangle uses its quadratic map. The stiffness `B^T D B` and the body force are
  integrated with the 6×6 Gauss–Duffy rule at the mapped points; a triangle whose Jacobian is not
  positive at a quadrature point is refused.
- **Traction.** Integrated along the quadratic edge with a 6-point Gauss–Legendre rule, weights
  `|x'(s)|`; callbacks receive those points and the unit outward normal of `x'(s)`, so a pressure
  `-p n` follows the curved edge.
- **Prescribed displacements.** A `(node, component)` key holds that node; an edge whose two endpoints
  hold the same component and that no tag lists is held at their mean. A `(tag, component)` key with a
  scalar or a callback `(points) -> (Q,)` holds every node and edge unknown of the tag's edges at the
  value at its point. Two different values for one unknown are refused (equal means within `1e-12` of the
  larger one, or, near 0, of the largest given displacement, or of 1 m when that value exceeds 1 m),
  and every connected component must be held against its three planar rigid motions, as in P1. Tag keys also work with
  `element_order=1` (expanded to node keys) and are refused with `motion`.

## Results

`ElasticityResult` keeps its P1 shapes. `displacement` (N, 2) is the P2 field at the nodes; `strain` and
`stress` (M, 3) are taken at each triangle's (mapped) centroid, where the field varies inside the
triangle; the applied, reaction and residual forces (N, 2) split each edge unknown's force half to each
endpoint, so sums over nodes, such as the support reactions, are exact.

## Validation

```sh
python -m pytest -q tests/galerkin/test_elasticity_p2_curved.py tests/galerkin/test_elasticity_p2_patch.py
```

The gates were registered before the results. Measured on Linux x86_64, Python 3.12, NumPy 2.5.4,
SciPy 1.18.1, one thread; E = 200 GPa, nu = 0.3. Errors are relative L2 and `H^1`-seminorm errors over
the discrete domain, from all P2 unknowns.

### Closed forms and a manufactured solution

| Case (plane strain; plane stress below) | Curved P2: L2; orders | Curved H1 orders | Straight-sided P2: L2; orders |
|---|---|---|---|
| E-1 Lamé cylinder 1..2, inner pressure 100 MPa, n = 2 to 16 | 4.23e-3 … 7.83e-6; 3.05, 3.02, 3.00 | 1.88, 1.96, 1.98 | 2.35e-2 … 3.30e-4; 2.11, 2.04, 2.01 |
| E-2 Kirsch plate, quarter `[0, 4]²` without `r < 1`, the exact traction on the outer sides, n = 2 to 32 | 3.54e-2 … 1.73e-5; 1.74, 2.58, 3.26, 3.42 | 1.12, 1.47, 1.76, 1.91 | 4.32e-2 … 4.71e-5; 1.77, 2.48, 2.89, 2.71 |
| E-3 manufactured `u = 1e-3 (sin 0.7x cos 0.4y, cos 0.7x sin 0.4y)`, body force, tag-callback displacements, exact outer traction, n = 2 to 16 | 2.21e-3 … 3.74e-6; 3.09, 3.08, 3.04 | 2.02, 2.03, 2.02 | 3.09e-3 … 2.20e-5; 2.79, 2.27, 2.07 |

Plane stress: E-1 curved 7.36e-6 (orders 3.06, 3.03, 3.01), E-2 1.59e-5 (H1 1.75, 1.91 last), E-3 3.74e-6.

| Gate | Threshold | Result |
|---|---|---|
| G-1 | curved: L2 order ≥ 2.7 and H1 order ≥ 1.8 over the last two level pairs, both planes | met for E-1 and E-3; E-2: L2 met (3.26, 3.42; 3.26, 3.39), H1 **registered, not met** for the pair (8, 16): 1.76 (strain), 1.75 (stress); (16, 32) gives 1.91 |
| G-2 | finest curved L2 ≤ 5e-5, H1 ≤ 5e-3 | met (largest 1.73e-5 and 2.10e-3) |
| G-3 | finest curved L2 at least 10 times below straight's, last order 0.5 higher | met for E-1 (42 and 42 times); order part met everywhere; ratio **registered, not met** for E-2 (2.7, 2.9 times) and E-3 (5.9, 4.8 times) |
| G-9 | free residual ≤ 1e-9 of the largest applied force; applied + reaction = 0 per component within 1e-10 | met (at most 3.4e-13 and 1.3e-13) |

**G-3's ratio follows the level, not a defect of the curved element** (measured after the results, plane strain). The
straight-sided error falls at order 2 and the curved one at order 3, so their ratio about doubles with each level, and the level where it passes 10
depends on the case. One level further, at n = 32, E-3 reaches 11.8 times. E-2 gives 2.7 times at n = 32 and 5.2 times at n = 64, where its curved error is 1.10 times
that of the P2 nodal interpolant of the exact displacement (2.78 times at n = 8).

On the Kirsch plate both solves are still before their asymptotic rates at these levels: the
straight-sided L2 order rises to 2.89 before falling to 2.71, and the curved H1 order reaches 1.8 only
over (16, 32). The cause was not investigated further.

### Patch, Jacobian, unchanged P1, refusals

| Gate | Threshold | Result |
|---|---|---|
| G-5 quarter annulus and Kirsch plate, curved, n = 2, 4, 8, both planes: a linear displacement by tag displacements everywhere, or on the straight sides with the traction `sigma.n` on the arcs | every unknown within `1e-11 max|u|`, centroid stress within `1e-10 max|sigma|` | met: at most 1.3e-14 and 3.9e-14 |
| G-6 every curved triangle on the 231-point lattice | `det J > 0` | quarter annulus 0.804, 0.913, 0.959, 0.980; Kirsch 0.909, 0.965, 0.985, 0.993, 0.997; a folded mesh is refused |
| G-7 `element_order=1` against the call without it | every result array equal | met |
| G-10 refusals | raise | met: `motion`, JAX values, `element_order` 0, 3, `True`, `2.0`, `"2"`, `curved_edges` with order 1 or malformed, a component other than 0 or 1, unheld rigid modes, two values for one unknown |

### Independent cross-check

Registered before the results, with the stored values produced before any galerkin value of the case:
scikit-fem 12.0.2 (BSD-3-Clause) `MeshTri2` isoparametric P2 solves of E-1 in plane strain on the same
meshes, curved map, 36-point Duffy rule and 6-point edge rule, n = 2, 4, 8, 16, curved and straight-sided
(`tests/galerkin/test_crosscheck_skfem_heat_elasticity_p2_curved.py`, record
`curved_p2_elasticity_xe_lame.json`). The meshes match first, then vertex displacements within `1e-10`
of their largest value and the energy `U^T K U` and mean inner radial displacement within `1e-10`
relative: met at every level, at most 3.9e-13, 2.4e-13 and 9.5e-14.

## Limitations

- **Circles only**, as for heat and electrostatics; other curves stay polygonal.
- **Stress at centroids.** The P2 stress varies inside the triangle; the result reports it at the
  centroid only.
- **Linear only.** Shape derivatives and JAX/PyTorch inputs need `element_order=1`.

## Coupled to pore pressure

[`galerkin.poroelasticity`](poroelasticity.md) couples this P2 skeleton to a P1 pore pressure (Biot, plane
strain); with `biot_coefficient=0` it reproduces `solve_elasticity(element_order=2)` to 1e-12.
