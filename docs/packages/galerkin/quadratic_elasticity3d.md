# Quadratic tetrahedra for 3D solids

**English** | [한국어](../../locales/ko/pages/packages/galerkin/quadratic_elasticity3d.md)

Use ten-node tetrahedra when bending or a local interface moment requires a more accurate displacement field. Lift an existing linear mesh with `QuadraticMesh3D.from_mesh`, then use the same static elasticity, prescribed-temperature or temperature-history solver as for linear tetrahedra.

```python
import numpy as np
from galerkin import QuadraticMesh3D, box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

vertices = box_mesh(0.01, 0.008, 0.002, 4, 3, 2)
solid = QuadraticMesh3D.from_mesh(vertices)
fixed = {(int(node), axis): 0.0 for node in solid.boundary["x0"] for axis in range(3)}
temperature = 300.0 + 5.0 * vertices.nodes[:, 2] / 0.002
result = solve_thermoelasticity_3d(
    solid, youngs_modulus=70e9, poisson_ratio=0.25, prescribed_displacement=fixed,
    temperature=temperature, stress_free_temperature=300.0,
    linear_expansion_coefficient=12e-6,
)
assert result.displacement.shape == (solid.num_nodes, 3)
assert result.stress.shape == (vertices.num_tets, 3, 3)
```

### Mesh and boundary data

The four original vertices and six edge midpoints define each straight-sided tetrahedron. Original vertex IDs retain their positions in the node array. The remaining IDs follow the lexicographically sorted endpoint pairs in `solid.edges`. Tagged six-node triangles retain the orientation and row numbers of the linear boundary faces. Coincident faces on different material bodies remain separate. To clamp a face, use its node IDs from **the quadratic mesh** so that the edge midpoints are also prescribed.

The temperature array can contain one value in K per original vertex or one value per quadratic node. Vertex temperatures interpolate linearly inside each tetrahedron. With values on all ten nodes the thermal strain load uses the quadratic temperature field. Displacement and all nodal forces use the expanded mesh. Returned stress and strain tensors are element volume averages. Coordinates, forces, stresses and moments use m, N, Pa and N·m, respectively.

Matching faces support perfect displacement continuity or finite normal and tangential stiffness. With a finite interface, the solver integrates spring traction and its moment over the selected original face rows. A perfect bond supplies weak nodal forces. A partial patch uses each node’s share of the adjacent face areas, as described in the [interface guide](elastic_interface3d.md).

### Curved edges

On a round body the straight edges cut the circles to polygons, and no element order gives back the lost area or
stiffness. `CurvedMesh3D(quadratic, edge_nodes)` takes the edge nodes where you put them, for example on the exact
surface: one position in m per row of `quadratic.edges`. The numbering stays that of `QuadraticMesh3D`.

```python
quadratic = QuadraticMesh3D.from_mesh(mesh)
middle = quadratic.nodes[mesh.num_nodes:].copy()
rim = ...                                   # the rows of quadratic.edges whose two ends lie on the cylinder
middle[rim, :2] *= (radius / np.linalg.norm(middle[rim, :2], axis=1))[:, None]
curved = CurvedMesh3D(quadratic, middle)
result = solve_elasticity_3d(curved, ...)
```

`solve_elasticity_3d`, `solve_thermoelasticity_3d` and `solve_steady_heat_3d(..., element_order=2)` take it. It is a
type of its own: the other solvers of ten-node meshes integrate straight elements and refuse it. Tied or elastic
interfaces between separate faces and section resultants are refused too; bodies that share nodes are fine.

- **No folds.** The Jacobian determinant of a ten-node element is a cubic. The mesh is accepted only when its 20
  Bernstein coefficients are positive in every element, which proves the determinant positive everywhere. Otherwise
  it is refused with the number of such elements. An element with two faces on the same smooth
  surface is nearly flat where they meet and often fails.
- **Integration.** One rule serves the stiffness, the stresses and their nodal forces: eight positive points, exact for
  cubics. The four points of straight elements are not exact here, and a uniform stress would be off by their error.
  Volumes and the loads of a body force or a heat source are exact. Face loads use the degree-6 rule with the curved
  face's own normal and area at each point.
- **Uniform strain, rotation, uniform temperature gradient and free expansion** are reproduced to rounding on any
  curved mesh. On a quarter tube under inner pressure the error of the pressure's work falls 13 times when the elements
  are halved, against 4 times with straight edges.
- **Stress** is the volume mean of the element, as for straight elements, so a peak at a round surface still reads low.

### Heater switch-off

```sh
python examples/galerkin/elastic_interface_heater_3d.py --quadratic --refined
```

This example solves the DC and transient heat equations on the original mesh and transfers the vertex temperatures to the structural solve. It supplies 2 W for 1 s, then cools for 1 s. The hypothetical 25 µm layer has a Young’s modulus of 100 MPa and a Poisson ratio of 0.25. All moments below act on the free half of the heater interface about the cut centre (5, 4, 1.5) mm. Each comparison uses the same thermal time step of 1/64 s.

| Structural space | Tetrahedra | Tip z at switch-off (µm) | Axial shear (N) | Transverse moment (N·mm) |
| --- | ---: | ---: | ---: | ---: |
| Linear, same mesh as quadratic example | 4,608 | −0.29888 | −0.76250 | +0.082511 |
| Quadratic, refined example | 4,608 | −0.38832 | −0.52063 | −0.029577 |
| Quadratic, further refinement | 11,520 | −0.38727 | −0.52102 | −0.029661 |
| Independent quadratic reference with a through-thickness heat solution, half-width symmetry | 36,864 | −0.38610 | −0.52139 | −0.029738 |

The independent fourth-order brick solution gives −0.029732 N·mm. The two quadratic solid estimates above differ from it by 0.52% and 0.24%. For comparison, the earlier 138,240-element linear calculation gave −0.016553 N·mm. The positive and negative contributions to the moment nearly cancel. Both displacement and temperature resolution matter for this small net value. The finite-interface normal force converges more slowly. The refined example gives +0.818 mN, compared with +0.898 mN for the independent quadratic reference.

After a further second of cooling, the refined example gives −0.00976 µm tip displacement, +0.00303 N shear and +0.00319 N·mm moment. These are quasistatic responses to the computed temperature history.

The [3D section loads guide](solid_section3d.md) shows how to measure force and moment through a solid.
