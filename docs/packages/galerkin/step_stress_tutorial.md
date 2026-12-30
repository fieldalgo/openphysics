# Tutorial: stress in a bracket from a STEP file

**English** | [한국어](../../locales/ko/pages/packages/galerkin/step_stress_tutorial.md)

[Documentation home](../../README.md) · [Mechanics](../../physics/mechanics.md)

An L bracket is screwed to a wall through two holes and carries 100 N on its shelf. This page goes from its STEP file to
the stress and checks the answer by hand. It needs only packages that pip installs: galerkin, gmshio and Gmsh. Studio's
[CAD route](../simcase/cad_imported_part_guide.md) reads STEP files too, but needs the CAD worker and meshloom, which
`pip install "openphysics[cad]"` adds.

```bash
python -m pip install "gmsh<5"
```

Gmsh has its own licence (GPL); gmshio runs it as a separate program ([gmshio](../gmshio/overview.md)).

## 1. A STEP file

Use your own part. To follow this page exactly, save this as `make_bracket.geo` and run `gmsh -0 make_bracket.geo`; it
writes `bracket.step`:

```text
// your CAD system writes this file; here Gmsh does: an L bracket, 6 mm thick, with two 8 mm holes
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 60, 40, 6};
Box(2) = {0, 0, 0, 6, 40, 50};
BooleanUnion(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
Cylinder(4) = {-1, 10, 38, 10, 0, 0, 4};
Cylinder(5) = {-1, 30, 38, 10, 0, 0, 4};
BooleanDifference(6) = { Volume{3}; Delete; }{ Volume{4, 5}; Delete; };
Save "bracket.step";
```

## 2. Name the faces and mesh

A STEP file has no names for supports and loads, so give them where the faces are. Save this as `bracket.geo`, beside the
STEP file:

```text
SetFactory("OpenCASCADE");
Merge "bracket.step";                      // coordinates in mm
Mesh.MeshSizeMax = 3;

// faces wholly inside a box {xmin, ymin, zmin, xmax, ymax, zmax}
holes() = Surface In BoundingBox {-1, 5, 33, 7, 35, 43};
shelf() = Surface In BoundingBox {5.9, -0.1, 5.9, 60.1, 40.1, 6.1};
free() = Surface {:};
free() -= holes();
free() -= shelf();

Physical Volume("bracket") = Volume {:};
Physical Surface("holes") = holes();
Physical Surface("shelf") = shelf();
Physical Surface("free") = free();         // every outer face needs exactly one name
```

To see your part and its face numbers, open the STEP file with `gmsh bracket.step`. Where a box around a face is awkward, list
the numbers instead: `holes() = {7, 8};`.

## 3. Solve and check

```python
import numpy as np
from galerkin import QuadraticMesh3D, from_mesher
from galerkin.elasticity3d import solve_elasticity_3d
from gmshio import generate, to_fem3d

fem = to_fem3d(generate("bracket.geo", dim=3))
print({name: len(faces) for name, faces in fem.boundary_faces.items()}, "faces")
print("size", np.ptp(fem.nodes, axis=0), "mm")
fem.nodes = fem.nodes * 1e-3                           # mm to m: the solver takes metres and cannot tell

linear = from_mesher(fem)
mesh = QuadraticMesh3D.from_mesh(linear)               # ten-node tetrahedra: good in bending
held = np.unique(mesh.lift_faces(linear.tagged_faces["holes"]))
load, area = 100.0, 0.054 * 0.040                      # N on the shelf's top face, m^2
result = solve_elasticity_3d(
    mesh, youngs_modulus=69e9, poisson_ratio=0.33,     # aluminium
    prescribed_displacement={(int(n), axis): 0.0 for n in held for axis in range(3)},
    traction={"shelf": (0.0, 0.0, -load / area)})

print("reaction", result.reaction_force.sum(axis=0).round(6), "N")
print("largest deflection", result.displacement[:, 2].min() * 1e3, "mm")

# check: bending stress of the shelf at x = 30 mm, against M y / I of a cantilever from there to its end
centre = linear.nodes[linear.tets].mean(axis=1)
slab = (abs(centre[:, 0] - 0.030) < 0.003) & (centre[:, 2] > 0.0045)
moment = load / 0.054 * 0.030**2 / 2
height = centre[slab, 2].mean() - 0.003
print("stress", result.stress[slab, 0, 0].mean() / 1e6, "MPa; beam", moment * height / (0.040 * 0.006**3 / 12) / 1e6, "MPa")
```

It takes about 8 s and prints (the last digits differ between machines and Gmsh versions):

```text
{'holes': 112, 'shelf': 598, 'free': 2242} faces
size [60. 40. 50.] mm
reaction [  0.  -0. 100.] N
largest deflection -0.1465511977404454 mm
stress 2.3870369424840385 MPa; beam 2.3543324025278043 MPa
```

Read the lines in this order:

1. **The faces.** Every name has faces, or a box in step 2 missed its target.
2. **The size** is your part's in millimetres. The solver takes metres and cannot tell: without the `1e-3` it solves a bracket
   60 m long and reports no error.
3. **The reaction** equals the load. In the wrong unit it is 100 MN here.
4. **The stress in the middle of the shelf** is within 1.4 % of beam theory, and within 0.5 % with `MeshSizeMax = 2`.

## 4. Before you use the number

- **Use ten-node tetrahedra.** With `linear` in place of `mesh`, the four-node elements give 0.089 mm instead of 0.147 mm and
  a stress 15 % low on the same mesh.
- **Refine once.** With `MeshSizeMax = 2` the deflection changes by 0.2 %.
- **Do not read the peak** at the sharp inner corner or at the edges of the held holes: the exact stress there is infinite,
  and the number grows with every refinement. Model the fillet, or read the stress a wall thickness away.
- **The holes are glued here**, which is stiffer than screws.
