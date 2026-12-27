# Coupling layer and kernel interface

**English** | [한국어](../../locales/ko/pages/packages/galerkin/coupling.md)

`galerkin.coupling` carries values from one physics to the next. It defines
what a *kernel* (a solver for one physics) must expose so that another kernel
can consume its result. The finite-element engine in this package is the first
kernel behind this contract. The API may change during 0.x
([stability](../../../CHANGELOG.md#stability-in-0x)).

```python
import numpy as np
from galerkin.coupling import Field, OneWayChain, transfer
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(.02, .01, 4, 2)  # metres
temperature = Field(mesh, np.full(mesh.num_nodes, 300.), location="node", unit="K")
same = transfer(temperature, mesh)     # identity on the same mesh
```

## Mesh contract

A kernel works on a `galerkin.mesh.Mesh` (2D, linear (P1) triangles) or a
`galerkin.mesh3d.Mesh3D` (linear tetrahedra), SI coordinates in metres. Two
meshes are the same for coupling when `MeshSignature` matches:

- node coordinates are exactly equal, without tolerance;
- element connectivity (triangles or tetrahedra) is equal, in the same element
  order and the same node order within each element;
- by default, element region indices and region names are equal too.
  `regions=False` compares geometry and connectivity only.

Boundary tags are not part of the signature: each physics sets its own
boundary conditions on the shared mesh. An exactly equal copy of a mesh
matches. Any other mesh is a different mesh.

A field keeps to its own kind of mesh: a triangle field given a tetrahedral
mesh, or the reverse, raises `ValueError` naming the mesh it needs. Quadratic,
curved and hexahedral 3D meshes (`QuadraticMesh3D`, `CurvedMesh3D`,
`HexMesh3D`) are refused. On tetrahedra a signature holds its connectivity in
`tets` and `triangles` is None; on triangles the reverse.

## Field contract

A `Field` is bound to the signature of the mesh it was built on.

| Item | Contract |
|---|---|
| `location` | `"node"`: one value per mesh node, shape (N,). `"element"`: one value per triangle or tetrahedron, constant on it, shape (M,). |
| `values` | Read-only float64 copy; finite real numbers. Booleans, complex, non-numeric, nonfinite and out-of-range values raise `ValueError`. |
| `unit` | Nonempty SI unit string, for example `"K"` or `"W/m^3"`. It is recorded, never converted or inferred. |
| Array library | NumPy only. JAX and PyTorch arrays raise `TypeError`: a field between physics would cut their derivative. |

The optional `name` labels the values in these error messages. `Field.on_mesh(mesh)`
returns the values after checking the signature, and raises `ValueError` with
the caller's message when the mesh differs.

## Transfer

`transfer(field, mesh)` returns a field bound to `mesh` with the same values,
location and unit: the identity on the same mesh. A different mesh raises
`ValueError`. There is no interpolation, averaging or projection between
meshes. Conservative projection between a grid and a mesh is planned together
with a second kernel and does not exist yet.

## Transfer between tetrahedral meshes

`galerkin.coupling.transfer3d` moves a scalar field between two independent
tetrahedral meshes (`Mesh3D`) of the same bodies, for a coupled study whose
physics are meshed separately (CAD document version 15, section 9). Its public
names are `interpolate_p1`, `transfer_conservative`, `plan_transfer`,
`TransferPlan`, `TransferRefused`, `Interpolated` and `Conserved`.

```python
import numpy as np
from galerkin.coupling.transfer3d import interpolate_p1, transfer_conservative
from galerkin.mesh3d import box_mesh

coarse, fine = box_mesh(.02, .01, .005, 4, 2, 1), box_mesh(.02, .01, .005, 8, 4, 2)  # metres
temperature = interpolate_p1(coarse, 300. + 100. * coarse.nodes[:, 0], fine,
                             outside_distance_limit=0.)
power = transfer_conservative(fine, np.full(len(fine.tets), 2e6), coarse,
                              outside_distance_limit=0.)
temperature.values, power.density, power.relative_error  # relative_error ~ 1e-16
```

- A mesh's bodies are its tetrahedron regions (`Mesh3D.regions`, body 0 when it
  has none); both meshes number them alike. Each target node or quadrature
  point is located among the source tetrahedra of its own body; a node shared
  by several bodies takes the lowest index. A point on a face or edge shared by
  several tetrahedra takes the one where it lies deepest, ties going to the
  lowest tetrahedron index, so the result does not depend on search order.
- `interpolate_p1(source_mesh, values, target_mesh, *, outside_distance_limit)` evaluates
  the nodal P1 field `values` at the target nodes. It reproduces any linear
  field to rounding.
- `transfer_conservative(source_mesh, density, target_mesh, *, outside_distance_limit)`
  moves a density with one value per source tetrahedron (any per-volume
  quantity, in the caller's unit). A degree-2, four-point rule on each target
  tetrahedron gives the raw density; each body is then rescaled by
  S_b / R_b, the source total over the raw total, so per-body totals are kept
  to rounding. `Conserved` returns the raw and rescaled densities, the totals
  per body (`bodies`, by index) and overall, and both relative errors against
  the source total.
- `outside_distance_limit` (a length in the meshes' unit, metres for galerkin
  meshes; one number, or `{body index: number}` with 0 for a missing body)
  bounds how far a point may lie outside its body's source mesh, as curved faces
  meshed with different chords do. A point within the limit takes its nearest
  point on that body's source boundary; `nodes_outside` or `points_outside`
  and `max_outside` report them. Any point beyond raises `TransferRefused`,
  which lists every such point with its body, distance and limit. A string, or
  a negative limit, is refused.
- `plan_transfer(source_mesh, target_mesh, *, outside_distance_limit,
  moves="both")` locates once what the plan moves and returns a
  `TransferPlan`: the target's nodes for `interpolate(values)`
  (`moves="interpolate"`), its quadrature points for `conserve(density)`
  (`moves="conserve"`), or both. Each method then moves any number of fields
  without searching again (a coupled loop's iterates), bit for bit as
  `interpolate_p1` and `transfer_conservative` would, which are one-shot plans;
  the other method of a one-kind plan raises `ValueError`. The plan's
  `nodes_outside`, `max_outside`, `points_outside` and `max_outside_points`
  report the points outside. `plan_transfer` refuses before moving anything,
  as the one-shot function of the same kind would: every node beyond the
  limit, or every quadrature point (indexed among all 4 T of them,
  tetrahedron t's being 4 t to 4 t + 3); with `"both"` the nodes first. A
  one-kind plan does half the search, and a density-only plan is not refused
  for a node that only an interpolation would use.
- Scalar fields only; no vector or tensor transfer, no transfer between
  different bodies.

## One-way chain

`OneWayChain(error)` runs the stages of a one-way workflow in order:

```python
chain = OneWayChain(lambda stage, exc, **context: RuntimeError(f"[{stage}] {exc}"))
with chain.stage("heat"):
    ...
with chain.stage("mechanics", time_index=3):
    ...
chain.completed  # ("heat", "mechanics")
```

A failing stage raises the exception built by `error(stage, exc, **context)`,
chained from the original cause. Each finished stage is recorded in order.
The chain has no iteration or feedback; fixed-point coupling (for example
[temperature-dependent Joule heating](temperature_joule_heating.md), or the
mechanics-to-heat [two-way gap coupling](thermal_mechanical_workflow.md#two-way-gap-coupling))
keeps its own loop.

## Limits

- P1 meshes only, of triangles (`Mesh`) or tetrahedra (`Mesh3D`), and scalar
  values only. Second-order, curved and hexahedral 3D meshes, vectors and edge
  (Nédélec) fields are not fields of this layer.
- `Field` and `transfer` work on the same mesh only; between tetrahedral
  meshes use `transfer3d` above. There is no grid-to-mesh transfer.
- NumPy only; derivatives do not cross a field.
- No general fixed-point driver. Four loops run inside this layer as internal
  modules, each moved unchanged from its caller and none part of the public
  API: `coupling.fixed_point` (the under-relaxed sweeps of the
  [multiphysics document](../simcase/multiphysics_document.md#solve-order-and-loops))
  and `coupling.picard` (the three loops of Studio's CAD studies: steady and
  transient conduction and heat, and heat and structure,
  [CAD document version 14](../simcase/cad_document_v14.md)). They are separate
  algorithms, not one (the two conduction-and-heat loops share a stopping test;
  the other two have their own), and their callers hand in every solve. Other
  two-way workflows run their own iteration.

The existing workflows ([Joule heating](joule_heating.md),
[temperature-dependent Joule heating](temperature_joule_heating.md),
[steady heat to mechanics](thermal_mechanical_workflow.md) and
[transient heat to mechanics](transient_thermal_mechanical.md)) keep their own
contracts.
