# Bolt preload, links and point springs of 3D solids

**English** | [한국어](../../locales/ko/pages/packages/galerkin/structural_connections3d.md)

`galerkin.structural_connections3d` joins 3D solid parts without gluing whole faces: rigid and distributing links from a
reference point to faces, linear springs between points, point masses, and pretension sections that tighten a bolt.
`solve_connected_elasticity_3d` solves the static, linear problem and `solve_connected_modes_3d` finds natural frequencies,
both on linear (`Mesh3D`) or ten-node (`QuadraticMesh3D`) tetrahedra. All quantities are SI numbers.

**There is no contact.** Faces that are joined stay joined, also where a real joint would open. Read the joint before
trusting a result: see [Has the joint opened?](#has-the-joint-opened)

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.structural_connections3d import DistributingLink, PointSpring, solve_connected_elasticity_3d

mesh = box_mesh(0.10, 0.02, 0.02, 20, 4, 4)
clamp = {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
result = solve_connected_elasticity_3d(
    mesh, youngs_modulus=210e9, poisson_ratio=0.3, prescribed_displacement=clamp,
    links={"tip": DistributingLink("x1", position=(0.13, 0.01, 0.01))},     # a point 30 mm beyond the end face
    force={"tip": (0, 0, -500)},
    springs={"stop": PointSpring("tip", translational_spring_stiffness=(0, 0, 1e6))})
tip = result.points["tip"]
print(tip.displacement, tip.rotation)                # m, rad, at the point
print(result.springs["stop"].force)                  # N, on the point
```

## Model

A **link** ties the faces of one or more tags to a reference point at `position`, which has a displacement U and a small
rotation θ. The point needs no mesh node and may lie anywhere.

- **`RigidLink`** (RBE2 type). Every node of the faces moves as u = U + θ × (x − x₀). The faces cannot deform. Its point
  can be prescribed: `prescribed_points={("name", "uz"): 1e-4, ("name", "rx"): 0.0}`, in m and rad. Components not
  prescribed are free, so holding only `ux`, `uy`, `uz` makes a ball joint.
- **`DistributingLink`** (RBE3 type). The faces stay free to deform. U and θ are the rigid motion closest to the faces'
  displacement, in the surface integral of the squared difference. A force F and a moment M on the point act on the
  faces as the traction t = F/A + b × (x − c), with c their centroid and b set by the moment. The point follows its
  faces, so it cannot be prescribed; hold it with a spring to ground. Its faces may contain supported nodes, which
  then take part of the load directly.
- **`PointSpring`** joins the points of two links, or one and ground. It has three translational (N/m) and three
  rotational (N m per radian) stiffnesses along `axes`. Zero leaves a direction free. Both ends are carried rigidly to
  one `position`, so a rigid motion of everything gives no force and the moments balance.
- **`PretensionSection`** is a planar cut through a bolt. The two sides are separate face tags with coincident nodes, as
  for bonded interfaces. Tangential displacements are equal; the normal overlap is one unknown, the `adjustment`
  (m, positive shortens the bolt). Give the tension `axial_force`, or the `adjustment` found before. Negative
  `axial_force` is refused; zero is an untightened bolt.
- **`bonded_interfaces`** joins matching face pairs perfectly, as in [elasticity](elasticity3d.md).

`force` (N) and `moment` (N m) map link names to vectors on their points. Materials, supports, body force and traction are
those of [`solve_elasticity_3d`](elasticity3d.md).

A node may belong to one rigid link, one section or one bond, not to two of them. Two rigid links that together hold every
node of an element are accepted. Anything that can move without strain or spring energy is refused with the number of
free motions, counted from the geometry.

**Results.** The fields of `Elasticity3DResult`, plus three mappings by name: `points` (displacement, rotation, applied
load, reaction, and the `force` and `moment` the link passes to its faces, about the point), `springs` (force and moment
on the first point) and `pretension_sections` (`adjustment`, `axial_force`). `bond_force` holds the nodal forces of all
connections.

### Weights differ between tools

Tools that weight nodes instead of surface give other values for a distributing link. A clamped steel block
(40 × 20 × 20 mm, force on the centre of its end face) with **equal** nodal weights gives this difference from the surface
integral:

| End face | Axial displacement | Transverse displacement | Rotation |
|---|---:|---:|---:|
| 4 × 4 equal cells | +3.9 % | +0.4 % | +1.3 % |
| 8 × 8 equal cells | +1.9 % | +0.2 % | +0.9 % |
| 4 × 4 cells graded toward one corner | +11.2 % | +3.2 % | +5.5 % |

Weights equal to each node's tributary area differ by at most 0.2 % here. When comparing tools, compare the weights first.

## Tightening a bolt and loading it

Use two solves. The first gives the tension and returns the adjustment; the second locks it and adds the service load.

```python
cut = ("bolt_low_z1", "bolt_high_z0")
tightened = solve_connected_elasticity_3d(mesh, pretension_sections={
    "bolt": PretensionSection(cut, axial_force=20e3)}, **joint)
locked = tightened.pretension_sections["bolt"].adjustment
loaded = solve_connected_elasticity_3d(mesh, pretension_sections={
    "bolt": PretensionSection(cut, adjustment=locked)}, traction=service, **joint)
loaded.pretension_sections["bolt"].axial_force        # the bolt force under load
```

The problem is linear. Preload does not stiffen the structure (no stress stiffening), and the order of several bolts makes no
difference.

### Has the joint opened?

A bonded joint can carry tension; a bolted one cannot. Read the joint face after every loaded solve:

1. `result.bond_resultant("lower_joint", position=...)` gives the normal force on the face; negative pushes the parts
   together. If it is positive, the joint is open.
2. The largest normal stress of the elements on the face. **If it is positive anywhere, the joint would open there**, even
   while the resultant is still compressive.

[`examples/galerkin/bolted_joint_3d.py`](../../../examples/galerkin/bolted_joint_3d.py) does both for two 10 mm plates and
one bolt tightened to 20 kN:

| Load on the plate | Bolt | Joint resultant | Largest joint stress | |
|---:|---:|---:|---:|---|
| 0 kN | 20.00 kN | −20.00 kN | −2.07 MPa | closed |
| 0.4 kN | 20.01 kN | −19.61 kN | −0.57 MPa | closed |
| 5 kN | 20.10 kN | −15.10 kN | +16.70 MPa | **opens** |

At 5 kN the joint still pushes with 15 kN in total, but its rim is in tension. The bolt force of that row is not valid: a real
joint opens at the rim and the bolt takes more of the load. The stresses come from linear tetrahedra on a coarse mesh; near the
limit, refine before deciding. A contact solve is needed beyond it.

## Natural frequencies

`solve_connected_modes_3d` takes the same links, springs and bonded interfaces, `mass_density`, and `point_masses`: a `PointMass`
on a link's point stands for a rigid part that is not meshed.

```python
import numpy as np
from galerkin.structural_connections3d import PointMass, RigidLink, solve_connected_modes_3d

motor = PointMass(mass=0.8, rotational_inertia=np.diag([2e-4, 3e-4, 3e-4]))          # kg, kg m^2
modes = solve_connected_modes_3d(
    mesh, youngs_modulus=210e9, poisson_ratio=0.3, mass_density=7850.0, prescribed_displacement=clamp,
    links={"flange": RigidLink("x1", position=(0.13, 0.01, 0.01))},                  # the motor's centre of mass
    point_masses={"flange": motor}, mode_count=4)
print(modes.frequency)                                                                # Hz
```

- `position` of the link must be the centre of mass; `rotational_inertia` is about it, in global axes. The offset from the faces is
  accounted for.
- The result is a `StructuralModes3DResult`. Its shapes have unit generalized mass, the point masses included.
- Supports and `prescribed_points` must be zero. Every rigid motion must be held; springs count as holding.
- A tightened, locked bolt is a joined pair: list the two sides of its section in `bonded_interfaces`. Preload does not change the
  frequencies here (no stress stiffening), and the opening of a joint is not modelled.
- **Use a `QuadraticMesh3D` for anything that bends**: linear tetrahedra overestimate bending frequencies on coarse meshes
  (see [Limits](#limits)). A support and a rigid link then hold every vertex and edge node of their faces, and a distributing link averages the
  quadratic displacement over its faces. On linear tetrahedra the answers are those of before, to the bit.

## Solution

Links, sections and bonds are eliminated, so the operator stays symmetric positive definite. Up to 10,000 unknowns it is
factored; above, it is solved by the [iteration of the elastic solver](elasticity3d.md#linear-solve), with the
factorization as fallback. The result is then refined with its residual. If a refinement still changes a displacement or a
stress by more than 1e-9 of the largest one in the whole model, the solve raises `ValueError` ("too ill-conditioned") instead of returning a doubtful answer. Besides extreme springs, a solid thousands of thicknesses long does this: a bar 3000
thicknesses long on ten-node tetrahedra is refused. The scale is the model's, not each body's:
a lightly stressed body on very soft springs, next to one with a far larger stress, can have a larger error relative to its
own stress. An independent review found up to 1e-7 of it at springs 1e-8 of the stiffness and 1e-5 at 1e-10. In the
runs below that happened for a body hung on springs 1e-5 of its own stiffness or softer, and for a distributing point with
springs 1e7 of it or stiffer. A clamped body with springs on a rigid point was solved at every ratio from 1e-8 to 1e8.

A distributing link with springs fills a dense block over its face nodes: 1,000 face nodes add 9 million entries. Without springs
it adds none. A point mass on a distributing link fills the same block of the mass matrix. Ten-node tetrahedra have about four times
the face nodes of the vertices alone.

Modes on ten-node tetrahedra are factored in a nested-dissection order of the places of the unknowns. A bracket with 69,594 displacement
components and four modes took 11 s and 1.0 GB with a rigid link, 21 s and 1.7 GB with a distributing one that carries a spring and a mass, and
11 s and 0.9 GB without connections (one thread, 2027-01-02).

## Validation

Criteria and thresholds were registered before the code. Errors are relative.

| | Check | Result |
|---|---|---|
| K1 | ten models, linear and ten-node, against scikit-fem matrices with every constraint as a Lagrange multiplier: displacement, points, adjustment, spring and section forces | ≤ 1e-9 (gate) |
| K1 | tighten, lock, then load, ν = 0.3, against the same reference | ≤ 1e-9 (gate) |
| B1, B2 | force and moment balance about two origins, link by link; energy | ≤ 1e-9 (gate) |
| X1 | clamped bar, ν = 0, eccentric force and moment through either link, exact beam solution | ≤ 1e-9 (gate), at 1e-9, 1 and 1e3 m |
| X2 | bolt and member as parallel springs: adjustment, then both forces under load | ≤ 1e-9 (gate), same units |
| D1 | distributing link against `solve_elasticity_3d` with the linear traction, curved face | ≤ 1e-9 (gate) |
| Z1 | rigid motion of an assembly with every kind of connection | forces ≤ 1e-9 (gate) |
| H1 | sphere bonded in a fixed shell, ν = 0.3, 4, 8, 12 divisions, closed form | orders 1.88 (force), 1.87 (moment), 1.80 (distributing), gate 1.7; last errors 7.0e-3, 1.7e-2, 8.6e-3 |
| H1 | the same at ν = 0.45 | **registered, not met**: order 1.679 (force) and 1.627 (distributing), gate 1.7; 1.809 (moment) meets it. scikit-fem gives the same errors on the same meshes to 1e-9, so linear tetrahedra are not yet in their asymptotic range this close to incompressibility |
| H2 | closing the gap of a cut ring in plane strain (Volterra dislocation) | linear: order 1.93 (gate 1.7), last 5.0e-2 (gate 7e-2); ten-node: order 3.76 (gate 3), last 5.9e-4 (gate 1e-3) |
| U1 | length units 1e-9 to 1e3 m, stress units 1e-9 to 1e11 | ≤ 1e-9 (gate) |
| I1 | iteration against factorization, 12,000 unknowns, point half a face and 20 faces away | ≤ 1e-8 (gate) |
| S2 | springs 1e-8 to 1e8 of the body's stiffness: displacement, stress and spring force against an extended-precision refinement | ≤ 1e-8 (gate) or refused |
| K2 | six modes of four models with full inertia tensors at eccentric points, against scikit-fem matrices reduced by the null space of the constraint rows: frequencies, shapes | ≤ 1e-9 (gate) |
| U1 | frequencies in length units 1e-9 to 1e3 m | ≤ 1e-9 (gate) |
| T1 | axial rod with tip mass, spring or both on either link, three modes, 10, 20, 40 divisions, closed form | orders 2.00 to 2.01 (gate 1.8 to 2.2), last ≤ 1.2e-3 (gate 2e-3) |
| T3 | first torsion mode of a round tube with a tip rotary inertia, 2, 3, 5 divisions of the wall, closed form | order 2.05 (gate 1.7), last 6.8e-3 (gate 3e-2) |
| Q1 | K2 on ten-node tetrahedra (Q1 to Q5 registered 2027-01-02, before the solver took them) | ≤ 1e-9 (gate) |
| Q2 | six rigid motions of a ten-node solid, read by the points of rigid and distributing links; nodal forces | ≤ 1e-12 (gate) |
| Q3 | T1 on ten-node tetrahedra, 4 to 32 divisions: order | 4.00 to 4.06 (gate 3.5) |
| Q3 | the same: error of the worst of three modes at 16 divisions | **registered, not met**: 9.5e-6 to 2.2e-5, gate 1e-5; three of the six cases are above it. At 32 divisions all are at most 1.4e-6 |
| Q4 | T3 on ten-node tetrahedra, 2, 3, 4 divisions; the edges are straight, so the error of the round faces is left | order 2.01 (gate 1.7); 1.4e-2 and 6.4e-3 at 2 and 3 divisions against 4.5e-2 and 1.9e-2 with linear ones |
| Q5 | frequencies on ten-node tetrahedra in length units 1e-9 to 1e3 m | ≤ 1e-9 (gate) |
| P | CalculiX 2.21, same mesh, not run in CI: rigid link; section written as equations | 1.2e-7; 2.3e-7 (its printed digits; gate 1e-6). Frequencies are not compared: its linear tetrahedra integrate the mass at one point |

**Axial rod on ten-node tetrahedra (Q3).** The error falls sixteenfold at every halving, as it should. The gate at 16 divisions was set too low for the third mode. Use 32
divisions where 1e-5 is needed.

**Nearly incompressible materials.** Measured after the criterion was missed (post hoc): with 16 divisions the order between
neighbouring meshes rises to 1.86 (force) and 1.75 (distributing). Use ten-node tetrahedra when ν approaches 0.5. On that sphere at
ν = 0.49 with 13,710 displacement components the stiffness error is 45 % with linear and at most 4.3 % with ten-node
tetrahedra.

CalculiX's own pretension card, applied to the unsplit tetrahedral mesh, gave another adjustment (1.04e-5 against
1.93e-5 m). The cause was not found, and it is not used as a reference.

## Limits

- No contact, separation or friction, and no large rotation: a link's rotation is infinitesimal.
- Four-node tetrahedra are far too stiff in slender solids: a 200 × 10 × 10 mm cantilever one element thick bends 22 % of what it
  should. Both solvers [warn](slender_solid3d.md), also for a solid that only links or springs hold.
  `solve_connected_modes_3d` also gives a `LockingWarning` when stress jumps between elements hold more than 15 % of the energy of a mode (a frequency
  about 8 % too high) and the shape of the solid showed nothing. A `QuadraticMesh3D` removes it.
- Links tie all three displacement components. Springs are linear and carry no preload of their own.
- Springs and links cannot be combined with elastic interfaces, thermal strain or JAX and PyTorch values.
- The two sides of a section need matching triangles, a plane and their own node numbers.
- simcase documents use it through [`bolts` and `connections`](../simcase/mechanics_connections3d.md); Studio does not.
