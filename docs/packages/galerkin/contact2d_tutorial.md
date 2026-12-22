# First contact calculation: a roller on a block

**English** | [한국어](../../locales/ko/pages/packages/galerkin/contact2d_tutorial.md)

Press a rigid roller into an elastic block, find the contact pressure, and compare it with Hertz's formula.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 14 s and `--quick`
about 2 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A long rigid roller of 50 mm radius rests on an aluminium block, 80 mm wide and 40 mm high, whose underside is
fixed. The roller then moves down by 0.01 mm. The block has a Young's modulus of 70 GPa and a Poisson ratio of
0.33 (approximate example inputs). There is no friction. The section is in plane strain, so forces are per metre of
roller length.

The [script](../../../examples/galerkin/roller_contact.py) describes three things for
`solve_frictionless_contact_2d`:

| Object | Holds |
|---|---|
| `ElasticBody2D` | The block: mesh, material and supports |
| `RigidSurface2D` | The roller: a line of points on its arc, and its downward movement |
| `ContactPair2D((0, "top"), roller)` | Which edge of which body may touch the roller |

You give the **movement** of the roller, and the solver returns the force. You do not say where the bodies touch: the
solver finds the contact zone by itself. The cells under the roller must be much smaller than that zone, so the mesh
is fine there and coarse elsewhere.

## 2. Run and read the pictures

```sh
python examples/galerkin/roller_contact.py --output roller_contact.png
```

![Shear stress in the block under the roller, and contact pressure against Hertz's formula](../../gallery/roller_contact.png)

- **Left:** the largest shear stress is not at the surface. It is 105.6 MPa at a depth of 0.34 mm. This is why
  rolling contacts often start to fail below the surface.
- **Right:** the pressure is highest in the middle and drops to zero at the edge of the contact. The line is
  Hertz's formula for the force that the solver found.

| Mesh | Force | Contact width, computed (Hertz) | Peak pressure, computed (Hertz) |
|---|---|---|---|
| 3136 triangles | 242.07 kN/m | 1.000 mm (0.886) | 358.4 MPa (347.9) |
| 12544 triangles | 238.97 kN/m | 0.900 mm (0.880) | 347.1 MPa (345.7) |
| 50176 triangles (drawn) | 238.00 kN/m | 0.900 mm (0.878) | 345.4 MPa (345.0) |

The computed width is a sum of whole cell edges, so it moves in steps of the cell size. On the drawn mesh one edge
is 0.025 mm long. Judge the contact by its force and pressure first. Hertz's formula also assumes a very large
block; here the block is about 90 times wider than the contact.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 12544-triangle mesh.

| Change | Force | Peak pressure (Hertz) |
|---|---|---|
| Original | 239.0 kN/m | 347.1 MPa (345.7) |
| `PRESS = 20e-6` (twice the movement) | 516.0 kN/m | 509.0 MPa (508.0) |
| `RADIUS = 0.1` (twice the radius) | 258.0 kN/m | 254.5 MPa (254.0) |

Twice the movement gives more than twice the force, because the contact zone grows. This is what makes contact
nonlinear even when the material is linear. A larger radius spreads nearly the same force over a wider zone.

**A mesh effect to know.** Keep the triangles along the contact edge regular. In a trial where the diagonals changed
direction in the middle of the edge, the pressure at that one node came out 8% too high on the finest mesh.

## 4. Know the limits

- **No yielding.** The block stays elastic at any stress. Compare the shear stress with your material's limit.
- **Small deformation and small sliding.** The touching parts are paired once, before anything moves.
- **No friction in this function.** The [contract page](contact2d.md#coulomb-friction) describes a separate one.
- **Each body needs its own supports.** A body held only by contact is refused. Move it by a prescribed displacement.
- The contract page records registered criteria that this module missed, in its friction and large sliding parts,
  which this example does not use. Read [its validation](contact2d.md#validation) and
  [limits](contact2d.md#limits) before relying on a result. This example is an illustration, not acceptance
  evidence.

Continue with the [2D contact contract](contact2d.md) or [contact in 3D](contact3d.md).
