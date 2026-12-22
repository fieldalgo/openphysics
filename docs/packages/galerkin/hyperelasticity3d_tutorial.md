# First large deformation: a soft strip bent far

**English** | [한국어](../../locales/ko/pages/packages/galerkin/hyperelasticity3d_tutorial.md)

Bend a soft strip until linear theory gives an impossible answer, and see what the large-deformation solver gives.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 28 s and `--quick`
about 3 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A strip 100 mm long, 10 mm wide and 5 mm thick is clamped at one end. A load of up to 75 mN pulls the free end down. The
material is soft, with a Young's modulus of 2 MPa and a Poisson ratio of 0.3 (approximate example inputs).

| Input | Value | Meaning |
|---|---|---|
| Mesh | `QuadraticMesh3D` | Second-order elements. First-order ones are much too stiff in bending |
| `traction` on `x1` | Load divided by the end area | A dead load: it keeps pointing down while the strip turns |
| `load_steps` | 10 | The load grows in ten equal parts, and each is solved in turn |

The [script](../../../examples/galerkin/soft_strip_bending.py) calls `solve_neo_hookean_3d`, and then
`solve_elasticity_3d` with the same inputs for comparison. The load steps have a second use: the result keeps the shape
at every step, so one run gives the whole curve of load against drop.

## 2. Run and read the pictures

```sh
python examples/galerkin/soft_strip_bending.py --output soft_strip_bending.png
```

![Shapes of the bent strip at five loads, and tip drop against load](../../gallery/soft_strip_bending.png)

- **Left:** the computed shapes at true scale. The tip moves down and also back towards the clamp, by 30 mm at full load.
- **Right:** linear theory follows a straight line past the length of the strip, which is impossible. The computed drop
  levels off. It agrees with the exact solution for a thin beam that may turn by any angle.

| At 75 mN | Tip drop | Tip moves back |
|---|---|---|
| 240 tetrahedra | 64.36 mm | 29.78 mm |
| 1920 tetrahedra (drawn) | 64.58 mm | 29.96 mm |
| Thin beam, exact | 64.68 mm | 30.13 mm |
| Linear theory, 1920 tetrahedra | 119.20 mm | — |

The beam solution leaves out shear and stretching, so a small difference from the 3D result is expected.

**When is linear theory good enough?** Here it is 1.4% too large at a drop of 12 mm, 5.6% at 23 mm and 20% at 40 mm. As a
rule for this strip, a drop above about a tenth of the length calls for the large-deformation solver.

## 3. Change one input

Edit `YOUNGS_MODULUS` at the top of a copy of the script. These values are from 240 tetrahedra.

| `YOUNGS_MODULUS` | Computed drop | Linear theory |
|---|---|---|
| 2 MPa (original) | 64.36 mm | 118.46 mm |
| 4 MPa | 45.94 mm | 59.23 mm |
| 20 MPa | 11.68 mm | 11.85 mm |

Twice the stiffness halves the linear drop but not the real one. At 20 MPa the strip stays nearly straight and both
answers agree.

## 4. Know the limits

- **Nearly incompressible rubber is a problem.** Real rubber has a Poisson ratio close to 0.5. These elements then become
  too stiff, first-order ones badly so. This example uses 0.3. The contract page lists how much is lost at 0.45 and 0.49.
- **Dead loads only.** A pressure that turns with the surface is not available.
- **No snapping.** The solver cannot follow a part that jumps from one shape to another.
- **Cost.** It grows fast with the mesh: the 1920-tetrahedra run takes most of the 28 s.
- The contract page records registered criteria that this engine missed, on how fast its iteration converges. Read
  [its validation](hyperelasticity3d.md#validation) and [limits](hyperelasticity3d.md#limits) before relying on a result.
  This example is an illustration, not acceptance evidence.

Continue with the [large deformation contract](hyperelasticity3d.md), which also covers Mooney–Rivlin and Ogden
materials, or the [large deformation documents](../simcase/mechanics_hyperelasticity3d.md).
