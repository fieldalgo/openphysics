# First spinning part: when does a blade resonate?

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rotating_modes3d_tutorial.md)

Find how the vibration of a blade changes as it spins, and read off the speeds to avoid.

A **natural frequency** is one at which a part keeps vibrating by itself after a tap. When something pushes the part at that same
frequency, the vibration builds up: this is **resonance**. A **Campbell diagram** draws both, the natural frequencies and the pushes,
against speed, so that the dangerous speeds are where the lines meet.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 11 s and `--quick`
about 1.5 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A flat steel blade, 200 mm long, 30 mm wide and 4 mm thick, is clamped to a hub 50 mm from the axis. It turns like a fan blade
whose flat side faces along the axis. Steel has a Young's modulus of 200 GPa, a Poisson ratio of 0.3 and a density of 7850 kg/m³
(approximate example inputs). The speed goes from 0 to 100 turns per second.

The [script](../../../examples/galerkin/spinning_blade.py) calls `campbell_diagram_3d`. Three inputs describe the spin:

| Input | Value | Meaning |
|---|---|---|
| `rotation_axis` | `(0, 0, 1)` | Direction of the axis; the blade is thin in this direction |
| `position` | 50 mm behind the clamp | A point on the axis |
| `angular_velocity` | 11 speeds | In rad/s: turns per second times 2π |

The results are what a sensor **glued to the blade** would see. A sensor standing on the ground sees other frequencies.

## 2. Run and read the pictures

```sh
python examples/galerkin/spinning_blade.py --output spinning_blade.png
```

![Campbell diagram of the blade, and its first frequency against speed](../../gallery/spinning_blade.png)

- **Left:** each blue line is a natural frequency. Each grey line is a disturbance that hits the blade a whole number of times
  per turn, for example 3× for three struts in the air flow. Where a grey line meets a blue one, the blade resonates. Two such
  points are marked for the first frequency; the other meetings in the picture count as well.
- **Right:** the first frequency rises with speed, because the centrifugal pull stretches the blade and makes it stiffer. The dots
  follow a separate calculation for a thin blade.

| Mesh | First frequency at rest | at 100 turns/s | Meets 3× at | Meets 2× at |
|---|---|---|---|---|
| 168 tetrahedra | 83.15 Hz | 150.50 Hz | 30.6 turns/s | 53.6 turns/s |
| 1344 tetrahedra (drawn) | 82.47 Hz | 149.96 Hz | 30.3 turns/s | 53.1 turns/s |
| Thin blade | 81.54 Hz | 149.18 Hz | — | — |

The 1× line never meets the first frequency in this range: the blade stiffens faster than that line climbs. An unbalance fixed to the
blade is no such disturbance; it only bends the blade by a constant amount.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 168-tetrahedra mesh.

| Change | At rest | At 100 turns/s | Meets 2× at |
|---|---|---|---|
| Original | 83.2 Hz | 150.5 Hz | 53.6 turns/s |
| `HUB = 0.2` (larger hub) | 83.2 Hz | 185.1 Hz | 74.4 turns/s |
| `THICKNESS = 0.006` | 124.4 Hz | 177.0 Hz | 80.1 turns/s |

A larger hub changes nothing at rest but pulls harder at speed. A thicker blade starts higher and gains less from the spin.

**What can go wrong**

- **Turns per second given as rad/s.** `angular_velocity` is in rad/s. Without the factor 2π, the 168-tetrahedra blade "at 100" shows
  85.5 Hz instead of 150.5 Hz, and the stiffening seems to be missing.
- **First-order elements.** On the drawn mesh without `QuadraticMesh3D`, the first frequency at rest is 182 Hz instead of 82 Hz. Thin
  parts in bending need second-order elements.
- **The axis in the wrong place or direction.** `position` is a point on the axis, measured in the mesh's own coordinates. Turn the
  blade's flat side to another direction and its frequencies change.

## 4. Know the limits

- **Frequencies, not amplitudes.** There is no damping and no force here, so the diagram shows where resonance happens and not how
  bad it is.
- **The support turns with the part.** Bearings on the ground that differ between directions are not covered.
- **Straight blades only, by default.** The default assumes that the spin does not bend the part. The solver warns when it does, and
  the contract page shows the `"large"` form for that case.
- **Constant speed.** Running up through a resonance is a different calculation.
- The contract page records registered criteria that this module missed in its comparison with another program, all for a block
  that turns about an oblique or offset axis. Read [its validation](rotating_modes3d.md#validation) and
  [limits](rotating_modes3d.md#limits) before relying on a result. This example is an illustration, not acceptance evidence.

Continue with the [spinning solid contract](rotating_modes3d.md), which also finds the critical speeds of shafts, the
[vibration under static load](prestressed_modes3d_tutorial.md) guide or the
[spinning component documents](../simcase/mechanics_rotating_modes3d.md).
