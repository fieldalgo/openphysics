# First flow in time: oil around a shaft that starts to turn

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_navier_stokes_tutorial.md)

Start a shaft in still oil, follow the motion as it spreads outwards, and compare it with an exact solution.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 40 s and `--quick`
about 4 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A shaft of 10 mm radius sits in the centre of a fixed round housing of 20 mm radius. The space between them is full of
oil at rest. At time zero the shaft starts to turn at 10 rad/s, so its surface moves at 0.1 m/s. The oil has density
900 kg/m³ and viscosity 0.09 Pa s (approximate example inputs).

| Input | Value | Meaning |
|---|---|---|
| `time` | 0 to 0.4 s in equal steps | Every step is stored; steps must be equal |
| `initial_velocity` | Zero everywhere | The oil at rest |
| `prescribed_velocity` on `inner` | A function of `(x, y, t)` | The turning surface of the shaft |
| `prescribed_velocity` on `outer` | `(0, 0)` | The fixed housing |

The [script](../../../examples/galerkin/shaft_spin_up.py) calls `solve_transient_navier_stokes`. No pressure is given:
with the velocity known on the whole boundary, the solver sets the mean pressure to zero.

**How long to compute?** Motion needs a time of about `gap² / (π² ν)` to cross the oil, with `ν` the viscosity divided by
the density. Here that is 0.1 s, so 0.4 s shows almost the whole start. Work this out before you choose the time step.

## 2. Run and read the pictures

```sh
python examples/galerkin/shaft_spin_up.py --output shaft_spin_up.png
```

![Speed of the oil at three instants, and speed against radius, computed and exact](../../gallery/shaft_spin_up.png)

- **Rings:** at 0.02 s only a thin layer next to the shaft moves. The motion spreads outwards from there. The speed is
  the same all the way around, as it should be.
- **Right:** the exact speed along a radius, with the computed values as dots. The first curve is steep at the shaft and
  zero outside. The last one is close to the final state.

At mid-gap the exact speed is 1.01 mm/s at 0.02 s, 16.88 mm/s at 0.08 s and 38.05 mm/s at 0.40 s. The final value is
38.89 mm/s, so the start is not quite over at the end of the run.

| Mesh and time steps | Largest error at 0.02 s | at 0.08 s | at 0.40 s |
|---|---|---|---|
| 192 triangles, 20 steps | 4.11% | 1.36% | 1.07% |
| 432 triangles, 40 steps | 4.82% | 0.57% | 0.53% |
| 768 triangles, 80 steps (drawn) | 1.16% | 0.38% | 0.32% |

Errors are shares of the shaft's surface speed. The first instant is the hardest: the shaft starts at once, so the layer
is thinner than a cell or two and only a few steps have passed. That error even rises once before it falls. If the start
itself matters to you, use a finer mesh at the shaft and shorter steps.

## 3. Change one input

Edit `VISCOSITY` at the top of a copy of the script. The computed values are from 432 triangles and 40 steps.

| `VISCOSITY` | Mid-gap speed at 0.08 s, computed | Exact |
|---|---|---|
| 0.045 Pa s | 5.96 mm/s | 6.21 mm/s |
| 0.09 Pa s (original) | 16.47 mm/s | 16.88 mm/s |
| 0.18 Pa s | 28.76 mm/s | 29.17 mm/s |

Thicker oil passes the motion on faster. The final state is the same for all three: in this geometry it depends only on
the two radii and the spin.

## 4. Know the limits

- **Two dimensions.** When a shaft turns fast enough, rings of swirling oil form along its length, and this model cannot
  show them. Here the spin is far too slow for that. Check it before you raise the speed.
- **Laminar, constant viscosity, no heating.** Oil that is sheared hard warms up and thins.
- **Cost.** Each step solves the whole flow, about twice over in this example. A flow with many vortices needs
  thousands of small cells and hundreds of steps, and takes much longer.
- **Equal time steps only,** and every step is kept in memory.
- Read the contract's [validation](transient_navier_stokes.md#validation) and [limits](transient_navier_stokes.md#limits)
  before relying on a result. This example is an illustration, not acceptance evidence.

Continue with the [transient flow contract](transient_navier_stokes.md), the [steady flow contract](navier_stokes.md) or
[transient flow in 3D](transient_navier_stokes3d.md).
