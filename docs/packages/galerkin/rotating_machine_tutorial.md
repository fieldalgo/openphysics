# First motor calculation: flux lines and torque

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rotating_machine_tutorial.md)

Turn a magnet rotor inside a stator, draw the flux lines, and plot torque against rotor angle.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 9 s and `--quick`
about 2 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

The model is the cross-section of a small four-pole motor, 50 mm long. From the centre outwards:

| Part | Outer radius | Input |
|---|---|---|
| Rotor iron | 20 mm | Relative permeability 1000 |
| Magnet ring, four radial poles | 24 mm | Remanence 1.2 T, relative permeability 1.05 |
| Air gap | 26 mm | — |
| Winding, four coil sides of 30° each | 30 mm | 10 turns per side, 10 A |
| Yoke | 40 mm | Relative permeability 1000 |

All values are approximate example inputs. The coil sides sit in air, not in iron slots.

Rotor and stator are **two separate meshes** that meet on a circle of 25 mm radius inside the air gap. Three
rules follow:

1. Both meshes need the same number of equally spaced nodes on that circle. `disk_mesh` and
   `layered_annulus_mesh` with the same `n_theta` give this.
2. Rotor angles must be whole steps between those nodes. With 384 nodes, one step is 0.9375°.
3. Build both with `diagonals="alternating"`. The default split adds a false offset to the torque.

The [script](../../../examples/galerkin/magnet_motor_torque.py) calls `solve_rotating_machine_static`, one
magnetostatic solve per angle, once with 10 A and once with no current.

## 2. Run and read the pictures

```sh
python examples/galerkin/magnet_motor_torque.py --output magnet_motor_torque.png
```

![Flux lines of the four-pole motor, and torque against rotor angle at 10 A](../../gallery/magnet_motor_torque.png)

- **Left:** each closed loop leaves a north pole, crosses the gap, returns through the yoke and enters a south
  pole. Orange and blue coil sides carry current in opposite directions. Closely spaced lines mean strong field.
- **Right:** the torque repeats every 180°, one electrical period of a four-pole machine. It is largest at 45°,
  where the poles face the coil sides, and zero where the boundary between poles does.

The orange dots come from a second route. The run without current gives the flux linkage λ of the coil. In this
machine, whose winding sits in air, the torque must equal the current times the slope of λ with angle.

| Nodes on the circle | Largest torque | Largest difference between the two routes |
|---|---|---|
| 96 | 0.2265 N m | 0.44% |
| 192 | 0.2272 N m | 0.23% |
| 384 (drawn) | 0.2272 N m | 0.05% |

Without current, the torque is zero to rounding (about 1e-13 N m): a machine with no slots has no cogging.
Both routes use the same field solver, so their agreement checks the torque formula, not the field itself.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 192-node mesh.

| Change | Largest torque |
|---|---|
| Original | 0.2272 N m |
| `REMANENCE = 0.4` (T, typical of a ferrite magnet) | 0.0757 N m |
| `SIDE_ANGLE = np.pi / 3` (coil sides twice as wide) | 0.2210 N m |

The model is linear, so a third of the remanence gives exactly a third of the torque. Wider coil sides with the
same turns lose a little, because their outer turns reach the edges of the poles.

## 4. Know the limits

- **Linear iron.** Real iron saturates. At high current or with thin iron this model gives too much torque.
- **No slots here.** A slotted stator adds cogging torque, which needs a much finer mesh.
- **Two dimensions.** End windings and leakage at the ends are left out.
- **The angle is prescribed.** Speed does not follow from the torque.
- The contract page records registered criteria that this engine missed on the default meshes, most of them caused
  by the false torque offset, and what alternating diagonals changed. It also says that no outside machine tool was
  compared. Read [its validation](rotating_machine.md#validation) and [limits](rotating_machine.md#limits) before
  relying on a result. This example is an illustration, not acceptance evidence.

Continue with the [rotating machine contract](rotating_machine.md), which also covers motion in time and back-EMF,
or the [rotating machine documents](../simcase/em_rotating_machine2d.md).
