# First vibration under load: a strip that changes pitch

**English** | [한국어](../../locales/ko/pages/packages/galerkin/prestressed_modes3d_tutorial.md)

Cool or warm a metal strip held between rigid walls, see its pitch change, and find the temperature at which it buckles.

The pitch is the strip's lowest **natural frequency**, the one at which it keeps vibrating after a tap. **Buckling** is what a thin
part does when it is squeezed too hard along its length: it suddenly gives way sideways.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 15 s and `--quick`
about 3.5 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A steel strip, 200 mm long, 10 mm wide and 2 mm thick, is fixed to a rigid wall at each end and free of stress at 293.15 K. When
it cools it wants to shrink and the walls pull it tight, like tuning a string up. When it warms it is squeezed. Steel has a Young's
modulus of 200 GPa, a Poisson ratio of 0.3, a density of 7850 kg/m³ and an expansion of 12 × 10⁻⁶ per kelvin (approximate example
inputs).

| Input | Value | Meaning |
|---|---|---|
| `prescribed_displacement` | 0 on both ends | The walls, for the static load and for the vibration |
| `temperature` | One value per node, in K | Here the same everywhere |
| `stress_free_temperature` | 293.15 K | The temperature without stress |

The [script](../../../examples/galerkin/heated_strip_modes.py) calls `solve_prestressed_modes_3d` once per temperature. The call first finds the static stress and then the
vibration of the stressed strip.

## 2. Run and read the pictures

```sh
python examples/galerkin/heated_strip_modes.py --output heated_strip_modes.png
```

![First frequency of the strip and its square against warming](../../gallery/heated_strip_modes.png)

- **Left:** the first frequency is 262 Hz without stress, 457 Hz after 60 K of cooling and only 78 Hz after 25 K of warming.
- **Right:** the square of the frequency falls almost in a straight line. Where it reaches zero, the strip no longer springs back:
  it buckles. So a few vibration tests at safe temperatures tell you where buckling will come.

| | Frequency reaches zero at |
|---|---|
| 240 tetrahedra | 27.74 K of warming |
| 1920 tetrahedra (drawn) | 27.40 K of warming |
| Thin beam, exact | 27.42 K of warming |

| Warming | Computed | Thin beam |
|---|---|---|
| −60 K | 457.13 Hz | 452.69 Hz |
| 0 K | 261.89 Hz | 259.42 Hz |
| 20 K | 137.65 Hz | 136.64 Hz |
| 25 K | 78.35 Hz | 78.29 Hz |

The 3D values lie up to 1% above those of the thin beam. Part of that is mesh error: the coarser mesh gives 265.27 Hz at 0 K.
A warming of only 27 K is enough to buckle this strip.

## 3. Change one input

Edit one constant at the top of a copy of the script. Set the temperatures below the new limit. These values are from the
240-tetrahedra mesh.

| Change | Frequency without stress | Buckles at |
|---|---|---|
| Original | 265.3 Hz | 27.7 K |
| `THICKNESS = 0.004` (twice as thick) | 527.4 Hz | 109.8 K |
| `LENGTH = 0.1` (half as long) | 1061.6 Hz | 110.5 K |

Twice the thickness, or half the length, raises the buckling temperature four times.

At 35 K of warming the original strip has already buckled. The solver then refuses with a message that the loads are at or above the
buckling load. It does not return a frequency.

**What can go wrong**

- **First-order elements.** On the drawn mesh without `QuadraticMesh3D`, the frequency without stress is 758 Hz instead of 262 Hz.
  Thin parts in bending need second-order elements.
- **Too few temperatures near buckling.** The frequency drops steeply there. Extend its square, as in the right picture, not the
  frequency itself.
- **Forgetting the reference temperature.** The stress comes from the difference to `stress_free_temperature`. That is the temperature
  at which the strip was fixed to the walls, not necessarily room temperature.

## 4. Know the limits

- **Perfectly straight strip.** A real strip is slightly bent and bows out gradually before the computed temperature.
- **Rigid walls.** Real walls give a little, which lowers both the stress and the frequency.
- **Small vibration, no damping,** and nothing is said about the shape after buckling.
- **Supports matter twice.** They hold the static load and the vibration. If the two differ, use `prestress_displacement`, and check
  that `unstable_static_modes` is 0. Above 0, the part has buckled on its static supports and the frequencies belong to no real state.
- Read the contract's [validation](prestressed_modes3d.md#validation) and [limits](prestressed_modes3d.md#limits) before relying on a
  result. This example is an illustration, not acceptance evidence.

Continue with the [vibration under static load contract](prestressed_modes3d.md), [linear buckling](buckling3d.md) or
the [documents](../simcase/mechanics_prestressed_modes3d.md).
