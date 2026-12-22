# First induction heating calculation: a rod in a coil

**English** | [한국어](../../locales/ko/pages/packages/galerkin/induction_heating_tutorial.md)

Drive a coil with alternating current, find where the induced currents heat a metal rod, and pass that heat to
a temperature solve on the same mesh.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 11 s and `--quick`
about 2 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

The model is a body of revolution, drawn in the half plane of radius `r` and height `z`. A rod of 10 mm radius and
60 mm length sits in an insulating lining inside a 10-turn coil. The coil carries 100 A (amplitude) at 30 kHz.

| Input | Rod | Lining | Coil | Air |
|---|---|---|---|---|
| Electrical conductivity [S/m] | 1.4 × 10⁶ | 0 | 0 (see below) | 0 |
| Thermal conductivity [W/(m K)] | 15 | 0.2 | 400 | 0.026 |

The rod values are typical of a nonmagnetic stainless steel. All values are approximate example inputs.
The coil and the far boundary, 80 mm out and 100 mm up and down, are held at 300 K, as if the coil were
water-cooled. The coil's conductivity is zero because its current is imposed and spread evenly over its section.

The [script](../../../examples/galerkin/induction_heated_rod.py) makes two calls on one mesh:

1. `solve_axisymmetric_eddy_current` returns the time-averaged loss of every element, `joule_power_density`.
2. `solve_steady_induction_heat` uses that loss as the heat source and returns the temperature.

Alternating current stays within about one skin depth of the surface, `δ = 1 / √(π f μ σ)`. Here it is 2.46 mm,
and the coarsest mesh has 1 mm cells in the rod. Compute this length before you choose a mesh.

## 2. Run and read the pictures

```sh
python examples/galerkin/induction_heated_rod.py --output induction_heated_rod.png
```

![Loss density in the rod, and temperature of the rod, lining and surrounding air](../../gallery/induction_heated_rod.png)

- **Left:** the loss sits in a thin layer under the surface that faces the coil and is close to zero on the axis.
  It fades towards the rod ends, which lie outside the coil.
- **Right:** the rod is nearly uniform in temperature although it is heated only at its skin. The steep drop is in
  the lining, which conducts poorly and touches the cold coil.

| Printed quantity | Value | Meaning |
|---|---|---|
| Loss in the rod | 112.2, 111.2, 110.9 W | On 3720, 14880 and 60500 triangles, for the full revolution |
| Hottest point | 843.3, 841.4, 841.6 K | On the same meshes |
| Heat leaving | 110.900 W | Equals the loss: the two solves pass on all the heat |
| Axis-to-surface difference at mid-height | 1.87 K | Small beside the 540 K rise |

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 14880-triangle mesh.

| `FREQUENCY` | Skin depth | Loss | Hottest point |
|---|---|---|---|
| 3 kHz | 7.77 mm | 14.1 W | 369 K |
| 10 kHz | 4.25 mm | 55.8 W | 573 K |
| 30 kHz (original) | 2.46 mm | 111.2 W | 841 K |

At low frequency the skin depth approaches the rod radius, and the rod takes up little power. Next, halve
`CURRENT`. The problem is linear, so the loss and the temperature rise both fall to exactly one quarter.

## 4. Know the limits

- **One way.** The conductivity does not change with temperature. A real steel rod at 840 K has a different
  conductivity from a cold one, so this example shows the method and does not predict a heater.
- **Constant thermal conductivities.** The air and lining values are constants close to those at room temperature.
  Air conducts more than twice as well near 840 K, so the real temperatures around the rod would differ.
- **No radiation or convection.** Heat crosses the air by conduction only. At these temperatures radiation from the
  open lining ends would matter.
- **The coil's own loss is not included,** nor is hysteresis in magnetic steel.
- **Steady state only.** There is no heating-up time in this result.
- The contract page records a registered criterion that this engine missed: the temperature error inside the
  cylinder relative to its very small internal difference. In this example, too, trust the 540 K rise more than the
  1.87 K difference. Read [its validation](induction_heating.md#validation) and
  [limitations](induction_heating.md#limitations) before relying on a result.

Continue with the [induction heating contract](induction_heating.md), the
[eddy-current contract](eddy_current_axisymmetric.md) or [induction heating in 3D](induction_heating_3d.md).
