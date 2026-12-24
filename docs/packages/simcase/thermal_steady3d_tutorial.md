# First 3D heat document: a chip on a cooled plate

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_steady3d_tutorial.md)

[Documentation home](../../README.md)

Write a 3D heat model as one JSON file, run it, and check the answer by hand.

**You need** `simcase`. The run took about 2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A silicon chip of 10 × 10 mm makes 20 W. A thin film of thermal grease joins it to a copper plate of the same size. Air or
water cools the plate from below; everything else is insulated.

Open [`thermal_chip_stack3d.json`](../../../examples/simcase/thermal_chip_stack3d.json) and read it in this order:

| Part | Meaning |
|---|---|
| `geometry` … `domain` | the box that holds the model, 10 × 10 × 3.6 mm. Its numbers are in `length_unit` |
| `layers` | three layers from the bottom up: 3 mm copper, 0.1 mm grease, 0.5 mm silicon |
| `materials` | the thermal conductivity of each: 390, 3 and 130 W/(m K) |
| `heat_source_density` | 4 × 10⁸ W/m³ in the silicon. Times its volume, 5 × 10⁻⁸ m³, that is 20 W |
| `convection` on `z0` | cooling of the lowest face: 5000 W/(m² K) to a coolant at 300 K |
| `mesh.element_size` | 0.5 mm |

`z0` and `z1` are the lowest and the highest face of the layers. A region is named after its **material**, so the heat source
says `silicon`. A face that no key names is insulated, and the run lists it as a note. The values are approximate example inputs.

## 2. Work it out by hand

All 20 W flow straight down through 10⁻⁴ m², which is 2 × 10⁵ W/m². Each part adds a temperature difference:

| Part | Formula | Difference |
|---|---|---|
| Cooling | flux / 5000 | 40.0 K |
| Copper | flux × 0.003 / 390 | 1.5 K |
| Grease | flux × 0.0001 / 3 | 6.7 K |
| Silicon | flux × 0.0005 / (2 × 130) | 0.4 K |

The silicon has a 2 because its heat starts all through the layer, not at its top. The sum on 300 K is **348.59 K**.

## 3. Run and compare

```sh
python -m simcase run examples/simcase/thermal_chip_stack3d.json -o out/chip
```

The run prints `temperature: 340 K to 348.633 K` and gives no warning. The folder `out/chip` holds `summary.json` for reading and
`fields.npz` with the temperature of every node.

The [script](../../../examples/simcase/chip_stack.py) runs the same document, does the sum above and draws the picture:

```sh
python examples/simcase/chip_stack.py --output chip_stack.png
```

![Temperature through copper, grease and silicon, and the temperature difference of each part](../../gallery/chip_stack.png)

- **Left:** the run and the hand calculation agree at every height. The grease is the steep part.
- **Right:** most of the degrees are lost to the coolant. Better cooling helps far more than a better plate here.

| Quantity | Run | By hand |
|---|---|---|
| Hottest point | 348.63 K | 348.59 K |
| Cooled face | 340.00 K | 340.00 K |
| Heat that leaves | 20.000 W | 20 W |

The last row is worth a look in every run: heat made and heat leaving must agree. The 0.04 K at the hottest point comes from the
mesh: with 0.25 mm elements it is 0.01 K.

## 4. Change one input

Copy the JSON file, change one value and run the copy.

| Change | Hottest point | By hand |
|---|---|---|
| Original | 348.63 K | 348.59 K |
| Grease half as thick: `thickness` 0.05, and `zmax` 3.55 | 345.30 K | 345.26 K |
| Poor grease: 1 W/(m K) | 361.96 K | 361.92 K |
| Twice the cooling: 10000 W/(m² K) | 328.63 K | 328.59 K |

**Now make the plate larger than the chip.** The hand calculation no longer holds, because the heat also spreads sideways. This
is what 3D is for. The new shape needs `meshloom`, the 3D mesher; the original does not. Change the domain to −10 … 10 mm in
x and y, and `features` to

```json
[
  {"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "plate", "thickness": 3, "material": "copper"}]},
  {"name": "joint", "type": "box", "xmin": -5, "xmax": 5, "ymin": -5, "ymax": 5, "zmin": 3, "zmax": 3.1, "material": "grease"},
  {"name": "chip", "type": "box", "xmin": -5, "xmax": 5, "ymin": -5, "ymax": 5, "zmin": 3.1, "zmax": 3.6, "material": "silicon"}
]
```

A `box` keeps its own name as its region, so the heat source now says `chip`. With 1 mm elements the hottest point is 318.89 K
after about 16 s. If you spread the heat evenly over the whole plate by hand, you get 317.44 K, which is too low: the plate is cooler at
its edges than under the chip.

**What can go wrong**

- **Units.** Coordinates are plain numbers in `length_unit`. Every other value carries its unit.
- **A total in place of a density.** `heat_source_density` is in W/m³. Divide the power by the volume of the region.
- **No way out for the heat.** Without a fixed temperature or cooling there is no steady state, and the run is refused.

## 5. Know the limits

- **Steady state.** For heating up use [`thermal.transient3d`](thermal_transient3d.md).
- **Perfect contact** between layers. Put the resistance of a joint into a thin layer, as the grease here.
- **The cooling is your input.** The model does not solve the air or water. Find the coefficient from data, or solve the flow with
  [conjugate heat](conjugate_heat.md).
- **Constant conductivities** here. The contract page shows how to give a table over temperature.

Continue with the [contract of `thermal.steady3d`](thermal_steady3d.md) and its [validation](thermal_steady3d.md#validation), or
with [the first 3D stress document](mechanics_elasticity3d_tutorial.md).
