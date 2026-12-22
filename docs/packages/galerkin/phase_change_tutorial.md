# First freezing calculation: ice growing from a cold wall

**English** | [한국어](../../locales/ko/pages/packages/galerkin/phase_change_tutorial.md)

Cool water from one side, follow the ice front, and compare it with an exact solution.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 5 s and `--quick`
about 2 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A 100 mm layer of still water starts at 5 °C. At time zero its left wall drops to −10 °C and stays there. The far
end is insulated. Ice grows from the wall for one hour.

| Input | Ice | Water |
|---|---|---|
| Thermal conductivity [W/(m K)] | 2.2 | 0.57 |
| Heat capacity per volume [J/(m³ K)] | 2.1 × 10⁶ | 4.2 × 10⁶ |

Freezing releases 334 kJ/kg, which is 3.34 × 10⁸ J/m³ at the density of 1000 kg/m³ used for both phases. All values
are approximate example inputs. Pass temperatures to the engine in kelvin.

The [script](../../../examples/galerkin/freezing_front.py) calls `solve_phase_change_heat` on a strip one cell high,
which makes the problem one-dimensional. `solidus_temperature` and `liquidus_temperature` are both 273.15 K, so all
the water freezes at one temperature. The mesh stays fixed; the front is found from the `liquid_fraction`.

The exact solution, due to Neumann, holds for a layer without a far end. The front moves as
`s = 2 λ √(α t)`, with `α` the diffusivity of ice and `λ` from the heat balance at the front.

## 2. Run and read the pictures

```sh
python examples/galerkin/freezing_front.py --output freezing_front.png
```

![Temperature at three times, and ice thickness against time, computed and exact](../../gallery/freezing_front.png)

- **Left:** each curve has a kink at 0 °C, where the front is. Ice is on the cold side. The slope changes there because
  the front releases heat and because ice conducts better than water.
- **Right:** the ice grows quickly at first and then slows down, since heat must cross ever thicker ice. Doubling the
  thickness takes four times as long: 10.19 mm after 15 minutes, 20.38 mm after 60.

| Mesh and time steps | Ice after 60 min | Difference from the exact 20.381 mm | Largest temperature error |
|---|---|---|---|
| 100 cells, 100 steps | 20.376 mm | −0.02% | 0.184 K |
| 200 cells, 200 steps | 20.372 mm | −0.04% | 0.050 K |
| 400 cells, 400 steps (drawn) | 20.379 mm | −0.01% | 0.041 K |

The error does not fall evenly from row to row. The front crosses the mesh cell by cell, so the error depends on
where in a cell the front stands at the end. Judge several meshes, not one pair. The far end has cooled by about
0.03 K after an hour, so the "no far end" of the exact solution is nearly, but not exactly, true.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from 200 cells and 200 steps.

| Change | Computed ice | Exact ice |
|---|---|---|
| Original | 20.372 mm | 20.381 mm |
| `WALL = 253.15` (−20 °C) | 28.826 mm | 28.831 mm |
| `START = 293.15` (20 °C) | 17.444 mm | 17.470 mm |

Twice the wall's cooling gives about √2 times the ice, not twice. Warmer water slows the front, because its heat must
leave as well. For a longer time, lengthen the layer too, or the insulated end begins to matter.

## 4. Know the limits

- **Still water.** Real water moves when parts of it have different temperatures, and that changes the front.
- **No expansion.** Ice takes up about 9% more room than water; the model uses one density.
- **No supercooling.** Freezing starts exactly at 0 °C.
- **One material, constant boundary values** (only prescribed temperatures may change in time), planar 2D at most.
- The contract page records registered criteria that this engine missed, with their numbers, among them several
  convergence orders. Read [its validation](phase_change.md#validation) and
  [limitations](phase_change.md#limitations) before relying on a result. This example is an illustration, not
  acceptance evidence.

Continue with the [phase change contract](phase_change.md) or the
[transient heat tutorial](transient_tutorial.md).
