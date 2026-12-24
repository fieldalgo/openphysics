# First unit cell: a circuit board with copper vias

**English** | [한국어](../../locales/ko/pages/packages/simcase/homogenization_tutorial.md)

[Documentation home](../../README.md)

Replace a board full of small copper vias by one block with the right conductivity, found from a single via.

**You need** `simcase` and the 3D mesher [`meshloom`](../meshloom/overview.md), which needs Rust to build. The two runs of the script took about
2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

```sh
python -m pip install maturin -e packages/meshloom
```

## 1. Define the problem

A circuit board conducts heat poorly. Copper vias, here filled cylinders of 0.3 mm diameter in a square grid of 1 mm, carry heat through it. A
model of a whole board cannot draw thousands of them. So compute **one cell** that repeats, and use its average.

Open [`homogenization_copper_via3d.json`](../../../examples/simcase/homogenization_copper_via3d.json) and read it in this order:

| Part | Meaning |
|---|---|
| `domain`, `background` | one cell, 1 × 1 × 0.2 mm of board material, 0.3 W/(m K) |
| `features` | the via, a `cylinder` of copper, 390 W/(m K), in the middle |
| `cell` | `mirrored_octant`: the run mirrors the drawing in x, y and z, so the mesh fits at opposite sides. Eight cells of the same grid give the same average |
| `mesh.element_size` | 0.1 mm |

There is no heat source and no temperature: the run applies one kelvin per metre along x, y and z in turn. The cell is thinner than a board
because nothing changes along the via. The values are approximate example inputs.

## 2. Work it out by hand

The copper takes the share f = π × 0.3² / 4 = 7.07 % of the area.

```text
along the vias  = f x 390 + (1 - f) x 0.3                                             = 27.85 W/(m K)
across the vias = 0.3 x (390 (1 + f) + 0.3 (1 - f)) / (0.3 (1 + f) + 390 (1 - f))     = 0.346 W/(m K)
```

The first line is exact. The second is Maxwell's formula for round rods that are not too close together.

## 3. Run and compare

```sh
python -m simcase run examples/simcase/homogenization_copper_via3d.json -o out/via
```

The run prints the conductivity as a 3 × 3 table for x, y and z, and gives no warning. The [script](../../../examples/simcase/via_cell.py) runs the
document for two via diameters and draws the picture:

```sh
python examples/simcase/via_cell.py --output via_cell.png
```

![Temperature around four vias, and conductivity along and across the vias for two diameters](../../gallery/via_cell.png)

| Via diameter | Along: run | By hand | Across: run | By hand |
|---|---|---|---|---|
| 0.3 mm | 27.32 W/(m K) | 27.85 W/(m K) | 0.348 W/(m K) | 0.346 W/(m K) |
| 0.6 mm | 109.54 W/(m K) | 110.49 W/(m K) | 0.540 W/(m K) | 0.536 W/(m K) |

- **Along** the vias the board conducts 91 times better than without them, with 7 % copper.
- **Across** them it gains only 16 %. The heat still has to cross the board material between the vias, as the left picture shows.

**The run is 1.9 % low along the via** because the mesh draws the circle with flat sides, which cuts off some copper. With 0.05 mm elements the
two values are 27.61 and 0.346 W/(m K).

## 4. Change one input

| Change | Along | Across |
|---|---|---|
| Original | 27.32 W/(m K) | 0.348 W/(m K) |
| Cell half as high: both `zmax` 0.1 | 27.32 W/(m K) | 0.348 W/(m K) |
| Closer vias, 0.7 mm grid: `xmax`, `ymax` 0.7 and `cx`, `cy` 0.35 | 55.44 W/(m K) | 0.407 W/(m K) |
| Coarse mesh: 0.2 mm, warns with `W-CELL-MESH` | 25.78 W/(m K) | 0.353 W/(m K) |

**What can go wrong**

- **`"cell": "whole"` for this drawing** is refused: the mesh points at opposite sides do not match. The message says so.
- **Hollow vias.** Real vias are often plated tubes. Use the area of the copper ring in the hand formula; the cell here is filled.
- **A single average for all directions.** This board conducts 79 times better in one direction than in the others. `simcase material`
  refuses to turn it into one number.

## 5. Know the limits

- **Many cells.** The average holds where the part is much larger than the cell and the temperature changes little across one cell. Under a
  chip as small as a few vias, draw the vias.
- **Perfect contact** between copper and board.
- **An average has no peaks.** It does not give the temperature right beside a via.

Continue with the [contract of the unit cell documents](homogenization.md), which also covers stiffness, or with
[the first 3D heat document](thermal_steady3d_tutorial.md).
