# First busbar calculation: alternating current in two copper bars

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_eddy_current_tutorial.md)

[Documentation home](../../README.md)

At a high frequency a current crowds into part of its conductor and loses more power. Find out where it flows and what it
costs, from a JSON document.

**You need** `simcase`. The script took about 8 s, and 2 s with `--quick`, on one
thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

Two long copper bars, 4 × 4 mm each and 2 mm apart, carry 1 A there and back. The model is their cross-section. A grounded
box of 40 × 40 mm around them stands for the far surroundings.

Open [`eddy_current_busbar_pair.json`](../../../examples/simcase/eddy_current_busbar_pair.json):

| Part | Meaning |
|---|---|
| `features` | the two bars `a` and `b`, as rectangles in air |
| `conductors` | 1 A in `a`, and 1 A at a phase of 180° in `b`: the return current |
| `frequency` | the list of frequencies in Hz; all are solved in one run |
| `prescribed_magnetic_vector_potential` | 0 on the four sides of the box: no field passes through them |

**Two lengths decide the result.** The skin depth `δ = 1 / √(π f μ σ)` is the depth in which most of the current flows. In
copper it is 9.3 mm at 50 Hz, 1.5 mm at 2 kHz and 0.47 mm at 20 kHz. Compare it with the 4 mm bar. The elements must be
smaller than the skin depth.

**Currents are peak values.** If you know the rms current, multiply it by 1.414. With an evenly spread current the two bars
would lose `1 / (σ × area)` × (1 A)² = 1.0776 mW per metre of length.

## 2. Run and read the pictures

The document runs as it is:

```sh
python -m simcase run examples/simcase/eddy_current_busbar_pair.json -o out/busbars
```

The [script](../../../examples/simcase/busbar_losses.py) runs it at five frequencies, with 0.1 mm elements in the bars, and
draws the picture:

```sh
python examples/simcase/busbar_losses.py --output busbar_losses.png
```

![Current density in two bars at 50 Hz and 20 kHz, and their loss against frequency](../../gallery/busbar_losses.png)

- **Left:** at 50 Hz the current fills the bars evenly.
- **Middle:** at 20 kHz it flows in a thin layer, mostly on the sides that face each other. The insides carry almost nothing.
- **Right:** the loss rises to 3.6 times that of an even current.

| Frequency | Loss of both bars | Against an even current |
|---|---|---|
| 50 Hz | 1.0778 mW/m | 1.000 |
| 500 Hz | 1.0972 mW/m | 1.018 |
| 2 kHz | 1.3289 mW/m | 1.233 |
| 10 kHz | 2.7644 mW/m | 2.565 |
| 20 kHz | 3.8796 mW/m | 3.600 |

With 0.05 mm elements the loss at 20 kHz is 3.8747 mW/m, 0.1 % lower.

## 3. Change one input

Edit one constant at the top of a copy of the script. The copy must stay in the same folder, because it reads the document
beside it.

| Change | 2 kHz | 20 kHz |
|---|---|---|
| Original | 1.233 | 3.600 |
| `GAP = 1.0` (closer) | 1.294 | 4.137 |
| `GAP = 6.0` (farther apart) | 1.148 | 3.014 |
| `WIDTH, HEIGHT = 2.0, 8.0` (wide sides face each other) | 1.100 | 2.704 |
| `WIDTH, HEIGHT = 8.0, 2.0` (narrow sides face each other) | 1.279 | 3.505 |

Copper area is the same in the last two rows, and so is the loss of a direct current. Turning the wide sides to each other
gives the current more surface to flow on. At 50 Hz none of these changes matters.

**What can go wrong**

- **Elements larger than the skin depth.** The shipped document has 0.5 mm elements. At 20 kHz it gives 4.0063 mW/m and warns
  with `W-SKIN-DEPTH`. Give each bar an `element_size` of half the skin depth or less, then compare with a finer one.
- **rms taken for peak.** The loss is then half of the real one.
- **The box too close.** Its sides push the field back. Make it larger and compare.

See [When a run gives a warning](../../guide/warnings.md) for any other warning.

## 4. Know the limits

- **Long, straight conductors.** The model is a cross-section. Bends, ends and joints are not in it.
- **Constant conductivity.** Copper at 100 °C conducts about a quarter less than at 20 °C. Give the value at the working
  temperature.
- **One material law.** The bars are linear; iron near them needs a constant permeability here.
- The contract page records a registered check that this document type missed: a wire scaled to 1 µm or 1 m does not repeat the
  1 mm result to 1e-9, because the mesh differs. Read [its validation](em_eddy_current2d.md#validation) before you
  rely on a result.

Continue with the [contract of `em.eddy_current2d`](em_eddy_current2d.md), which also gives the impedance matrix, or with
[induction heating](../galerkin/induction_heating_tutorial.md).
