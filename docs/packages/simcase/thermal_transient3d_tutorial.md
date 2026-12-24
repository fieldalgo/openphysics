# First 3D heat document in time: a chip that warms up

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_transient3d_tutorial.md)

[Documentation home](../../README.md)

Find out how fast a cooled chip heats up after it is switched on, and choose time steps you can trust.

**You need** `simcase`. The run took about 2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

This is the chip of [the first 3D heat document](thermal_steady3d_tutorial.md): 20 W in a silicon chip, on grease, on a copper plate
that is cooled from below. Everything starts at 300 K, and the power is switched on at time zero.

Open [`thermal_chip_warmup3d.json`](../../../examples/simcase/thermal_chip_warmup3d.json). Only these parts are new:

| Part | Meaning |
|---|---|
| `volumetric_heat_capacity` | the heat that warms 1 m³ by 1 K: density times specific heat. 3.45, 2 and 1.63 MJ/(m³ K) for copper, grease and silicon |
| `initial_temperature` | 300 K everywhere at the first instant |
| `study.time` | the instants to compute, in seconds. They are close together at the start and further apart later |

The geometry's plain numbers, such as `thickness` and `zmax`, are in its `length_unit`, here mm. The values are approximate example inputs.

## 2. Work it out by hand

Treat the stack as one block that warms up evenly. Then one number, the time constant, says how fast it goes:

```text
heat to warm 1 m^2 by 1 K = 0.003 x 3.45e6 + 0.0001 x 2e6 + 0.0005 x 1.63e6 = 11365 J/(m^2 K)
time constant             = 11365 / 5000                                    = 2.27 s
cooled face after time t  = 300 K + 40 K x (1 - exp(-t / 2.27 s))
```

The 40 K are those of the steady calculation. After one time constant 63 % of the rise is done, after three 95 %. The hottest
point is 8.6 K above the cooled face, as in the steady state.

## 3. Run and compare

```sh
python -m simcase run examples/simcase/thermal_chip_warmup3d.json -o out/warmup
```

The run gives no warning. The [script](../../../examples/simcase/chip_warmup.py) runs the same document, does the sum above and draws the picture:

```sh
python examples/simcase/chip_warmup.py --output chip_warmup.png
```

![Temperature of the stack over time, run and by hand, and the first second with short and long steps](../../gallery/chip_warmup.png)

| Time | Cooled face: run | By hand | Hottest point: run | By hand |
|---|---|---|---|---|
| 1 s | 313.12 K | 314.24 K | 320.83 K | 322.83 K |
| 2 s | 322.19 K | 323.41 K | 330.22 K | 332.00 K |
| 5 s | 334.61 K | 335.57 K | 343.09 K | 344.16 K |
| 12 s | 339.65 K | 339.80 K | 348.31 K | 348.39 K |

**The run is a little behind the hand calculation**, for two reasons. After 5 s each makes about half of the 1.1 K:

- **The block does not warm up evenly.** The chip is hotter than the cooled face, so the stack holds more heat than the hand calculation counts.
- **Each time step has an error.** The method always lags a little while the temperature rises. With each step cut in four, the
  hottest point after 5 s is 343.64 K, 0.55 K higher.

## 4. Choose the time steps

The chip itself is thin and warms up much faster than the plate. The right half of the picture shows it: the hottest point jumps by 7 K
in the first 0.1 s. Steps of 0.5 s step over that.

| Steps | Hottest point after 1 s | After 5 s | Warning |
|---|---|---|---|
| Each step cut in four, 136 steps | 321.16 K | 343.64 K | none |
| The document, 34 steps | 320.83 K | 343.09 K | none |
| Even, 0.5 s, 24 steps | 320.11 K | 342.73 K | `W-TIME-STEP` |

Start with steps that are short against the fastest part and let them grow. Then cut them all in half and compare. The mesh matters
less here: with 0.5 mm elements the values change by 0.03 K.

## 5. Change one input

Copy the JSON file, change one value and run the copy.

| Change | Time constant | Hottest point after 2 s | By hand | After 12 s | By hand |
|---|---|---|---|---|---|
| Original | 2.27 s | 330.22 K | 332.00 K | 348.31 K | 348.39 K |
| Twice the cooling: 10000 W/(m² K) | 1.14 s | 324.02 K | 325.15 K | 328.66 K | 328.59 K |
| Plate of 6 mm: `thickness` 6 and `zmax` 6.6 | 4.34 s | 322.60 K | 324.89 K | 346.93 K | 347.60 K |

Better cooling makes the chip colder and also quicker. A thicker plate only buys time: it ends up slightly hotter.

**What can go wrong**

- **The specific heat in place of the volumetric one.** Data sheets give J/(kg K). Multiply it by the density in kg/m³.
- **An end that comes too early.** After 12 s, five time constants, this stack is almost steady. Compare the last instants before you
  call a value final, or solve the steady state with [`thermal.steady3d`](thermal_steady3d_tutorial.md).

## 6. Know the limits

- **The power stays on** in this document. [`heat_source_window`](thermal_transient3d.md#keys) switches it on and off once. The cooling
  cannot change in time.
- **Perfect contact** between layers, and a cooling coefficient that is your input, as in the steady document.
- **The hottest instant between two steps is not seen.** Only the listed instants are computed.

Continue with the [contract of `thermal.transient3d`](thermal_transient3d.md) and its [validation](thermal_transient3d.md#validation),
or with [the first 3D thermal stress document](mechanics_thermoelastic3d_tutorial.md).
