# First insulation calculation: a direct voltage on oil and pressboard

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_electroquasistatic_tutorial.md)

[Documentation home](../../README.md)

Switch a direct voltage onto two layers of insulation and watch the electric stress move from one to the other, from a JSON
document.

**You need** `simcase`. The script took about 2 s on one thread of a Linux container.
From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A layer of oil and a layer of pressboard, 1 mm each, lie between two plates. At time zero the upper plate goes to 1 kV.

Open [`em_charging_two_layer_insulation.json`](../../../examples/simcase/em_charging_two_layer_insulation.json):

| Input | Oil | Pressboard |
|---|---|---|
| `relative_permittivity` | 2.2 | 4.4 |
| `electrical_conductivity` | 3 × 10⁻⁹ S/m | 1 × 10⁻¹⁰ S/m |

The values are example inputs, not data of a product. The study asks for 28 instants up to 120 ms, close together at first.

**Think before you run.** At the first instant no charge has crossed the layers, so they share the voltage like two
capacitors in series: the smaller permittivity takes more. After a long time only the leakage current counts, and they share it
like two resistors: the smaller conductivity takes more. In between, charge gathers where the layers meet, with the time
constant (for layers of equal thickness)

```text
tau = eps0 (2.2 + 4.4) / (3e-9 + 1e-10) = 18.9 ms
```

## 2. Run and read the pictures

The document runs as it is:

```sh
python -m simcase run examples/simcase/em_charging_two_layer_insulation.json -o out/insulation
```

The [script](../../../examples/simcase/charging_insulation.py) runs the same document, compares it with the formula and draws
the picture:

```sh
python examples/simcase/charging_insulation.py --output charging_insulation.png
```

![Electric field in the oil and the pressboard over time, and the charge between them](../../gallery/charging_insulation.png)

- **Left:** the field moves from the oil to the pressboard. The lines are the formula, the dots are the run.
- **Right:** the charge on the common face grows and settles.

| Printed quantity | Pressboard | Oil |
|---|---|---|
| Just after switching on | 333.3 V | 666.7 V |
| After 120 ms | 966.7 V | 33.3 V |

The pressboard ends with almost three times the stress of the first instant. An electrostatic calculation gives only the first
row and would miss this. The largest difference from the formula is 0.44 V, from the length of the time steps.

## 3. Change one input

Edit one constant at the top of a copy of the script, and keep the copy in the same folder.

| Change | Time constant | Pressboard after 120 ms |
|---|---|---|
| Original | 18.9 ms | 966.7 V |
| `OIL_CONDUCTIVITY = 3e-10` | 146 ms | 566.8 V, still rising |
| `BOARD_CONDUCTIVITY = 1e-11` | 19.4 ms | 995.4 V |
| `BOARD_CONDUCTIVITY = 3e-9` (as the oil) | 9.7 ms | 500.0 V |

The first instant is 333.3 V in every row: it does not depend on the conductivities.

**What can go wrong**

- **Time steps that are too long.** With only the instants 0 and 120 ms in the document, the pressboard gets 1094.3 V. That is
  more than the 1000 V applied, which is impossible. The run warns with `W-CHARGE-REVERSAL`. Keep steps below 2.4 times
  `ε/σ` of the material that the message names, here 6.5 ms in the oil.
- **Stopping too early.** If the last values still change, the run has not settled. Compare the end time with the time
  constant.
- **Conductivities that are guesses.** They decide the final field, and in insulation they change by powers of ten with
  temperature, moisture and field. Try the range that you expect.

See [When a run gives a warning](../../guide/warnings.md) for any other warning.

## 4. Know the limits

- **No breakdown.** The result is a field. Compare it with the strength of your material yourself.
- **Constant conductivities.** They do not change with the field or the temperature here.
- **No magnetic effects.** For currents in metal at a high frequency use
  [eddy currents](em_eddy_current_tutorial.md).
- Metal inside the model makes the first values of current and loss unusable. The engine page says
  [which ones](../galerkin/electroquasistatic.md#the-state-at-the-first-instant).

Continue with the [contract of the 2D documents](em_electroquasistatic2d.md), which also solve at a frequency, the
[3D documents](em_electroquasistatic3d.md) or the [engine](../galerkin/electroquasistatic.md).
