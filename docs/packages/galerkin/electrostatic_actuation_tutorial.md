# First electrostatic actuator: a beam that snaps down

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatic_actuation_tutorial.md)

Raise the voltage under a tiny beam, follow it down, and find the voltage at which it can no longer hold itself up.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 15 s and `--quick`
about 3 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A silicon beam, 100 µm long and 2 µm thick, is clamped at both ends 1 µm above a grounded plate. A voltage between beam and
plate pulls the beam down. Silicon has a Young's modulus of 169 GPa and a Poisson ratio of 0.06 along the usual crystal
direction (approximate example inputs). The model is a section, per metre of depth.

The pull grows as the gap closes, and faster than the beam's resistance. Beyond some voltage there is no balance any more, and the
beam snaps onto the plate. That voltage is called **pull-in**.

The [script](../../../examples/galerkin/beam_pull_in.py) builds one mesh with two regions, `"solid"` for the beam and `"gap"` for the air under it, and calls
`electrostatic_actuation_path_2d`. You do not give a list of voltages. The solver follows the curve of balance states from 0 V,
around its turning point and a little beyond.

## 2. Run and read the pictures

```sh
python examples/galerkin/beam_pull_in.py --output beam_pull_in.png
```

![The beam at pull-in, and the drop of its middle against voltage](../../gallery/beam_pull_in.png)

- **Left:** the last shape the beam can hold. The height is stretched: the beam really is fifty times longer than thick.
- **Right:** the beam moves little at first and then faster. The curve turns back at 135.5 V. The dashed part beyond it also
  balances, but the slightest push sends the beam away from it, so no real beam stays there.

| Mesh | Pull-in voltage | Drop of the middle at pull-in |
|---|---|---|
| 288 triangles | 135.69 V | 41.0% of the gap |
| 1152 triangles (drawn) | 135.48 V | 41.0% of the gap |
| Stiff plate on a spring | 120.5 V | 33.3% of the gap |

The last row is the textbook estimate `V = √(8 k g³ / (27 ε₀))`. It replaces the beam by a flat, stiff plate on a spring; `k` is the
spring's stiffness per area, chosen so that an even load moves the plate as far as the middle of the beam, and `g` is the gap.

**Why is the estimate 11% low?** The plate comes down as a whole, so the gap closes everywhere at once and the pull grows over the
whole area. The beam is held at its ends: only its middle comes close to the ground, and near the clamps the gap stays almost open. At
the same drop of the middle the beam is therefore pulled less than the plate, and it takes more voltage to make it snap. A separate
thin-beam calculation, not part of the script, puts numbers on this: the bent shape alone raises 120.5 V to 133.8 V. The beam also gets
longer as it bends, which stiffens it, and that adds only about 2 V more.

A state is **stable** when the beam returns to it after a small push. `stability_limit_electric_potential` is the voltage up to which
the solver found the states stable. Here it equals pull-in. With a
soft, thick layer it can be lower, and then it is the one to use.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 288-triangle mesh.

| Change | Pull-in voltage | Plate on a spring |
|---|---|---|
| Original | 135.7 V | 120.5 V |
| `GAP = 0.5e-6` (half the gap) | 47.5 V | 42.6 V |
| `LENGTH = 200e-6` (twice the length) | 34.0 V | 30.1 V |

Twice the length needs only a quarter of the voltage, and half the gap about a third. The estimate stays 10 to 11% low, because the
bent shape of the beam is nearly the same in all three cases.

**What can go wrong**

- **The edge between the regions misses the mesh lines.** The solver takes whole triangles as beam or gap. If the mesh has no line at
  the height of the gap, the model silently gets another gap. In a trial, half the gap on evenly spaced rows gave 38.3 V instead of
  47.5 V, without any message. The script stretches its rows to fit; check this first in your own mesh.
- **A voltage above pull-in.** Asking `solve_electrostatic_actuation_2d` for one raises `PullInError`. That is the answer, not a failure.
- **Reading the dashed part as a safe state.** Use only the solid part of the curve, and keep a margin to its end.

## 4. Know the limits

- **Slow voltage only.** A voltage switched on at once makes the beam overshoot, and it snaps at a lower voltage than this.
- **No contact.** The solver stops before the beam lands, and does not say when it lets go again.
- **No built-in stress.** Real thin films are often stretched or compressed from manufacture, which moves pull-in a lot.
- **Two dimensions.** The field at the sides of a narrow beam is left out.
- **Refine at the clamps.** The stress is singular in those corners. The contract page gives 0.1 to 0.6% as the error that a uniform
  mesh like this one leaves in the pull-in voltage.
- The contract page also records two registered criteria that this module missed. Both concern computing time, not accuracy. Read
  [its validation](electrostatic_actuation.md#validation) and [limits](electrostatic_actuation.md#limits) before relying on a
  result. This example is an illustration, not acceptance evidence.

Continue with the [electrostatic actuation contract](electrostatic_actuation.md), which also gives the beam's frequencies under
voltage, or the [actuation documents](../simcase/em_electrostatic_actuation2d.md).
