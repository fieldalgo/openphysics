# First 3D Joule heating documents: a copper strip that carries 232 A

**English** | [한국어](../../locales/ko/pages/packages/simcase/joule3d_tutorial.md)

[Documentation home](../../README.md)

Find out how warm a conductor gets from its own current, how fast, and how it cools down again.

**You need** `simcase`. Both runs together took about 2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A copper strip, 100 mm long, 10 mm wide and 1 mm thick, joins two terminals. The terminals hold its ends at 300 K, and 40 mV lie across it.
Its sides lose no heat.

| Document | Type | What it solves |
|---|---|---|
| [`joule_strip3d.json`](../../../examples/simcase/joule_strip3d.json) | `joule.steady3d` | the current, and the temperature after a long time |
| [`joule_strip_warmup3d.json`](../../../examples/simcase/joule_strip_warmup3d.json) | `joule.transient3d` | the current flows for 30 s, then it is off for 30 s |

Read these parts:

| Part | Meaning |
|---|---|
| `materials` | electrical conductivity 5.8 × 10⁷ S/m, thermal conductivity 390 W/(m K); for the second document also the heat capacity |
| `prescribed_electric_potential` | 40 mV on the end `left`, 0 V on `right` |
| `prescribed_temperature` | 300 K on both ends |
| `electric_potential_window` | second document: the voltage is on from 0 to 30 s |
| `iteration` | second document: how exactly current and temperature must agree in each step |

The values are approximate example inputs.

## 2. Work it out by hand

```text
resistance     R = L / (sigma A) = 0.1 / (5.8e7 x 1e-5)       = 172.4 microohm
current        I = V / R         = 0.04 / 172.4e-6            = 232 A
heat           P = V I                                        = 9.28 W
middle - ends    = V^2 sigma / (8 k) = 0.04^2 x 5.8e7 / 3120  = 29.7 K
time constant    = L^2 C / (pi^2 k)  = 0.01 x 3.45e6 / 3849   = 9.0 s
```

The length does not appear in the 29.7 K: a longer strip on the same voltage carries less current and gets just as warm.

## 3. Run and compare

```sh
python -m simcase run examples/simcase/joule_strip3d.json -o out/strip
python -m simcase run examples/simcase/joule_strip_warmup3d.json -o out/warmup
```

Neither run gives a warning. The [script](../../../examples/simcase/current_strip.py) runs both, does the hand calculation and draws the picture:

```sh
python examples/simcase/current_strip.py --output current_strip.png
```

![Temperature along the strip, and of its middle over time, run and by hand](../../gallery/current_strip.png)

| Quantity | Run | By hand |
|---|---|---|
| Current | 232.00 A | 232.00 A |
| Heat made | 9.280 W | 9.280 W |
| Middle, steady | 329.75 K | 329.74 K |
| Middle after 10 s | 318.79 K | 319.68 K |
| Middle at 30 s, end of the current | 328.16 K | 328.66 K |
| Middle at 60 s | 301.59 K | 301.04 K |

**The run over time lags a little**, both when it warms up and when it cools down. That is the error of the time steps: with each step cut in
four the middle is at 319.45 K after 10 s and at 301.18 K after 60 s.

## 4. Change one input

Copy the steady document, change one value and run the copy.

| Change | Current | Middle | Middle by hand |
|---|---|---|---|
| Original | 232 A | 329.75 K | 329.74 K |
| Twice the voltage: 80 mV | 464 A | 418.99 K | 418.97 K |
| Twice as long: `xmax` 200 | 116 A | 329.74 K | 329.74 K |
| Half as thick: `thickness` and `zmax` 0.5 | 116 A | 329.75 K | 329.74 K |
| Aluminium: 3.5 × 10⁷ S/m, 235 W/(m K) | 140 A | 329.79 K | 329.79 K |

At a given voltage the shape does not matter, and neither does the metal: good conductors of current conduct heat well too.
**At a given current all this is different**: half the thickness then doubles the resistance and the voltage.

**Copper that gets warm conducts worse.** Give the conductivity as a model, and add `"initial_temperature": "300 K"` and
`"iteration": {"temperature_tolerance": "1e-6 K"}` to the physics entry:

```json
"electrical_conductivity": {"model": "linear_resistivity", "reference_conductivity": "5.8e7 S/m",
  "reference_temperature": "293 K", "resistivity_temperature_coefficient": "0.0039 1/K",
  "valid": {"temperature": ["250 K", "400 K"]}}
```

The current drops to 211 A and the middle to 327.52 K. Near room temperature that is 9 % less current, too much to leave out.

## 5. Know the limits

- **You give a voltage, not a current.** Current and voltage are proportional here, so scale the voltage by hand.
- **No contact resistance** at the terminals. In a real joint it can make more heat than the strip.
- **Direct current.** Fast alternating current runs near the surface.
- **The sides are insulated.** Add `convection` to the faces `z0`, `z1`, `bottom` and `top` for a strip in air.

Continue with the contracts of [`joule.steady3d`](joule_steady3d.md) and [`joule.transient3d`](joule_transient3d.md), or with
[the first 3D heat document](thermal_steady3d_tutorial.md).
