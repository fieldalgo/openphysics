# First 3D thermal stress document: a strip of two metals

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_thermoelastic3d_tutorial.md)

[Documentation home](../../README.md)

Warm a part, let it expand, and see how far it bends and where the stress comes from.

**You need** `simcase`. The run took about 2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A strip is made of 1 mm steel with 1 mm brass on top. It is 40 mm long, 4 mm wide and held at its left end. At 293 K it is straight and free
of stress. Then it is warmed by 50 K. Brass expands more than steel, so the strip bends down, away from the brass. Old thermostats work this
way.

Open [`thermoelastic_bimetal3d.json`](../../../examples/simcase/thermoelastic_bimetal3d.json) and read it in this order:

| Part | Meaning |
|---|---|
| `length_unit` | mm: the plain numbers of the geometry, such as `thickness` and `xmax`, are in it |
| `layers` | 1 mm steel, then 1 mm brass on top of it |
| `materials` | Young's modulus 200 and 100 GPa, Poisson ratio 0.3 and 0.34, `linear_expansion_coefficient` 12 and 19 ppm/K, and the thermal conductivity |
| `stress_free_temperature` | 293 K: the temperature at which nothing pulls or pushes |
| `prescribed_temperature` | 343 K on the face `left`. All other faces are insulated, so the whole strip gets this temperature |
| `supports` | the face `left` is held in all directions |
| `element_order` | 2: elements that bend correctly on a coarse mesh |

The run solves the temperature first and then the stress, on one mesh. The values are approximate example inputs.

## 2. Work it out by hand

A thin strip of two metals takes the shape of a circle. For two layers of equal thickness, with t = 2 mm
for both together and n = 200 / 100 the ratio of the Young's moduli:

```text
curvature = 24 x (difference in expansion) x (warming) / (t x (14 + n + 1/n))
          = 24 x 7e-6 x 50 / (2e-3 x (14 + 2 + 0.5))            = 0.2545 1/m
tip       = curvature x L^2 / 2 = 0.2545 x 0.04^2 / 2           = 203.6 um
```

## 3. Run and compare

```sh
python -m simcase run examples/simcase/thermoelastic_bimetal3d.json -o out/bimetal
```

The run gives no warning. The [script](../../../examples/simcase/bimetal_strip.py) runs the same document, does the hand calculation and draws the picture:

```sh
python examples/simcase/bimetal_strip.py --output bimetal_strip.png
```

![Deflection along the strip, and the stress through steel and brass, run and by hand](../../gallery/bimetal_strip.png)

**Left:** the run bends 211.1 µm at the tip, 3.7 % more than the 203.6 µm by hand. A finer mesh does not remove this, because it is real: the
held end cannot get wider, and that tilts the strip a little. The longer the strip, the less it matters: 2.5 % at 60 mm and 1.9 % at 80 mm.

**Right:** nothing pulls on the strip, and still there is stress in it. The steel is stretched where it meets the brass and the brass is
pressed there. The narrow-strip formula lets each metal change its width freely. In this strip the two also hold each other sideways, and the
stress is higher:

| Height | Run | By hand, narrow | By hand, wide |
|---|---|---|---|
| 0.25 mm, steel | −8.0 MPa | −6.4 MPa | −9.0 MPa |
| 0.63 mm, steel | 17.6 MPa | 12.9 MPa | 18.7 MPa |
| 1.25 mm, brass | −18.9 MPa | −12.7 MPa | −19.0 MPa |
| 1.63 mm, brass | −3.8 MPa | −3.1 MPa | −4.3 MPa |

Plus is stretched, minus is pressed. "Wide" divides each Young's modulus by (1 − Poisson ratio). This strip, twice as wide as it is thick,
is already close to the wide one. **The deflection hardly shows this difference**, so a good deflection does not prove a good stress.

## 4. Change one input

Copy the JSON file, change one value and run the copy.

| Change | Tip deflection | By hand |
|---|---|---|
| Original | 211.1 µm | 203.6 µm |
| Warming by 100 K: 393 K on `left` | 422.2 µm | 407.3 µm |
| Length 20 mm: `xmax` | 54.8 µm | 50.9 µm |
| Half as thick: both `thickness` 0.5, and `zmax` 1 | 421.6 µm | 407.3 µm |
| Linear elements: remove `element_order` | 135.2 µm, warns with `W-P1-LOCKING` | 203.6 µm |

Twice the warming bends twice as far. Half the thickness does too. The last row is a warning to take seriously: linear elements are far too
stiff for a thin strip that bends.

**What can go wrong**

- **The largest stress at the held end.** The summary gives 215 MPa in the steel there; with 2 mm elements it is 173 MPa. It grows with every
  finer mesh, so do not quote it. The edge where the two metals meet at the free sides has the same problem. Read the stress away from
  both.
- **The wrong stress-free temperature.** For soldered or glued parts it is near the temperature at which the joint became solid, not room
  temperature.
- **No way for the heat.** The temperature is solved, not given. Without a fixed temperature or cooling the run is refused.

## 5. Know the limits

- **Steady temperature.** For the stress while a part warms up use
  [`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md).
- **Small deflections and no yield.** The stress grows with the warming without end. Compare it with the strength of your materials.
- **A perfect joint.** The metals cannot slide or peel off.
- **Constant properties** here. The contract page shows what else you can give.

Continue with the [contract of `mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md) and its
[validation](mechanics_thermoelastic3d.md#validation), or with [the first 3D vibration document](mechanics_modes3d_tutorial.md).
