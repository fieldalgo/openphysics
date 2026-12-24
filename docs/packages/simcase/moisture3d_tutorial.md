# First moisture documents: plastic on copper in damp air

**English** | [한국어](../../locales/ko/pages/packages/simcase/moisture3d_tutorial.md)

[Documentation home](../../README.md)

Find out how long a plastic takes to fill with moisture, and how far the swelling bends it.

**You need** `simcase`. Both runs together took about 3 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A chip package is a layer of moulding compound, a filled plastic, on copper. Damp air at 85 % relative humidity reaches the top of the
compound. The plastic takes up water and swells; the copper does not.

| Document | Type | What it solves |
|---|---|---|
| [`moisture_compound3d.json`](../../../examples/simcase/moisture_compound3d.json) | `moisture.transient3d` | how the moisture moves into 1 mm of compound in four weeks |
| [`hygrothermal_strip3d.json`](../../../examples/simcase/hygrothermal_strip3d.json) | `mechanics.hygrothermal3d` | the same, and the bending of a strip 6 mm long that is held at one end |

Read these parts:

| Part | Meaning |
|---|---|
| `diffusion_coefficient` | how fast moisture moves in the compound, 10⁻¹² m²/s |
| `saturated_moisture_concentration` | what the compound holds at 100 % humidity, 4 kg/m³ |
| `impermeable` | the copper takes up nothing |
| `hygroscopic_expansion_coefficient` | swelling per moisture, 2 × 10⁻⁴ m³/kg |
| `prescribed_relative_humidity` | 85 % on `z1`, the top. All other faces are sealed |
| `study.time` | the times to store, in hours, and the longest time step |

The first document is a column only 0.25 mm wide: moisture moves straight down, so a wider piece gives nothing new. The values are approximate
example inputs.

## 2. Work it out by hand

```text
time scale     = thickness^2 / D = (1e-3)^2 / 1e-12 = 1e6 s          = 278 h
early uptake   = 2 sqrt(D t / pi) / thickness, after 24 h            = 33 %
final moisture = 0.85 x 4                                            = 3.4 kg/m^3
final swelling = 2e-4 x 3.4                                          = 0.068 %
```

Twice the thickness takes four times as long. The script adds the full series for the uptake, and the bending of a thin strip of two
materials, of which only one swells.

## 3. Run and compare

```sh
python -m simcase run examples/simcase/moisture_compound3d.json -o out/moisture
python -m simcase run examples/simcase/hygrothermal_strip3d.json -o out/strip
```

Neither run gives a warning. The [script](../../../examples/simcase/damp_strip.py) runs both, does the hand calculation and draws the picture:

```sh
python examples/simcase/damp_strip.py --output damp_strip.png
```

![Moisture in the compound and deflection of the strip over four weeks, run and by hand](../../gallery/damp_strip.png)

| Time | Moisture: run | By hand | Deflection of the tip: run | By hand |
|---|---|---|---|---|
| 1 day | 33.5 % | 33.2 % | | |
| 4 days | 65.5 % | 65.4 % | | |
| 7 days | 81.7 % | 81.8 % | 10.96 µm | 10.55 µm |
| 14 days | 95.9 % | 95.9 % | | |
| 28 days | 99.8 % | 99.8 % | 12.68 µm | 12.19 µm |

The strip bends down, away from the compound that grows. The run bends 4 % more than the hand calculation, mostly because of the held
end: with a Poisson ratio of 0, which takes that effect away, it is 1.3 %.

## 4. Check the mesh and the time steps

Damp air meets a dry surface at the first instant. Elements that are too thick then take up water that is not there yet:

| `element_size` | `maximum_step` | Moisture after 1 day | Warning |
|---|---|---|---|
| 0.125 mm | 2 h | 33.5 % | none |
| 0.25 mm | 2 h | 35.3 % | `W-EXPOSURE-MESH` |
| 0.5 mm | 2 h | 41.5 % | `W-EXPOSURE-MESH` |
| 0.125 mm | 24 h | 30.3 % | `W-STEP-UNBOUNDED` |

By hand it is 33.2 %. The error fades with time: after four weeks all four agree within 0.3 %. The strip has 0.25 mm elements, and for
that reason it stores no time before one week.

## 5. Change one input

| Change | Result | Original |
|---|---|---|
| Compound 2 mm thick: `thickness` 2, `zmax` 2.5 | 44 % full after 7 days | 82 % |
| Four times the diffusion coefficient | 97 % full after 4 days | 65 % |
| Drier air: 60 % | tip 8.95 µm after 28 days | 12.68 µm |
| Strip 10 mm long: `xmax` 10 | tip 34.56 µm after 28 days | 12.68 µm |

**What can go wrong**

- **The wrong diffusion coefficient.** It grows strongly with temperature. Take the value for the temperature of the test.
- **Linear elements in the strip.** Without `"element_order": 2` the tip moves 11.32 µm, and the run warns with `W-P1-LOCKING`.
- **The largest stress** at the held end and at the edge between the two materials grows with a finer mesh. Do not quote it.

## 6. Know the limits

- **One uniform temperature, one constant humidity.** No drying and no change of the air over time.
- **No vapour pressure and no peeling.** The run does not say whether the package cracks in the solder oven.
- **Stress does not move the moisture.**

Continue with the [contract of both types](moisture3d.md), or with [the first 3D thermal stress document](mechanics_thermoelastic3d_tutorial.md).
