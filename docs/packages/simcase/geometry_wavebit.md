# A layers component as a Wavebit RCWA stack (stage 3, first lowering, experimental)

**English** | [한국어](../../locales/ko/pages/packages/simcase/geometry_wavebit.md)

[Documentation home](../../README.md)

**Status: experimental.** `simcase.geometry_wavebit.rcwa_stack` lowers one `3d` component of a
[version 1 geometry document](geometry_document.md) to the stack that
[Wavebit](https://github.com/fieldalgo/wavebit)'s RCWA solver takes. It is the first piece of
stage 3 and uses only what version 1 already defines: it adds no keyword to the contract. What
RCWA needs and version 1 does not hold (the media above and below the stack, the optical
material behind each name) is passed as arguments. The
[stage 3 preview](geometry_document.md#stage-3-preview-wavebit-not-frozen) lists what an
amendment has to add; [what is refused](#what-is-refused) says where this lowering stops until then.

Wavebit is not a simcase dependency. Install it beside simcase (`pip install wavebit`); without
it the function refuses by name and says so. The lowering was checked against Wavebit 0.0.6.

## Use

```python
import wavebit
from wavebit import rcwa
from simcase.geometry_wavebit import rcwa_stack

document = {"openphysics": "0.3", "geometry": {
    "version": 1,
    "parameters": {"pitch": {"value": "450 nm"}, "dia": {"value": "200 nm"}},
    "components": {
        "cell": {"dimension": "2d", "length_unit": "nm", "depth": None,
                 "domain": {"xmin": "-pitch/2", "xmax": "pitch/2", "ymin": "-pitch/2", "ymax": "pitch/2"},
                 "background": {"material": "air"},
                 "features": [
                     {"name": "pillar", "type": "circle", "cx": 0, "cy": 0, "r": "dia/2", "material": "TiO2"},
                     {"name": "notch", "type": "rect", "x": 40, "y": -30, "w": 100, "h": 60, "material": "air"}]},
        "meta": {"dimension": "3d", "length_unit": "nm",
                 "domain": {"xmin": "-pitch/2", "xmax": "pitch/2", "ymin": "-pitch/2", "ymax": "pitch/2",
                            "zmin": 0, "zmax": 600},
                 "background": {"material": "air"},
                 "features": [{"name": "stack", "type": "layers", "z0": 0,
                               "layers": [{"name": "pillars", "thickness": 600, "footprint": "cell"}]}]}}}}

materials = {"air": wavebit.Material(epsilon=1.0), "SiO2": wavebit.Material(epsilon=1.45 ** 2),
             "TiO2": wavebit.Material(epsilon=2.4 ** 2)}
lowered = rcwa_stack(document, materials=materials, above="air", below="SiO2")

problem = rcwa.Problem(stack=lowered.stack, units=lowered.units, excitation=rcwa.Excitation(
    wavelength=633.0, sources=(rcwa.PlaneWave(polarization="s"),)))
result = rcwa.run(problem, numerics=rcwa.Numerics(orders=(5, 5)))
print(float(result.R.sum()), float(result.T.sum()))    # 0.01578659763167098 0.9842134023683172
```

The numbers in the last line are what this example printed with Wavebit 0.0.6 (CPython 3.13,
NumPy 2.5.5, SciPy 1.18.1). They are one solve at 11 x 11 orders, not a converged result.

`rcwa_stack(document, *, materials, above, below, component=None, length_unit=None)`:

| Argument | Meaning |
|---|---|
| `document` | a format 0.3 document (a dict), a `simcase.Document`, or a parsed `GeometryModel` |
| `materials` | maps every material name the structure uses to a Wavebit material |
| `above`, `below` | names (keys of `materials`) of the half-space media over the last layer and under the first |
| `component` | the `3d` component to lower; may be left out when exactly one component is not used as a footprint |
| `length_unit` | Wavebit's unit for the returned lengths: `m`, `mm`, `um` or `nm`. By default the component's own unit, or the nearest of the four: `pm` and `Angstrom` give `nm`, `mil` gives `um`, `cm` and `in` give `mm` |

It returns an `RcwaStack`:

| Field | Value |
|---|---|
| `stack` | a `wavebit.rcwa.Stack`: period, layers bottom to top, `top` and `bottom` |
| `units` | a `wavebit.Units` in `length_unit`. The wavelength of the excitation is in the same unit |
| `component`, `length_unit` | the component that was lowered and the unit of the lengths |
| `layers` | the document's layer names, in the order of `stack.layers` |
| `regions` | per layer, the ids of the footprint features behind `stack.layers[i].regions`, in painting order (empty for a slab layer) |

## What is lowered

The component must be `3d` and hold exactly one `layers` feature whose z range is the
component's z range.

| Document | Wavebit |
|---|---|
| the component's x-y domain | the period, an axis-aligned rectangular cell. Its centre is Wavebit's origin: Wavebit measures shapes from the centre of the cell, so a domain may sit anywhere |
| the layers, from `z0` upward | `Stack.layers`, bottom to top |
| a slab layer (`material`) | a uniform `Layer` |
| a footprint layer (`footprint`, `map`) | one `Layer`: the footprint's background is the layer's background, and the footprint's features are its regions in list order. The document's later-wins rule is Wavebit's painting order. `map` replaces the material of a region or of `background` |
| `rect` | `Rectangle(size, center)` |
| `circle` | `Circle(radius, center)` |
| `polygon` | `Polygon(vertices)` |
| `trapezoid` | a four-vertex `Polygon` (Wavebit has no in-plane trapezoid) |

Every number is converted once. The reader holds each length as an exact integer count of
picometres; derived values (a rectangle's centre, a trapezoid's corners, a position relative to
the cell centre) are computed in exact rational arithmetic, and the result is divided by the
unit and rounded to the nearest double in one step.

## What is refused

Each refusal is a `GeometryError` with code `E-CONTRACT`, the JSON path of the offending place
and the names involved. Nothing outside this list is changed silently.

| Refused | Why |
|---|---|
| a footprint feature that reaches past the domain | version 1 clips a feature at the domain; a periodic cell would wrap it. The two are different structures, and `periodic` is reserved. A feature may touch the cell edge from inside |
| `path` and `segment` features in a footprint | a Wavebit layer takes rectangles, circles and polygons. An arc has no exact counterpart |
| a footprint finalized with `imprint` | a Wavebit layer is painted later-wins |
| void (a `null` material), in a feature, a `map` or a background | RCWA needs a medium everywhere |
| a material name missing from `materials` | the document names materials; their optical values are not in it |
| a component that is not `3d`, holds another feature than one `layers`, or whose z range differs from the stack's | boxes, cylinders, spheres and extrudes are not lowered to RCWA layers yet. The media beyond the stack are `above` and `below`, so the domain must not hold space beside the stack |

Not available yet, each waiting for a contract amendment: oblique and hexagonal cells,
ellipses, rotated shapes, sloped side walls, half-space media written in the document, and
features that wrap across the cell. FDTD scenes are not lowered.

## Verification

`tests/simcase/test_geometry_wavebit.py`; the criteria were fixed before the code was written.

| Check | Criterion | Result |
|---|---|---|
| W1: the lowered stack against the same structure written by hand in Wavebit with literal numbers, per diffraction order, 7 x 7 orders | reflectance and transmittance differ by exactly 0 in seven cases (a circle with a notch; three layers with two maps; a polygon and a trapezoid; a line spanning the cell; a domain off the origin; a micrometre document lowered to nanometres; lengths written as parameter expressions); at most 1e-12 for the micrometre document lowered to micrometres | passed |
| W2: 25 seeded documents (1 to 3 layers, 1 to 4 features, maps, a cell off the origin): Wavebit's `rcwa.sample_structure` of every lowered layer, 64 x 64 samples, against an oracle that reads the written numbers with exact rational point membership and shares no code with the lowering | 0 mismatches among the samples whose four neighbours agree in the oracle | passed |
| W3: one document per refusal | code, path and every name in the message | passed |
| W4: R + T on the lossless W1 structures | within 1e-10 of 1 | passed |

Five deliberate faults in the lowering (a circle centre left unshifted, `map` ignored, layers
reversed, a rectangle's width and height swapped, the containment check removed) each failed
at least one of these checks.

Limits of this evidence: W1 and W2 show that the lowered declarations are the ones a person
would write for the same document; they do not test Wavebit's solver, which has its own
acceptance. W2 does not compare samples next to a boundary, where Wavebit's renderer may blend.
The checks ran on Linux with Wavebit 0.0.6 from PyPI; macOS and Windows were not run.
