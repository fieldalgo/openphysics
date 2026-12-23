# Conduction and radiation in a medium (`thermal.participating_radiation2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/participating_radiation2d.md)

One document kind solves steady heat conduction together with grey thermal radiation in a medium that absorbs, emits and
scatters it: hot gas in a furnace, a gas layer between plates, fibrous insulation. It is planar, per metre of depth, and runs
[`galerkin.participating_radiation`](../galerkin/participating_radiation.md) from Python and the command line. Studio does not
run it.

> **The refractive index is 1.** Do not use this kind for glass: glass emits about 2.25 times as much, and its surfaces are
> not opaque.

```json
"materials": {"gas": {"thermal_conductivity": "22.68 W/(m K)", "absorption_coefficient": "1 1/m"}},
"physics": {"heat": {
  "type": "thermal.participating_radiation2d",
  "method": "discrete-ordinates", "angular_quadrature": {"polar": 8, "azimuthal": 32},
  "prescribed_temperature": {"left": "1000 K", "right": "500 K"},
  "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}},
  "symmetry": ["bottom", "top"]}}
```

Shipped examples:

- `participating_gas_slab`: a gas layer between black walls, conduction and radiation of similar size;
- `participating_furnace_square`: a square of heated gas over a cooled load, with insulated refractory walls;
- `participating_fibrous_insulation`: an optically thick, mostly scattering layer. Its values are illustrative.

## Document

Format 0.3, one version 1 `2d` component, `mesh.element_size`, study `{"type": "single"}` (the default). Regions may
have different materials. Void features are refused: there is no radiation across a gap or around a body inside the
medium.

| Key | Contract |
|---|---|
| `materials.<m>.thermal_conductivity` | Required, constant |
| `materials.<m>.absorption_coefficient` | Required, `>= 0`, in `1/m` or `1/cm`: the thermal (total, grey) coefficient, not the optical one at one wavelength |
| `materials.<m>.scattering_coefficient` | Optional, isotropic scattering |
| `method` | Required: `"p1"` or `"discrete-ordinates"`. [Which one](../galerkin/participating_radiation.md#which-method) |
| `angular_quadrature` | `{"polar": n, "azimuthal": n}`, required with discrete ordinates and refused with P1; `azimuthal` is a multiple of 4 |
| `wall_radiation` | `{boundary: {"emissivity": number in [0, 1]}}`. **Every exterior edge that is no symmetry line needs an emissivity**; none is assumed |
| `symmetry` | List of boundaries that are mirror lines; they take no other condition, also not through a selection on the same edges |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | As in [`thermal.steady2d`](thermal_regions2d.md) region documents, constant. Two adjacent walls share a corner node with one temperature: different prescribed temperatures there are refused |

A wall has the temperature of the medium's nodes on it. A wall without a thermal condition is insulated: it still absorbs and
emits, and gives back by conduction what it takes. A `boundary_tags` name on part of a side takes its edges from the side, so
both may be named; a selection shares its edges with the side and may not.

`radiation` and `enclosure_radiation` of the other heat kinds mean something else, a surface's exchange with its surroundings
and surfaces facing each other across an empty gap. This kind refuses both by name, and `natural_convection`.

## Results

`fields.npz` holds `temperature` and `incident_radiation` at the nodes, and `heat_flux` (conduction), `radiative_heat_flux` and
`radiative_heat_source_density` (positive cools the medium) per triangle. `summary.json` adds:

- `wall_radiative_heat_rate_per_depth` per wall, **positive into the wall**;
- the generated, reaction, prescribed and convective heat rates, as in `thermal.steady2d`;
- `relative_heat_imbalance` and `relative_radiation_imbalance`, over the sum of magnitudes;
- Newton residuals, transport sweeps, the smallest incident radiation and the number of nodes with a negative one.

## Refusals and warnings

Refused before the solve: a boundary in both `wall_radiation` and `symmetry`, two names that share an edge, an exterior edge in
neither (the message names the boundaries), missing or superfluous directions, a transparent region with P1, a temperature at or
below 0 K, no temperature that anything holds. A solve of more than 8 million triangles times directions is refused too, with
the estimated memory. A solve that does not converge is `E-DOMAIN` at the physics entry, with the engine's reason.

| Warning | Meaning |
|---|---|
| `W-RADIATION-THIN` | P1 in a thin medium (extinction times the mean beam length below 1). `validate` gives it too when there is one material |
| `W-RADIATION-LAYER` | The cells are coarse for the radiation's boundary layers; values near walls and corners need finer ones |
| `W-RADIATION-NEGATIVE` | A negative incident radiation, with the count and the smallest value |
| `W-RADIATION-ENGINE` | Any other warning of the engine |

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

Registered before the kind was written, with two amendments before any gate was run; `tests/simcase/test_participating_radiation2d.py`.

| Gate | Check | Measured | Bound |
|---|---|---|---|
| K1 | The document against a hand-written engine call: the three examples and a two-region document, each with both methods | equal bit for bit | equal |
| K2 | Gas slab, 8 × 32 directions, against the exact slab: flux and mid temperature | 6.3e-5 | 5e-3 |
| K2b | The same with P1 | 5.1e-2: the method's error | recorded |
| K3 | A document in other units | met | 1e-12 |
| K4 | No absorption, scattering or emission, against `thermal.steady2d` | met | 1e-10 |
| K5 | Both balances of every case of K1 | ≤ 2e-13 | 1e-10 |
| K6 | Furnace, radiation into the load: 200, 100, 50 mm at 4 × 16 directions; then 8 × 32 at 100 mm | 73.81, 74.33, 74.47 kW/m: last change 1.9e-3; directions 1.0e-4 | 1e-2 |
| K7, K8 | Refusals before the engine is called; warnings in the summary | met | as listed |
| K9 | Twice in a process and once in a fresh one | identical apart from timing | identical |
| K11 | Gas slab with its cold wall held by convection, against the exact slab: flux and mean wall temperature | 1.9e-5, 2.2e-5 | 5e-3 |

Injected faults that fail their gates: absorption and scattering swapped, two walls' emissivities swapped, symmetry read as
black walls. No document was found whose solution has negative radiation; that warning is tested with an injected one.

## Limits

- The [engine's limits](../galerkin/participating_radiation.md#limits) apply: grey, isotropic scattering, steady, constant
  properties, ray effects of discrete ordinates, P1's error in thin media.
- No coupling to other physics in one document and no Studio screen.
- Discrete ordinates cost time in proportion to triangles times directions: the furnace example takes about 5 s on one core
  with 4 × 16 directions and took 28 s with 8 × 32.
