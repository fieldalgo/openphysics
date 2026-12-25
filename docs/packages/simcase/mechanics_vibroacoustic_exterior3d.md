# A solid vibrating in an unbounded fluid, and its sound (`mechanics.vibroacoustic_exterior3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_vibroacoustic_exterior3d.md)

[Documentation home](../../README.md)

`mechanics.vibroacoustic_exterior3d` finds the harmonic vibration of one solid `3d` component in air or water and the sound it
radiates, both ways coupled. You draw and mesh **the solid only**; the fluid is a material name. The solve is
[`galerkin.vibroacoustics3d_exterior`](../galerkin/vibroacoustics3d_exterior.md), which holds the method. For a fluid
inside a closed region use [`mechanics.vibroacoustic3d`](mechanics_vibroacoustic3d.md). Studio does not open this type.

The example [`examples/simcase/vibrating_block_in_water.json`](../../../examples/simcase/vibrating_block_in_water.json) is
a free polymer block of 1 × 0.8 × 0.3 m in water, pushed on its lower face with 100 Pa at 50 and 100 Hz:

```json
{
  "openphysics": "0.3",
  "name": "Polymer block driven in water, vibration and radiated sound",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 800, "zmin": 0, "zmax": 300},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "block", "thickness": 300, "material": "polymer"}]}]}}},
  "materials": {"polymer": {"youngs_modulus": "3 GPa", "poisson_ratio": 0.35, "mass_density": "1200 kg/m^3"},
                "water": {"speed_of_sound": "1500 m/s", "mass_density": "1000 kg/m^3"}},
  "physics": {"response": {"type": "mechanics.vibroacoustic_exterior3d",
                           "surrounding_material": "water",
                           "gauge_pressure": {"z0": "100 Pa"},
                           "frequency": {"unit": "Hz", "values": [50, 100]},
                           "observation_points": {"above": ["0.5 m", "0.4 m", "3 m"]}}},
  "mesh": {"element_size": "250 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/vibrating_block_in_water.json"))
result.radiated_power               # (2,) W: 2.14e-6, 8.55e-6
result.sound_power_level            # (2,) dB re 1 pW: 63.3, 69.3
result.displacement                 # (2, N, 3) complex, m, exp(-i omega t)
result.acoustic_pressure            # (2, wet nodes) complex, Pa, on the surface
result.observation_point_pressure   # (2, 1) complex, Pa, 3 m above the block
```

## Keys

Supports, loads, frequencies and damping are those of [`mechanics.harmonic3d`](mechanics_harmonic3d.md#keys), except that
a frequency is above 0 Hz and no support is needed: inertia holds a free body.

| Key | Meaning |
|---|---|
| `physics.<name>.surrounding_material` | required: the material of the fluid around the solid. It gives `speed_of_sound` and `mass_density`, and no region uses it |
| `physics.<name>.element_order` | 2 (default: ten-node tetrahedra) or 1. Linear tetrahedra are too stiff where the solid bends |
| `physics.<name>.fluid_loading` | `true` (default), or `false`: the radiated sound does not push back on the solid. Good for heavy solids in air, wrong in water |
| `physics.<name>.incident_plane_wave` | `{"direction": [x, y, z], "acoustic_pressure": "1 Pa"}`: a sound wave that arrives along `direction`, its phase zero at the coordinate origin |
| `physics.<name>.observation_points` | `{name: [x, y, z]}`, at most 1,000 points in the fluid |
| `physics.<name>.response_points` | `{name: [x, y, z]}`, nodes of the solid whose motion is read out, with the rules and the `response_points.csv` of [`mechanics.harmonic3d`](mechanics_harmonic3d.md#response-points) |
| `physics.<name>.accept` | `{"<W-CODE>": "<reason>"}` acknowledges a warning of the table below |

A load or an incident wave is required. Every region is solid; the walls of a closed cavity touch a vacuum. A point in the
solid, on its surface or in a cavity is refused before the solve, and so is a mesh over 100,000 displacement unknowns
(76,000 at order 2) or fluid matrices over 4 GiB (about 9,000 wet nodes).

## Warnings

Every warning of the solver is a diagnostic of the run, in its own words, in `summary.json` and on the command line, where
`--strict` ends with 3.

| Code | At | When |
|---|---|---|
| `W-SOLID-WAVELENGTH-MESH` | `mesh.element_size` | an element is longer than a sixth (order 1) or a third (order 2) of the solid's shear wavelength |
| `W-FLUID-WAVELENGTH-MESH` | `mesh.element_size` | a surface element is longer than a sixth of the sound's wavelength |
| `W-NARROW-GAP-MESH` | `mesh.element_size` | a part is thin, or two bodies are close, against the elements there |
| `W-WET-SURFACE-MESH` | `mesh.element_size` | the surface is too coarse for the fluid's force, or most of it is sides with one element across |
| `W-RESPONSE-MESH` | `mesh.element_size` | by an [estimate on the same mesh](../galerkin/vibroacoustics3d_exterior.md#a-mesh-that-moves-the-response), a finer one would change the largest displacement or the radiated power by more than 3 %; the text gives both and a resonance close by |
| `W-SLOW-COUPLING` | `physics.<name>.frequency` | the iteration took more than 100 steps; the text says why and what helps |
| `W-POINT-NEAR-SURFACE` | `physics.<name>.observation_points` | a point is closer to the surface than the elements there are long |
| `W-EXTERIOR-ACOUSTICS` | `physics.<name>` | any other warning of the solver |

**No warning does not mean a fine enough mesh.** `W-RESPONSE-MESH` left 3 of 64 wrong answers silent on
random documents, two of them with `element_order` 1, which hides its own error. Halve `element_size` and compare before you use a number.

## Results

The result format is `mechanics.vibroacoustic_exterior3d-result-v1`. `fields.npz` holds the mesh nodes (with the edge nodes
at order 2), `displacement`, `wet_node_ids`, `wet_triangles`, the total `acoustic_pressure` at the wet nodes, the powers, and
the pressure at the observation points. `summary.json` has per frequency:

| Key | Meaning |
|---|---|
| `maximum_displacement_amplitude`, `maximum_surface_pressure_amplitude` | the largest values over the nodes |
| `input_power`, `dissipated_power`, `radiated_power` | fed by the loads, lost to damping, given to the fluid (negative where an incident wave drives the solid) |
| `sound_power_level` | dB re 1 pW; null where the radiated power is not positive |
| `power_balance` | (fed − lost − radiated) over the sum of their sizes |
| `dissipation_correction`, `iteration_count`, `relative_residual` | as in the [solver](../galerkin/vibroacoustics3d_exterior.md#contract) |
| `observation_points` | the complex pressure at each point |

`simcase.solve_vibroacoustic_exterior3d(doc, mesh)` solves on an existing mesh or its read-back, and
`simcase.check_vibroacoustic_exterior3d` refuses what `run` refuses before the solve, except the fluid's memory.

## Validation

`tests/simcase/test_vibroacoustic_exterior3d.py` holds the checks fixed before the code. They are on the way from the
document to the solver; the physics has [its own](../galerkin/vibroacoustics3d_exterior.md#validation).

| Check | Threshold | Measured |
|---|---|---|
| a run against the solver called with arguments written in the test, orders 1 and 2, every key; also on the read-back mesh | identical arrays | identical |
| twice the load; the body in m and in mm | 1e-10; 1e-9 | 0; 0 |
| a fluid of 1e-9 kg/m³ against `mechanics.harmonic3d` | 1e-6 | 5.4e-11 |
| power balance of the example | 1e-8 | 2.3e-12 |
| every kind of solver warning is a diagnostic, an unknown one too | all | all; two close bodies and the unknown one raised by a stand-in |
| a rubber block (1e7 Pa, 300 Hz) names its shear wavelength | warns | warns: 0.185 m |
| the example: no warning; half the element size | displacement ≤ 5 %, power ≤ 2 % | 1.3 %, 0.2 % |
| refusals before the solve, at the key | all | 16 of 16; the fluid's memory at the start of the solve |
| pressure at a point; saved files read back | identical | identical |

## Limitations

- Loads are in phase, and damping is one α and one β for the body. No fluid in cavities, no coupled modes, no directivity.
- A surface velocity without a solid is not a document; call
  [`galerkin.acoustics3d_boundary`](../galerkin/acoustics3d_boundary.md).
- Headless only, and not exported to other formats.
