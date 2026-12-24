# Vibro-acoustic response of a 3D component (`mechanics.vibroacoustic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_vibroacoustic3d.md)

[Documentation home](../../README.md)

`mechanics.vibroacoustic3d` finds the steady harmonic response of one `3d` component of a version 1
geometry block whose regions are an elastic solid and an acoustic fluid, coupled where they meet, to drives
that vary as exp(−iωt) at one or more frequencies. It is a type of the kind `mechanics3d`, beside
[`mechanics.harmonic3d`](mechanics_harmonic3d.md), whose geometry, mesh routes, boundary names, supports,
solid loads, frequencies and damping it shares. The solve is
[`galerkin.vibroacoustics3d.solve_vibroacoustic_3d`](../galerkin/vibroacoustics3d.md) on linear tetrahedra
(P1 for the displacement and the pressure) or, at `element_order: 2`, on ten-node tetrahedra (P2 for both). Studio does not open this type.

The example
[`examples/simcase/vibroacoustic_plate_cavity.json`](../../../examples/simcase/vibroacoustic_plate_cavity.json)
is a 100 × 100 × 2 mm aluminium plate on a 50 mm layer of water, the plate's four edges fixed, a 1 kPa
pressure amplitude on its top face, the cavity's other walls rigid, at 200 and 800 Hz:

```json
{
  "openphysics": "0.3",
  "name": "Aluminium plate on a water layer, vibro-acoustic response",
  "geometry": {"version": 1, "components": {"cavity": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 52},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "water", "thickness": 50, "material": "water"},
                             {"name": "plate", "thickness": 2, "material": "aluminium"}]}]}}},
  "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"},
                "water": {"speed_of_sound": "1500 m/s", "mass_density": "1000 kg/m^3"}},
  "physics": {"response": {"type": "mechanics.vibroacoustic3d",
                           "supports": {"left": "fixed", "right": "fixed", "bottom": "fixed", "top": "fixed"},
                           "gauge_pressure": {"z1": "1 kPa"},
                           "frequency": {"unit": "Hz", "values": [200, 800]},
                           "stiffness_proportional_damping_coefficient": "1e-5 s",
                           "element_order": 2}},
  "mesh": {"element_size": "10 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/vibroacoustic_plate_cavity.json"))
result.displacement                      # (2, N, 3) complex, m, zero on nodes of the water only
result.acoustic_pressure                 # (2, N) complex, Pa, zero on nodes of the plate only
result.maximum_pressure_amplitude        # (2,) Pa, the largest |p| over the nodes
```

## Media and keys

Each material is a solid or a fluid by the properties it gives: a solid gives `youngs_modulus`,
`poisson_ratio` and `mass_density`; a fluid gives `speed_of_sound` and `mass_density` and no elastic
property. A material that gives both kinds, or neither, is refused at `materials.<m>`; a missing property
of its medium is `E-PROPERTY-MISSING`. The component must have a solid and a fluid region.

| Key | Meaning |
|---|---|
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}`, on the boundary's solid faces |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | solid loads, as in `mechanics.harmonic3d`, all in phase; the body force acts on the solid tetrahedra |
| `physics.<name>.prescribed_acoustic_pressure` | `{boundary: pressure}` on the boundary's fluid faces |
| `physics.<name>.outward_normal_velocity` | `{boundary: v_n}`, positive leaving the fluid, on its fluid faces |
| `physics.<name>.specific_acoustic_impedance` | `{boundary: Z > 0}` (Z = ρc absorbs a wave leaving along the normal), on its fluid faces |
| `physics.<name>.frequency` | required: one frequency or a tagged array of 1 to 100, each > 0 Hz and given once |
| `physics.<name>.mass_proportional_damping_coefficient`, `.stiffness_proportional_damping_coefficient` | Rayleigh α ≥ 0 (1/s), β ≥ 0 (s) of the solid; absent means 0 |
| `physics.<name>.element_order` | 1 (linear tetrahedra, the default) or 2 (ten-node tetrahedra for the displacement and the pressure; [element order](#element-order)) |
| `mesh.element_size` | required |

A boundary name may cover both media, such as a side of a `layers` stack: a solid key takes its faces on
solid tetrahedra and a fluid key its faces on fluid tetrahedra. A name with no face in the key's medium is
refused at the key's path ("has no face on a fluid region"). A boundary takes one acoustic condition; two
loads or conditions on the same mesh faces are refused, and so is a load component on faces a support holds. Untagged solid faces are traction free and
untagged fluid faces rigid. A document needs a drive: a solid load, a normal velocity or a nonzero
prescribed pressure (`E-KEY-MISSING` at `physics.<name>`). A frequency of 0 Hz is refused (the fluid has
no static response). `prescribed_displacement`, `gravitational_acceleration`, `force`, `absolute_pressure`,
`mode_count`, `plane`, the material keys on the entry and every heat key are refused by name.

## Element order

`element_order: 2` puts the displacement and the pressure on every node of galerkin's ten-node `QuadraticMesh3D`. The
coupling on a wet face stays a load and its transpose, integrated exactly over the six-node face. `tetrahedra` is
(T, 10), the layout `vibroacoustic3d-p2-node-tet-regions-v1`, and the summary adds `element_order` and
`mesh.quadratic_nodes`. Absent or `1`, a document runs as before, to the bit.

At order 1 the run reports `W-P1-LOCKING` when the solid's linear tetrahedra are too stiff ([estimate and limits](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff)). It does
not judge the mesh of the fluid.

The bound on the coupled unknowns is then 76,000. It is the largest measured count that keeps the peak memory within
4 GiB and a factorization within 1,800 s, rounded down (a 100 mm cube of water under aluminium, two frequencies, one
fresh process per point, one BLAS thread, VmHWM, 4-core 15 GiB Linux container, 2026-12-23):

| Coupled unknowns | Solid share of the thickness | Peak memory | One factorization |
|---|---|---|---|
| 65,340 | 50 % | 2,470 MiB | 51 s |
| 67,518 | 65 % | 2,730 MiB | 60 s |
| 69,696 | 80 % | 3,052 MiB | 81 s |
| 74,052 | 90 % | 3,252 MiB | 95 s |
| 76,230 | 83 % | 3,811 MiB | 132 s |

No larger count was measured. Every frequency is a factorization, so near the bound a sweep of 100 takes hours.

## Run

Before the solve the runner bounds the coupled unknowns (3 per solid node plus 1 per fluid node) at
100,000, or 76,000 at `element_order: 2` (`E-MESH-COUNT` at `mesh.element_size`), and the returned arrays at F × 4N complex values ≤
40,000,000. It then calls the engine with the solid regions, ρ by region, E and ν by solid region, c by
fluid region, `prescribed_displacement = {(node, component): 0.0}` on the supports' solid faces, the face
tractions (a gauge pressure p as −p n), the body force, the acoustic conditions on the boundaries' fluid
faces, the frequencies and α, β. A run and this direct call give byte-identical arrays.
`simcase.solve_vibroacoustic3d(doc, mesh)` solves on an existing mesh or its read-back, and
`simcase.check_vibroacoustic3d(doc, mesh)` refuses as `run` does before the solve.

The rigid-motion check of the static types is not applied: at a frequency above 0 inertia and the fluid
hold the solid. An undamped coupled resonance is singular; the engine refuses it and `run` reports it at
`physics.<name>.frequency` (`E-DOMAIN`) with the engine's sentence.

## Results

The result format is `mechanics.vibroacoustic3d-result-v1`, layout `vibroacoustic3d-p1-node-tet-regions-v1`,
time convention exp(−iωt). `fields.npz` holds the mesh, `frequency` (F,), the complex `displacement`
(F, N, 3) and `acoustic_pressure` (F, N), `relative_residual` (F,) and the held components. `summary.json`
has the envelope, field maps, route, regions (with their `medium`), materials, mesh, echoed supports, loads
and acoustic conditions as given (SI), both damping coefficients, and per frequency:

| Summary key | Meaning |
|---|---|
| `frequencies[j].maximum_displacement_amplitude`, `.maximum_displacement_node` | the largest \|u\| over the nodes, and that node |
| `frequencies[j].maximum_acoustic_pressure_amplitude`, `.maximum_acoustic_pressure_node` | the largest \|p\| over the nodes, and that node |
| `frequencies[j].relative_residual`, `maximum_relative_residual` | the engine's coupled residual |

Export to other formats refuses this layout as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_mechanics_vibroacoustic3d.py` holds the checks registered before implementation
(2026-12-15). The type adds no physics; the engine's physics is checked by its own tests
([3D vibro-acoustics](../galerkin/vibroacoustics3d.md)). Measured on Linux, 2026-12-15:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| A1 | The example through `simcase.run` against the engine called directly with arguments the test builds from the mesh; also `solve_vibroacoustic3d` on the `mesh3d_from_arrays` read-back | SHA-256 of frequencies, displacements, pressures and residuals identical | identical |
| A2 | the loads × 2; the body in m and in mm | within 1e-12; within 1e-10 | 0 and 0 (bit-identical on this mesh) |
| A3 | the damping keys left out against given as 0 | bit-identical | identical |
| A4 | keys refused by name, a material of both or neither medium, a missing property, no fluid region, a condition on a boundary without faces of its medium, frequencies (0, repeated, 101), no drive, impedance 0, two acoustic conditions on one boundary, the size bound | code and path, before any solve, the path written once | all |
| A5 | the engine's singular-system refusal (a stand-in engine, as `mechanics.harmonic3d`'s H5) | `E-DOMAIN` at `physics.<name>.frequency` with the engine's sentence | passes |
| A6 | the saved files; `check_vibroacoustic3d` on the read-back; each helper refusing the other types | exact | all |

One A4 expectation written before the run named the velocity key of a boundary given a velocity and an
impedance; the check reports the later key in the order prescribed pressure, velocity, impedance
(`specific_acoustic_impedance`), and the test asserts that path (the registration fixed only that it is
refused with a code and path).

At `element_order: 2` (registered 2026-12-23 before the code; `tests/simcase/test_element_order_2_dynamics3d.py`):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| O1, O2 | as for [`mechanics.harmonic3d`](mechanics_harmonic3d.md#validation) | SHA-256 identical | identical |
| V1 | with a fluid of 1e-6 kg/m³ the plate's largest \|u\| against `mechanics.harmonic3d` | 1e-4 | 3.2e-8 |
| V2, E1 | the example against half its element size (126,750 unknowns, run once outside the bound, 10.2 GiB): max \|u\| and max \|p\| at 200 and 800 Hz; first frequency of the dry plate | 5 % | +0.8, +0.5 % and −0.1, −0.1 %; 3.0 % too stiff |

## Limitations

- **Linear tetrahedra are stiff in bending**, so at `element_order: 1` a thin plate comes out far too stiff. On the
  example's 10 mm mesh the plate without the water has its first frequency at 6,375 Hz on linear tetrahedra (12 times
  too stiff), 1,820 Hz on ten-node tetrahedra and 1,793 Hz at 5 mm (thin-plate theory 1,784 Hz); its largest
  displacement at 200 Hz is 5.09e-8 m on linear against 7.14e-8 m on ten-node tetrahedra.
- In-phase drives only: each value is a real amplitude, and a specific acoustic impedance is real and
  positive.
- No coupled modes, no perfectly matched layer, no stress output (the engine's displacement and pressure
  only). Supports hold their components at zero.
- Headless: Studio does not open this type, and the export to other formats refuses its layout (it is not
  in `SUPPORTED_LAYOUTS`); read `fields.npz`.
