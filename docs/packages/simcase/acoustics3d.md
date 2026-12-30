# Acoustic pressure and modes of a 3D fluid (`acoustics.pressure3d`, `acoustics.modes3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/acoustics3d.md)

[Documentation home](../../README.md)

The kind `acoustics3d` solves linear acoustics in one `3d` component of a version 1 geometry block whose
regions are all fluid. It has two types:

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

- `acoustics.pressure3d`: the steady complex pressure amplitude, time dependence exp(−iωt), driven at one or
  more frequencies, through [`galerkin.acoustics3d.solve_acoustic_pressure_3d`](../galerkin/acoustics3d.md),
  called once per frequency;
- `acoustics.modes3d`: the lowest natural frequencies of the cavity and their pressure shapes, through
  `galerkin.acoustics3d.solve_acoustic_modes_3d`.

Both solve on linear (P1) tetrahedra, a document with a [moving frame](acoustics_porous_regions.md#a-moving-frame-in-3d) on ten-node ones, and share the geometry, mesh routes and boundary names of the other 3D
types. A vibrating solid beside the fluid is [`mechanics.vibroacoustic3d`](mechanics_vibroacoustic3d.md).
Studio's
[3D model](studio_3d.md#electromagnetic-and-acoustic-kinds) builds and runs both.

The example [`examples/simcase/acoustic_duct.json`](../../../examples/simcase/acoustic_duct.json) is a
200 × 150 × 1000 mm air duct, its z0 end vibrating at 1 mm/s and its z1 end closed by the impedance ρc =
411.6 Pa s/m, which absorbs a plane wave; its side walls are rigid:

```json
{
  "openphysics": "0.3",
  "name": "Air duct with a vibrating end and an anechoic end, acoustic pressure",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 150, "zmin": 0, "zmax": 1000},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "air", "thickness": 1000, "material": "air"}]}]}}},
  "materials": {"air": {"speed_of_sound": "343 m/s", "mass_density": "1.2 kg/m^3"}},
  "physics": {"response": {"type": "acoustics.pressure3d",
                           "outward_normal_velocity": {"z0": "1 mm/s"},
                           "specific_acoustic_impedance": {"z1": "411.6 Pa s/m"},
                           "frequency": {"unit": "Hz", "values": [200, 343]}}},
  "mesh": {"element_size": "50 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

[`examples/simcase/acoustic_box_modes.json`](../../../examples/simcase/acoustic_box_modes.json) asks the seven
lowest modes of a rigid-walled 500 × 400 × 300 mm air box (`"type": "acoustics.modes3d"`, `"mode_count": 7`).

```python
from simcase import Document, run
duct = run(Document.load("examples/simcase/acoustic_duct.json"))
duct.acoustic_pressure            # (2, N) complex, Pa
duct.maximum_pressure_amplitude   # (2,) Pa, about rho c v = 0.41 Pa for the travelling wave
box = run(Document.load("examples/simcase/acoustic_box_modes.json"))
box.frequency                     # (7,) Hz: about 0, 343, 429, 549, 572, 667, 686 at 50 mm elements
box.acoustic_pressure             # (7, N) real shapes, each scaled to a largest |p| of 1 Pa
```

## Example: a loudspeaker box

- **A closed box.** Take `acoustic_box_modes.json` and put the inside size of your box into `domain` and the layer's
  `thickness`. The first mode, near 0 Hz, is the constant pressure of any closed air volume. The next follow
  f = (c/2) √((l/a)² + (m/b)² + (n/d)²): a 300 × 200 × 400 mm box gives 429.4 and 572.5 Hz at 25 mm elements against
  428.8 and 571.7 Hz.
- **A ported (bass reflex) box.** Give the cabinet and the port as two `box` features of air on a void background, and hold
  the port's outer end at zero pressure with `"prescribed_acoustic_pressure": {"z1": "0 Pa"}`. This shape needs `meshloom`,
  the 3D mesher that `pip install "openphysics[cad]"` adds. The same cabinet with a 50 × 50 × 100 mm port gives 51.0 Hz at 20 mm elements;
  the Helmholtz formula f = (c/2π) √(A / (V L')), with L' the port's length plus 0.85 of its equivalent radius for the
  inner end, gives 50.0 Hz. The zero pressure leaves out the air that moves outside the port, so a real box is tuned lower:
  lengthen the port by about 0.6 to 0.85 of that radius for it.

The walls are rigid and the box has no driver or damping: these are the frequencies, not the loudness.

## Materials and keys

Every meshed region's material gives `mass_density` and `speed_of_sound` (`E-PROPERTY-MISSING` when one is
missing). A material that gives `youngs_modulus` or `poisson_ratio` is a solid and is refused at
`materials.<m>`.

| Key | Types | Meaning |
|---|---|---|
| `physics.<name>.prescribed_acoustic_pressure` | both | `{boundary: pressure}`; the modes type takes 0 Pa only (a pressure-release face) |
| `physics.<name>.outward_normal_velocity` | pressure | `{boundary: v_n}`, positive leaving the fluid |
| `physics.<name>.specific_acoustic_impedance` | pressure | `{boundary: Z > 0}`, Z = p / v_n; Z = ρc absorbs a wave leaving along the normal |
| `physics.<name>.frequency` | pressure | required: one frequency or a tagged array of 1 to 100, each > 0 Hz and given once; or [one-third octave bands](acoustic_bands.md) |
| `physics.<name>.mode_count` | modes | required: 1 to 100, fewer than the free nodes |
| `physics.<name>.accept` | both | `{"W-WAVELENGTH-MESH": "reason"}`: acknowledges the warning of [cells too large for the waves](../galerkin/wave_cells.md); `W-ABSORBING-GUIDE` that of [an end of impedance ρc that reflects](../galerkin/wave_cells.md#the-impedance-ρc-at-the-end-of-a-duct) |
| `mesh.element_size` | both | required |

Every exterior face without a condition is rigid (v_n = 0). Values are real and constant per boundary
name. A boundary takes one condition, and two names that share mesh faces and both carry a condition are
refused. A pressure document needs a drive: a nonzero velocity or prescribed pressure (`E-KEY-MISSING` at
`physics.<name>`). The modes type refuses `frequency`, `outward_normal_velocity` and
`specific_acoustic_impedance` by name, the pressure type refuses `mode_count`; both refuse the solid keys
(`supports`, `traction`, `gauge_pressure`, `body_force_density`, `prescribed_displacement`, `force`,
`gravitational_acceleration`), the material keys on the entry, `plane`, `pml` and `element_order`.

## Porous absorbers

`physics.<name>.porous_regions` fills regions with foam or fibrous material and `physics.<name>.absorption` asks for the sound absorption coefficient at a driven boundary (pressure type only):
[porous absorbers](acoustics_porous_regions.md).

## Perforated plates and screens

`physics.<name>.perforated_plates` puts a perforated or microperforated plate between two regions, in the gas or on an absorber (pressure type only):
[perforated plates](acoustics_perforated_plates.md#three-dimensions). `physics.<name>.acoustic_screens` does the same for a cloth, a wire mesh or a
film: [thin screens](acoustic_screens.md).

## Narrow tubes and slits

`physics.<name>.narrow_ducts` (pressure type only) puts the engine's
[narrow-tube and slit fluid](../galerkin/acoustics3d.md#narrow-tubes-and-slits-viscous-and-thermal-losses) in named
regions: in a vent or gap comparable with the viscous and thermal boundary layers, the walls take energy out of the
sound. Each entry is `{region: {...}}`:

| Key | Meaning |
|---|---|
| `cross_section` | required: `circle` or `slit` |
| `radius` | the circle's radius (a length > 0); a slit refuses it |
| `gap` | the slit's full width (a length > 0); a circle refuses it |
| `ambient_temperature` | required: T0 > 0 |

The region's material gives, besides `mass_density` and `speed_of_sound`, the gas's `dynamic_viscosity`,
`thermal_conductivity` and `specific_heat_capacity` (`E-PROPERTY-MISSING` at `materials.<m>.<key>` when one is
missing). An unknown region is `E-SELECTION-UNKNOWN`, the other cross-section's size key `E-CONTRACT`, a missing size
`E-KEY-MISSING`, a size or temperature that is not positive `E-DOMAIN`. The modes type refuses the key by name, and
`specific_heat_capacity` is read by this type only. In a narrow region the engine uses ρ_eff and K_eff in place of
ρ and ρc²; the summary adds `narrow_ducts`: per region the cross-section, its size, T0 and per frequency ρ_eff and
K_eff (re, im). A document without the key calls the engine as before and saves the same files.

Checks registered before implementation (2026-12-21), in `tests/simcase/test_acoustics3d_narrow_ducts.py`.
(n1) is `examples/simcase/acoustic_narrow_slit_duct.json` (a 10 mm duct, 0.4 × 0.4 mm: 5 mm of a 20 µm slit's air,
then 5 mm of plain air, 1 mm/s at z0, 2 kHz); (n2) is the duct all narrow (a 0.2 mm circle) at 1 and 10 kHz.
Measured on Linux, 2026-12-21:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| N1 | `simcase.run`, `solve_acoustics3d` on the run's mesh, the engine called with `narrow_regions` the test builds | SHA-256 identical | identical (n1, n2) |
| N2 | (n1) against the exact two-segment solution, (n2) against the exact one-segment solution, every node | rel ≤ 5e-3 at 0.1 mm; error at 0.2 mm ≥ 1.5 × error at 0.1 mm | (n1) 8.86e-5 (2.90e-4 at 0.2 mm); (n2) 1.01e-6 and 4.61e-5 (3.52e-6, 1.53e-4) |
| N3 | without the key | no `narrow_regions` argument, no summary key, the existing tests and fixtures unchanged | holds |
| N4 | refusals: region, size key, missing size, size ≤ 0, cross-section, gas property, modes type | code and path before any solve | all seven |
| N5 | the summary's ρ_eff and K_eff against `NarrowDuct.effective_fluid` | bit for bit | equal |

## Run

Before the solve the runner bounds the pressure unknowns (one per node) at 100,000 (`E-MESH-COUNT` at
`mesh.element_size`), the pressure array at F × N ≤ 40,000,000 complex values, and the mode count below the
free nodes (`E-DOMAIN` at `physics.<name>.mode_count`). Each boundary name with a condition becomes the
engine's face tag `acoustic:<name>`; ρ and c are given by region. A pressure run and the engine called
directly on the same mesh give byte-identical arrays. At a natural frequency of a lossless cavity the system
is singular; the engine refuses it and `run` reports it at `physics.<name>.frequency` (`E-DOMAIN`) with the
engine's sentence.

The engine returns each mode at unit modal mass, ∫ p² / (ρc²) dV = 1, with the sign its eigensolver
happens to return (the solver starts from a random vector). The modes type saves each shape scaled to a
largest nodal |p| of 1 Pa and signed so that the first node (lowest index) with |p| ≥ 0.1 Pa is positive,
so two runs save the same shapes. `simcase.solve_acoustics3d(doc, mesh)` solves on an existing mesh or its
`mesh3d_from_arrays` read-back, and `simcase.check_acoustics3d(doc, mesh)` refuses as `run` does before the
solve.

## Results

| Type | Result format | Layout | `fields.npz` |
|---|---|---|---|
| `acoustics.pressure3d` | `acoustics.pressure3d-result-v1` | `acoustics-pressure3d-p1-node-tet-regions-v1` | mesh, `frequency` (F,), complex `acoustic_pressure` (F, N) |
| `acoustics.modes3d` | `acoustics.modes3d-result-v1` | `acoustics-modes3d-p1-node-tet-regions-v1` | mesh, `frequency` (M,), real `acoustic_pressure` (M, N) |

`summary.json` has the envelope, field maps, route, regions, materials, mesh and the echoed conditions (SI).
The pressure type adds the time convention and, per frequency, `maximum_acoustic_pressure_amplitude`,
`maximum_acoustic_pressure_node` and `maximum_acoustic_pressure_position`; the modes type adds
`mode_count`, `mode_shape_scaling` and each mode's `frequency`. Export to other formats refuses both
layouts as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_acoustics3d_documents.py` and, for A7,
[`test_crosscheck_skfem_acoustics3d_documents.py`](../../reference-comparisons.md#acoustic-pressure-and-modes-of-a-3d-fluid) hold the checks registered before implementation (2026-12-16; one
amendment before any measurement replaced the engine's unit-modal-mass shapes by the scaled shapes above,
whose unit is Pa). Air c = 343 m/s, ρ = 1.2 kg/m³. Measured on Linux, 2026-12-16:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| A1 | the duct example through `simcase.run` against the engine called directly with arguments the test builds; also on the `mesh3d_from_arrays` read-back | SHA-256 identical | identical |
| A2 | the box-modes example against the engine called directly | λ = (2πf)² within 1e-10 max λ; mass-weighted cosine ≥ 1 − 1e-10; max \|p\| = 1 and the sign rule | 1.6e-15; 1 − 2.3e-15; holds |
| A3 | plane wave in the duct at 343 Hz against `refsol.acoustics.tube` | at 25 mm max error / (ρcv) ≤ 3e-2; order 50 → 25 mm ≥ 1.6 | 6.70e-3; 1.98 |
| A4 | the duct driven by 1 Pa at z0, rigid at z1, 300 Hz, against p₀ cos k(L − z) / cos kL | at 25 mm ≤ 3e-2; order ≥ 1.6 | 5.59e-3; 1.95 |
| A5 | rigid 0.5 × 0.4 × 0.3 m box, seven modes, against `refsol.acoustics.rigid_box_modes` | f₀ ≤ 1e-4 f₁; six others within 2e-2 at 25 mm, from above; order of the largest error ≥ 1.6 | f₀ = 0; largest 5.1e-3 (667 Hz), all above; 1.98 |
| A6 | the box with z1 pressure-released, five modes, against the quarter-wave formula | within 2e-2 at 25 mm, from above | largest 4.1e-3, all above |
| A7 | scikit-fem assembles P1 stiffness, mass, impedance and load on our 50 mm meshes | duct pressure within 1e-9; box: six frequencies within 1e-9, cosines ≥ 1 − 1e-8 | 1.0e-14; 7.7e-15, 1 − 3.1e-15 |
| A8 | m against mm; velocity × 2 | 1e-10; 1e-12 | pressure 0 (bit-identical), λ 2.6e-15; 0 |
| A9 | refusals: materials, frequencies, mode count, impedance, two conditions, unknown boundary, no drive, nonzero modal pressure, keys refused by name, study, plots, dimension, size bounds | code and path before any solve, the path written once | all |
| A10 | the engine's singular-system refusal (a stand-in engine) | `E-DOMAIN` at `physics.<name>.frequency` with the engine's sentence | passes |
| A11 | the saved files; `check_acoustics3d` on the read-back; each helper refusing another type | exact | all |
| A12 | two runs of the modes example | saved shapes within 1e-8 | 9.9e-14 |

Report only (not gates): at 12.5 mm the A3, A4 and largest A5 errors are 1.73e-3, 1.43e-3 and 1.3e-3
(orders 25 → 12.5 mm 1.96, 1.97, 1.98). Ten engine calls on the example's mesh spread the nonzero λ by
5.4e-15 relative and flipped the sign of 28 of the 70 mode shapes; the saved shapes of ten runs differed
by at most 9.9e-14.

## Limitations

- P1 only: in A3, 20 elements per wavelength left 2.6 % of ρcv after one wavelength of travel, 40 left
  0.67 %; the engine's ten-node tetrahedra are used only with a moving frame.
- Real values only: a specific acoustic impedance is real and positive, drives are in phase.
- No perfectly matched layer (`pml` is refused); close an open domain with `specific_acoustic_impedance`,
  which absorbs only a wave arriving along the normal.
- The modes are of the lossless cavity (rigid or pressure-released faces); a rigid cavity has the constant
  mode at 0 Hz first. Degenerate modes (equal frequencies) come as some basis of their space.
- The export to other formats refuses the layouts of `run`'s results.
