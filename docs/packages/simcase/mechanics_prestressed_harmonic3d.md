# Harmonic response of a 3D component under static load (`mechanics.prestressed_harmonic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_prestressed_harmonic3d.md)

[Documentation home](../../README.md)

`mechanics.prestressed_harmonic3d` finds how a supported `3d` component answers loads that vary in time at given
frequencies while static loads hold it under stress: a bolted bracket on a running engine, a tensioned bar shaken
sideways, a warm plate between rigid walls under a sound pressure. Its resonances stand at the frequencies of
[`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md), not at those of the unloaded part.
[`galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d`](../galerkin/prestressed_harmonic3d.md) holds the
method and its limits. Studio does not run this type; use Python or the command line.

The example [`prestressed_harmonic_tension_bar.json`](../../../examples/simcase/prestressed_harmonic_tension_bar.json)
is the bar of the modes page, 10 × 10 × 200 mm of steel pulled at 100 MPa and then held at both ends, shaken sideways:

```json
{
  "openphysics": "0.3",
  "name": "Steel bar, pulled, held at both ends and shaken sideways",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 200},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "bar", "thickness": 200, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"bar": {
    "type": "mechanics.prestressed_harmonic3d",
    "supports": {"z0": "fixed", "z1": "fixed"},
    "prestress_supports": {"z0": "fixed"},
    "static_load": {"traction": {"z1": ["0 Pa", "0 Pa", "100 MPa"]}},
    "harmonic_load": {"body_force_density": ["1000 kN/m^3", "0 N/m^3", "0 N/m^3"]},
    "frequency": {"unit": "Hz", "values": [0, 600, 1200, 1250, 1400, 1500]},
    "mass_proportional_damping_coefficient": "80 1/s",
    "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

```sh
python -m simcase run examples/simcase/prestressed_harmonic_tension_bar.json -o bar
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/prestressed_harmonic_tension_bar.json"))
result.maximum_displacement_amplitude   # (6,) m: 2.40e-6, 3.03e-6, 1.37e-5, 2.27e-5, 2.01e-5, 8.52e-6
result.displacement                     # (6, N, 3), complex, m: the vibration alone
result.static_displacement              # (N, 3), m: the static solution under the 100 MPa
```

The pull moves the first resonance from 1284.5 Hz to 1322.5 Hz. Without it the same load gives 4.79e-5 m at 1250 Hz and
1.37e-5 m at 1400 Hz. These two frequencies stand 5 % from the resonance: at 1300 Hz, 1.7 % from it, the amplitude is 6.93e-5 m on this mesh and
7.65e-5 m on 2.5 mm elements, because a shift of the resonance by 0.2 % already changes it by a tenth.

## Two sets of loads

| Key | What it does | Takes |
|---|---|---|
| `physics.<name>.static_load` | stays constant and gives the stress | `traction`, `gauge_pressure`, `body_force_density`, and the [thermal prestress](mechanics_buckling3d.md#thermal-prestress) keys `stress_free_temperature` with `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` |
| `physics.<name>.harmonic_load` | shakes the body: the amplitudes of loads that vary as exp(−iωt), all in phase | `traction`, `gauge_pressure`, `body_force_density` |

Each is required and holds at least one load. A load key on the entry itself is refused with both places named, so a load
cannot be taken for the wrong kind. Without a static load use [`mechanics.harmonic3d`](mechanics_harmonic3d.md).
The static loads are checked against the static supports and the harmonic ones against those of the vibration. The two sets
may act on different selections that overlap.

## Other keys

| Key | Meaning |
|---|---|
| `materials.<m>` | as in [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md#keys) |
| `physics.<name>.supports`, `.prescribed_displacement` | as there: whole faces and single components that hold the vibrating body |
| `physics.<name>.prestress_supports`, `.prestress_displacement` | as there: what holds the static solve instead |
| `physics.<name>.element_order` | required: `1` or `2`, without a default. Linear tetrahedra lock in bending: use `2` for slender or thin parts |
| `physics.<name>.frequency` | required: 1 to 100 different values, 0 or more |
| `physics.<name>.mass_proportional_damping_coefficient` | α ≥ 0 (1/s); absent means none |
| `physics.<name>.stiffness_proportional_damping_coefficient` | β ≥ 0 (s); absent means none |
| `physics.<name>.accept` | `{"W-PRESTRESS-UNSTABLE": "reason"}` or `W-PRESTRESS-SUPPORT-RELEASED`: acknowledges a warning; `W-P1-LOCKING` and `W-P2-THIN-PLATE`, of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending), likewise |
| `mesh.element_size` | required |

**Damping.** α and β are the Rayleigh coefficients. A damping ratio ζ at the frequency f from α alone is α = 4πfζ: 0.5 % at
1322.5 Hz is 83 1/s. **β multiplies the elastic stiffness and not the stiffness that the static stress gives**, because a
loss inside the material comes from its strain. The summary says so in `damping_note`. A program that applies β to the whole
tangent stiffness gives another damping for the same β. `modal_damping_ratio` is refused: this type solves without modes.

**The two warnings of the prestress** are those of [the modes](mechanics_prestressed_modes3d.md#keys), with the same meaning.
`W-PRESTRESS-UNSTABLE`: the static loads buckle the body on the static supports alone, and the response belongs to no real
state. `W-PRESTRESS-SUPPORT-RELEASED`: the static solve holds something that the vibration does not. With `--strict` an
unacknowledged one gives exit code 3.

**A slender or thin body on linear tetrahedra** is too stiff, and its resonances move. With `element_order` 1 the example
above answers 3.06e-6 m at 1250 Hz instead of 2.27e-5 m. The run gives `W-P1-LOCKING` before the solve, and at
`element_order: 2` `W-P2-THIN-PLATE` for elements too long for a thin plate.

Refused after the solve (`E-DOMAIN`): static loads at or above the buckling load, at `physics.<name>.static_load`, and an
undamped frequency at which the system is numerically singular, at `physics.<name>.frequency`. Close to a resonance with
little damping the response is large but finite; nothing refuses it.

## Results

The result format is `mechanics.prestressed_harmonic3d-result-v1`, layout `prestressed-harmonic3d-p1-node-tet-regions-v1`
(`…-p2-node-tet-regions-v1` at `element_order: 2`), time convention exp(−iωt). `fields.npz` holds the mesh, `frequency` (F,)
and the complex `displacement` (F, N, 3), `stress` (F, T, 9; xx, xy, xz, yx, …, zz) and `reaction_force` (F, N, 3), which
includes inertia and damping. It also has `relative_residual` (F,), the components held in the vibration and in the static solve, and
`temperature` with a thermal prestress. At `element_order: 2` the nodal arrays are on the ten-node mesh and a stress is the
volume mean of its element.

**`displacement`, `stress` and `reaction_force` are the vibration alone.** The static solution is saved apart, as
`static_displacement` (N, 3) and `static_stress` (T, 3, 3), and is not added. At an instant the total is
u(t) = u_static + Re[u exp(−iωt)].

`summary.json` has the envelope of the 3D mechanics types, both sets of supports, `static_load` and `harmonic_load` as given
(SI), the damping coefficients, and per frequency the largest displacement amplitude with its node and place, the reaction
of each support and the residual. `static_state` gives the largest static displacement and von Mises stress, and
`unstable_static_modes` the count behind the first warning.

A run and the direct engine call on the same mesh give identical arrays.
`simcase.solve_prestressed_harmonic3d(doc, mesh)` solves on an existing mesh or its read-back, and
`simcase.check_prestressed_harmonic3d` refuses what `run` refuses before the solves. Export to other formats refuses this
layout; read `fields.npz`.

## Validation

Fixed before implementation (2026-12-23), in `tests/simcase/test_mechanics_prestressed_harmonic3d.py` and
`tests/simcase/test_crosscheck_skfem_prestressed_harmonic3d_documents.py`. Measured on Linux, Python 3.12, one OpenBLAS
thread. All but PH5 are met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| PH1 | The example, and two materials with heat and every load, at both element orders, against engine calls with SI inputs written in the test | every array identical | identical |
| PH2 | A bar of L/b = 20, ν = 0, held at both ends under an axial load of 2, −0.5 and −0.9 times the buckling force, shaken by an even body force with mass damping, ten-node tetrahedra of b/2, at 0, 0.5, 0.9, 1.1 and 2 times the first frequency: the middle against a clamped Timoshenko beam | amplitude ≤ 2 %, phase ≤ 2° | ≤ 1.2 %, ≤ 0.25° |
| PH3 | The same at b, b/2, b/4, amplitude | falling, finest ≤ 2 % | at most 17 %, 1.2 %, 0.12 % |
| PH4 | A zero static load, `element_order: 1`, against `mechanics.harmonic3d` | ≤ 1e-10 | 3.3e-14 |
| PH5 | 0 Hz at 0.9 of the buckling load, a 200 mm cantilever, against the static deflection of K + K_σ solved in extended precision | ≤ 1e-9 | **not met**: 5.4e-10, 7.8e-10, 1.2e-9 and 1.7e-9 with four BLAS kernels |
| PH6 | Work of the harmonic load over a cycle against the energy that both dampings take, both element orders | ≤ 1e-9 | 1.8e-13 |
| PH7 | The document of PH1 with every load and both dampings against scikit-fem 12.0.2 on the saved mesh, 0, 2 and 9 kHz, both element orders: displacement and reactions | ≤ 1e-8 | 1.1e-12 |
| PH8 | No damping, at the frequency of a `mechanics.prestressed_modes3d` document | refused, or at least 100 times the response 0.1 % beside it | refused |
| PH9 | The example in mm and GPa, or m and MPa | ≤ 1e-9 | identical |
| PH10 | Static loads of 0.99 and 1.01 times the buckling load of the static supports; a released support | silent and reported; reported | as required |
| PH11 | Existing modes, harmonic, spectrum, random vibration and rotating documents before and after the change, compared once by hand; no test repeats it | every array identical | identical |
| PH12 | Damping ratio 0.5 %, a sweep of ±3 % in steps of 0.1 % around the first frequency of the modes document, at 2, 0 and −0.5 times the buckling force | one peak within 0.1 %, and none at the unloaded frequency | on the frequency |

PH4 to PH6 check consistency, not accuracy.

**PH5.** So slender a bar so close to buckling is at the limit of double precision: plain solves written in the test are off
by 2e-10 to 7e-9 in the same comparison, also depending on the kernel. After that result the test was given a 100 mm bar,
where the difference is at most 1.7e-10 with the same four kernels. That case was chosen after the result and does not count
as the registered one. The threshold and the engine were not changed.

Sixteen deliberate mistakes were tried, among them the two sets of loads swapped, the stress stiffness left out or reversed,
β applied to it, the sign of the damping, the static supports ignored, reactions without damping and frequencies in another
order. Fifteen made these tests fail, or those of the engine for a static stress added to the response. The sixteenth, a face
of one selection given the load of its neighbour, passed; the check of overlapping selections was extended and now fails on it.

## Limitations

- Small vibrations about the undeformed shape, with the stress of linear statics: no large static displacements, contact or
  rotation. A pressure keeps its direction and does not follow the deformation.
- Of a bar on [two pinned ends](mechanics_prestressed_modes3d.md#a-bar-on-two-pinned-ends) only half can be solved, and that model
  answers only loads that are symmetric about the middle.
- The harmonic loads are in phase; a load with a phase needs the [engine](../galerkin/prestressed_harmonic3d.md). Shaking
  at the supports is not taken.
- A temperature that varies in time is not taken as a harmonic load.
- Near a resonance the amplitude follows the damping given and the error of the mesh in the frequency: check both.
- The size bounds are those of [the modes](mechanics_prestressed_modes3d.md#limitations), and
  F × (6N + 9T) ≤ 40,000,000 complex values (F frequencies, N nodes, T tetrahedra).
- Constant isotropic materials, bonded at every interface. Verified on Linux.
