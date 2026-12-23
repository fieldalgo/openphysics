# 2D rotating machines (`em.rotating_machine2d`, `em.rotating_machine_static2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_rotating_machine2d.md)

[Documentation home](../../README.md)

The two types solve a planar machine with a turning rotor through
[`galerkin.rotating_machine`](../galerkin/rotating_machine.md), on P1 triangles over an axial length:

- `em.rotating_machine2d` turns the rotor in time and returns the torque, the flux linkage, current and voltages
  of each winding, the loss and the energy at every instant;
- `em.rotating_machine_static2d` sweeps rotor angles magnetostatically and returns the cogging torque when no
  current flows.

The geometry is a `machine` block, not a version 1 component: a rotor disk and a stator annulus of concentric
layers, each layer optionally split by angle into named sectors (slots, coil sides, magnet poles). They meet on a
sliding circle with the same number of nodes on each side. Studio's
[Transient magnetics](workspace.md#transient-magnetics-2d) page opens, edits values of and runs both types.

```python
from simcase import Document, run

machine = run(Document.load("examples/simcase/machine_slotless_4pole.json"))
machine.torque                     # (K + 1,) N m, counter-clockwise positive (Arkkio's band formula)
machine.arrays()["induced_voltage"]  # (K + 1, windings) V, the back-EMF dλ/dt
cogging = run(Document.load("examples/simcase/machine_cogging_12s8p.json"))
cogging.torque                     # (9,) N m over one 15° cogging period
```

[`machine_slotless_4pole.json`](../../../examples/simcase/machine_slotless_4pole.json) is a slotless 4-pole machine
(rotor iron, a radial sinusoidal magnet, a 4-side winding band and a yoke; N = 96) turning at 9000 deg/s,
one pitch per step, over one electrical period. Its back-EMF peaks at 3.22 V.
[`machine_cogging_12s8p.json`](../../../examples/simcase/machine_cogging_12s8p.json) has 12 slots and 8 surface
poles (N = 192), swept over one cogging period; its peak cogging torque is 0.730 N m.

## The machine block

```json
"geometry": {"machine": {
  "version": 1, "length_unit": "mm", "angular_divisions": 96, "axial_length": "50 mm",
  "rotor":  {"layers": [{"name": "rotor_iron", "outer_radius": 20, "radial_divisions": 8, "material": "iron"},
                        {"name": "magnet", "outer_radius": 24, "radial_divisions": 4, "material": "ndfeb"},
                        {"name": "rotor_gap", "outer_radius": 25, "radial_divisions": 2, "material": "air"}]},
  "stator": {"inner_radius": 25, "layers": [
     {"name": "stator_gap", "outer_radius": 26, "radial_divisions": 2, "material": "air"},
     {"name": "band", "outer_radius": 30, "radial_divisions": 4, "material": "air",
      "sectors": [{"name": "side", "centre": "0 deg", "width": "30 deg", "material": "coil",
                   "repeat": {"count": 4, "step": "90 deg"}}]},
     {"name": "yoke", "outer_radius": 40, "radial_divisions": 5, "material": "iron"}]}
}}
```

- **Radii.** The rotor's last outer radius is the sliding circle and equals the stator's `inner_radius`. Radii
  increase strictly. Radii are bare numbers in `length_unit`.
- **Divisions.** `angular_divisions` N (at least 12) is the number of nodes around every ring. `radial_divisions`
  is per layer.
- **Air at the circle.** The layer at the sliding circle is air on each side: no sectors, μr = 1, σ = 0 (the
  engine's rule).
- **Sectors.** A sector takes the elements whose centroid angle lies within `centre ± width/2`. The other elements
  take `remainder` (default: the layer name).
- **Repeats.** `repeat: {count, step, alternate}` makes copies `<name>0`, `<name>1`, …; with `alternate`, a
  magnet's copies alternate their sign.
- **Region names.** They are unique across rotor and stator.
- **Meshes.** Galerkin's `disk_mesh` (rotor) and `layered_annulus_mesh` (stator) with the same N, regions renamed
  per element. `simcase.machine_meshes(doc)` returns them, and `simcase.solve_rotating_machine2d(doc, meshes)`
  solves on them. The divisions of `geometry.machine` set the meshes; a key in `mesh` is refused (`E-KEY-UNKNOWN`).
- **Rotor disk only.** A rotor with a bore is not taken.

## Physics keys

| Key | Meaning |
|---|---|
| `windings` | `{name: {"sides": {region: {"turn_count": N, "direction": "+z" \| "-z"}}, "current" \| "electric_potential", "resistance"}}`; each winding lies on one side; a voltage-driven winding needs `resistance` > 0; a drive is a constant or a sine or table waveform (as in [`em.transient_eddy2d`](em_transient_eddy2d.md)) |
| `permanent_magnets` | `{region or repeated sector: {"remanent_flux_density", "pattern": "radial" \| "parallel" \| "radial_sinusoid", "sign", "direction", "pole_pairs"}}`; the recoil permeability is the region's `relative_permeability` (required) |
| `conductors` | `{region: {"electric_field": E}}`, the longitudinal field of a solid conductor (a conducting region; default 0, shorted ends) |
| `rotor_speed` | transient, required: rad/s, deg/s or rpm; the angle at each study time is `initial_rotor_angle + ω (t − t0)`, each a whole pitch 360/N (to 1e-8 pitch), else refused with the nearest allowed speed |
| `initial_rotor_angle`, `initial_state`, `time_integration` | transient: default 0, `"rest"` (or `"magnetostatic"`), `"bdf2"` (or `"backward_euler"`) |
| `rotor_angles` | static, required: a tagged array of angles, each a whole pitch; at most 2001 |
| `torque_band` | required: `[r_in, r_out]`, two node rings of the air gap (Arkkio's band) |
| `prescribed_magnetic_vector_potential` | required: `{"outer": Wb/m}`, the stator's outside |

Materials give `relative_permeability` (real, > 0; default 1) and `electrical_conductivity` (default 0). A
winding's material does not conduct. The study is the shared transient study with a tagged time array (uniform),
or `{"type": "single"}` for the sweep.

## Results

The rotor and the stator are one node and triangle set, the rotor first, in its own frame (the summary's `mesh`
gives `rotor_nodes` and `rotor_triangles`). `fields.npz` holds:

- the mesh, `rotor_angle` and (transient) `time`;
- `magnetic_vector_potential` per node and `magnetic_flux_density` per triangle at each instant or angle;
- `torque`, `flux_linkage` (per winding), `magnetic_energy`;
- transient: `current`, `electric_potential`, `induced_voltage` (per winding) and `joule_power`;
- static: `magnetic_coenergy`.

The summary gives per winding the values at the end and their largest magnitudes, the torque at the end and its
largest magnitude, and a note on the torque. **Torque accuracy:** the torque is Arkkio's band formula as the engine
computes it. It carries the engine's mesh-orientation offset, which falls with refinement (see the
[engine's validation](../galerkin/rotating_machine.md#validation)). Flux linkages, voltages and fields carry no
such offset.

## Validation

`tests/simcase/test_em_rotating_machine2d.py` holds the checks registered before implementation (2026-12-21;
amendments A1 and A2 changed key forms only). (m1) is the engine's SL machine as a document at N = 192, turning at
50π rad/s, one pitch per step, one electrical period, open circuit, from the magnetostatic state. (m2) is (m1)
without the magnet, still, its winding driven by 1 V through 0.1 Ω. (m3) is the cogging example. (m4) is (m1) at
N = 96, static, with 10 A over 24 angles. Measured on Linux, 2026-12-21:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| M1 | `simcase.run`, `solve_rotating_machine2d` on the run's meshes, and the engine called with meshes and remanence the test builds itself from the same numbers, (m1)–(m4); the CLI's saved arrays | SHA-256 of every array identical | identical, all four; CLI identical |
| M2 | (m1)'s A at t0 against the SL closed form | max nodal error / max A ≤ 2e-3 | 5.61e-4 |
| M3 | (m1)'s λ and back-EMF against the closed form (EMF from index 2) | ≤ 2e-3; ≤ 5e-3 | 3.65e-4; 1.06e-3 (peak 3.206 V) |
| M4 | (m2)'s current against (V/R)(1 − e^(−t/τ)), L from the static sweep at 1 A | ≤ 1e-4 of V/R at 1, 2, 5 τ | 3.84e-6, 2.82e-7, 1.55e-7 (L = 2.13107e-5 H) |
| M5 | (m3)'s torque at 0° and 15° | ≤ 1e-8 of the peak | 1.3e-13 |
| M6 | the angles the engine receives; an off-grid speed or angle | bit for bit; `E-DOMAIN` with the nearest allowed value | equal; refused |
| M7 | the three magnet patterns and the alternating copies | bit for bit | equal |
| M8 | refusals: unequal sliding radii, a non-air layer at the circle, radii not increasing, N < 12, overlapping sectors, a duplicate region name, a winding on both sides, a voltage winding without R, a magnet without recoil permeability, a static document with `rotor_speed`, `geometry.components` on a machine type, no torque band; a band off the gap rings (the engine's words) | code and path | all 13 |
| M9 | (m1) at N = 96 twice in one process and once in a fresh process | bit-identical | identical |

## Limitations

- Linear materials only; whole-pitch angles only (no interpolation between pitches); a rotor disk; P1 triangles.
- The torque carries the engine's mesh-orientation offset (above); no torque value is checked against a closed
  form here.
- A solid conductor's eddy-current density is not a result array (the engine returns its loss).
