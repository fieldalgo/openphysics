# 2D transient eddy currents (`em.transient_eddy2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_transient_eddy2d.md)

[Documentation home](../../README.md)

`em.transient_eddy2d` solves linear eddy currents in the time domain, from rest, on the material regions of one
version 1 component: `2d` (the planar potential A_z per metre of depth) or `axisymmetric` (the hoop potential
A_phi on (r, z), over the full revolution). It calls
[`galerkin.transient_eddy_current`](../galerkin/transient_eddy_current.md) (`solve_transient_eddy_current`,
`solve_transient_axisymmetric_eddy_current`) on P1 triangles over the study's uniform times, with BDF2 (the
default) or backward Euler. The mesh is the region mesh of the heat documents. Studio's
[Transient magnetics](workspace.md#transient-magnetics-2d) page opens, edits values of and runs it.

```python
from simcase import Document, run

bars = run(Document.load("examples/simcase/transient_eddy_busbar_pair.json"))
bars.time                         # (K + 1,) s; index 0 is the rest state
bars.current                      # (K + 1, conductors) A
bars.joule_power                  # (K + 1,) W/m on a planar component
coil = run(Document.load("examples/simcase/transient_eddy_coil_over_plate.json"))
coil.drive                        # (K + 1, coils) V, the terminal voltage of each coil
```

[`transient_eddy_busbar_pair.json`](../../../examples/simcase/transient_eddy_busbar_pair.json) is two 4 × 4 mm
copper bars in a 40 mm flux-wall box carrying ±1 A at 2 kHz (sines with phases ±90°), two periods at 100 steps.
[`transient_eddy_coil_over_plate.json`](../../../examples/simcase/transient_eddy_coil_over_plate.json) is a 20-turn
coil over a copper plate (axisymmetric), 1 A at 1 kHz.

In 3D: [3D transient eddy currents (`em.transient_eddy3d`)](em_transient_eddy3d.md).

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.conductors` | planar only: `{name: {"region": r, "current": I}}` or `"electric_field": E` (V/m), a solid conductor driven by its net current or its longitudinal field |
| `physics.<n>.coils` | axisymmetric only: `{name: {"region": r, "turn_count": N, "current": I}}` or `"electric_potential": V` with `"resistance": R` (required then), a stranded coil |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{boundary: Wb/m}`, flux walls; required on a planar component (the return path), optional on an axisymmetric one (A_phi = 0 on the axis) |
| `physics.<n>.time_integration` | `"bdf2"` (default) or `"backward_euler"` |
| `physics.<n>.accept` | `{"W-CURRENT-STEP": "reason"}`: acknowledges that warning, which `simcase run --strict` then passes |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, uniformly spaced, at most 20,001 instants |

A drive is a constant (acting from the first step), `{"waveform": "sine", "amplitude", "frequency", "phase"}`
(amplitude · sin(2πft + phase), the phase in deg or rad) or `{"waveform": "table", "time": [...], "values": [...]}`
(piecewise linear, held at its first value before its first time and at its last value after its last time). A
conductor or coil without a drive carries 0 A. Materials give `electrical_conductivity` (default 0 S/m) and a real
`relative_permeability` (default 1); a coil's material has no conductivity. `frequency`, `magnetic_material`,
`element_order` and `initial_magnetic_vector_potential` are refused by name; the engine's own refusals (a time grid
that is not uniform) come after meshing as `E-CONTRACT` at the physics entry, in its words.

## Results

`fields.npz` holds the mesh, `time`, `magnetic_vector_potential` (K + 1, N), `magnetic_flux_density` and
`current_density` per triangle and instant, `current` and `electric_field` (planar) or `electric_potential`
(axisymmetric) per conductor or coil and instant, and the Joule power and magnetic energy per instant (per metre of
depth on a planar component). `summary.json` gives per conductor or coil the current and the drive at the last
instant and their largest magnitudes, the loss and energy at the last instant and the largest loss.

**`W-CURRENT-STEP`.** Every run starts from rest. A current that is not 0 at the first study time (a constant, a sine with a phase, a table
that starts elsewhere) is switched on within the first time step, and the electric field or potential of that step is about L i/dt. **The largest
field, potential and Joule power of the summary then depend on the time step:** in the two examples, which start at the peak of a sine to reach the
steady state soon, half the time step gives 1.9 and 2.0 times the largest field and potential. Start the drive at 0, or read the
values of the last period. The warning stands at the drive's `current` path. A start below a tenth of the drive's largest later change per step is
left alone.
A table that jumps later, or a pulse, does the same at that step, and warns too: when half the time step would see a current that changes 1.1 times
as fast, or when a 64th of a step already changes a tenth of the largest change per step. **A table that only bends is not named:** its largest values
can still be up to 16 % off on 20 to 400 steps per period, so repeat such a run with half the step ([how the rules were judged](#validation)).

## Validation

`tests/simcase/test_em_transient_eddy2d.py` holds the checks registered before implementation (2026-12-21).
(e1) is the bar example over ten periods at 200 steps per period; (e2) the coil example likewise; (e3) the coil of
(e2) in air, a 1 V step through 0.1 Ω; (e4) (e1) with a constant ±1 A held to 20 ms. Measured on Linux, 2026-12-21:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| E1 | `simcase.run` against the galerkin solve on the same mesh with the drives as the test's callables, (e1)–(e4) | SHA-256 of every array identical | identical, all four |
| E2 | (e2)'s last period, first Fourier coefficient, against `em.eddy_current_axisymmetric` at 1 kHz | coil voltage amplitude against \|Z\| · 1 A and mean loss against ½ Re Z · (1 A)², each ≤ 2e-3 | 3.14e-4; 1.70e-4 (\|Z\| 0.0566368 Ω, Re Z 0.0049933 Ω) |
| E3 | (e4) at 20 ms against `em.magnetostatics2d` with the same currents on the same mesh | rel ≤ 1e-6 in A | 6.27e-15 |
| E4 | (e3) against (V/R)(1 − e^(−Rt/L)), L = 2W/I² from `em.magnetostatics2d`, at 1, 2, 5 τ_L with τ_L/200 steps | ≤ 1e-4 of V/R | 3.84e-6, 2.82e-7, 1.55e-7 (L = 1.18397e-5 H) |
| E5 | sine and table drives against the test's own formula at every instant; a table holds its last value | bit for bit | equal |
| E6 | refusals: non-uniform times, no flux walls (planar), both drives, a voltage coil without resistance, a conducting coil material, an unknown waveform, a single study, coils on a planar component | code and path | all eight |

The registration also named a second form of the study times, `{"start", "stop", "steps"}`: registered, not met.
It is not implemented, because the shared study schema of every transient kind takes a tagged time array only; a
document lists its times (the examples write them out).

`W-CURRENT-STEP` was registered with two gates before the samples were run (2026-12-24). Truth: a document is wrong when half the time step changes
its largest field, potential or Joule power by more than 5 %, and right when both change by less than 1 %.

- First rule, a warning when the start is at least the largest later change per step, on 80 random documents: registered, not met. It was silent on 7 of the 79 wrong ones.
- Changed rule, a tenth of that change, on 80 new documents: none of the 45 wrong ones is silent, but the gate that at most 5 % of the right documents warn is
  registered, not met: 4 of 32 warn. Their starts are 0.12, 0.13, 0.14 and 1.25 of the largest change. A warning at any start other than 0 would have warned for 14 of the 32.
- A reviewer's own 80 documents of sines and tables gave more of both: 6 of 23 right ones warn, five of them tables, and 5 of 45 wrong ones are
  silent, at most 8.9 % off with 16 to 46 steps.
- The rule for a later jump, on 80 new tables that start at 0: registered, not met on both gates. All 32 jumps and pulses warn, up to 100 % off. Of the 63
  wrong documents 15 are silent, 14 of them ramps and bent tables, 5 to 16 % off; 2 of the 10 right ones warn. Without this rule all 63 were silent.

## Limitations

- On an axisymmetric component `W-AXISYMMETRIC-FLUX` says that the mesh loses flux beside a large permeability: voltages and energy are too low, roughly by the share it
  names ([why, and how large](../galerkin/magnetostatics.md#flux-beside-a-large-permeability)).
- Linear materials only (no B-H curve), P1 triangles, from rest; the time step is uniform.
- Studio edits values, not shapes; it keeps field maps at its kept instants (every instant in the series).
