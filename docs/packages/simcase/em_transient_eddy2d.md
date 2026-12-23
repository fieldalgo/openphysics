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
| `physics.<n>.core_loss` | optional: the loss law of each core region and the `period`; see [Core loss](#core-loss) |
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

## Core loss

The optional `core_loss` block gives the magnetic loss of core regions over the **last** `period` of the run, for any periodic
waveform (iGSE). Laws and coefficients are those of [`em.eddy_current2d`](em_eddy_current2d.md#core-loss); this type also needs the period:

```json
"core_loss": {"regions": {"core": {"law": "steinmetz", ...}}, "period": "20 ms"}
```

- The period is a whole number of time steps, at least 2, and holds a whole number of cycles of every sine drive; anything else is refused.
- Every table drive must repeat after the period. One that differs from itself a period earlier by more than 1e-3 of its range is refused:
  the period is wrong, or the drive still changes. With one period in the run this cannot be checked, and the warning says so.
- Every sine drive needs at least 20 steps per cycle; fewer are refused. At 20 the loss of a settled sine was within 0.6 % of
  `em.eddy_current2d`, at 100 within 0.03 %.
- Put the corners of a table drive on time steps. `W-WAVEFORM-SAMPLING` warns, before the solve, when the drive's own loss read at the steps is more than 1e-2 off
  that of the table, and gives the ratio. For the Steinmetz law of the tests (exponents 1.4 and 2):

  | Drive | Steps per period: ratio |
  |---|---|
  | triangle, corners at 1/4 and 3/4 | 6: 0.52, 20: 1.00, 22: 0.86, 30: 0.90 |
  | square, edges of 2 % of the period | 20: 0.53, 40: 0.69, 100: 1.00 |
  | sine with a 50th harmonic of 10 % | 25 to 100: 0.25, 400: 0.98 |

  In all of these the loss comes out too low. The ratio is that of a core whose B follows the current.
- The loss is that of a settled periodic field. `summary.json` gives the window used (`start`, `end`, `steps`), the largest difference
  between its two ends and from the period before (both as a part of the range of B), and the change of the loss from the period before.
- Ends that differ by more than 1e-2 are refused, and so is a constant flux density, which has no core loss. `W-PERIODIC-STATE` warns about a
  difference of the ends above 1e-3, a flux density more than 5e-3 away from the period before (the drives repeat, but the field has not settled), a loss that
  changed by more than 1e-2, and a run without a whole period before the window. Start-up currents can decay slowly: run more periods and compare.
- `W-LAMINATION-THICK` ([sheets against the skin depth](em_eddy_current2d.md#core-loss)) comes after the solve here: the flux density of the last period
  is split into harmonics, and each is weighed with its own skin depth. It is raised when the classical part is too large by more than that of a sine at one skin
  depth, 0.16 %.
- The total is `core_loss_per_depth` (W/m) on a planar component, with `core_loss` (W) when it has a depth, and `core_loss` (W, full
  revolution) on an axisymmetric one.

E4, the ratio in `W-WAVEFORM-SAMPLING` against the ratio of the solved losses (200 steps per period as the reference) to 2e-2: registered, not met. With copper bars
the square gave 0.525 against 0.556 at 20 steps and 0.693 against 0.720 at 40; the triangle stayed within 9e-3. Eddy currents in the bars round the edges of B.
With bars of 1e5 S/m all four agree within 1e-3.

A document without the block gives the same bytes as before.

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

## Limitations

- Linear materials only (no B-H curve), P1 triangles, from rest; the time step is uniform.
- Studio runs a document with a `core_loss` block but does not show the core loss.
- Studio edits values, not shapes; it keeps field maps at its kept instants (every instant in the series).
