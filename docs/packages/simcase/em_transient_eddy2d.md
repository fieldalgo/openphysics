# 2D transient eddy currents (`em.transient_eddy2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_transient_eddy2d.md)

[Documentation home](../../README.md)

`em.transient_eddy2d` solves linear eddy currents in the time domain, from rest, on the material regions of one
version 1 component: `2d` (the planar potential A_z per metre of depth) or `axisymmetric` (the hoop potential
A_phi on (r, z), over the full revolution). It calls
[`galerkin.transient_eddy_current`](../galerkin/transient_eddy_current.md) (`solve_transient_eddy_current`,
`solve_transient_axisymmetric_eddy_current`) on P1 triangles over the study's uniform times, with BDF2 (the
default) or backward Euler. The mesh is the region mesh of the heat documents. Studio's
[2D magnetics](workspace.md#2d-magnetics) page opens, edits values of and runs it.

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
[`transient_eddy_capacitor_discharge.json`](../../../examples/simcase/transient_eddy_capacitor_discharge.json)
discharges a 10 µF capacitor, charged to 100 V, into that coil through 0.1 Ω: [a circuit](#circuit). The largest loss in the plate, 191 W, needs small
elements in the plate and the coil (0.35 and 0.7 mm, the air 2 mm): with 1 mm everywhere it is 202 W, with 0.17 and 0.4 mm 187 W.

In 3D: [3D transient eddy currents (`em.transient_eddy3d`)](em_transient_eddy3d.md).

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.conductors` | planar only: `{name: {"region": r, "current": I}}` or `"electric_field": E` (V/m), a solid conductor driven by its net current or its longitudinal field |
| `physics.<n>.coils` | axisymmetric only: `{name: {"region": r, "turn_count": N, "current": I}}` or `"electric_potential": V` with `"resistance": R` (required then), a stranded coil |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{boundary: Wb/m}`, flux walls; required on a planar component (the return path), optional on an axisymmetric one (A_phi = 0 on the axis) |
| `physics.<n>.time_integration` | `"bdf2"` (default) or `"backward_euler"` |
| `physics.<n>.core_loss` | optional: the loss law of each core region and the `period`; see [Core loss](#core-loss) |
| `physics.<n>.accept` | `{"W-CURRENT-STEP": "reason"}`: acknowledges that warning, which `simcase run --strict` then passes |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, uniformly spaced, at most 20,001 instants |

A drive is a constant (acting from the first step), `{"waveform": "sine", "amplitude", "frequency", "phase"}`
(amplitude · sin(2πft + phase), the phase in deg or rad) or `{"waveform": "table", "time": {"unit": "ms", "values": [...]}, "values": {"unit": "A", "values": [...]}}`
(piecewise linear, held at its first value before its first time and at its last value after its last time). A
conductor or coil without a drive carries 0 A. Materials give `electrical_conductivity` (default 0 S/m) and a real
`relative_permeability` (default 1); a coil's material has no conductivity. `frequency`, `magnetic_material`,
`element_order` and `initial_magnetic_vector_potential` are refused by name; the engine's own refusals (a time grid
that is not uniform) come after meshing as `E-CONTRACT` at the physics entry, in its words.

**Warnings about the time steps and the mesh.** Without a `circuit`:

- `W-WAVEFORM-SAMPLING` (`study.time`), before the solve: a sine has fewer than 25 steps in a period with `bdf2`; with `backward_euler`, fewer than 63 for a
  current and 107 for a voltage or an electric field. With t = 2π/steps, `bdf2` makes the induced field t²/3 and its loss 2t²/3 too large (4 % at 25). Backward Euler turns
  a coil's voltage by t/2 and takes up to 0.9 t/2 of the loss, 7 % at 40 steps; under a voltage through a resistance the current is off as well, and the loss by up to
  0.8 t, 8 % at 63 steps. `bdf2` needs far fewer steps.
  A voltage that nearly cancels, as that of a wire with a given current beside one driven by an electric field, can be further off: 0.054 and 0.256 were seen in 120 documents.
- `W-WAVEFORM-SAMPLING`, after the solve: a coil switched onto a constant voltage through a resistance has between 25 and 95 % of its final current after the
  first step. With n steps per time constant L/R that part is 1/(1 + n). Below 3 steps the rise is not followed; far below one step the current has settled as it should.
- `W-SKIN-DEPTH` (`mesh.element_size`): a conducting region has less than one element per skin depth at its surface, at the highest sine frequency
  ([the rule](em_eddy_current2d.md)).

`accept` each at its path; `--strict` ends with 3. Table drives, solid conductors driven by a constant electric field and circuits are not judged this way.

**Iron.** `W-SATURATION` names a region with a constant `relative_permeability` of 100 or more that is above 2 T in 1 % or more of its volume at any
study time ([the limit](em_magnetostatics2d.md#iron-past-saturation)), with a `circuit` too. This kind takes no B-H curve;
[`em.transient_eddy3d`](em_transient_eddy3d.md#saturable-iron) does.

## Circuit

With `physics.<n>.circuit` the coils, or the conductors and windings of a planar component, are joined to a circuit of
lumped elements and
[`galerkin.circuit_eddy_current`](../galerkin/circuit_eddy_current.md) solves the field and the circuit together.

```json
"coils": {"coil": {"region": "winding", "turn_count": 20, "nodes": ["b", "0"]}},
"circuit": {"ground": "0", "elements": {
  "bank": {"element": "capacitor", "nodes": ["a", "0"], "capacitance": "10 uF", "electric_potential": "100 V"},
  "wire": {"element": "resistor", "nodes": ["a", "b"], "resistance": "0.1 Ohm"}}}
```

| `element` | Values |
|---|---|
| `resistor` | `resistance`, above 0 |
| `inductor` | `inductance`, above 0; its current starts at 0 |
| `capacitor` | `capacitance`, above 0; optional `electric_potential`, its voltage at the first time (0 V when absent) |
| `voltage_source` | `electric_potential`, a drive as above |
| `current_source` | `current`, a drive as above |
| `diode` | `resistance` (conducting) below `blocking_resistance`; optional `electric_potential`, the forward threshold, one number (0 V when absent) |
| `switch` | `resistance` (closed) below `blocking_resistance` (open); `time`, the instants at which it turns over; optional `closed`, its state before the first one (`false` when absent) |

- `nodes` is [positive, negative]. A voltage is v(positive) − v(negative), and a current is positive when it flows through
  the element from the positive to the negative node. A source that supplies power therefore has a negative absorbed power.
- A positive current in a conductor flows along +z, out of the drawing, and in a winding along the `direction` of each side. In a
  coil it flows along +φ, into the drawing when r points right and z up, as `current_density` does.
- Every coil, conductor and winding gives its own `nodes`, and no `current`, `electric_potential`, `electric_field` or
  `resistance`: put the winding's resistance in the circuit. A node that nothing else uses leaves it open; the same node
  twice shorts it.
- `ground` is the node at 0 V (`"0"` when absent). Every node needs a path to it.
- A planar component gives its `depth`, the length along z that the circuit's currents and voltages are over.
- `windings` are stranded windings of a planar component, and need a circuit:
  `{name: {"sides": {region: {"turn_count": N, "direction": "+z" | "-z"}}, "nodes": [p, n]}}`. Windings may share a region.
- Names of elements, coils, conductors and windings are all different.

**A jump that the step does not resolve.** When a capacitor's voltage, or an inductor's current or a winding's flux linkage, changes by more than half
of its range over the run within one step, `W-CIRCUIT-IMPULSE` names the element. An ideal source stepped onto a capacitor, or through a
resistance so small that RC is shorter than the step, gives a current of about C ΔV/dt: 10 times the current for a step 10 times
shorter. A current source that does not start at 0, in series with a coil or inductor, gives such a first voltage. With BDF2 the next step has a false value of half the size
and opposite sign. These values are also the `largest_*` of the summary, and the energies of the two steps are wrong. Ramp the source, add the
resistance the real circuit has, or shorten the step below the time constant.

**No warning does not mean that the values are free of the step.** A jump of less than half the range is not named: 1 µF charged to 3 V and put
straight on a ±10 V, 1 kHz sine source peaks at 0.237 A with 200 steps in 2 ms and at 2.94 A with 2,000. Of 240 random circuits with 100 steps, the largest
current or voltage of 96 grew at least five times with a step 10 times shorter, and 62 of those gave no warning; none of the 94 that the
step resolved gave one. When a peak matters, solve again with a shorter step and compare.

**Part of a symmetric device.** The run knows only what is modelled. For a planar component that holds 1/m of the device, with the parts connected in
series, give `depth` as m times the real length and leave the turns, resistances and sources of the real device: voltages,
powers and energies are then those of the whole. This does not fit a solid conductor that the plane cuts, whose halves are in
parallel. An axisymmetric coil cut at a plane of constant z has no depth to change: give 1/m of the circuit's
voltages, resistances and inductances and m times its capacitances. The currents are then the real ones, and voltages, powers and energies are 1/m of them.

**Diodes and switches.** A switch with a freewheeling diode:

```json
"q": {"element": "switch", "nodes": ["a", "b"], "resistance": "10 mOhm", "blocking_resistance": "1e4 kOhm",
      "closed": true, "time": {"unit": "ms", "values": [4]}},
"d": {"element": "diode", "nodes": ["0", "b"], "resistance": "10 mOhm", "blocking_resistance": "1e4 kOhm",
      "electric_potential": "0.7 V"}
```

- A diode conducts from its first node to its second. Keep `blocking_resistance` at 1e8 Ω (1e5 kOhm) or less: voltages lose digits above.
- Every instant of a switch is one of `study.time`'s; the new state acts from the next step.
- A switch that opens while the current of a winding or inductor has no other path is refused with
  `E-INTERRUPTED-CURRENT` at the switch, during the solve. Give the current a path: a freewheeling diode, a resistance across the winding or a snubber.
- `W-DIODE-CHATTER` names a diode that changes state in four steps in a row: its state follows the time step, not the circuit.
- The [engine's page](../galerkin/circuit_eddy_current.md#diodes-and-switches) describes the model and what counts as interrupted.

A node without a path to ground, a loop of voltage sources, a cut set of current sources and every wrong key are refused
before meshing.

## Results

`fields.npz` holds the mesh, `time`, `magnetic_vector_potential` (K + 1, N), `magnetic_flux_density` and
`current_density` per triangle and instant, `current` and `electric_field` (planar) or `electric_potential`
(axisymmetric) per conductor or coil and instant, and the Joule power and magnetic energy per instant (per metre of
depth on a planar component). `summary.json` gives per conductor or coil the current and the drive at the last
instant and their largest magnitudes, the loss and energy at the last instant and the largest loss.

With a circuit the layouts are `em-transient-eddy2d-circuit-p1-v1` and `em-transient-eddy-axisymmetric-circuit-p1-v1`.
Powers and energies are then totals over the component's depth (`joule_power` in W, `magnetic_energy` in J), and the
drive of every source is its voltage, `electric_potential`. More arrays, one column per name:

| Array | Columns |
|---|---|
| `element_current`, `element_electric_potential`, `element_electric_power` (absorbed) | every element, then every coil, conductor and winding |
| `node_electric_potential` | every node |
| `flux_linkage` | every coil and winding |
| `stored_energy` | every inductor and capacitor |

`numerical_dissipation` is the energy in J, per step, that the sources supply and that neither a loss nor the stored energies account for: what
the time steps lose. The summary gives its largest value (by size, with its sign; of steps equal to rounding, the first) with its time, its sum, and `largest_total_stored_energy` to compare
them with. The sum can hide a jump, because BDF2's next step takes the energy back; look at the largest value too, and
where a switch opens. An LC circuit at 20 steps a period loses about half of its energy in ten periods.

With diodes or switches there is also `element_conducting` (0 or 1; one column per diode and switch), and each has its
`state_change_count` in the summary.

`field_components` in `summary.json` names the columns. Its `circuit` block gives each element's values at the last
instant and their largest magnitudes. Index 0 is the state before the sources act: only the capacitors have a voltage.

**`W-CURRENT-STEP`.** Every run starts from rest. A current that is not 0 at the first study time (a constant, a sine with a phase, a table
that starts elsewhere) is switched on within the first time step, and the electric field or potential of that step is about L i/dt. **The largest
field, potential and Joule power of the summary then depend on the time step:** in the two examples, which start at the peak of a sine to reach the
steady state soon, half the time step gives 1.9 and 2.0 times the largest field and potential. Start the drive at 0, or read the
values of the last period. The warning stands at the drive's `current` path. A start below a tenth of the drive's largest later change per step is
left alone.
A table that jumps later, or a pulse, does the same at that step, and warns too: when half the time step would see a current that changes 1.1 times
as fast, or when a 64th of a step already changes a tenth of the largest change per step. **A table that only bends is not named:** its largest values
can still be up to 16 % off on 20 to 400 steps per period, so repeat such a run with half the step ([how the rules were judged](#validation)).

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

**With a circuit** (`tests/simcase/test_em_transient_eddy2d_circuit.py`), registered before implementation (2026-12-23) and
measured on Linux under OpenBLAS Haswell and SkylakeX; C2 and C3 use the mesh, steps and thresholds of the engine's
own tests, whose results were known:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| D1 | the document against the engine called with the test's own elements: a coil, two bars, a planar winding | SHA-256 of every array identical | identical, all three |
| D2 | six documents without a circuit, before and after the change: arrays, summary (without its timing) and log; measured once | identical bytes | identical |
| C1 | the RL step of E4 through a source and a resistor | ≤ 1e-4 of V/R | 3.84e-6, 2.82e-7, 1.55e-7 |
| C2 | series RLC, damping ratio 0.1, 1, 3: current; capacitor voltage of a 1 V step | 2e-4, 5e-4, 3e-3 of the largest; 2e-4 V | 8.8e-5, 2.3e-4, 1.45e-3; ≤ 7.6e-5 V |
| C3 | the discharge of a capacitor, damping ratio 0.1 | 2e-4 | 8.8e-5; 7.6e-5 V |
| C4 | a source and a resistor against the coil's own `electric_potential` and `resistance` | ≤ 1e-10 | 7.7e-15 |
| C5 | the same document in F, kV, kOhm, nH and ms | ≤ 1e-12 | 0 |
| C6 | sum of the absorbed powers | ≤ 1e-10 of the largest | 2.2e-14 |
| R1 | 25 refusals, before meshing | code and path | all |

**With diodes and switches** (`tests/simcase/test_em_transient_eddy2d_switching.py`), registered before implementation
(2026-12-23), the same two kernels; K1 to K3 use the engine tests' mesh, steps and thresholds, whose results were known:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| D3 | the document against the engine called with the test's own elements: a rectifier, a buck converter, a cut with a freewheeling diode | SHA-256 of every array identical | identical, all three |
| D4 | the three circuit documents of D1 before and after diodes and switches were added; measured once | identical bytes | identical |
| K1 | half-wave rectifier, 1,200 steps a period, threshold 0 and 0.7 V, against its closed form | ≤ 1e-4 of the largest current | 3.7e-5, 3.8e-5 |
| K2 | full bridge, output voltage | ≤ 1e-6 of 10 V | 1.9e-9 |
| K3 | the first ten periods of a buck converter, 40 steps a period, against the exact maps: current; output voltage | ≤ 1e-3 of the largest | 4.5e-4; 3.2e-4 |
| X1 | a cut without a path; the same with a freewheeling diode | `E-INTERRUPTED-CURRENT` at the switch; solved | met |
| X2 | a diode that alternates with the step | one `W-DIODE-CHATTER` at the diode, none in K1 to K3 | met |
| R2 | 13 refusals, before meshing | code and path | all |

After two independent reviews (2026-12-23), with criteria fixed before the changes: `W-CIRCUIT-IMPULSE` for a stepped source on 1 µF, ideal and through 1 mΩ, for a
current step into a coil and an inductor and for two capacitors joined by a switch, and none in any document above; the peak
current 10.0 times larger at a step 10 times shorter (gate 1 %); half of the bars with twice the depth against the whole, current 1.5e-5 and loss
4.9e-5 of the largest (gate 1e-2).

The registration also named a second form of the study times, `{"start", "stop", "steps"}`. Every transient type takes it since
2026-12-24 ([study times by steps](document_format.md#study-times-by-steps)); the examples write their times out.

**Warnings about steps and mesh** (2026-12-24). The limits come from earlier random documents and were registered before the code; these are new random documents, a coil on a rod
of permeability 1 or in air, against Bessel functions and the exponential. Wrong means more than 5 % off, right means within 2 %. Bounds: no wrong document
without a warning, and at most 10 % of the warned ones right.

| Documents | Solved | Wrong | Wrong without a warning | Warned | Warned and right |
|---|---|---|---|---|---|
| `em.eddy_current_axisymmetric` | 186 | 42 | 0 | 50 | 1 |
| a sine, `bdf2` | 133 | 80 | 0 | 84 | 0 |
| a sine, `backward_euler` | 115 | 61 | 2 | 86 | 14 |
| a coil switched on | 180 | 92 | 0 | 98 | 0 |

- A sine with `backward_euler`, no wrong document silent and at most 10 % of the warned ones right: registered, not met. Two of 61 were silent, 5.0 and 5.5 % off at 48 and 40 steps, and 14 of 86 (16 %) were
  right. All 14 had a skin depth of 1.9 rod radii or more, where the phase error hardly changes the loss. The limit was 40 steps then, and only the loss was judged.
- The limits of 63 and 107 steps were registered after that and judged on new documents, a coil on a rod of permeability 1, by the worse of the loss and the coil's
  voltage (its current under a voltage drive); the bounds are the same. The voltage is off by t/2 even where the loss is right.

  | A sine | Solved | Wrong | Wrong without a warning | Warned | Warned and right | Silent at the limits before |
  |---|---|---|---|---|---|---|
  | current, `backward_euler` | 120 | 87 | 0 | 95 | 0 | 19, by up to 7.8 % |
  | voltage, `backward_euler` | 120 | 73 | 0 | 95 | 1 | 22, by up to 9.7 % |
  | voltage, `bdf2` | 60 | 1 | 0 | 15 | 1 | 0 |
- With iron in the rod 18 of 118 wrong documents stayed silent: linear elements can lose the flux of an axisymmetric iron core, and these warnings do not see that. The 18 were not examined one by one.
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
- `core_loss` and `circuit` do not go together yet: the loss checks its period against the sources' own drives.
- Switches turn over at given instants only, not on a voltage or current. A circuit reads no netlist. Studio does not run
  a document with a circuit.
- Linear materials only (no B-H curve), P1 triangles, from rest; the time step is uniform.
- Studio shows a `core_loss` block and its results; the loss law and the period are edited in the document.
- Studio edits values, not shapes; it keeps field maps at its kept instants (every instant in the series).

[Published problems as documents](published_problems.md) compares this page's documents with published values.
