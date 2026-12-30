# 3D transient eddy currents (`em.transient_eddy3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_transient_eddy3d.md)

[Documentation home](../../README.md)

`em.transient_eddy3d` solves eddy currents in the time domain, from rest, on one `3d` component, in linear
materials or in saturable iron ([Saturable iron](#saturable-iron)). It calls
[`galerkin.transient_eddy_current3d`](../galerkin/transient_eddy_current_3d.md) on lowest-order Nédélec tetrahedra
over the study's uniform times, with BDF2 (the default) or backward Euler. The geometry, mesh routes, boundary names,
materials, ports and flux walls are those of [`em.eddy_current3d`](em_magnetic3d.md); the drives and the time series
are those of [`em.transient_eddy2d`](em_transient_eddy2d.md). It is a command-line and API kind; Studio does not run
it.

```python
from simcase import Document, run

line = run(Document.load("examples/simcase/transient_eddy3d_coaxial_line_sine.json"))
line.time                         # (K + 1,) s; index 0 is the rest state
line.current, line.voltage        # (K + 1, ports) A and V, conductors then coils
line.magnetic_flux_density        # (K + 1, T, 3) T per tetrahedron
line.current_density              # (K + 1, T, 3) A/m^2, sigma E
line.joule_power                  # (K + 1,) W
rod = run(Document.load("examples/simcase/transient_eddy3d_rod_step.json"))
rod.voltage[:, 0]                 # the solenoid's terminal voltage after a 10 A step
```

[`transient_eddy3d_coaxial_line_sine.json`](../../../examples/simcase/transient_eddy3d_coaxial_line_sine.json) is the
coaxial line of [`eddy_current_coaxial_line.json`](../../../examples/simcase/eddy_current_coaxial_line.json) with a
10 A sine (phase 90°) in its copper inner conductor at 17,469 Hz, the frequency where the skin depth is half the
radius, two periods at 100 steps.
[`transient_eddy3d_rod_step.json`](../../../examples/simcase/transient_eddy3d_rod_step.json) is the copper rod in the
long solenoid of [`induction_rod_in_solenoid.json`](../../../examples/simcase/induction_rod_in_solenoid.json) with a
10 A current step, one diffusion time τ = μ0σa² = 72.9 µs at 100 steps. Both need `meshloom`, the 3D mesher that
`pip install "openphysics[cad]"` adds ([which shapes need it](../../capabilities.md#3d-shapes-that-need-meshloom)).

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.coils` | stranded solenoids `{name: coil}` with the geometry keys of [`em.eddy_current3d`](em_magnetic3d.md#keys) (`type`, `center`, `inner_radius`, `outer_radius`, `zmin`, `zmax`, `turns`) and one drive: `"current"` (A), or `"voltage"` (V) with `"resistance"` (Ω, > 0, required then) |
| `physics.<n>.conductors` | solid conductors `{name: {"region": r, "terminals": [inflow, outflow], "current": I}}`, or `"voltage": V` between the terminals |
| `physics.<n>.flux_walls` | boundary names where n × A = 0; required with a conductor (its terminals lie on them). Every other outer face is natural (n × H = 0) |
| `physics.<n>.time_integration` | `"bdf2"` (default) or `"backward_euler"` |
| `physics.<n>.backward_euler_steps` | the backward-Euler steps before BDF2 starts, an integer from 1 (default) to the number of steps; 2 for a current step from rest (see `W-CURRENT-STEP` below) |
| `physics.<n>.accept` | `{code: "reason"}`: acknowledges `W-CURRENT-STEP`, `W-TIME-STEP`, `W-SKIN-DEPTH` or `W-SATURATION`, which `simcase run --strict` then passes |
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0, a constant; absent: 0 S/m. A coil's region has none |
| `materials.<m>.relative_permeability` | real, > 0; absent: 1 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, uniformly spaced ([to rounding](../galerkin/transient_eddy_current.md#time-grid)), at most 20,001 instants |
| `materials.<m>.bh_model` | saturable iron: `{"type": "frohlich", "initial_relative_permeability", "saturation_flux_density"}` or `{"type": "table", "magnetic_flux_density", "magnetic_field"}`, as in [`em.magnetostatics3d`](em_magnetic3d.md#b-h-curves); the material then takes no `relative_permeability`. It may conduct |
| `mesh.element_size` | required; a feature's `element_size` refines its region |

A drive is as in `em.transient_eddy2d`: a constant (acting from the first step),
`{"waveform": "sine", "amplitude", "frequency", "phase"}` (amplitude · sin(2πft + phase)) or
`{"waveform": "table", "time": {"unit": "ms", "values": [...]}, "values": {"unit": "A", "values": [...]}}` (piecewise linear, held at both ends). Every port names
exactly one drive. There are 1 to 8 ports, conductors first, then coils, each in document order.

Refused by name: `frequency` (a single frequency is `em.eddy_current3d`), `remanent_flux_density` (no permanent
magnets), `element_order`, `prescribed_temperature`, `initial_magnetic_vector_potential` (the run
starts from rest), and a conductivity or permeability on the physics entry. Refused by value before meshing:
- no port, or more than 8;
- a port with both drives or none;
- a voltage-driven coil without a resistance > 0, or a resistance on a solid conductor;
- a coil value out of range (as the time-harmonic kind);
- a conductor whose region is not a region of the component, or whose terminals are not two distinct boundary names;
- conductors without `flux_walls`;
- a malformed waveform (the 2D kind's messages);
- study times that are not uniform, or more than 20,001;
- a study that is not transient;
- a `bh_model` with `relative_permeability`, an unknown curve type, missing curve keys or a table the engine refuses
  (`em.magnetostatics3d`'s checks and messages);
- `backward_euler_steps` below 1 or above the number of steps (a fraction or a boolean is refused as for any count).

After meshing, before the solve:
- a terminal that does not lie on a flux wall;
- a coil whose ends cut mesh edges, that carries no current or that passes through a conducting tetrahedron;
- a run whose time series would hold more than 2 GiB, 8 (K + 1)(3E + 6T) bytes for E edges and T tetrahedra (the
  message gives both numbers and asks for fewer study times or a coarser mesh).

`simcase.solve_transient_eddy3d(document, mesh)` solves on a mesh of `build_thermal3d_mesh` (or that mesh read back by
`mesh3d_from_arrays`) and gives `run`'s result bit for bit, with no mesh time.

**Cells and skin depth.** When every drive is a sine, `W-SKIN-DEPTH` reports cells that are too large for the skin depth at the highest
frequency ([rule](../galerkin/wave_cells.md#skin-depth)). Other drives are not judged. `accept` takes this code too.

## Is the time step short enough?

With a sine drive the settled solution is that of the harmonic problem with the scheme's symbol in place of iω. For a round rod
in a coil the loss is then up to 2θ²/3 high with `bdf2`, and the voltage up to θ/2 off with `backward_euler`, with
θ = 2π / (steps a period); the voltage of one wire driven by a current is up to θ²/3 or θ/2 off. A sine **voltage** gives a current that is off as well: with
`backward_euler` the loss in the metal is then up to 0.84θ off, unless the metal is the driven wire alone (θ/2). A run warns with `W-TIME-STEP` (at
`study.time`; `--strict` ends with 3, and `physics.<name>.accept` acknowledges it) when this is above 0.05 for a
drive, and says how many steps to take: 23 a period with `bdf2`, and with `backward_euler` 63 for a current and 106 for a voltage. No constant is
fitted. Other drives and the sources of a `circuit` are not judged, and the first periods after rest are not either.

| Judged on 60 new documents, 8 to 100 steps a period, against the same mesh at 240 steps | Threshold | Measured |
|---|---|---|
| loss or voltage of the last period off by more than 0.05 without the warning | none | 0 of 32 (the largest was 0.33) |
| both within 0.01 with it | ≤ 5 % | 0 of 14 |
| 35 warned documents solved again with the steps to take | no warning, off by ≤ 0.05 | all; the largest is 0.0497 |

An earlier form of the rule counted a wire's voltage by its inside alone and missed 4 of 28 on its own 60 documents
(**registered, not met**); the table is of the corrected rule on new ones.

Those documents were all driven by currents. On 60 new ones driven by voltages, 10 to 170 steps a period, judged by the worst of the whole
loss, the metal's loss and the current, 0 of 31 wrong ones were silent (the largest was 0.28 off), 0 of 9 right ones were warned, and the 41 warned ones
were at most 0.046 off at the steps to take. None of them fell between 63 and 106 steps and was off by more than 0.05; the rod of
`transient_eddy3d_rod_step.json` does: at 8 kHz through 0.8 mΩ its loss is 7.2 % low at 63 steps and 4.4 % at 106.

An independent review of 150 more linear documents found 0 of 42 wrong ones silent, and 9 of 53 right ones warned (≤ 5 %: **registered, not met**): the
rule is an upper limit, and in a wire thin against the skin depth or a circuit of large resistance the resistance alone sets the answer. `accept` it there.

**Conducting saturable iron** takes its loss in pulses as the flux reverses, and the steps above are not enough: at 23 to 93 steps a period the loss was 0.10 to 0.70
off in silence. With a `bh_model` on a conducting material the run also splits the current density of the last period into harmonics, counts the
loss of each with its own θ, and warns when more than 0.1 of the loss is in doubt:

```text
sum over k of P_k min(2 theta_k^2 / 3 or theta_k / 2, 1) / sum of P_k > 0.1,   theta_k = 2 pi k / (steps a period)
```

This is 2 to 5 times the error, so it gives no number of steps: take twice as many, compare the losses, and go on until they agree. A few hundred a period may be needed.

| 24 new documents, a conducting iron rod in a coil, 8 to 300 steps a period, against 480 steps with `bdf2` | Threshold | Measured |
|---|---|---|
| loss or voltage off by more than 0.05 without the warning | none | 0 of 21 (the largest was 0.87 off) |
| both within 0.01 with it | ≤ 5 % | not decidable: none of the 24 was within 0.01 |

Nine of the wrong ones had more steps than the linear rule asks for. The losses at 240 and 480 steps differ by up to 0.09, so an error near 0.05 is uncertain here.

## Results

`em.transient_eddy3d-result-v1`, layout `em-transient-eddy3d-p1-tet-v1`, saved as `summary.json`, `fields.npz`,
`model.json` and `log.txt`.

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | the mesh |
| `relative_permeability`, `electrical_conductivity` | (T,) | 1, S/m | |
| `time` | (K + 1,) | s | |
| `magnetic_flux_density` | (K + 1, T, 3) | T | per tetrahedron and instant |
| `current_density` | (K + 1, T, 3) | A/m² | σE at the tetrahedra (stranded coil currents not included) |
| `current`, `electric_potential` (the port voltage) | (K + 1, ports) | A, V | per port and instant |
| `joule_power`, `magnetic_energy` | (K + 1,) | W, J | the loss ∫σ\|E\|² plus the coil resistances' R I², and ½ ∫ν\|B\|² |

The summary gives per port its drive, the current and voltage at the last instant and their largest magnitudes, the
loss and energy at the last instant and the largest loss, `source_work_at_end` (the engine's `source_work`: the
sources' work from rest) and `relative_energy_balance`, (source work − W(T) − ∫P dt) / max |source work| over the run, with the loss
by the time trapezoid (null when the source work is 0 throughout). `magnetic_field()` is B / (μ0 μr), and H(|B|) of the
curve on saturable iron.

## Circuit

With `physics.<n>.circuit` the coils and conductors are joined to a circuit of lumped elements, and
[`galerkin.circuit_eddy_current3d`](../galerkin/circuit_eddy_current_3d.md) solves the field and the circuit together. The
elements, their signs, the refusals, the warnings and the circuit's arrays are those of the
[2D kind](em_transient_eddy2d.md#circuit).

```json
"coils": {"solenoid": {"type": "solenoid", ..., "turns": 1, "nodes": ["b", "0"]}},
"circuit": {"elements": {
  "bank": {"element": "capacitor", "nodes": ["a", "0"], "capacitance": "100 uF", "electric_potential": "10 V"},
  "wire": {"element": "resistor", "nodes": ["a", "b"], "resistance": "1 mOhm"}}}
```

- Every coil and conductor gives `nodes`, [positive, negative], in place of `current`, `voltage` and `resistance`. A positive current
  enters a conductor at its first terminal, and turns about +z in a solenoid. Conducting regions that are no port carry eddy currents as before.
- The materials are linear: a `bh_model` is refused, and so is `backward_euler_steps` (BDF2 always starts after one step).
- The layout is `em-transient-eddy3d-circuit-p1-tet-v1`. `joule_power` is the loss of the conducting bodies alone; a winding's
  resistance is an element with its own power. `circuit` replaces `source_work_at_end` and `relative_energy_balance` in the summary.
- The solve keeps two sparse factorizations: 2.6 GB for 56,058 edges and 11.2 GB for 109,228
  ([cost](../galerkin/circuit_eddy_current_3d.md#cost)). The 2 GiB limit of the time series counts the circuit's arrays too.

## Saturable iron

**Iron without a curve.** A region with a constant `relative_permeability` of 100 or more that is above 2 T in 1 % or more of its volume at any study time gets `W-SATURATION`, with that time
([what the limit rests on](em_magnetostatics2d.md#iron-past-saturation)). An inrush current is set by saturation: the example below gives 20 A with its curve and 5.4 A, at 14 T, with a constant 1000.

A material with a `bh_model` is passed to the engine's
[saturable iron](../galerkin/transient_eddy_current_3d.md#saturable-iron) as `magnetic_material`, per region: every
step is a Newton solve with the consistent tangent. Any ports may drive the document, and the iron may conduct. A
step whose Newton stops (no tolerance within its iterates, a nonfinite residual, or a line search without decrease)
is refused with `E-SOLVE-STOPPED` at `physics.<entry>`, in the engine's words (the step and its time), with one next
step: more study times around that time. No result is returned. A
document with a `bh_model` adds three arrays (a linear document's arrays and summary are unchanged):

| Array | Shape | Unit | |
|---|---|---|---|
| `magnetic_coenergy` | (K + 1,) | J | the coenergy ∫∫B dH |
| `iteration_count` | (K + 1,) | 1 | Newton iterates per step, 0 at rest |
| `maximum_magnetic_flux_density` | (K + 1,) | T | the largest \|B\| over the tetrahedra of the `bh_model` materials (not the whole mesh) |

The summary adds `saturable_iron`: the regions, the coenergy at the end, the largest core \|B\| and the largest Newton
count. The engine's [step guidance](../galerkin/transient_eddy_current_3d.md#saturable-iron) applies: around the
saturation knee the current needs dt ≲ L_inc/(10 R).

**`W-CURRENT-STEP`.** A port driven by a current whose value at the first study time is not 0 (a constant, or a sine
or table that does not start at 0) is a current step from rest. With BDF2 started after one backward-Euler step (the
defaults) the port voltage undershoots after the step, so the document gets this warning at the port's `current`
path, naming `physics.<n>.backward_euler_steps: 2`. There is no warning for a voltage drive, a current that starts at
0, `backward_euler_steps` ≥ 2, or `time_integration: "backward_euler"`. A current step into **conducting** saturating
iron also gets it, whatever the step rule: such a step is not resolved in time unless dt falls below the diffusion
time μ_d σ h² of the saturated surface cells (μ_d the differential permeability there), so the warning asks for a
short ramp instead, or for the first steps' loss and the energy balance not to be read at the run's accuracy; see
[A current step](../galerkin/transient_eddy_current_3d.md#a-current-step).

[`transient_eddy3d_saturable_rod_inrush.json`](../../../examples/simcase/transient_eddy3d_saturable_rod_inrush.json)
is the rod of `transient_eddy3d_rod_step.json` made of non-conducting iron (Frohlich, μ_i 1000, B_s 1.6 T) and the
solenoid driven by 10 V through 0.5 Ω: 20 A steady (H = 4e4 A/m, about 1.60 T in the rod), 200 steps of
25 ns to 5 µs. The unsaturated inductance L0 gives τ0 = L0/R = 15.8 µs, but the iron saturates and the current reaches 20 A within 1 µs.
Until 2026-12-24 the example ran to 3 τ0 with as many steps, only four of them on the inrush, and gave a peak of 22.1 A that is not there: the
current of this circuit never exceeds V/R. **For a saturating coil, choose the step from the saturated inductance.**

```python
inrush = run(Document.load("examples/simcase/transient_eddy3d_saturable_rod_inrush.json"))
inrush.current[:, 0]              # the inrush current, A
inrush.maximum_magnetic_flux_density  # (K + 1,) T
inrush.iteration_count            # (K + 1,) Newton iterates per step
```

### Saturable iron: validation

`tests/simcase/test_em_transient_eddy3d_saturable.py` holds the checks registered before the implementation
(2026-12-22, with four amendments before the code). The thresholds of S2 and S3 were set after a probe of the method
on the inrush document; the other checks are exact or blind. The reference is the circuit equation
dλ/dt = V − R i(λ) solved by SciPy (LSODA, rtol 1e-11) with the closed form
λ(i) = πa² B(i/h) + μ0 (i/h) [π(b² − a²) + ∫_b^c τ² 2πr dr] of the infinite solenoid (the rod is σ = 0, so the field is
magnetostatic at every step and uniform in the rod), B(H) the Frohlich law written in the test. Measured on Linux with
the Haswell and SkylakeX OpenBLAS kernels (one thread), equal to the digits shown:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| S1 | the example against the galerkin call made by the test (its own winding, curve and drive), and on the read-back mesh | SHA-256 equal | equal |
| S2 | the example as it was until 2026-12-24 (to 3 τ0) on L0: max over time of \|λ − λ_ODE\| / max λ_ODE at 100, 200, 400 steps | ≤ 6e-2 at 200; decreasing | 7.7e-2, 2.87e-2, 1.69e-2 |
| S3 | the document of S2: λ at the end against the closed λ(i), 200 steps, L0, L1, L2 (the mesh error) | ≤ 2e-2 on L0; decreasing | −7.5e-3, −4.1e-3, −2.2e-3 |
| S3, reported | max current error over time (the saturation knee; the engine's N3r) | — | 0.104 at 200 steps |
| S4 | the two linear examples before and after | arrays SHA-256 equal; summary: the old keys plus two, old values unchanged | arrays equal; **registered, not met** on the summary: `defaults_applied` lists `backward_euler_steps: 1` and the rod-step example, itself a 10 A current step from rest, now carries `W-CURRENT-STEP`; every other value is unchanged |
| S5 | the rod conducting (σ = 2e6 S/m), a constant 20 A for 30 τ_rod, two start steps, against `em.magnetostatics3d` with the same curve | B ≤ 1e-8 | 2.9e-12 (Haswell), 2.7e-12 (SkylakeX) |
| S6 | `maximum_magnetic_flux_density` against \|B\| over the rod recomputed by the test; `iteration_count` 0 at rest, ≥ 1 after; coenergy + energy = λ i at the end | equal; as stated; ≤ 1e-8 | equal; met; 2.3e-9 (peak 1.63 T, at most 5 Newton iterates); the example until 2026-12-24: 6.1e-9 (1.64 T, 6) |
| S6b, post hoc | a case whose largest \|B\| is outside the iron (a weak curve in the outer shell, the rod air): the iron's peak against the mesh's | iron peak < 0.1 × the mesh's; `maximum_magnetic_flux_density` equal to the iron's | 2.7e-3 T against 5.2e-2 T; equal |
| S7 | refusals (a curve with `relative_permeability`, an unknown curve type, a missing key, a table the engine refuses, a magnet) | one error each, code and path | met |
| S8 | `W-CURRENT-STEP` for a constant current step, none for a voltage drive, a current from 0 (sine, ramp), two start steps or backward Euler | as stated | met |
| S8b | a current step into conducting iron warns with the ramp guidance even with two start steps; non-conducting iron or a ramp does not | as stated | met |
| S9 | `explain` and `fix` of a curve value; the fixed document runs bit-identical | met | met |
| S10 | simcase's registry, slot, provider, result-type, Studio-unit, example-table, geometry, units and refusal tests, and `tools/capability_table.py --check` | pass | 2328 passed, 3 skipped (both kernels); the check passes |
| S11 | injected faults (J1 the curve not passed to the engine; J2 the peak over every tetrahedron) | each detected | J1 detected (λ error 0.92); J2 **registered, not met** on S6: on the example the rod holds the largest \|B\|, so both maxima coincide; detected by S6b (post hoc) |
| S12 | `backward_euler_steps: 2` equals the galerkin call with 2; 0 and 201 (`E-DOMAIN`), 1.5 (`E-DOMAIN`) and `true` (`E-VALUE-FORM`) refused | as stated | met; a fraction is refused by the document layer with `E-DOMAIN`, as every count, where the amendment named `E-CONTRACT` |
| S13 | `relative_energy_balance` against the residual recomputed by the test; on the example | 1e-12; ≤ 1e-2 | met; −1.4e-4; the example until 2026-12-24: −7.6e-4 |

The new tests run in 42 s by default (one thread); S2's and S3's series and S5 are marked slow.

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

`tests/simcase/test_em_transient_eddy3d.py` holds the checks registered before the implementation (2026-12-22). The
thresholds of K2 and K3 were set after a probe of the method on these documents, at two to ten times the probe's
values or at its trend; the other checks are blind. The geometry is the 3D magnetic kinds' (rod a = 1 mm, gap to
1.5 mm, winding to 2 mm, shell to 3 mm, height 0.5 mm); meshes L0, L1, L2 have `element_size` 0.5, 0.354 and 0.25 mm
with the rod at half of it. Measured on Linux with the Haswell and SkylakeX OpenBLAS kernels (one thread), equal to
the digits shown:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| K1 | each example against the galerkin call made by the test (its own winding field, walls, terminals and drive), and on the read-back mesh | SHA-256 equal | equal |
| K2 | the coaxial line, six periods: the last period's first Fourier coefficient of the conductor voltage against `em.eddy_current3d`'s Z · 10 A, and the mean loss against ½ Re Z (10 A)² | ≤ 1e-3 at 200 steps per period; ratio 100 → 200 ≥ 3 | 3.08e-4 and 1.14e-4; ratios 4.00, 3.95 |
| K2, reported | the start-up transient left after five periods: the coefficient of period 5 against period 6 | — | ≤ 1.5e-13 (200 steps), ≤ 1.3e-13 (100 steps) |
| K3 | the rod after the step, 100 steps per τ: the coil voltage against V(t) = N πa² B0 Σ (4/τ) e^(−j_n² t/τ), B0 = μ0 N I/h, j_n the zeros of J0 | at 0.5τ ≤ 3e-2 on L2 and decreasing L0 → L2; at 0.2τ ≤ 5e-3 on L2 | 0.5τ: −2.88e-2, −1.86e-2, −1.01e-2; 0.2τ: −4.1e-4 |
| K3, reported | the same at 0.05τ (the first steps after a current step are limited by τ/100) | — | 4.3e-4, −1.37e-2, −1.27e-2 |
| K4 | the coaxial line with a constant 10 A for 30 τ against `em.magnetostatics3d` on the same mesh | B and energy ≤ 1e-6 | 6.7e-14, 4.9e-15 |
| K5 | the solenoid alone (the rod in air), 1 V through 1 mΩ, L from `em.magnetostatics3d`: current at τ_L, 2τ_L, 5τ_L against (V/R)(1 − e^(−t/τ_L)) | ≤ 1e-4 | −6.1e-6, −3.3e-7, 1.6e-7 |
| K6 | the constant, sine (phase in deg and rad) and table drives the engine receives, at every instant | bit for bit | equal |
| K7 | each example written in m instead of mm | ≤ 1e-10 | met |
| K8 | energy balance ∫ Σ V I dt = W(T) + ∫ P dt (BDF2) | ≤ 1e-2 | rod step −5.7e-3, K5 −1.5e-6 |
| K9 | refusals, each with one error diagnostic | code and path | all 29 |
| K10 | `explain`, `fix` and the saved files | met | met |

In K2 the first Fourier coefficient is taken over the sixth period, so the start-up from rest has had five periods
(about four rod diffusion times) to decay; the reported row shows how little of it is left. The K3 voltage at 0.5τ
decays like e^(−j_1² t/τ), so its relative error grows with time as for the
[engine's sphere](../galerkin/transient_eddy_current_3d.md#validation); it halves from L0 to L2.

Four faults were injected, each in a scratch checkout of the kind (K11):

| Injection | Registered gate | Result |
|---|---|---|
| J1 the sine phase read in degrees | K6 fails | detected (the drives differ at the first instant) |
| J2 the conductor's terminals swapped | K2 voltage error ≥ 1 | **registered, not met: K2 passes (3.1e-4)**. Swapping the terminals reverses both the current and the voltage of the port, so the impedance K2 compares is unchanged; K1 detects the swap (the arrays' SHA-256 differ), checked after the results |
| J3 the coil lengths taken as authored numbers | K7 fails | detected (the misplaced winding is refused on the millimetre document) |
| J4 the coil resistance dropped | K5 ≥ 10 × its threshold | detected by refusal: the engine refuses a voltage-driven coil without resistance |

The new tests run in 26 s by default (one thread); K3's convergence series is marked slow.

**With a circuit** (`tests/simcase/test_em_transient_eddy3d_circuit.py`), registered before implementation (2026-12-23), under
OpenBLAS Haswell and SkylakeX:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| D5 | the document against the engine called with the test's own elements, walls, terminals and winding: a discharge into a coil, a wire and a coil in series, a cut with a freewheeling diode | SHA-256 of every array identical | identical, all three |
| D7 | the examples of this kind and of `em.rotating_machine2d` and an RL step without a circuit, before and after; measured once | identical bytes | identical |
| P1 | the RL step of a coil in air, L from `em.magnetostatics3d`, at 1, 2, 5 τ with τ/200 steps | ≤ 1e-4 of V/R | 3.8e-6, 2.8e-7, 1.6e-7 |
| P2 | a source and a resistor against the coil's own `voltage` and `resistance`, a copper rod inside | ≤ 1e-10 | 6.8e-15 |
| P5 | sum of the absorbed powers | ≤ 1e-10 of the largest | 5.2e-15 |
| X3 | a cut without a path; a diode that alternates with the step | code and path | met |
| R3 | eight refusals, before meshing | code and path | all |

## Limitations

- Linear materials, or saturable iron through single-valued isotropic B-H curves (no hysteresis, no laminations);
  no magnets. Lowest-order Nédélec tetrahedra, from rest; the time step is uniform.
- Stranded solenoids about z-parallel axes and solid conductors between flux-wall terminals only; no applied wall
  field and no motion. A circuit takes linear materials only.
- Conductors with a hole (a ring, a plate with an opening) cannot be solved: the engine's gauge refuses a multiply
  connected air region ([engine limits](../galerkin/transient_eddy_current_3d.md#limits)).
- The per-instant arrays hold every tetrahedron at every instant; a run above 2 GiB of them is refused.
- Studio does not run this kind.
