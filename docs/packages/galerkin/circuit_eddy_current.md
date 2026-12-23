# Circuits coupled to 2D transient eddy currents

**English** | [한국어](../../locales/ko/pages/packages/galerkin/circuit_eddy_current.md)

`galerkin.circuit_eddy_current` solves a lumped circuit and a 2D transient magnetic field together: linear resistors,
inductors, capacitors, voltage and current sources, [diodes and timed switches](#diodes-and-switches), joined at named nodes to the windings, coils and solid conductors of a
field model. The field is that of [2D transient eddy currents](transient_eddy_current.md): planar `A_z` over a model
length, or axisymmetric `A_phi` over the full revolution, on P1 triangles, in SI units. Use it for a coil in a
resonant circuit, a transformer with loads, or busbars fed through a filter. For one resistance per coil the existing
solver is enough. As a document, without diodes and switches: [the `circuit` block of `em.transient_eddy2d`](../simcase/em_transient_eddy2d.md#circuit).

```python
import numpy as np
from galerkin.circuit_eddy_current import (Capacitor, Circuit, FieldBranch, Resistor, VoltageSource,
                                           solve_circuit_eddy_current)
from galerkin.mesh import Mesh, rectangle_mesh

base = rectangle_mesh(0.016, 0.002, 64, 1)                       # m
x = base.nodes[base.triangles].mean(axis=1)[:, 0]
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
            regions=np.where(x < 0.012, 0, 1), region_names=["bore", "winding"])
circuit = Circuit([
    VoltageSource("source", "in", "0", electric_potential=1.0),  # V, or a callback t -> V
    Resistor("r", "in", "a", resistance=40.0),                   # Ohm
    FieldBranch("w", "a", "b"),                                  # the winding "w" of the field model
    Capacitor("c", "b", "0", capacitance=1e-6),                  # F
])
result = solve_circuit_eddy_current(
    mesh, time=np.linspace(0.0, 2e-3, 401), length=0.5, circuit=circuit, windings={"w": {"winding": 100.0}},
    prescribed_magnetic_vector_potential={"left": 0.0})
print(result.current["w"].max(), result.electric_potential["c"][-1])   # A, V
```

## Formulation

The field equation is `K A + M_sigma dA/dt = W i + (Q/l) v`. `W` is the load per ampere of the stranded branches
(windings and coils, uniform current density) and `Q/l` the load per volt of the solid conductors over the model length
`l`. A field branch closes the circuit with

```text
stranded:  v = dPsi/dt,   Psi = l W^T A  (planar),  W^T A  (axisymmetric)
solid:     i = (G/l) v - Q^T dA/dt
```

The circuit is written by modified nodal analysis: the unknowns are the node potentials and the currents of field
branches, voltage sources and inductors. Every time derivative, of the field, the capacitors and the inductors, is the same
difference quotient, that of the [transient solver](transient_eddy_current.md#formulation): BDF2 after one backward-Euler
step (the default), or backward Euler. Each step is therefore one linear system for the field and the circuit, with no
iteration between two solvers. It is solved by exact block elimination: for each of the at most two step coefficients, one
sparse LU of the field matrix and one small dense circuit matrix.

**Signs.** An element's voltage is `v(positive) - v(negative)`, and its current is positive when it flows through the
element from `positive` to `negative`. Every element absorbs `v i`; a source that supplies power has a negative
`electric_power`. A `CurrentSource("i", "0", "a", current=1.0)` drives 1 A into node `a`. A positive winding current flows
along +z (planar) or +phi (axisymmetric) where the turns are positive.

## Inputs

| Element | Value |
|---|---|
| `Resistor(name, positive, negative, *, resistance)` | Ohm, > 0 |
| `Inductor(name, positive, negative, *, inductance)` | H, > 0 |
| `Capacitor(name, positive, negative, *, capacitance, electric_potential=None)` | F, > 0; its voltage at `time[0]` in V (`None`: 0) |
| `VoltageSource(name, positive, negative, *, electric_potential)` | V, a number or a callback `t -> V` |
| `CurrentSource(name, positive, negative, *, current)` | A, a number or a callback `t -> A` |
| `Diode(name, positive, negative, *, resistance, blocking_resistance, electric_potential=None)` | conducts from `positive` to `negative`; Ohm, 0 < `resistance` < `blocking_resistance`; the forward threshold in V, ≥ 0 (`None`: 0) |
| `Switch(name, positive, negative, *, resistance, blocking_resistance, time, closed=False)` | Ohm closed and open; the instants in s at which it toggles, each on the time grid; its state before the first |
| `FieldBranch(name, positive, negative)` | the winding, coil or conductor `name` of the field model |

`Circuit(elements, *, ground="0")` holds them; nodes are strings and `ground` is the node at 0 V.

| Argument | `solve_circuit_eddy_current` (planar) | `solve_circuit_axisymmetric_eddy_current` |
|---|---|---|
| `time`, `time_integration` | as in the transient solver | same |
| `length` | the model length along z in m | — |
| `windings` / `coils` | `{winding: {region: signed turns}}`; windings may share a region | `coils` as in the transient solver |
| `conductors`, `electrical_conductivity` | solid conductors as in `solve_eddy_current`, both optional | `electrical_conductivity` of the solid bodies |
| `prescribed_magnetic_vector_potential` | flux walls, required, may vary in time | as in the transient solver |

Every winding, coil and solid conductor needs exactly one `FieldBranch`. Windings and coils have no resistance of their
own: put a `Resistor` in series. A branch to an otherwise unused node is open; one with both terminals on one node is
shorted. A passive conducting body in a planar model is a conductor with an open or a shorted branch.

<a id="diodes-and-switches"></a>

## Diodes and switches

**Diode.** Piecewise linear: `i = v/blocking_resistance` below the threshold and `i = (v - electric_potential)/resistance` above
it; the two lines meet. Both resistances are finite because an ideal diode leaves circuits undetermined: with every
diode of a bridge off, its source floats. The leakage is counted as a loss. **Keep `blocking_resistance`
at about 1e8 Ohm or less**: voltages lose digits above. The diode voltage of a full-wave rectifier was wrong by 1.8e-5 V at 1e10 Ohm and by
1.7e-3 V at 1e12 Ohm; 1e14 Ohm was refused. There is no exponential law, reverse recovery or
junction capacitance.

**States.** In each step the diodes' currents and voltages satisfy a linear complementarity problem on the small circuit system.
Its matrix is positive definite, so the states are unique, and least-index pivoting finds them in finitely many changes
without repeating a set. No field system is factorized again. `CircuitStateError` names the diodes if rounding still prevents it.

**Changes of state.** A switch instant must be a point of the time grid; the new state acts from the next step, which is taken with
backward Euler. A diode event lies inside a step and is not located: that step is solved again with backward Euler, and so is the
next. Currents of windings and inductors keep second order in the step; the values of the event step itself are averages over a
step in which the diode conducts for a part. `backward_euler_step` marks these steps, `conducting` holds every state and
`state_change_count` the number of changes. A diode that changes state in four consecutive steps follows the time step, not the
circuit; `CircuitChatterWarning` says so once per diode.

**Interrupted currents.** A switch that opens in series with a winding or inductor leaves its current without a path. `CircuitInterruptionError` refuses such a run. When
the energy of the field, or of a lumped inductor, changes by more than half in the opening step, the opening is repeated in a trial step 100
times shorter, once with the switches open and once with them held closed. The run is refused when the two differ by more than half of the
energy. A source that jumps, a current that rises, and a current that a diode or resistor takes to 0 within the step are the same in
both and are accepted; a current without a path is gone at once. A decay is refused only when its time constant is below about 1/240 of the
step. The half and the 100 are conventions, not laws; the message gives both measured parts and the ways out: a freewheeling diode, a
resistance across the winding or along the leakage path, a snubber, or a smaller step. A winding whose flux passes to another winding or to eddy currents is accepted. **The
field counts as one group**, so cutting a small winding while a large flux stays is not refused. `numerical_dissipation` holds,
per step, the supplied energy that neither a loss nor the stored energies account for: check it at every opening.

## Results

`CircuitEddyCurrentResult` and `CircuitAxisymmetricEddyCurrentResult` hold read-only arrays over `time`: the field arrays
of the transient solver; `current`, `electric_potential` (the element's voltage) and `electric_power` (absorbed) per
element; `node_electric_potential` per node; `flux_linkage` per winding or coil; `stored_energy` per inductor and
capacitor; `joule_power`, the loss in the solid conductors; and `magnetic_energy`. Powers and energies are totals over
`length` or the revolution. Index 0 is the state before the sources act: capacitors at their given voltage, everything
else 0. The node potentials at index 0 are that convention, not a solution.

## Refusals

- **Structure**, when the `Circuit` is made, naming the elements or nodes: repeated names, a loop of voltage sources only,
  a cut set of current sources only, and a node without a path to `ground`. Magnetic coupling is not a path, so an
  isolated secondary needs its own reference: connect one of its nodes to `ground`. This single connection carries no
  current.
- **Systems without a unique solution.** Two perfectly coupled windings (on the same region) in a loop without resistance
  leave the split of the current undetermined. The circuit matrix is scaled and refused when its smallest singular
  value is at most `64·2^-52` of the largest, naming the elements involved; a resistance in that loop removes it. A step whose
  scaled residual exceeds 1e-9, or whose values are not finite, is refused with its number.
- Values that are not finite or not positive where they must be, text, and what the transient solvers refuse.

## Validation

The cases, closed forms and gates were registered before the code, after trials with a separate prototype. Linux
container, one BLAS thread; the numbers are the larger of the Haswell and SkylakeX OpenBLAS kernels. Case S is a half
solenoid with an exact 1D field (100 turns, 0.5 m, 10 mm core, exact air-core inductance 41.888 mH). Tests:
`tests/galerkin/test_circuit_eddy_current.py` and `test_crosscheck_circuit_eddy_current.py`.

| Id | Check | Gate | Measured |
|---|---|---|---|
| E0 | The transient solver's file and tests are unchanged | pass | 25 passed |
| E1 | Agreement with the transient solvers: coil by voltage through R and by current, two bars by current and by voltage | ≤ 1e-10 | ≤ 2.1e-13 |
| E2 | S in series with R and 1 µF, 1 V step, against the closed form with the inductance of [`magnetostatics`](magnetostatics.md) on the same mesh, 1,600 steps: damping ratio 0.1; 1; 3; discharge at 0.1 | ≤ 2e-4; 5e-4; 3e-3; 2e-4 of the peak | 8.9e-5; 2.4e-4; 1.5e-3; 8.9e-5 |
| E3 | Capacitor voltage in the same runs | ≤ 2e-4 V | ≤ 7.6e-5 |
| E4 | Time order, 1,600 → 3,200 steps | BDF2 ≥ 1.8; backward Euler ≥ 0.9 | 2.00, 1.96, 1.87, 2.00; 0.98 |
| E5 | `flux_linkage/current` against the exact inductance, 32, 64, 128 cells | ≤ 2e-4 at 64; order ≥ 1.9 | 8.6e-5; 2.00 |
| E6 | S with a copper core, 1 V step through R, against the exact transient at 0.02 to 0.5 `mu0 sigma d²` (128 cells, 1,000 steps) | ≤ 2e-4 | 3.2e-5 |
| E7 | Its mesh order at 0.05 `mu0 sigma d²`, 32 → 64 cells | ≥ 1.8 | 2.01 |
| E8 | Two coils in air, the secondary on R; on R and C: against the matrix exponential of the equivalent circuit, 2,000 steps; order | ≤ 5e-5; ≥ 1.8 | 1.1e-5, 1.2e-5; 2.01, 2.01 |
| E9 | Open secondary: its voltage against `(M/L)(V - R i)`; its current | ≤ 1e-9; ≤ 1e-12 | 1.7e-13; 3e-32 |
| E10 | Sinusoidal steady state through R and C, 200 steps per period, against the frequency-domain impedance: a coil over a copper plate; two bars; error ratio 100 → 200 | ≤ 1e-3; ≥ 3.5 | 4.6e-4; 5.2e-4; 4.0 |
| E11 | GetDP 3.2.0 on the same mesh, backward Euler, a copper core, one and two windings (stored values) | ≤ 1e-9 | 1.5e-13 |
| E12 | ngspice 42 on the equivalent circuit of E8 (stored values), judged once; the test reports it | ≤ 5e-5 | 9.8e-6 |
| E13 | The scheme's exact power identity, four cases, both schemes, over the largest stored energy `E`. The dissipation of a step is `dt` (sources − losses) − energy change, the change of `E(x_n)` for a backward-Euler step and of `(E(x_n) + E(2x_n − x_{n−1}))/2` for a BDF2 step; it is compared with its squared-difference form, and must not be negative | sum and each step ≤ 1e-11; dissipation ≥ −1e-14 | 1.6e-12, 1.6e-14; smallest 3.3e-13 |
| E14 | Physical energy balance by the trapezoidal rule, S with a copper core, 800 steps of BDF2 | ≤ 1e-3 | 2.0e-4 |
| E15 | Kirchhoff's current law at every node; element voltages against node potentials (these are formed from them) | ≤ 1e-10 | 7.6e-17; 0 |
| E16 | Six injected faults: linkage sign, model length, capacitor history, inductor history, a wrong BDF2 coefficient, a solid conductor's induced current | each ≥ 10 times its gate | all detected (≥ 400 times; order −115) |
| E17 | Identical bytes in one process and in a fresh process | identical | met |
| E18 | Refusals | named errors | 34 cases: met |
| E19 | Zero sources and capacitors stay at exactly 0 | 0 | met |

Reported, not gated: an undamped LC tank keeps 98.6 %, 99.76 % and 99.95 % of its energy after ten periods at 100, 200 and
400 steps per period (BDF2). Backward Euler's balance in E14 is 2.4e-2. On the coil of E1 (1,000 steps) the run takes the
same time as the transient solver.

### Validation of diodes and switches

Registered before their code. H is S (64 cells) behind one diode and 10 Ohm, 10 V at 50 Hz, on resistance 0.01 Ohm, blocking 1e7 Ohm;
F has 2 Ohm and a freewheeling diode; E is H with a copper core; K is a buck converter (24 V, duty 0.4, 10 µs, 100 µH, 10 µF, 5 Ohm). The
references are exact between events, with the events found by root finding. Tests: `tests/galerkin/test_circuit_switching.py`.

| Id | Check | Gate | Measured |
|---|---|---|---|
| W0 | Five runs of linear circuits before and after | identical bytes | met |
| W1 | H current, 1,200 steps per period, threshold 0; 0.7 V | ≤ 1e-4 of the peak | 3.8e-5; 3.9e-5 |
| W2 | H extinction angle, from the transcendental equation of the conduction angle | within one step | met |
| W3 | Order in the step: least-squares slope over seven step counts, 150 to 1,200 per period, H (two thresholds); F | ≥ 1.7 | 1.93, 1.91; 1.97 |
| W4 | F current, 1,200 steps per period | ≤ 1e-4 | 1.8e-5 |
| W5 | E current, 1,200 steps per period; slope as in W3 | ≤ 2e-4; ≥ 1.7 | 1.1e-4; **slope 1.69: registered, not met** |
| W6 | K in its 200th period against the exact periodic orbit, 160 steps per period; its ripple; order 80 → 160 | ≤ 1e-4; ≤ 1e-3; ≥ 1.8 | 1.5e-5; 2.0e-6; 2.00 |
| W7 | Full bridge on a resistor, threshold 0.7 V | ≤ 1e-6 | 2.0e-9 |
| W8 | Diode states of 400 random networks (1 to 6 diodes) against enumeration of all states | 400 | 400 |
| W9 | A cut primary, its flux taken over by the secondary: the energy lost against `½ L₁ I² (1 − k²)`; order in the step at 4e-3, 2e-3 and 1e-3 of the secondary's time constant | ≤ 1e-2; ≥ 0.9 | 9.1e-5; **orders 0.79, −0.43: registered, not met** |
| W10 | A winding cut without a path; loosely coupled windings; with a freewheeling diode; over a copper core; a small winding under a large flux, its lost energy against `½ L I²` | refused; refused; q ≤ 1e-3; accepted; ≤ 1e-2 | q = 1.0; 0.80; 5.8e-6; 0.34; met |
| W11 | The exact power identity of every step, by its own scheme (H, F, K, X); smallest dissipation | ≤ 1e-11; ≥ −1e-14 | 6.2e-13; **−5.1e-14: registered, not met** |
| W12 | Energy balance of H and F by the trapezoidal rule, `numerical_dissipation` included (weak: that field closes the balance by its definition) | ≤ 1e-3 | 8.8e-5 |
| W13 | Load voltage two steps after every event of H | ≤ 1e-2 of the amplitude | 5.3e-5 |
| W14 | Injected faults: no restart, threshold ignored, leakage loss dropped, states frozen, interruption rule off | all detected | all detected |
| W18 | What interrupts a current, registered after an independent review. An unrelated switch opens while a source jumps (1 V to 100 V, 5 A to −5 A and to 1 A; winding or lumped inductor), and equals the run in which it stays closed (backward Euler) | accepted; ≤ 1e-10 | met; 7.5e-16 |
| W18 | A diode against 5 kV takes the current to 0 within the step; one of two parallel switches opens; a snubber with a ring period of 10, 1 and 0.1 steps; a resistance with `L/R` = 1/50 step | accepted | met |
| W18 | Two switches in series, or in parallel, open together; a winding cut while another's current rises; a snubber of 1/1000 step; `L/R` = 1/1000 step | refused | met |
| W15, W16, W17 | Identical bytes; refusals by name; one warning for alternating states and none in H, F, K | met | met |

The causes of the three misses were found after the result (*post hoc*); no gate was changed.

- *W5's slope.* The largest error follows a turn-on, where the field enters the core in a thin layer that the coarser of the seven
  step counts do not resolve. Over 1,200 to 4,800 steps per period the slope is 1.82.
- *W9's order.* The open switch's blocking resistance passes a current that grows as the step shrinks. With 1e10 Ohm instead of
  1e7 Ohm the error falls with order 2 (9.3e-5, 2.3e-5, 5.9e-6). The error itself is a hundredth of its gate.
- *W11's sign.* The dissipation is a difference of much larger numbers, and its rounding is about 5e-14 of the stored energy; the
  squared form, which has no such subtraction, is never negative. With the field energy summed over the elements the smallest value is
  −6e-16 on F and −1.1e-14 on the cut primary.

Reported, not gated: ngspice 42 with an exponential diode differs by at most 0.4 % of the peak on H and 1.5 % on F.

## Limits

- Diodes and switches are piecewise linear; switches follow given instants, not a voltage or current. No transistors, controlled
  sources or mutual inductance between lumped inductors. No SPICE netlists.
- P1 triangles, linear constant materials, uniform time steps; no 3D. For a turning rotor see
  [circuits coupled to a 2D rotating machine](circuit_rotating_machine.md).
- Winding and inductor currents start at 0. Only capacitors take an initial value.
- When symmetry leaves part of a device out of the model, adapt `length` and the turns yourself: the solver does not know the
  missing part.
- A step applied to a loop of voltage sources and capacitors gives a first-step impulse current that grows as `1/dt`; a
  current step into a winding or an inductor gives such a voltage. Ramp the source, or add the resistance the real
  circuit has.
- **The step must resolve the ringing of a capacitor with the windings and inductors, period about `2 pi sqrt(L C)`: at least 25 steps
  per period, 50 for about 2 %.** In a series R-L-C circuit at damping ratio 0.1, started by a voltage step, the largest current
  error with BDF2 is 0.60, 0.29, 0.09 and 0.02 of the peak at 6, 12, 25 and 50 steps per period. With less damping the phase error grows with
  every period: without any, 0.63 of the peak after six periods at 25 steps.
- `CircuitStepWarning` names the capacitor, the period, the error and the step to use when the ringing makes a current wrong by 5 % of its
  largest value or more, once per solve; the result is not changed. The error is computed, not assumed: the ringing modes of the coupled
  system are integrated exactly from the force that the computed solution satisfies, within each run of steps with the same diode and switch
  states. In 16 R-L-C runs (damping ratio 0.02 to 0.7, 6 to 50 steps per period) it agreed with the closed form within 0.01 wherever the error was below 1. A ringing that nothing
  excites, a slow source or a parasitic capacitor, does not raise it. Eddy currents enter with their response to one step size, and an error
  carried over from before a change of diode or switch states is not counted.
- An overdamped circuit has a fast start: resolve its short time constant (E2, damping ratio 3).
- macOS and Windows were not measured.
