# Circuits coupled to 2D transient eddy currents

**English** | [한국어](../../locales/ko/pages/packages/galerkin/circuit_eddy_current.md)

`galerkin.circuit_eddy_current` solves a lumped circuit and a 2D transient magnetic field together: linear resistors,
inductors, capacitors, voltage and current sources, joined at named nodes to the windings, coils and solid conductors of a
field model. The field is that of [2D transient eddy currents](transient_eddy_current.md): planar `A_z` over a model
length, or axisymmetric `A_phi` over the full revolution, on P1 triangles, in SI units. Use it for a coil in a
resonant circuit, a transformer with loads, or busbars fed through a filter. For one resistance per coil the existing
solver is enough.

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

## Limits

- Linear elements only: no diodes, switches, controlled sources or mutual inductance between lumped inductors. No SPICE
  netlists.
- P1 triangles, linear constant materials, uniform time steps; no motion, and no 3D.
- Winding and inductor currents start at 0. Only capacitors take an initial value.
- When symmetry leaves part of a device out of the model, adapt `length` and the turns yourself: the solver does not know the
  missing part.
- A voltage step on a loop of voltage sources and capacitors gives an impulse current that grows as `1/dt`; a current step
  into a winding or an inductor gives such a voltage. **With the default `"bdf2"` a false impulse of the opposite sign follows
  in the second step.** In units of the exact impulse over one step (`C V/dt`, `L I/dt`) the two steps are 1 and −0.5 for a
  step at `time[0]`, constant sources included, and 1.5 and −0.5 for a later one. The `electric_power` of the second step has the
  wrong sign, and after a step at `time[0]` the current summed over the steps gives half of the charge; the capacitor
  voltage and the flux linkage themselves are right. `"backward_euler"` gives 1 and 0. Use it for such circuits, ramp the source over
  several steps, or add the resistance the real circuit has.
- An overdamped circuit has a fast start: resolve its short time constant (E2, damping ratio 3).
- macOS and Windows were not measured.
