# Circuits coupled to a 2D rotating machine

**English** | [한국어](../../locales/ko/pages/packages/galerkin/circuit_rotating_machine.md)

`galerkin.circuit_rotating_machine` solves a machine with a turning rotor and a lumped circuit together, in SI units. The
machine is that of [2D rotating machines](rotating_machine.md): two meshes that meet on a sliding circle, linear materials,
magnets, windings and solid conductors on either side. The circuit is that of
[circuits coupled to 2D eddy currents](circuit_eddy_current.md): resistors, inductors, capacitors, sources, diodes and timed
switches. Use it for a generator on a rectifier, a drive in block commutation, or a cage whose end rings have a resistance and
an inductance. For one resistance per winding the machine solver alone is enough. As a document:
[the `circuit` block of `em.rotating_machine2d`](../simcase/em_rotating_machine2d.md#circuit).

```python
import numpy as np
from galerkin.circuit_eddy_current import Circuit, Diode, FieldBranch, Resistor
from galerkin.circuit_rotating_machine import solve_circuit_rotating_machine
from galerkin.mesh import Mesh, disk_mesh, layered_annulus_mesh

n, mm = 48, 1e-3                                                  # nodes on the sliding circle
rotor = disk_mesh([20*mm, 24*mm, 25*mm], [4, 2, 1], n, ["iron", "magnet", "rotor_gap"], diagonals="alternating")
ring = layered_annulus_mesh(25*mm, [26*mm, 30*mm, 40*mm], [1, 2, 3], n, ["stator_gap", "band", "yoke"],
                            diagonals="alternating")
x, y = ring.nodes[ring.triangles].mean(axis=1).T
side = np.floor(np.mod(np.arctan2(y, x), 2*np.pi)/(np.pi/2)).astype(int)
regions = np.where(ring.regions == 1, 3 + side, ring.regions)     # the band as four coil sides
stator = Mesh(ring.nodes, ring.triangles, ring.boundary, ring.boundary_edges, regions,
              ring.region_names + [f"side{k}" for k in range(4)])


def remanence(x, y):                                              # T, radial, four poles
    angle = np.arctan2(y, x)
    return 1.2*np.cos(2*angle)[:, None]*np.stack([np.cos(angle), np.sin(angle)], axis=1)


air = dict.fromkeys(["rotor_gap", "stator_gap", "band"] + [f"side{k}" for k in range(4)], 1.0)
steps = np.arange(n + 1)
result = solve_circuit_rotating_machine(
    rotor, stator, time=np.linspace(0.0, 0.04, n + 1), rotor_angle=2*np.pi/n*steps,        # one pitch per step
    relative_permeability={"iron": 1000.0, "yoke": 1000.0, **air}, length=0.05,
    integration_annulus_radii=(24*mm, 26*mm), permanent_magnet={"magnet": (remanence, 1.05)},
    windings={"a": {f"side{k}": 10.0*(-1)**k for k in range(4)}}, prescribed_magnetic_vector_potential={"outer": 0.0},
    initial_state="magnetostatic",
    circuit=Circuit([FieldBranch("a", "x", "0"), Resistor("load", "y", "0", resistance=1.0),
                     Diode("d", "x", "y", resistance=0.01, blocking_resistance=1e6, electric_potential=0.7)]))
print(result.current["load"].max(), result.torque.min())             # A, N m
```

## Formulation

The field equations are those of the [machine solver](rotating_machine.md#formulation) and the circuit equations those of the
[circuit solver](circuit_eddy_current.md#formulation), with the same difference quotient for every time derivative. A step is one
linear system for both; there is no iteration between two solvers. Each side's interior is factorized once per step coefficient.
At every rotor position the dense system of the circle is solved for the history and for a unit drive of each branch, which
gives the small circuit system of that position.

**Signs.** Angle, speed and torque are counter-clockwise positive. A branch current flows along +z where the turns are positive.
Every element absorbs `v i`; in motor operation the windings absorb power, and the torque has the sign of the speed.

**Conducting regions without a branch are shorted.** A region with an `electrical_conductivity` is one solid conductor. If a
`FieldBranch` names it, it belongs to the circuit. **If none does, its longitudinal field is 0: ideal end rings of no
resistance.** This differs from the solvers for meshes at rest, which demand a branch for every conductor. Connect the bars
of a cage through resistors and inductors when its end rings matter.

A winding on the rotor in the circuit stands for ideal slip rings: brushes and commutators are not modelled.

## Inputs

`rotor_mesh`, `stator_mesh`, `relative_permeability`, `length`, `integration_annulus_radii`, `permanent_magnet`,
`electrical_conductivity`, `prescribed_magnetic_vector_potential` and `time_integration` are those of
[`solve_rotating_machine`](rotating_machine.md#inputs). The others:

| Argument | Meaning |
|---|---|
| `circuit` | a `galerkin.circuit_eddy_current.Circuit`; its [elements](circuit_eddy_current.md#inputs) |
| `windings` | `{winding: {region: signed turns}}`; each needs exactly one `FieldBranch` and has no resistance of its own |
| `time` | (S+1,) s, uniform; switch instants lie on it |
| `rotor_angle` | (S+1,) rad or a callback `t -> rad`, whole pitches `2 pi / N` |
| `initial_state` | `"rest"` (`A = 0`; the magnets' field then rises in the first step) or `"magnetostatic"` (the field of magnets and walls at `time[0]` with every winding current 0) |

The meshes hold the whole machine. There is no sector model and no scaling factor for one.

**The step and the pitch.** The rotor turns by whole pitches, so a step cannot be shorter than the time of one pitch: `2 pi / N`
over the speed. A converter that switches faster needs more nodes on the circle, and the cost of a step grows with them.

- A rotor that is held for some steps and then turns on in the same direction is refused with the pitch in the message. Such a run puts
  the whole change of flux into the turning steps, and its currents are wrong by multiples of their size
  ([numbers](rotating_machine.md#limits)). Angles do not show whether a rotor really stopped. **A slow start from rest is
  refused too**, when the rotor stands between its first pitches. There is no restart that takes over currents: every run begins with all
  winding currents 0, so a run cannot be split at an instant at which they flow.
- A changing number of pitches per step, a reversal included, gives one `CircuitRotorStepWarning`: the speed is stepped, and so is the
  induced voltage.

## Results

`CircuitRotatingMachineResult` holds the field arrays, `torque`, `joule_power` and `magnetic_energy` of the
[machine solver](rotating_machine.md#results) and the element and node quantities of the
[circuit solver](circuit_eddy_current.md#results), all read-only over `time`. Two fields need care:

- **`coupling_work` (J per step) is not the work of the physical torque.** It is the work done through the sliding circle in the discrete
  equations, and it holds the time scheme's own damping of a field that turns through the mesh. For the slotless generator SL, shorted
  through 1 Ω, over half a turn at N = 96, it is **−0.650 J with backward Euler and −0.0616 J with BDF2, while torque times angle
  is −0.0556 J**. It closes the discrete energy identity to rounding (M6), which checks the equations and not the accuracy. Use
  `torque` for mechanics.
- `numerical_dissipation` (J per step) is the supplied energy less losses, the change of the stored energies and torque times angle. It is
  what the step size and the mesh lose, and can have either sign.

**Interrupted currents** are refused as [for a mesh at rest](circuit_eddy_current.md#diodes-and-switches). With a turning rotor the rule measures the
energy of the winding currents alone, with the rotor standing where the switch opens: the magnets neither hide an interruption nor
cause a refusal. Because the step is tied to the pitch, two cases matter here:

- **A breaker that opens near a natural zero of the current can be refused**, at the nearest grid point as well: the rule ignores a
  current only below 0.1 % of its largest value. SL on 1 Ω, N = 96, opened at the grid point nearest to a zero, at 0.7 % of the peak, was
  refused. Give the rest of the current a path. A resistance across the winding must be small enough for `L/R` not to be shorter than about 1/240 of
  a step; here 30 Ω was accepted and 40 Ω refused. A diode also works, but shorts the winding in every other half-wave.
- **A cut can pass when the circuit's own `L/R` is shorter than about 1/40 of the step** and the current is driven by the rotation. SL
  opened at the crest was refused with 1 and 2 Ω in series and accepted with 5 Ω and more. The energy in question is small, 0.5 % of one step's heat at 5 Ω, but the
  voltage across the switch then means nothing.

## Validation

Gates were registered before the code. The interruption rule was amended three times during the work, the last time after the
first judged run and an independent review; M9 and M11 were then judged again, with the same verdicts. Linux container, one BLAS thread, OpenBLAS Haswell and SkylakeX kernels; the larger value is given. Tests:
`tests/galerkin/test_circuit_rotating_machine.py`.

**A slotless linear machine is a lumped one.** With a round gap and linear iron its windings obey `Psi = L i + Psi_m(angle)` with constant
`L`, so the same circuit can be stepped without a field. That reference is written in the tests with its own nodal equations
and finds the diode states by trying all of them.

The cases use the slotless 4-pole machine SL of the [machine page](rotating_machine.md#validation) at 50 Hz electrical, one pitch per
step, alternating meshes. **G1**: SL on 1 Ω and 1 mH. **G3**: SL with three phases in star on a diode bridge, 10 Ω and 200 µF.
**S6**: the same machine on six switches with freewheeling diodes, 8 V, 120° blocks locked to the rotor, 0.5 Ω and 1 mH per phase. **IM**: a
solid copper rotor in a three-phase winding fed through R and C at 12.5 % slip. **CB**: two copper bars joined by an end ring of R and L.

| Id | Check | Gate | Measured |
|---|---|---|---|
| M0 | Nine runs of the circuit solver for meshes at rest, before and after | identical bytes | met |
| M1 | The machine solver on the same grid: SL shorted through 1 Ω, SL and a copper rotor on given currents, SL open from the magnetostatic start, bars on voltages; fields, currents, voltages, linkages, torque, loss, energy | ≤ 1e-10 | 5.9e-13 |
| M2 | G3 and S6 against the lumped machine in the same steps, one period: currents and node voltages; diode states | ≤ 1e-9; the same | 7.6e-11; the same (12 and 25 changes) |
| M3 | G1 against the closed-form phasor, N = 192: current amplitude; mean torque; order of the amplitude 96 → 192 | ≤ 5e-3; ≤ 1e-2; ≥ 1.7 | 9.1e-4; 4.1e-4; 1.95 |
| M4 | Phase currents against the lumped machine in 64 times finer steps, N = 192, second period, largest difference over the peak: S6; G3 | ≤ 3e-2 | 8.9e-3; **G3 0.40: registered, not met** |
| M5 | IM against the Bessel closed form of all space harmonics, N = 96; 192: phase current; mean torque | ≤ 1e-2; ≤ 2e-2 | 2.4e-3, 2.4e-3; 5.9e-4, 3.0e-4 |
| M6 | The exact power identity of the discrete equations, `coupling_work` included, both schemes: G1 with a conducting sleeve, G3, S6, CB; sum and each step | ≤ 1e-11 of the largest energy | 3.5e-14 |
| M7 | Sum of `numerical_dissipation` over the heat, second period, N = 192, BDF2: G1; G3 | ≤ 1e-2 | 2.2e-3; **G3 1.7e-2: registered, not met** |
| M8 | Reactions of the two sides on the circle, equal and opposite | ≤ 1e-10 | 1.5e-13 |
| M9 | Interrupted currents: S6 with and without its freewheeling diodes; a salient rotor at its largest and smallest inductance, with and without one | accepted; refused by name | met |
| M9 | A current that rises while an unrelated switch opens: accepted, and equal to the run in which that switch stays closed | ≤ 1e-10 | backward Euler 7.6e-16; **BDF2 2.6e-2: registered, not met** |
| M9 | A resistance across an interrupted winding with `L/R` down to 1/50 of a step; at 1/1000 | accepted; refused | met |
| M10 | A held rotor; a reversal and a ramp; uniform rotation and rest | refused; one warning; silent | met |
| M11 | Injected faults: response of the previous position, rotor branches not turned, length dropped, magnet missing at the start, sign of the reaction; no trial step in the interruption rule | each ≥ 10 times its gate; S6 refused | ≥ 2e7 times; refused |
| M12, M13 | Identical bytes in one process and a fresh one; refusals by name | met | met |

The causes of the misses were found after the result (*post hoc*); no gate was changed.

- *G3's current (M4) and energy (M7).* The capacitor rings with the windings at a period of 0.69 ms, 3.3 steps at N = 192. The step does not resolve it. The
  difference is the step's and not the field's: the lumped machine in the same steps agrees to 9.2e-11, and its own error falls as
  0.40, 0.39, 0.20, 0.086, 0.023, 0.005 with 1, 2, 4, 8, 16 and 32 steps per pitch. Without the capacitor M7 is 7.8e-4 and M4 3.1e-2, still
  just above its gate. **Compare the period of `sqrt(L C)` with the step before you trust the ripple of a rectifier.**
- *The comparison with a switch that stays closed (M9).* The registration overlooked that an opening switch restarts BDF2 with a
  backward-Euler step. Here the source jumps in that very step, and the two schemes answer differently.

Reported, not gated: ngspice 42 on G3's lumped model, with the same piecewise linear diodes, is within 1.3e-3 of the peak of the finely stepped reference of M4. A step of G3 takes 4.1, 14.7 and 69 ms at N = 96, 192 and 384; SL on one resistance takes 0.18 s where the machine
solver takes 0.15 s. The kept responses of w branches take about `8 N² w` bytes over a full turn.

No machine program was compared.

## Limits

- Everything of the [machine solver](rotating_machine.md#limits) and the [circuit solver](circuit_eddy_current.md#limits): linear materials, given motion, no
  skew or end effects, whole pitches, uniform steps, switches at given instants.
- **The step must resolve the ringing of a capacitor with the windings, period about `2 pi sqrt(L C)`: at least 25 steps.** With the 3.3 steps of
  G3 at N = 192 the phase currents were wrong by 0.40 of their peak (M4). One step is one pitch, so this needs more nodes on the sliding
  circle. `CircuitStepWarning` says so, as in the [circuit solver](circuit_eddy_current.md#limits).
- **Pulse-width modulation** is practical only when its period spans several pitches.
- A switch in series with a solid conductor is not checked for an interrupted current: the conductor keeps its flux by eddy currents.
- macOS and Windows were not measured.
