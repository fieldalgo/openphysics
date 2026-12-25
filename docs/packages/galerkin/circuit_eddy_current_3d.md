# Circuits coupled to 3D transient eddy currents

**English** | [한국어](../../locales/ko/pages/packages/galerkin/circuit_eddy_current_3d.md)

`galerkin.circuit_eddy_current3d` solves a lumped circuit and a 3D transient magnetic field together, in SI units. The field model is
that of [3D transient eddy currents](transient_eddy_current_3d.md): the modified vector potential on lowest-order Nédélec tetrahedra,
linear materials. The circuit is that of [circuits coupled to 2D eddy currents](circuit_eddy_current.md): resistors, inductors,
capacitors, sources, diodes and timed switches. Use it for a transformer or an inductor in a converter, or for busbars fed through a
filter, when a plane or axisymmetric model does not do. Like the 3D engine it is an **internal module**, not part of `galerkin`'s
public API. As a document: [the `circuit` block of `em.transient_eddy3d`](../simcase/em_transient_eddy3d.md#circuit).

```python
import numpy as np
from galerkin.circuit_eddy_current import Circuit, Diode, FieldBranch, Resistor, Switch, VoltageSource
from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
from galerkin.eddy_current3d import StrandedCoil
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import box_mesh

mesh = box_mesh(1.0, 1.0, 1.0, 5, 5, 5)                                     # m


def turns(p):                                                              # 100 turns around z: T, J = curl T, per ampere
    x, y, z = np.abs(p - 0.5).T
    return np.stack([0*x, 0*x, 500*np.clip(0.5 - np.maximum(np.maximum(x, y), z), 0.0, 0.2)], axis=1)


time = np.linspace(0.0, 0.02, 101)                                         # s
gate = dict(resistance=0.01, blocking_resistance=1e6)                      # Ohm
result = solve_circuit_eddy_current_3d(
    mesh, time=time, flux_walls=["x0", "x1", "y0", "y1", "z0", "z1"],
    coils={"w": StrandedCoil(curl_current_density(mesh, turns))},
    circuit=Circuit([VoltageSource("v", "s", "0", electric_potential=10.0),
                     Switch("q", "s", "x", time=[time[50]], closed=True, **gate), Diode("d", "0", "x", **gate),
                     Resistor("r", "x", "y", resistance=1.0), FieldBranch("w", "y", "0")]))
print(result.current["w"].max(), result.current["w"][-1])                  # A
```

## Formulation

The field equation, the gauge and the unit potentials are those of the [3D engine](transient_eddy_current_3d.md#formulation); the circuit
equations, signs, diodes, switches and the restart after an event are those of the [2D page](circuit_eddy_current.md#formulation). The branches are

```text
stranded coil:    v = dPsi/dt,          Psi = b^T A,   b the load of the coil's current density per ampere
solid conductor:  i = G v + d^T M_sigma dA/dt,         d the edge values of grad phi0,  G = d^T M_sigma d
```

Every time derivative is the same difference quotient, so a step is one linear system for field and circuit.

**Three rules of its own.**

- **A coil's own `resistance` must be 0.** Put a `Resistor` in series with its `FieldBranch`.
- **Conductors that share a node are refused.** They are one body, and its conductance is no longer one number per conductor. The engine without a
  circuit accepts them.
- **A current source cannot drive a conductor whose current has no way back.** Between flux walls that nothing joins, the currents of the
  conductors and coils add up to zero ([the way back of a conductor's current](eddy_current_3d.md#the-way-back-of-a-conductors-current)). When the current sources
  allow no currents that satisfy this and Kirchhoff's current law, the solve is refused. A voltage source is accepted: the current is then 0.
  Where current sources alone drive such conductors, with opposite currents, only differences of their voltages have a value. The common part is held at 0, as in the engine without a circuit:
  two posts between the same walls get opposite voltages. `vector_potential` keeps the gauge of the solve, in which the better conductor's node is at 0. Anything else that joins their nodes, such as a resistor to ground, fixes it instead.

A conducting body that is not named among the `conductors` carries its eddy currents and needs no branch. It may have a hole, like a ring.
Where such a body touches a wall that varies in time, the wall sets its electric field: it is not an insulated body there.

**Holes through the mesh.** A void shaped like a ring leaves the field matrix singular. A coil whose current goes through it has no finite inductance, as around a core
of infinite permeability, and is **refused by name with its ampere-turns** before anything is factorized. Mesh the void with its material; if coils in series
cancel there, give them as one coil with the sum of their current densities. Other
problems on such a mesh are solved. The test reads the faces of the mesh in integers and takes 0.7 s for 138,861 edges with the default `tree="bfs"`. With `"dfs"` it can take much longer: 11 s instead of
0.2 s on an unstructured mesh of 48,033 edges. As a safety net every field solve must reach a relative
residual of 1e-3, or the run stops with `CircuitFieldSolveError`; sound models stayed below 4e-12, and
[large permeability ratios](magnetostatics_3d.md#holes-through-the-mesh) cost digits.

**Poor conductors and slow steps.** The part of A that is a gradient inside a conductor has no flux density; only the conductivity term of the equations fixes it, and
that term can be smaller than the rounding of the rest. It decides the electric field and the Joule power there. After every solve the net current into each node of the
conductors is therefore checked by itself, and where it is off by more than 1e-12 of its terms this part is solved for alone. If that does not reach
1e-12, a `ConductorPotentialWarning` says how far it got. On the 1,687 of 1,817 random problems that it solves,
with conductivities from 1e-12 to 1e12 S/m and steps from 1e-12 to 1e9 s, the vector potential of all but three was within 1e-6 of a reference in extended precision. Those three were
within 2e-5, with a relative permeability of 1e8 or more on elements whose sizes differ by 1e4.

Very poor conductors can still be refused, `factorizations="one"` much sooner than `"two"`.

**Limits.** `magnetic_energy` is half the integral of `nu |B|^2`. Until 2026-12-24 it was `1/2 a^T K a`, which cancels where the gradient part of A is much the largest: in a solid conductor whose
conductivity varies inside it, under a steady voltage for thousands of time constants. There it could be wrong by any factor and negative. The flux density lost digits in the same way, only later. Where that rounding could be more than 1e-9 of the
largest, the flux density of the step is now computed again from the electric field and the coil currents, without the gradient. On 4,000 random problems all are within 1e-6 of a reference in extended precision; before, 343
were not. Coils that lead each other's current back beside a poor conductor
give a `ConductorPotentialWarning`: each branch is solved for alone, and their fields then nearly cancel. Give such coils as one coil with the sum of their current densities. On the same problems, with coils from wall to
wall, coils cut by symmetry planes and posts that lead a coil's current back, no answer that was right before is wrong or refused. The vector potential
kept 7 digits up to a ratio of 1e8 between elements and 5 up to 1e12; where conductors that touch are further apart, a `ConductorPotentialWarning` says so. At steps where the electric field has nearly died out, it is accurate relative to its largest value of the run, not to itself.

## Inputs

| Argument | Meaning |
|---|---|
| `time`, `time_integration` | (S+1,) s, uniform, switch instants on it; `"bdf2"` or `"backward_euler"` |
| `circuit` | a `galerkin.circuit_eddy_current.Circuit`; its [elements](circuit_eddy_current.md#inputs) |
| `coils` | `{name: galerkin.eddy_current3d.StrandedCoil}`: a divergence-free current density per ampere where `sigma = 0`; `curl_current_density` makes one |
| `conductors` | `{name: galerkin.eddy_current3d.Conductor}`: regions and two terminals on flux walls |
| `electrical_conductivity`, `relative_permeability`, `flux_walls`, `wall_vector_potential`, `tree`, `space` | as in the [3D engine](transient_eddy_current_3d.md#inputs) |
| `factorizations` | `"two"` (default) or `"one"`, below |

Each coil and each conductor needs exactly one `FieldBranch`.

Boundary faces that lie on other boundary faces without sharing their nodes warn as in the
[time-harmonic engine](eddy_current_3d.md#boundary-faces-that-share-no-nodes) (`CoincidentBoundaryFacesWarning`).

## Results

`CircuitEddyCurrent3DResult` holds read-only arrays over `time`: `vector_potential` and `electric_field` (edge values), `magnetic_flux_density` per
tetrahedron, `joule_power` of all conducting bodies, `magnetic_energy`, and the element and node quantities of the
[2D page](circuit_eddy_current.md#results). `factorization_count` and `iteration_count` tell what the field solve took. With walls that vary in
time, `numerical_dissipation` also holds the work done through the walls.

## Cost

A sparse LU of the field matrix dominates. Box with a conducting block, one thread, 15 GB container:

| Cotree unknowns | One factorization | One solve | Peak memory of the process |
|---|---|---|---|
| 3,732 | 0.16 s | 1.8 ms | 0.12 GB |
| 10,835 | 1.8 s | 15 ms | 0.30 GB |
| 31,755 | 24 s | 66 ms | 1.1 GB |
| 56,058 | 94 s | 0.18 s | 2.6 GB |
| 109,228 | 26 min | 1.1 s | 11.2 GB |

**Beyond about 50,000 unknowns the direct solver stops being practical**: twice the unknowns took 16 times the time and four times the memory, and the default needs two
factorizations. The two largest were measured while other jobs used the machine's remaining cores.

The table is of the factor used until 2026-12-24. Since then SuperLU's symmetric mode is on, and it stores a third to a sixth
of the entries: on a box with a conducting block, 0.24 s instead of 1.75 s at 11,232 cotree unknowns and 2.5 s at 31,212. The larger
sizes were not measured again.

- `factorizations="two"` keeps one LU for backward Euler and one for BDF2: diodes and switches change between them at every event.
- `"one"` keeps the first only and uses it to precondition conjugate gradients for BDF2, to a relative residual of 1e-12. Without rounding 12 iterations are enough
  on any mesh. With element volumes that differ by a factor of 1e8, 13 were seen, and some steps ended in `CircuitFieldSolveError`: use `"two"` there. The transformer of the validation (12,755 unknowns, 200 steps) took 37 s and 0.69 GB instead of 12 s and 0.81 GB. It pays when
  the second factor does not fit into memory, or when a run has few steps.
- The interruption rule's trial step is always solved that way (at most 42 iterations in the validation), so no circuit needs a third
  factorization. A solve that does not reach its tolerance stops the run with `CircuitFieldSolveError`.
- The loop keeps `A` and `dA/dt` of every step: 16 bytes per edge and step, 0.37 GB per 100 steps on 234,000 edges.

**If the field were solved iteratively**, the tolerance would reach the circuit. On a small wire model a relative residual of 1e-8 changed the current by
1.4e-10 and the energy identity by 1.5e-10, and 1e-6 by 5.6e-8 and 5.4e-8. These are values of one mesh, not bounds.

## Validation

Gates were registered before the code, most of them after a trial with a prototype. Linux container, one BLAS thread; the larger
value of the OpenBLAS Haswell and SkylakeX kernels. Tests: `tests/galerkin/test_circuit_eddy_current3d.py`.

**A1**: a toroid coil in air. **A2**: two toroid coils (coupling 0.93), a half bridge on the first, a diode bridge with R and C on the second. **W**: a
solid copper wire with a coaxial return, 1 V through R and C. **T**: such a wire on 1 V inside a stranded toroid of 100 turns on a resistor. **B**: two copper
posts between walls inside two toroid coils. Models of coils in air are `Psi = L i` and are compared with a stepper written in the tests that has no
field. The currents of W and T are inverse Laplace transforms of closed forms. In T the coil changes the wire's current by 32 % at 0.1 diffusion
times: a one-way coupling would fail.

| Id | Check | Gate | Measured |
|---|---|---|---|
| V0 | The circuit loop, the machine module and the 3D engine are not edited; ten runs of them | identical bytes | met |
| V1 | The 3D engine on the same grid: A1, W by voltage and by current, T open; fields, currents, voltages, loss, energy | ≤ 1e-10 | 3.8e-12 |
| V2 | A1 with switch and diode, A2, against lumped coils: currents, node voltages; diode states | ≤ 1e-9; the same | 3.2e-10; the same (7 and 30 changes) |
| V3 | W against the closed form at 0.1, 0.5, 1, 2 diffusion times, over the peak | ≤ 2e-3 | 6.6e-4 |
| V3b | Its order in the mesh; in the step | ≥ 1.5; ≥ 1.8 | 2.11; 2.02 |
| V4 | T: wire at 0.1, 0.5, 2 diffusion times; coil at 0.5 and 2; coil at 0.1 | ≤ 2e-3; ≤ 5e-3; ≤ 2e-2 | 6.3e-4; 1.6e-3; 1.05e-2 |
| V4c | T with the winding sense reversed: the same wire current, the opposite coil current | ≤ 1e-10 | 0 |
| V5 | The exact power identity of every step, W, T, A2, both schemes | ≤ 1e-11 of the largest energy | W, T 8.6e-14; **A2 2.9e-10: registered, not met** |
| V6 | Sum of `numerical_dissipation` over the heat, W, T | ≤ 1e-2 | 1.2e-3 |
| V7 | A cut coil and a cut wire; with a diode; a coil around a copper core that keeps the flux; an unrelated switch while the source falls; a commutation within the step | refused; accepted | met |
| V7 | A current that ramped walls drive, cut, `L/R` of 1/10 step; 1/100 step | refused; accepted | **both accepted: registered, not met** |
| V7b | The trial step by conjugate gradients against a factorization | ≤ 1e-6 | 1.6e-8 |
| V8 | `"one"` against `"two"`, W with switch and diode: currents; identity | ≤ 1e-10; ≤ 1e-11 | wire 2.1e-11, **resistor and diode 2.8e-10; 3.5e-11: registered, not met** |
| V9 | GetDP 3.2.0 on W's mesh with its own circuit equations, backward Euler, every step (stored values) | ≤ 1e-8 | 4.8e-13 |
| V10 | Injected faults: coil's reaction, sign of the induced current, conductance, unconverged trial, a wrong BDF2 coefficient, too few iterations | each ≥ 10 times its gate; order < 1.5; named error | ≥ 19 times; −5.8; met |
| V11, V12 | Identical bytes in one process and a fresh one; refusals by name | met | met |
| V13 | Reciprocity of B's four branches: unit responses at three coefficients; currents of exchanged branches | ≤ 1e-10 | 6.5e-15; 4.8e-14 |
| V14 | A ring void: a coil through it; a coil beside it and a post, unit responses against a solve without a gauge; between two trees; a conducting ring driven by walls, likewise | refused; ≤ 1e-8; ≤ 1e-10; ≤ 1e-8 | met; 1.1e-14; 2.2e-13; 5.4e-13 |
| V14 | Number of holes of seven meshes, 0 to 2; both checks switched off | exact; ≥ 10 times wrong | met; −1.7e7 H instead of 1.1e-7 H |
| V15 | A void in the bore of a coaxial coil, the model turned and scaled by 1e−6 and 1e6; an unstructured mesh; one turn through a void beside 1e8 turns elsewhere; two coils whose links cancel, as one coil | solved, ≤ 1e-10; solved; refused; ≤ 1e-8 | 8.1e-15; met; met; 1.6e-15 |
| V16a | Poor conductors, 1,817 random problems, two processor settings: the vector potential against a reference in extended precision, or a warning | ≤ 1e-6 of the largest | 1,684 of 1,687 answered; **three up to 1.8e-5: registered, not met** |
| V16b | The same: terminal currents and magnetic energy against those before the change | ≤ 1e-7 | **currents 8.1e-5, energy a factor of 4: registered, not met** |
| V16c | The same: net current into each node of the conductors, at every instant; Joule power | ≤ 1e-9 of its terms; ≤ 1e-6 | **above 1e-6 at an instant of 104 problems, 9.1e-9 of the largest of the run; 1.4e-6: registered, not met** |
| V16d | The same, and 493 with other walls and touching walls: problems answered before that are refused | 0 | 0 |

V14 was registered after an independent review had found that a coil through a hole gave such a value without an error, V15 after its
re-check had found that the first form of the test refused sound models.

The causes of the misses were found after the result (*post hoc*); no gate was changed.

- *Identity and currents (V5, V8).* The field's part of the identity holds to 2e-14. The rest is the rounding of the small circuit system. In A2 the solver
  first assumes every diode blocking, which puts the coil's current through the blocking resistance; with 1e4, 1e6 and 1e8 Ohm the identity is off by 2e-13, 3e-10 and
  2e-8. In V8 the node voltages across a resistance of 1.7e-7 Ohm round: two elements in series differ by 1.5e-10 in the run without conjugate gradients too.
- *Poor conductors (V16).* The three potentials belong to a relative permeability of 1e8 or more on elements whose sizes differ by 1e4: the digits are lost in the curl-curl part. The
  currents differ because those before the change were wrong; the new ones are within 2e-11 of the reference. The energy before the change had lost its digits, as under Limits above. The net currents
  are off where the electric field has nearly died out and is the rounding of the difference of two potentials.
- *Ramped walls (V7).* The field counts as one group, and the walls' own field is most of its energy. **A cut of a current that varying walls drive is not
  detected.** Look at the current itself: `numerical_dissipation` holds the walls' work and does not show the cut. For a circuit with `L/R` below about 1/40 of a step the trial would miss it as well, because it holds the walls still.

The registration expected a conductor with a hole to be refused; it is solved. A square ring in a field that rises by 1 T/s dissipates 3.8 % more than
an independent 2D solution (895 W) on cells of 0.1 m, 10.6 % on 0.2 m.

## Limits

- Everything of the [3D engine](transient_eddy_current_3d.md#limits) and the [circuit solver](circuit_eddy_current.md#limits): linear constant materials, no motion, uniform steps, a start
  from rest, switches at given instants. No saturable iron.
- The interruption rule sees the field as one group: a small coil cut beside a large flux, or a current driven by varying walls, passes. Check
  `numerical_dissipation` for the first and the current itself for the second.
- A capacitor rings with the coils at a period of about `2 pi sqrt(L C)`; give it at least 25 steps. `CircuitStepWarning` says so
  when the ringing spoils a current, as for the [2D solver](circuit_eddy_current.md#limits).
- macOS and Windows were not measured.
