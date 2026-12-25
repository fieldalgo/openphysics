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
[2D magnetics](workspace.md#2d-magnetics) page opens, edits values of and runs both types.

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
poles (N = 192), swept over one cogging period. Its peak cogging torque is 0.273 N m, and zero at 0°, 7.5° and 15° as
its symmetry requires. The peak converges to about 0.271 N m ([mesh convergence](#mesh-convergence-of-the-cogging-torque)).
**The example's answer has changed twice:** until 2026-12-24 it had a quarter of its radial divisions and gave 0.322 N m, 19 % too high;
until 2026-12-23 the page gave 0.730 N m, which was wrong ([cell diagonals](#cell-diagonals)).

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
- **Divisions.** `angular_divisions` N (at least 12, even unless `cell_diagonals` is `"one_direction"`) is the number of
  nodes around every ring. `radial_divisions` is per layer.
- **Cell diagonals.** `cell_diagonals` says how the quadrilaterals between the rings are cut into triangles:
  `"alternating"` (the default) or `"one_direction"`; see [below](#cell-diagonals).
- **Air at the circle.** The layer at the sliding circle is air on each side: no sectors, μr = 1, σ = 0 (the
  engine's rule).
- **Sectors.** A sector takes the elements whose centroid angle lies within `centre ± width/2`. The other elements
  take `remainder` (default: the layer name). Sectors that fill the whole ring leave no remainder, which is refused: give all but
  one, and name the last one as `remainder`.
- **Repeats.** `repeat: {count, step, alternate}` makes copies `<name>0`, `<name>1`, …; with `alternate`, a
  magnet's copies alternate their sign.
- **Region names.** They are unique across rotor and stator.
- **Meshes.** Galerkin's `disk_mesh` (rotor) and `layered_annulus_mesh` (stator) with the same N, regions renamed
  per element. `simcase.machine_meshes(doc)` returns them, and `simcase.solve_rotating_machine2d(doc, meshes)`
  solves on them. The divisions of `geometry.machine` set the meshes; a key in `mesh` is refused (`E-KEY-UNKNOWN`).
- **Rotor disk only.** A rotor with a bore is not taken.

### Cell diagonals

With `"alternating"` neighbouring quadrilaterals are cut along opposite diagonals, and the mesh is its own mirror image
about every node line, and about no other line. With `"one_direction"` all are cut the same way; the mesh then has a handedness, and the torque
carries an offset that a symmetric machine does not have. The coarse cogging machine (m3), the example with a quarter of its radial divisions, on both, in N m:

| `cell_diagonals` | 0° | 1.875° | 3.75° | 5.625° | 7.5° | 9.375° | 11.25° | 13.125° | 15° |
|---|---|---|---|---|---|---|---|---|---|
| `"one_direction"` | 0.424 | 0.629 | 0.730 | 0.634 | 0.370 | 0.116 | 0.068 | 0.224 | 0.424 |
| `"alternating"` | 0.000 | 0.189 | 0.322 | 0.257 | 0.000 | −0.257 | −0.322 | −0.189 | 0.000 |

- **Documents from before 2026-12-23** were solved in one direction. Without the key they now give other torques; with
  `"cell_diagonals": "one_direction"` they give the old results, to the bit.
- **An odd N is refused** with alternating diagonals, because the pattern does not close around the circle. The number is not
  raised silently: rotor angles and speeds are whole pitches 360/N, so another N would move them off the grid.
- **The zero is exact** (to rounding) only when the machine is symmetric about node lines. For any other machine no exact
  cancellation is claimed.
- **`W-SECTOR-ODD-CELLS`: a sector, or a gap between two, of an odd number of cells.** Its middle is then no node line, and
  a symmetric machine gets a false torque on the alternating mesh too. The coarse cogging machine with magnets of 35.625° (19
  cells, centre 0.9375°) and slots of 13.125° (7 cells, centre 15.9375°) gives 0.080 N m at 0°, where it must be 0, a peak
  of 0.201 N m and a mean of 0.070 N m over a period; the co-energy gives a peak of 0.137 N m and
  −1e-5 N m at 0°. Magnets alone or slots alone
  are enough. The warning is at the layer's `sectors`, in `validate` and in the result, and the summary's `mesh` lists the
  layers as `odd_sector_layers`. Remedy: double `angular_divisions`, which makes every sector even and the torque at 0°
  zero. Or use the co-energy of a static sweep.
- **Fields** change little and are not always closer: the open-circuit field of the slotless machine at N = 192 is
  7.1e-4 from the closed form, against 5.6e-4 in one direction.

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

## Circuit

With `physics.<n>.circuit` the windings of `em.rotating_machine2d` are joined to a circuit of lumped elements, and
[`galerkin.circuit_rotating_machine`](../galerkin/circuit_rotating_machine.md) solves the field and the circuit together: a
generator on a rectifier, a drive in block commutation, a cage whose end rings have a resistance. The elements, their signs, the
refusals, the warnings and the circuit's arrays are those of [`em.transient_eddy2d`](em_transient_eddy2d.md#circuit).

```json
"windings": {"a": {"sides": {...}, "nodes": ["x", "0"]}},
"initial_state": "magnetostatic",
"circuit": {"elements": {
  "r": {"element": "resistor", "nodes": ["x", "y"], "resistance": "1 Ohm"},
  "l": {"element": "inductor", "nodes": ["y", "0"], "inductance": "1 mH"}}}
```

- Every winding gives `nodes`, [positive, negative], in place of `current`, `electric_potential` and `resistance`; its resistance is a
  resistor of the circuit. A conducting region joins the circuit with `conductors: {region: {"nodes": [...]}}` in place of
  `electric_field`; every other conducting region stays shorted.
- **Start.** `"magnetostatic"` is the field of the magnets with no current in any winding, a machine at open terminals until
  then. (Without a circuit it includes the currents of the drives at the first time.) From `"rest"` the magnets' field appears
  within the first step, and the voltages and currents of that step follow the step length; nothing warns of it.
- **Switches.** A current without another path is refused as `E-INTERRUPTED-CURRENT` at the switch. With a turning rotor a switch that
  opens near a zero crossing can be refused too; see [interrupted currents](../galerkin/circuit_rotating_machine.md#results).
- **Step.** Compare the period 2π√(LC) of a capacitor and the windings with the step before you trust a ripple.
- The layout is `em-rotating-machine2d-circuit-p1-rotor-stator-v1`. It has no `induced_voltage`: `electric_potential` of a winding is dλ/dt.
- `em.rotating_machine_static2d` refuses a circuit, and Studio does not run a document with one yet.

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
computes it. With `"one_direction"` [cell diagonals](#cell-diagonals) it carries the engine's mesh-orientation offset,
which falls with refinement (see the [engine's validation](../galerkin/rotating_machine.md#validation)), and the note
says so; flux linkages, voltages and fields carry no such offset. With alternating diagonals the offset is gone on
a machine symmetric about node lines whose sectors span even numbers of cells, but the torque of a slotted machine still needs
a finer mesh to settle: refine the angular **and** the radial divisions
([mesh convergence](#mesh-convergence-of-the-cogging-torque)); the run [says so](#a-mesh-too-coarse-for-the-torque). A static sweep has a second route without any false mean: the
torque is the difference of `magnetic_coenergy` over the difference of `rotor_angle` (rad), at constant current. The summary's
`mesh` gives `cell_diagonals`.

## Validation

`tests/simcase/test_em_rotating_machine2d.py` holds the checks registered before implementation (2026-12-21;
amendments A1 and A2 changed key forms only). (m1) is the engine's SL machine as a document at N = 192, turning at
50π rad/s, one pitch per step, one electrical period, open circuit, from the magnetostatic state. (m2) is (m1)
without the magnet, still, its winding driven by 1 V through 0.1 Ω. (m3) is the cogging example with a quarter of its radial divisions, as it was shipped until 2026-12-24. (m4) is (m1) at
N = 96, static, with 10 A over 24 angles. Measured on Linux, 2026-12-21, and again with alternating diagonals on
2026-12-23; no threshold changed. C1 to C3 were added that day, their gates set after a probe of the same case:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| M1 | `simcase.run`, `solve_rotating_machine2d` on the run's meshes, and the engine called with meshes and remanence the test builds itself from the same numbers, (m1)–(m4); the CLI's saved arrays | SHA-256 of every array identical | identical, all four; CLI identical |
| M2 | (m1)'s A at t0 against the SL closed form | max nodal error / max A ≤ 2e-3 | 7.14e-4 (one direction: 5.61e-4) |
| M3 | (m1)'s λ and back-EMF against the closed form (EMF from index 2) | ≤ 2e-3; ≤ 5e-3 | 3.65e-4; 1.06e-3 (peak 3.206 V) |
| M4 | (m2)'s current against (V/R)(1 − e^(−t/τ)), L from the static sweep at 1 A | ≤ 1e-4 of V/R at 1, 2, 5 τ | 3.84e-6, 2.82e-7, 1.55e-7 (L = 2.13198e-5 H; one direction: 2.13107e-5 H) |
| M5 | (m3)'s torque at 0° and 15° | ≤ 1e-8 of the peak | 1.4e-13 |
| M6 | the angles the engine receives; an off-grid speed or angle | bit for bit; `E-DOMAIN` with the nearest allowed value | equal; refused |
| M7 | the three magnet patterns and the alternating copies | bit for bit | equal |
| M8 | refusals: unequal sliding radii, a non-air layer at the circle, radii not increasing, N < 12, overlapping sectors, a duplicate region name, a winding on both sides, a voltage winding without R, a magnet without recoil permeability, a static document with `rotor_speed`, `geometry.components` on a machine type, no torque band; a band off the gap rings (the engine's words) | code and path | all 13 |
| M9 | (m1) at N = 96 twice in one process and once in a fresh process | bit-identical | identical |
| C1 | (m3)'s torque at 0°, 7.5° and 15°, and its odd symmetry about 7.5° | ≤ 1e-10 of the peak | 8.7e-14; 7.6e-14 |
| C2 | (m3) at N = 384, 3.75°: torque against the central difference of the co-energy | ≤ 1e-2 | 1e-4 (0.28274 against 0.28272 N m) |
| C3 | (m3) in one direction against the engine on uniform meshes | SHA-256 of every array identical | identical |

### Mesh convergence of the cogging torque

The coarse cogging machine, the example with a quarter of its radial divisions, with every division count, angular and radial, multiplied by 1, 2, 4 and 8. The co-energy column is a
second route through the same fields: the central difference of the co-energy over one pitch (N = 192: 1.875°; N = 384: 0.9375°;
N = 768: 0.46875°; N = 1536: 0.234375°) each side. It checks the torque formula, not the fields.

| N | Torque at 3.75° | Co-energy difference | From 0.271 |
|---|---|---|---|
| 192 (the example until 2026-12-24) | 0.3223 | 0.3211 | +19 % |
| 384 | 0.2827 | 0.2827 | +4 % |
| 768 | 0.2734 | 0.2736 | +0.9 % |
| 1536 | 0.2717 | 0.2719 | +0.3 % |

The changes are 0.040, 0.009 and 0.002 N m, so the limit is about 0.271 N m; the last digit is an extrapolation. At N = 768
and 1536 the largest value among the angles tried is also the one at 3.75°. In one direction the peak was 0.730, 0.431 and
0.327 N m at N = 192, 384 and 768. No outside tool has checked this value.
The example itself has N = 192 and four times the radial divisions of the first row: 0.2734 N m, +0.9 %, in half a second.

**Refine both directions.** With the angular divisions alone multiplied by 4 and 8 the peak goes to 0.331 and 0.332 N m, a
wrong limit 22 % too high: the layers stay one to four elements thick.

`tests/simcase/test_em_rotating_machine2d_circuit.py` holds the checks of the circuit, registered before its code (2026-12-23), measured
on Linux with two OpenBLAS kernels:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| D6 | a generator on R and L, a six-pulse rectifier, two rotor bars joined by an end ring, against the engine called with its own meshes and elements | SHA-256 of every array identical | identical, all three |
| D7 | documents without a circuit, before and after the change | byte-identical | identical |
| P3 | a source and a resistor against the winding's `electric_potential` and `resistance`, magnet and rotation included, from one start | ≤ 1e-10 in current and torque | 1.1e-13 |
| P4 | the current amplitude of the slotless generator on 1 Ω in its second period against the closed-form phasor, N = 192 (not blind) | ≤ 5e-3 | 1.06e-3 |
| P5 | the sum of the absorbed powers | ≤ 1e-10 of the largest | 7.7e-16 |
| X3 | a cut without a path; an alternating diode | the code at the element | met |
| R3 | nine refusals | code and path, before meshing | met |

### A mesh too coarse for the torque

The torque is a small difference of large pulls, and linear elements put it off long before the field looks wrong. After each solve the
run solves the field once more on the same mesh with quadratic elements, at the largest torque and at the next one that differs from it
by more than 2 %, with the currents and eddy currents of that instant held. **`W-TORQUE-MESH`** at `geometry.machine.angular_divisions`
says so when the two torques are more than 3 % of the largest torque apart. It gives both, and the divisions to use. The saved result is
that of the linear elements, as before; `accept` in the physics entry acknowledges the warning.

- **The torque of the quadratic elements is the better one**: of 117 machines that were told, it was closer in 115, 4 % off in the median where the linear elements were 24 % off. For the coarse cogging machine above it is 0.269 N m against
  0.322 N m, where 0.271 N m is right.
- A torque that cancels almost to nothing is measured against 0.2 % of the shear that the field in the gap could carry, 2πr²L⟨B²⟩/(2μ₀).
- The advice stops at 1536 angular divisions and at four times finer in one step, and takes minutes and gigabytes there; run again and see whether the warning is gone.
- Only those two angles are compared, and only angles or times of the document: another one can be further off, and a peak between them is not seen.
- **A mesh of more than 100,000 nodes is not compared**; the log and the summary's `torque_note` say so. At that size the check takes about 11 s and 1.2 GB
  (0.8 s for the shipped cogging machine).

The gates were registered on 2026-12-24 before measuring, for random magnet machines: 4 to 10 poles, 6 to 24 slots or none, with and
without current, 96 to 384 angular divisions, one to ten radial ones per layer. Wrong means more than 10 % of the largest torque off at
some angle, right less than 2 %. The reference is the quadratic torque on a mesh two or three times finer, with cells no longer along
the radius than 1.25 times along the circle; on three machines it and the engine's own linear elements at eight times the divisions
agree to 1 %. In a first sample of 177 machines 75 were wrong and nothing was said; none of the 47 without slots was.

| Gate, judged on new machines | 178 at fixed angles | 39 turning in time, half with eddy currents in the magnets |
|---|---|---|
| At most 5 % of the wrong torques are not told | 0 of 79: met | 0 of 18: not decidable, fewer than the 20 asked for |
| At most 5 % of the right ones are told | 0 of 61: met | 0 of 12: not decidable |
| Solved again as told, at most twice, at least 90 % end without the warning and within 5 % | 74 of 94, 79 %: **registered, not met** | 20 of 23, 87 %: **registered, not met** |
| At most 25 % more time in the median | 130 %, 0.4 s in the median and 2.2 s at most: **registered, not met** | 84 %, 0.3 s in the median and 1.3 s at most: **registered, not met** |
| The shipped machines are not told, and no saved value changes | met | met |

Of the 23 machines that did not end, 19 were within 5 % but still told, and 4 were 5.1 to 7.3 % off: the error falls only about as the 1.5th power of the
element size, and the advice stops at 1536 angular divisions. The run solves a system four times as large at two angles, which is why a sweep of a few angles takes twice as long. These figures were
measured without the limit of 100,000 nodes, which 78 of the 179 advised meshes exceed.

An independent review built its reference from linear elements alone, on 2, 4 and 8 times the divisions. Of its 38 wrong machines, 19 fixed and 19 turning, 2 were not told, both 11 to 17 % off
at an angle that is not compared; none of 24 right ones was, and in all 39 told the quadratic elements were closer.

## Limitations

- Linear materials only, and iron above 2 T gets `W-SATURATION` ([the limit](em_magnetostatics2d.md#iron-past-saturation)); whole-pitch angles only (no interpolation between pitches); a rotor disk; P1 triangles.
- The peak torque of a slotted machine depends on the mesh ([above](#mesh-convergence-of-the-cogging-torque)); no torque value is
  checked against a closed form here. With `"one_direction"` diagonals it also carries the mesh-orientation offset.
- A solid conductor's eddy-current density is not a result array (the engine returns its loss).
