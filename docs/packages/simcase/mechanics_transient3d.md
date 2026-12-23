# Transient response of a supported 3D component (`mechanics.transient3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_transient3d.md)

[Documentation home](../../README.md)

`mechanics.transient3d` integrates the motion of one supported `3d` component of a version 1 geometry block in
time, from rest, under loads that act from the first study time on: M a + C v + K u = f on linear tetrahedra,
with optional Rayleigh damping C = αM + βK. It is the fifth type of the kind `mechanics3d`, beside
[`mechanics.elasticity3d`](mechanics_elasticity3d.md), [`mechanics.modes3d`](mechanics_modes3d.md),
[`mechanics.buckling3d`](mechanics_buckling3d.md) and [`mechanics.harmonic3d`](mechanics_harmonic3d.md).
Geometry, mesh routes, boundary names, supports and loads are those of `mechanics.elasticity3d`; the materials
are those of `mechanics.modes3d`. The solve is
[`galerkin.structural_transient3d.solve_structural_transient_3d`](../galerkin/structural_transient3d.md).
Studio does not open this type.

**Time integration.** The engine uses the average-acceleration Newmark method (γ = 1/2, β = 1/4, the
trapezoidal rule), solved for the midpoint velocity with the operator M + hC + h²K, h = Δt/2. It is
unconditionally stable and adds no numerical damping; it lengthens periods, less so the smaller ωΔt. Without
damping it conserves the discrete energy: the kinetic plus strain energy equals the external work, which the
engine accumulates from each interval's mean endpoint load and midpoint velocity. The study times may be
unevenly spaced; evenly spaced times are factorized once.

The example [`examples/simcase/transient_plate.json`](../../../examples/simcase/transient_plate.json) is the
plate of the harmonic example (100 × 20 × 5 mm aluminium, clamped at one end) under a 1 kPa pressure on its top
face applied suddenly at t = 0, without damping, at 81 times 45 µs apart (0 to 3.6 ms, about two periods of its
first mode on this mesh at about 40 steps a period). The first period on this mesh is 26 % too short
([limitations](#limitations)):

```json
{
  "physics": {"response": {"type": "mechanics.transient3d", "supports": {"left": "fixed"},
                           "gauge_pressure": {"z1": "1 kPa"}}},
  "study": {"type": "transient", "time": {"unit": "us", "values": [0, 45, 90]}}
}
```

(geometry, materials and mesh as in the [harmonic example](mechanics_harmonic3d.md); three times are shown
here, the file lists all 81, from 0 to 3600 µs.)

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/transient_plate.json"))
result.time                             # (81,) s
result.displacement                     # (81, N, 3) m; also velocity, acceleration, applied_force, reaction_force
result.maximum_displacement_magnitude   # (81,) m, the largest |u| over the nodes at each time
result.external_work                    # (81,) J; also kinetic_energy, strain_energy, dissipated_energy
```

**The example's mesh is coarse, so the run warns** ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)), and `simcase run --strict` exits 3. It has 2 elements across the plate, and 6 would pass the size bound of this type.

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in `mechanics.modes3d` |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) (`W-P1-LOCKING`) |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | the loads, as in `mechanics.elasticity3d`, constant from the first study time on (a step load); at least one is required |
| `physics.<name>.mass_proportional_damping_coefficient` | α ≥ 0 (1/s); absent means 0 |
| `physics.<name>.stiffness_proportional_damping_coefficient` | β ≥ 0 (s); absent means 0 |
| `study` | required: `{"type": "transient", "time": {"unit": …, "values": [...]}}`, 2 to 2001 strictly increasing times |
| `mesh.element_size` | required |

A document with no load is refused before the solve (`E-KEY-MISSING` at `physics.<name>`: "a transient
response needs a load: … (each acts from the first study time on, a step load)"). A study that is not
transient is refused at `study.type`; fewer than two times at `study.time`; a time not above the one before at
its entry (`study.time.values[i]`); more than 2001 times is `E-DOMAIN` at `study.time`. A negative damping
coefficient is `E-DOMAIN` at its key; a material without a density is refused as in `mechanics.modes3d`.
`initial_displacement` and `initial_velocity` are refused by name (the motion starts at rest), and so are
`prescribed_displacement`, `gravitational_acceleration`, `force`, `absolute_pressure`, `mode_count`,
`frequency`, `plane`, the material keys on the entry and every heat key.

## Supports and run

The supports, their refusals, the rigid-motion rule and the load checks are those of
[`mechanics.elasticity3d`](mechanics_elasticity3d.md#supports). Before the solve the runner applies the size
bound of the factored 3D mechanics types (100,000 displacement unknowns, `E-MESH-COUNT`) and a bound on the
arrays it returns: S × (15N + 9T) values (S study times, N nodes, T tetrahedra) at most 50,000,000, about
400 MB; above it the run is refused at `study.time` with the count. It then calls the engine with E, ν and ρ
by region, `prescribed_displacement = {(node, component): 0.0}`, the face tractions (a gauge pressure p as
−p n), the body force, the study times in seconds and α, β, and keeps every time. A run and this direct call
give byte-identical arrays. `simcase.solve_transient3d(doc, mesh)` solves on an existing mesh or its
read-back; `simcase.transient3d_supports` and `simcase.check_transient3d` mirror the other helpers. An engine
refusal for values beyond floating-point range is `E-DOMAIN` at `physics.<name>` with the engine's sentence;
any other is `E-CONTRACT` there.

## Results

The result format is `mechanics.transient3d-result-v1`, layout `transient3d-p1-node-tet-regions-v1`.
`fields.npz` holds the mesh, `time` (S,), `displacement`, `velocity`, `acceleration`, `applied_force` and
`reaction_force` (S, N, 3), `stress` (S, T, 9), `kinetic_energy`, `strain_energy`, `dissipated_energy` and
`external_work` (S,), and the held components. `summary.json` has the envelope, field maps, route, regions,
materials, mesh and echoed supports of the 3D mechanics kinds, the loads as given (SI), both damping
coefficients, `time_integration`, and per time: `maximum_displacement_magnitude` and
`maximum_displacement_node`, `reaction_force_by_support` (per support, (S, 3) N) and the four energies.
Export to other formats refuses this layout as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_mechanics_transient3d.py` holds the checks fixed before implementation (2026-12-15).
The type adds no physics of its own, so the checks are on the connection from the document to the engine; the
engine's physics is checked by its own tests ([transient response](../galerkin/structural_transient3d.md)).
Measured on Linux, 2026-12-15:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| T1 | The example through `simcase.run`, against the engine called directly with arguments the test builds from the mesh; also `solve_transient3d` on the `mesh3d_from_arrays` read-back | SHA-256 of times, displacements, velocities, accelerations, stresses, reactions and energies identical | identical |
| T2 | the loads × 2; the body in m and in mm; the times in ms and in µs | ×2 within 1e-12; equal within 1e-10; equal within 1e-12 | passes |
| T3 | the damping keys left out against given as 0 | bit-identical | identical |
| T4 | refused keys, a study that is not transient, one time, a repeated or decreasing time, 2002 times, no load, no density, negative damping, the array bound, a rigid motion, a load on a held component | code and path, before any solve, the path written once | all |
| T5 | the engine's floating-point-range refusal | `E-DOMAIN` at `physics.<name>` with the engine's sentence | passes |
| T6, T7 | the helpers on the read-back mesh, each refusing the other types; the saved files | exact | all |

**T5 uses a stand-in.** The test replaces the engine with one that raises its floating-point-range sentence; no
input that really overflows is asserted.

**Recorded only (no gate).** On the example, fixed before the run:

| Quantity | Expected (written before the run) | Measured |
|---|---|---|
| the largest \|u\| over the run divided by the static largest \|u\| (`mechanics.elasticity3d`, same mesh and load) | about 2 for a suddenly applied load, 1.9 to 2.05 with several modes and 40 steps a period | 2.0241, at t = 0.9 ms (half of the first period, 1.79 ms) |
| max over time of \|K + U − W\| / max W, undamped | rounding level, about 1e-12 or less | 2.24e-11 — above the expectation written beforehand; recorded, not a gate |

The energy balance holds to 2.2e-11 of the largest work, not to the 1e-12 written before the run. A possible
cause, not checked: the energies are accumulated over 80 steps and the comparison subtracts numbers of the size of
W, so roundings of W add up. The engine's own energy checks are in its tests.

## Limitations

- **Linear tetrahedra are stiff in bending**, as in `mechanics.modes3d`: the periods of slender parts come out
  short. The example's first period is 1.79 ms on this mesh against 2.41 ms on ten-node tetrahedra (the plate is
  45 % too stiff). At half the element size the 81 stored times pass the array bound. Before trusting a period,
  compare the first frequency with
  [`galerkin.prestressed_modes3d.solve_prestressed_modes_3d`](../galerkin/prestressed_modes3d.md)
  on a `QuadraticMesh3D` without a prestress.
  The run warns of too few elements across a slender body ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)).
- Step loads only: every load is constant from the first study time on. A load that varies in time (the
  engine takes one) is not taken yet.
- The [fatigue life](fatigue_life.md) of the stored history is on request (`results.fatigue`).
- The motion starts at rest; a given initial displacement or velocity is not taken yet.
- Rayleigh damping only. Supports hold their components at zero. Small strain, constant isotropic materials,
  bonded at every interface.
- Every study time is kept, within the array bound above; choose the times to resolve the periods of interest
  (the method lengthens periods when ωΔt is not small).
- Headless only: Studio's validate answers it, Studio's mesh and run refuse it as they refuse
  `mechanics.modes3d`, and the results are not exported to other formats.
