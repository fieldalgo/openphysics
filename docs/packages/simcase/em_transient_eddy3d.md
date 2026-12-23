# 3D transient eddy currents (`em.transient_eddy3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_transient_eddy3d.md)

[Documentation home](../../README.md)

`em.transient_eddy3d` solves linear eddy currents in the time domain, from rest, on one `3d` component. It calls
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
10 A current step, one diffusion time τ = μ0σa² = 72.9 µs at 100 steps. Both need `meshloom`, the 3D mesher that is
built from source ([which shapes need it](../../capabilities.md#3d-shapes-that-need-meshloom)).

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.coils` | stranded solenoids `{name: coil}` with the geometry keys of [`em.eddy_current3d`](em_magnetic3d.md#keys) (`type`, `center`, `inner_radius`, `outer_radius`, `zmin`, `zmax`, `turns`) and one drive: `"current"` (A), or `"voltage"` (V) with `"resistance"` (Ω, > 0, required then) |
| `physics.<n>.conductors` | solid conductors `{name: {"region": r, "terminals": [inflow, outflow], "current": I}}`, or `"voltage": V` between the terminals |
| `physics.<n>.flux_walls` | boundary names where n × A = 0; required with a conductor (its terminals lie on them). Every other outer face is natural (n × H = 0) |
| `physics.<n>.time_integration` | `"bdf2"` (default) or `"backward_euler"` |
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0, a constant; absent: 0 S/m. A coil's region has none |
| `materials.<m>.relative_permeability` | real, > 0; absent: 1 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, uniformly spaced ([to rounding](../galerkin/transient_eddy_current.md#time-grid)), at most 20,001 instants |
| `mesh.element_size` | required; a feature's `element_size` refines its region |

A drive is as in `em.transient_eddy2d`: a constant (acting from the first step),
`{"waveform": "sine", "amplitude", "frequency", "phase"}` (amplitude · sin(2πft + phase)) or
`{"waveform": "table", "time": [...], "values": [...]}` (piecewise linear, held at both ends). Every port names
exactly one drive. There are 1 to 8 ports, conductors first, then coils, each in document order.

Refused by name: `frequency` (a single frequency is `em.eddy_current3d`), `bh_model` and `remanent_flux_density`
(linear materials only), `element_order`, `prescribed_temperature`, `initial_magnetic_vector_potential` (the run
starts from rest), and a conductivity or permeability on the physics entry. Refused by value before meshing:
- no port, or more than 8;
- a port with both drives or none;
- a voltage-driven coil without a resistance > 0, or a resistance on a solid conductor;
- a coil value out of range (as the time-harmonic kind);
- a conductor whose region is not a region of the component, or whose terminals are not two distinct boundary names;
- conductors without `flux_walls`;
- a malformed waveform (the 2D kind's messages);
- study times that are not uniform, or more than 20,001;
- a study that is not transient.

After meshing, before the solve:
- a terminal that does not lie on a flux wall;
- a coil whose ends cut mesh edges, that carries no current or that passes through a conducting tetrahedron;
- a run whose time series would hold more than 2 GiB, 8 (K + 1)(3E + 6T) bytes for E edges and T tetrahedra (the
  message gives both numbers and asks for fewer study times or a coarser mesh).

`simcase.solve_transient_eddy3d(document, mesh)` solves on a mesh of `build_thermal3d_mesh` (or that mesh read back by
`mesh3d_from_arrays`) and gives `run`'s result bit for bit, with no mesh time.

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
| `joule_power`, `magnetic_energy` | (K + 1,) | W, J | the loss ∫σ\|E\|² plus the coil resistances' R I², and ½ aᵀKa |

The summary gives per port its drive, the current and voltage at the last instant and their largest magnitudes, and
the loss and energy at the last instant and the largest loss. `magnetic_field()` is B / (μ0 μr).

## Validation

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

## Limitations

- Linear materials only (no B-H curve, no magnets), lowest-order Nédélec tetrahedra, from rest; the time step is
  uniform.
- Stranded solenoids about z-parallel axes and solid conductors between flux-wall terminals only; no applied wall
  field, no external circuit beyond one resistance per coil, no motion.
- Conductors with a hole (a ring, a plate with an opening) cannot be solved: the engine's gauge refuses a multiply
  connected air region ([engine limits](../galerkin/transient_eddy_current_3d.md#limits)).
- The per-instant arrays hold every tetrahedron at every instant; a run above 2 GiB of them is refused.
- Studio does not run this kind.
