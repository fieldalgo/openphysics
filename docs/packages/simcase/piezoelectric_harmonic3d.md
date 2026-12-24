# Harmonic response and admittance of a piezoelectric 3D component (`piezoelectric.harmonic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/piezoelectric_harmonic3d.md)

[Documentation home](../../README.md)

`piezoelectric.harmonic3d` computes the steady response of one `3d` component of a version 1 geometry block at a
list of frequencies, lossless or with material losses, with phasors in `exp(-i omega t)`. With exactly one electrode at a nonzero voltage
`V`, it reports that electrode's admittance `Y = I / V` (`I = -i omega Q`, the current into the electrode) and
impedance `Z = 1 / Y`. It is the second type of the kind `piezoelectric_dynamic3d`, next to
[`piezoelectric.modes3d`](piezoelectric_modes3d.md). Geometry, mesh routes, boundary names, supports, electrodes and
loads are those of [`piezoelectric.static3d`](piezoelectric_static3d.md). The solve is
[`galerkin.piezoelectric3d.solve_piezoelectric_harmonic_3d`](../galerkin/piezoelectric3d.md), on linear or quadratic
tetrahedra. Studio's 3D view sets, runs and shows this type
([Studio 3D](studio_3d.md#magnetic-and-piezoelectric-kinds)).

The example
[`examples/simcase/piezo_thickness_admittance.json`](../../../examples/simcase/piezo_thickness_admittance.json) is the
column of the modes example (PZT-4, 0.0625 × 0.0625 × 1 mm, lateral rollers, free in `z`) with 0 V at `z0` and 1 V at
`z1`, at 0.5, 1, 1.5, 2.5 and 3 MHz. Its resonance is near 2.007 MHz and its antiresonance near 2.277 MHz, so the
list brackets both.

## Keys

`materials.<m>`: the tensors of `piezoelectric.static3d` and `mass_density` (> 0). Optionally, the material losses,
each a number in `[0, 1]` and 0 when absent:

- `mechanical_loss_factor` `eta`: `c^E (1 - i eta)`, the reciprocal of the mechanical quality factor `Q_m`;
- `loss_tangent` `tan delta`: `eps^S (1 + i tan delta)`.

They are frequency independent and reach the engine as region tables (see
[3D piezoelectricity](../galerkin/piezoelectric3d.md)). Other types refuse them (`E-CONTRACT`).

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `"piezoelectric.harmonic3d"` |
| `frequency` | one frequency or a tagged array of 1 to 1000, each once, `>= 0`; 0 Hz is the static solve and needs supports that hold every rigid motion |
| `electric_potential` | `{boundary: voltage}`, at least one: the amplitude of each electrode's voltage |
| `floating_electrodes` | `[boundary, ...]`: open-circuit electrodes, zero total charge |
| `supports` | `{boundary: "fixed" \| "roller"}`, optional above 0 Hz |
| `traction`, `gauge_pressure`, `body_force_density`, `surface_charge_density` | in-phase load amplitudes, as in `piezoelectric.static3d` |
| `element_order` | 1 (default) or 2 |

**Use `element_order: 2` for anything that bends.** At order 1 the run reports `W-P1-LOCKING` when linear tetrahedra are too stiff at half of
the frequencies or more: where [the estimate](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff), on c^E times the strain, passes 5 %, or 17 % when
[each layer's even strain](../galerkin/stress_recovery.md#an-even-strain-that-hides-the-rest) is left out and the inertia is set against the rest. Of 122 new
strips and patches more than 10 % off at one frequency, against ten-node tetrahedra on the same mesh, 119 were reported; the three silent ones were
single strips on 6 and 8 elements, 11 to 18 % off. Of 44 responses right within 2 %, 4 were reported too.

Refused by name: the viscous damping keys (`loss_factor`, `damping_ratio`, `mass_proportional_damping_coefficient`,
`stiffness_proportional_damping_coefficient`; the message names the material losses), the material loss keys on the
entry, `mode_count`, `ground_electrodes` and
`terminal_electrode` (they belong to the modes type), `prescribed_displacement`, `prescribed_electric_potential`,
the material keys on the entry, the heat keys and `plane`.

**At a resonance.** With a material loss the response at a natural frequency is finite. Without loss it is
unbounded. The engine refuses a frequency
where the system is singular; the document reports that refusal as `E-DOMAIN` at `physics.<n>.frequency` with the
engine's words (`piezoelectric harmonic solve is singular at … Hz (an undamped resonance)`). Near a
resonance the response is large and finite, and the engine [corrects it](../galerkin/piezoelectric3d.md#beside-a-resonance) for
the rounding that moves the resonance, or refuses it in the same way. Compute the resonances with `piezoelectric.modes3d` and keep the
frequencies off them.

## Results

Result format `piezoelectric.harmonic3d-result-v1`, layout `piezoelectric-harmonic3d-p1-node-tet-regions-v1`
(`-p2-` for quadratic tetrahedra). `fields.npz` holds `node_coordinates`, `tetrahedra`, `tetrahedron_regions`,
`frequency` (F,) Hz, and the complex amplitudes `displacement` (F, N, 3) m, `electric_potential` (F, N) V and
`reaction_force` (F, N, 3) N. With a driven electrode it also holds `admittance` (F,) S. `summary.json` lists, per
frequency, the largest displacement amplitude, each electrode's charge and potential and, with a driven electrode,
the admittance and impedance as complex values. The impedance is `null` at 0 Hz, where `Y = 0`. Without exactly one
driven electrode, `admittance_reason` says why there is none. Python:
`simcase.solve_piezoelectric_harmonic3d(document, mesh)` solves on an existing mesh (bit for bit `simcase.run`'s
result), and `check_piezoelectric_harmonic3d` checks a document on a mesh without solving.

## Validation

Checks registered before implementation (2026-12-20), in `tests/simcase/test_piezoelectric_harmonic3d.py`. The
TH1 reference is the exact response of a laterally clamped (rolled) plate driven across its thickness:
`Q / V = C0 / (1 − k_t² tan(g) / g)` with `g = omega t / (2 v^D)`, `v^D = sqrt(c33^D / rho)` and
`C0 = eps33^S A / t`.

| Row | Check | Bound | Measured |
|---|---|---|---|
| I1 | the example through `run` against the engine called directly with arguments the test builds, P1 and P2 (SHA-256 of every array), also on the mesh read-back | identical | identical |
| I2 | the body in metres against millimetres | `<= 1e-10` | met |
| TH1 | `Q / V` at `f / f_a` = 1e-3, 0.3, 0.6, 1.2, 1.5: P2 at `h = t/16`; P1 at `h = t/64` | `<= 1e-5`; `<= 2e-3` | largest 2.4e-6; largest 3.2e-4 |
| TH1 | `Y = −i omega Q / V` and `Z Y = 1` | `<= 1e-12` | met |
| RE | the engine's resonance refusal, `E-DOMAIN` at `physics.<n>.frequency` with its words; a body left free at 0 Hz, `E-DOMAIN` at `supports` | — | met |

Also checked: a gauge pressure gives the response of its equivalent traction bit for bit; 0 Hz gives the static
`Q / V = C0 / (1 − k_t²)` and `Y = 0` with a `null` impedance; two driven electrodes give no admittance and the
reason; refusals with their code and path before any solve; `simcase explain`; the saved arrays and summary units.

**Material losses** (registered 2026-12-20, `tests/simcase/test_piezoelectric_harmonic3d_loss.py`):

- A document with both losses, including the lossless resonance frequency, equals the direct engine call bit for bit
  (P1, P2, read-back). Its admittance is finite with a positive real part.
- Zero losses equal the lossless document.
- Other types refuse the keys; values outside `[0, 1]` are `E-DOMAIN`.
- Viscous damping keys stay refused; explain lists the keys.

The loss physics is validated in [3D piezoelectricity](../galerkin/piezoelectric3d.md#material-loss-registered-2026-12-20).

## Limits

- Loss is frequency-independent material loss only (`mechanical_loss_factor`, `loss_tangent`); there is no viscous
  (Rayleigh) damping and no piezoelectric loss factor. Without loss there is no response at a resonance.
- The admittance is defined for exactly one driven electrode; several driven electrodes give the charges only.
- The per-frequency arrays are bounded at 40,000,000 values (`E-DOMAIN` at the frequency); the mesh at the size bound
  of 3D mechanics modes (`E-MESH-COUNT`).
