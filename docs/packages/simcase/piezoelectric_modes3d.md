# Resonance and antiresonance of a piezoelectric 3D component (`piezoelectric.modes3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/piezoelectric_modes3d.md)

[Documentation home](../../README.md)

`piezoelectric.modes3d` computes the undamped natural frequencies of one `3d` component of a version 1 geometry
block twice: once with a terminal electrode shorted to ground (the resonance frequencies `f_r`) and once with it
open (the antiresonance frequencies `f_a`). It pairs the two lists by mode shape and reports the effective coupling
factor `k_eff = sqrt(1 - (f_r / f_a)^2)` of each pair. It is the type of the kind `piezoelectric_dynamic3d`.
Geometry, mesh routes, boundary names and supports (`"fixed"`, `"roller"`) are those of
[`piezoelectric.static3d`](piezoelectric_static3d.md). Each solve is
[`galerkin.piezoelectric3d.solve_piezoelectric_modes_3d`](../galerkin/piezoelectric3d.md), on linear or quadratic
tetrahedra. Studio's 3D view sets, runs and shows this type
([Studio 3D](studio_3d.md#magnetic-and-piezoelectric-kinds)).

The example [`examples/simcase/piezo_thickness_resonator.json`](../../../examples/simcase/piezo_thickness_resonator.json)
is a column of PZT-4, 0.0625 × 0.0625 × 1 mm, poled along `z`, with rollers on its four sides (uniaxial strain),
free in `z`, grounded at `z0` and driven at `z1`, on quadratic tetrahedra. Its first pair is the rigid motion
along `z` (0 Hz); its second is the fundamental thickness mode: `f_r` 2.007314 MHz, `f_a` 2.277089 MHz, MAC
0.99902, `k_eff` 0.47213.

## Keys

`materials.<m>` gives the tensors of [`piezoelectric.static3d`](piezoelectric_static3d.md) (`elasticity_tensor`
`c^E`, `piezoelectric_stress_coefficient` `e`, `relative_permittivity` `eps^S / eps0`, in the mesh axes) and
`mass_density` (> 0).

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `"piezoelectric.modes3d"` |
| `mode_count` | the number of modes of each circuit, 1 to 100, required |
| `ground_electrodes` | `[boundary, ...]`, at least one: electrodes at 0 V in both solves |
| `terminal_electrode` | a boundary: at 0 V for the resonances, floating (zero total charge) for the antiresonances |
| `floating_electrodes` | `[boundary, ...]`, default `[]`: open-circuit electrodes in both solves |
| `supports` | `{boundary: "fixed" \| "roller"}`, optional; a body free to move has rigid-body modes at 0 Hz |
| `element_order` | 1 (default) or 2 |

**Use `element_order: 2` for anything that bends.** At order 1 the run reports `W-P1-LOCKING` when linear tetrahedra make a
mode's frequency about 5 % or more too high ([estimate and limits](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff), here on c^E times the
strain).

An electrode is one boundary, named after it, and a boundary is at most one electrode. Two electrodes may not
share mesh nodes (adjacent boundaries). A support and an electrode may name the same boundary only when both are
the same set of faces. Refused by name: `frequency` and `electric_potential` (they belong to the harmonic
response, [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md)), the loads (`traction`, `gauge_pressure`, `body_force_density`, `surface_charge_density`), damping keys
(the eigenproblem is lossless), `prescribed_displacement`, `prescribed_electric_potential`, the material keys on
the entry, `youngs_modulus`, `poisson_ratio`, the heat keys and `plane`. `study` is `{"type": "single"}` and
`results.plots` is `false`.

## Pairing

The two solves have the same mass and stiffness, and opening the terminal adds one rank-one stiffening. A mode without coupling keeps its
frequency and its shape. A strongly coupled one rises, and can pass others on the way: the radial mode of a PZT-4 disc 10 mm wide and 2 mm
thick goes from 225.7 to 263.5 kHz, past two modes at 232.2 kHz. So the modes are paired by their displacement shapes and not by their
order, with the largest sum of the modal assurance criterion `MAC = |a.b|^2 / (|a|^2 |b|^2)` over all pairs:

- `"paired"`: MAC ≥ 0.9; `k_eff` is reported. Modes of one frequency, as a square or round plate has them, are taken together.
- `"pairing ambiguous"`: no partner. `k_eff` is not reported, and the log and the summary say which of three causes it is.
    - The partner lies above the modes computed: **raise `mode_count`**.
    - Opening the terminal mixes the mode with others, as in a disc 10 mm wide and 5 mm thick (MAC 0.72 and 0.27 with two modes): read both frequencies from the impedance of [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md).
    - The mode of this shape lies a little below the resonance, pushed down by a strongly coupled mode that passed it. Its coupling is small and does not follow from the two frequencies.
- `"rigid-body mode"`: `f_r` below 1e-6 of the largest `f_a`, or below 1e-5 of the wave speed over the size of the body; no `k_eff`. A free body has six, so ask for more than six modes.

`antiresonant_frequency` lists the partner of each resonance, so it need not ascend. The MAC of **every** pair is reported.

## Results

Result format `piezoelectric.modes3d-result-v1`, layout `piezoelectric-modes3d-p1-node-tet-regions-v1`
(`-p2-` for quadratic tetrahedra). `fields.npz` holds `node_coordinates`, `tetrahedra`, `tetrahedron_regions`,
`resonant_frequency` (K,) Hz, `antiresonant_frequency` (K,) Hz, `electromechanical_coupling_squared` (K,),
`modal_assurance_criterion` (K,), `pairing_status` (K,) (0 paired, 1 rigid-body, 2 ambiguous), the mass-normalized
short-circuit shapes `mass_normalized_displacement` (K, N, 3) and their `relative_residual` (K,). `summary.json`
lists every pair (`modes`: index, both frequencies, MAC, pairing, `electromechanical_coupling_factor` or `null`
with its reason), the pairing rule and the largest residual of both solves. Python:
`simcase.solve_piezoelectric_modes3d(document, mesh)` solves on an existing mesh (bit for bit `simcase.run`'s
result), and `check_piezoelectric_modes3d` checks a document on a mesh without solving.

## Validation

Checks registered before implementation (2026-12-20), in `tests/simcase/test_piezoelectric_modes3d.py`. The
reference for TM1 and TM2 is the exact thickness mode of a laterally clamped (rolled) plate:
`c33^D = c33^E + e33² / eps33^S`, `f_a = sqrt(c33^D / rho) / (2t)`, `k_t² = e33² / (c33^D eps33^S)` and `f_r` the
root of `k_t² = (π/2)(f_r/f_a) tan((π/2)(f_a − f_r)/f_a)`.

**Exact criteria**

| Row | Check | Bound | Measured |
|---|---|---|---|
| I1 | the example through `run` against two direct engine calls the test builds, P1 and P2 (SHA-256 of every array), also on the mesh read-back | identical | identical |
| I2 | the body in metres against millimetres | `<= 1e-10` | met |
| TM1 | P2, `h = t/16`: `f_r`, `f_a`; `k_eff` against `sqrt(1 − (f_r/f_a)²)` of the exact frequencies; `k_t` from the computed pair | `<= 1e-6`, `<= 1e-6`, `<= 1e-5`, `<= 1e-5` | 5.6e-7, 7.1e-7, 5.3e-7, 5.0e-7 |
| TM1 | P1, `h = t/64`: `f_r`, `f_a` | `<= 1e-3` | 7.7e-5, 9.9e-5 |
| TM2 | convergence order of `f_r` and `f_a`, P2 at `h = t/4, t/8, t/16` and P1 at `t/16, t/32, t/64`; every error falls | P2 `>= 3.5`, P1 `>= 1.8` | P2 4.02 and 4.02, P1 1.96 and 1.96 |

**Model-tolerance checks.** LE33 and LE31 compare the 3D solve with 1D slender-bar formulas, which are exact only in
the slender limit. Their bounds are looser and judge the model, not the discretization.

| Row | Check | Bound | Measured |
|---|---|---|---|
| LE33 | a 2 × 2 × 10 mm bar poled and electroded along its length (a quarter with symmetry rollers), P2 `h = 0.5` mm: `f_a` against `1/(2L sqrt(rho s33^D))`; `k33` from the pair against `d33² / (s33^E eps33^T)` | 1 %, 2 % | 0.24 %, 0.19 % |
| LE31 | a 20 × 2 × 0.5 mm bar electroded on its large faces (a quarter), P2 `h = 0.25` mm: `f_r` against `1/(2L sqrt(rho s11^E))`; `k31` from the pair against `d31² / (s11^E eps33^T)` | 1 %, 3 % | 0.05 %, 0.41 % |

The MAC of every pair in these runs: the example 1.0 and 0.99902; the LE33 bar 1.0, 0.9957, 1.0, 0.9952; the LE31
bar between 0.9996 and 1.0 over its 14 pairs. Also checked: the pairing rule and its words on constructed shapes,
refusals with their code and path before any solve, the engine's refusal of more modes than free displacement
components (`E-DOMAIN` at `mode_count`), `simcase explain`, and the saved arrays and summary units.

**Post hoc** (added after the error injection "one region's density for all" passed the registered checks, whose
documents have one material): a two-layer column with different densities equals direct engine calls with a density
per region, bit for bit.

## Limits

- Lossless: no damping, so no quality factor or peak width; damping is a planned engine extension.
- A partner is looked for among the `mode_count` modes computed; see [Pairing](#pairing).
- `k_eff` is the coupling of the chosen terminal; another electrode configuration is another document.
- The size bound is that of 3D mechanics modes (`E-MESH-COUNT`).
