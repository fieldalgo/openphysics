# 2D rotating machines (magnetic transient with rotor motion)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rotating_machine.md)

New here? Start with the guided example: [First motor calculation: flux lines and torque](rotating_machine_tutorial.md).

`galerkin.rotating_machine` solves planar magnetics with a turning rotor on conforming P1 triangles, in SI units. It
gives torque, flux linkage, back-EMF and cogging-torque time series for a machine of axial length `L`. It builds on
the [2D transient eddy currents](transient_eddy_current.md) and on the permanent magnets of
[magnetostatics](magnetostatics.md). As a document: [`em.rotating_machine2d` and
`em.rotating_machine_static2d`](../simcase/em_rotating_machine2d.md).

```python
from galerkin.rotating_machine import solve_rotating_machine, solve_rotating_machine_static
```

## Geometry: two meshes and a sliding circle

The rotor mesh (a disk or an annulus) and the stator mesh (an annulus) meet on a **sliding circle** of radius `r_s`
inside the air gap. Each mesh must have exactly N nodes on that circle, at the angles `2 pi j / N` of its own frame.
`disk_mesh` (rotor) and `layered_annulus_mesh` (stator) with the same `n_theta` give exactly this. To split a layer
into slots, coil sides or magnet poles, rename regions per element by angle (build a new `Mesh` with the same nodes
and triangles).

Build both meshes with `diagonals="alternating"` (an even `n_theta`) for torque. The default split cuts every
quadrilateral along the same diagonal, and the Arkkio torque then carries an offset tied to that orientation (see
[Validation](#validation)). The alternating split uses the same nodes, boundaries and regions:

```python
from galerkin.mesh import disk_mesh, layered_annulus_mesh

rotor = disk_mesh([20e-3, 24e-3, 25e-3], [8, 4, 2], 192, ["rotor_iron", "magnet", "rotor_gap"],
                  diagonals="alternating")
stator = layered_annulus_mesh(25e-3, [26e-3, 30e-3, 40e-3], [2, 4, 5], 192, ["stator_gap", "band", "yoke"],
                              diagonals="alternating")
```

- **Locked step.** The rotor angle must be an integer multiple k of the pitch `2 pi / N` (to 1e-8 of a pitch). Rotor
  node j on the circle is then stator node `(j + k) mod N`, so the coupled mesh is conforming at every allowed angle
  and nothing is interpolated. Angles between pitches are refused in this release.
- **Rotor frame.** The rotor keeps its own frame. Its conductors, magnets and windings move with it, so `A_z` needs
  no `v x B` term. Rotor results (`rotor_magnetic_vector_potential`, `rotor_magnetic_flux_density`) are in that frame.
- **Rules at the circle.** Elements touching the sliding circle must be air: `mu_r = 1`, no conductor, magnet or
  winding.
- **Unique names.** Region names must be unique across the two meshes; every data table is keyed by region name.

## Formulation

In each frame, per metre of depth:

    -div((1/mu) grad A) + sigma dA/dt = sigma e_k + sum_w (turns_r / S_r) I_w + curl(nu B_r)

- **Solid conductors.** Every region given an `electrical_conductivity` is a solid conductor with
  `J = sigma (e_k - dA/dt)`. Its longitudinal field `e_k` comes from `electric_field` (V/m); the default 0 means
  shorted ends.
- **Stranded windings.** `windings={name: {region: signed turns}}` sets each side's current density to
  `turns I / area`. The flux linkage is `lambda = L sum turns/area int A dS`. A winding is driven by a current `I(t)`
  (`current`) or by a terminal voltage `V = R I + d lambda/dt` (`electric_potential` with `resistance`). Each
  winding lies on one side.
- **Permanent magnets.** `permanent_magnet={region: (B_r, mu_rec)}` gives a linear magnet `B = mu0 mu_rec H + B_r`.
  `B_r` is a (2,) vector or a callback `(x, y) -> (M, 2)` evaluated at element centroids, in the frame of the mesh
  that holds it. A radial or sinusoidal magnetization is a callback.
- **Materials and walls.** Materials are linear. Flux walls (`prescribed_magnetic_vector_potential`) are tags of the
  stator mesh; at least one is required.
- **Time stepping.** As in the transient eddy-current solver: BDF2 after one backward-Euler step (the default), or
  backward Euler, on a uniform grid. `d lambda/dt` and the conductor currents use the scheme's own difference.
  `initial_state` is `"rest"` (A = 0 at `time[0]`) or `"magnetostatic"`, the static solution with the sources at
  `time[0]`: a voltage-driven winding then carries `V/R` and a conductor `sigma e`.

**Solution method.** Each side's interior (its free nodes and the currents of its voltage-driven windings) is
factorized once per step coefficient. It is reduced to the N circle unknowns by a dense Schur complement. Each step
solves `S_stator + P_k^T S_rotor P_k` (dense, N × N, with the cyclic permutation `P_k`) and back-substitutes.

**Torque** is Arkkio's band formula over the air elements between two node rings of the gap,
`integration_annulus_radii = (r_in, r_out)`:

    T = L / (mu0 (r_out - r_in)) int_band r B_r B_theta dS            (on the rotor, counter-clockwise positive)

The band may lie on either side of the sliding circle or straddle it. See the validation section for a mesh
dependence of this torque on the structured polar meshes.

`solve_rotating_machine_static` is a magnetostatic sweep over rotor angles. With no current, its torque is the
cogging torque. It also returns the discrete co-energy `L f.A/2 + L int nu |B_r|^2/2`, whose central difference in
the angle is a virtual-work torque.

## Inputs

| Argument | Meaning |
|---|---|
| `rotor_mesh`, `stator_mesh` | galerkin `Mesh` objects with regions, meeting on the sliding circle |
| `time` | (S+1,) s, uniform, [to rounding](transient_eddy_current.md#time-grid) (transient only) |
| `rotor_angle` | rad, per instant (array or callback t -> rad) or (K,) angles for the sweep; whole pitches |
| `relative_permeability` | a number or `{region: mu_r}` for every region but the magnets |
| `length` | axial length L, m |
| `integration_annulus_radii` | `(r_in, r_out)`, m: two node rings of the gap enclosing a full ring of air elements |
| `permanent_magnet` | `{region: (B_r, mu_rec)}`, as above |
| `windings`, `current`, `electric_potential`, `resistance` | stranded windings and their drives |
| `electrical_conductivity`, `electric_field` | solid conductors (S/m) and their fields (V/m, default 0) |
| `prescribed_magnetic_vector_potential` | stator flux walls `{tag: Wb/m or callback}`; callbacks take `(x, y, t)` (transient) or `(x, y)` (sweep) |
| `initial_state`, `time_integration` | `"rest"` / `"magnetostatic"`; `"bdf2"` / `"backward_euler"` |

The solvers refuse the following, each with a named error:

- circle nodes that do not match (count, radius, angles), or an angle that is not a whole pitch;
- an element next to the circle that is not air;
- a torque band that is not a full air ring between two node rings;
- repeated region names, a winding spanning both meshes, or a region in two windings;
- a voltage-driven winding without `R > 0`;
- a non-uniform time grid, or a missing stator wall;
- text, and live (JAX/PyTorch) values.

### Rotor steps

`solve_rotating_machine` gives one `RotorStepWarning` when a step turns the rotor by more, or by less, than both steps
beside it, and the smaller difference is at least half of the largest step. Results are not changed. This finds a rotor
held for some steps and then turned, and a speed of less than about two pitches per step rounded to whole pitches. The
flux then changes in jumps. Error over the peak on SL (N = 96), against a finer circle that turns evenly at the same
mean speed:

| Pitches in successive steps | Open-circuit voltage | Current, shorted through 100 Ω | 1 Ω | 0.1 Ω | Warning |
|---|---|---|---|---|---|
| 1, 0 | 1.99 | 1.99 | 1.42 | 0.39 | yes |
| 1, 0, 0, 0 | 4.98 | 4.96 | 3.57 | 0.73 | yes |
| 1, 1, 1, 0 | 1.66 | 1.66 | 1.48 | 0.63 | yes |
| 2, 1 | 0.65 | 0.65 | 0.57 | 0.28 | yes |
| 3, 2 | 0.39 | 0.39 | 0.36 | 0.22 | no |
| 5, 4 | 0.20 | 0.20 | 0.19 | 0.15 | no |

In 520 motions rounded to whole pitches (ramps, starts, stops, reversals, ripple; closed-form flux) the voltage error was
0.44 or more with the warning and up to 0.72 without. So **no warning does not mean a small error**: turn by the same
number of pitches in every step. A rotor held in pairs of steps (1, 1, 0, 0) is not found. A speed that reaches its peak
for a single step (0, 2, 4, 2, 0) warns although it may be meant. Without a winding or a conductor nothing is induced and
nothing warns; the static sweep never does.

## Results

| Field | Unit | Meaning |
|---|---|---|
| `time`, `rotor_angle` | s, rad | instants and rotor angles |
| `rotor_magnetic_vector_potential`, `stator_magnetic_vector_potential` | Wb/m | nodal `A_z` per instant, each in its own frame |
| `rotor_magnetic_flux_density`, `stator_magnetic_flux_density` | T | `(dA/dy, -dA/dx)` per element |
| `torque` | N m | Arkkio torque on the rotor |
| `flux_linkage`, `current` | Wb, A | per winding |
| `electric_potential`, `induced_voltage` | V | per winding: terminal voltage `R I + d lambda/dt`, and `d lambda/dt` |
| `joule_power` | W | loss in the solid conductors (transient) |
| `magnetic_energy` | J | `L int nu/2 |B - B_r|^2` |
| `magnetic_coenergy` | J | the sweep's discrete co-energy |

Index 0 of a transient result is the state at `time[0]`. Arrays are read-only.

## Validation

The cases, closed forms and gates were registered before the code (14 gates, T1–T14).

**References.** The references are closed forms and galerkin's existing solvers. No independent rotating-machine
tool (commercial or third-party) was compared. FEMM was not used, because its licence is not on the project's
allowed list.

**Closed forms.** They solve every annular layer per harmonic `e^{in theta}`: `r^n` and `r^-n` (or `I_n` and `K_n`
of `sqrt(i n Omega mu0 sigma) r` in a conductor seen from the rotor), plus a particular solution. The conditions are
continuity of `A` and `nu dA/dr`, regularity at `r = 0`, and `A = 0` outside.

**Cases.** The setup is a Linux container on one BLAS thread. The tests are `tests/galerkin/test_rotating_machine.py`
and `test_rotating_machine_cogging.py`. The cases are:

- **SL**: a slotless 4-pole machine.
  - Rotor iron `mu_r = 1000` to 20 mm, then a ring magnet to 24 mm (`B_r = 1.2 T cos 2 theta`, radial,
    `mu_rec = 1.05`).
  - Gap to 26 mm, sliding circle at 25 mm.
  - A 4-side winding band to 30 mm (10 turns per side, 30° sides), then the yoke to 40 mm.
  - `L = 0.05 m`.
- **SV**: a solid copper rotor (20 mm) turning at 274 rad/s in the field of a 2-side DC winding (100 A).
- **CG**: 12 slots and 8 surface-magnet poles (cogging period 15°).

| Id | Case | Gate | Measured |
|---|---|---|---|
| T1 | SL open-circuit field against the closed form, max nodal error / max `A` | ≤ 2e-3 at N = 192; order 192 → 384 ≥ 1.8 | 2.24e-3, 5.61e-4, 1.41e-4 (N = 96, 192, 384); order 2.00: met |
| T2 | SL torque at 10 A over 24 angles against `T_max sin 2(theta - theta_0)` (`T_max` = 0.204 N m) | max error / `T_max` ≤ 5e-3 at N = 192; error falls ≥ 3 times 192 → 384 | 3.5e-2, **8.9e-3: registered, not met**, 2.2e-3; ratio 3.99: met |
| T3 | Torque methods: Arkkio against (a) the shell virtual-work moment of `solve_magnetostatics` on the merged mesh and (b) the co-energy's central difference | (a) SL ≤ 1e-2 of `T_max`; CG ≤ 3e-2 of the peak at N = 384, smaller at 384 than at 192. (b) ≤ 1e-2 | (a) **SL 1.5e-2; CG 7.4e-2 (192), 2.0e-1 (384): registered, not met**. (b) 7.9e-3: met. The co-energy difference is 1.1e-3 from the closed form |
| T4 | SL turning at 50 π rad/s, open circuit, one pitch per step: λ and back-EMF (second electrical period) | ≤ 2e-3; ≤ 5e-3 at N = 192 | 3.7e-4; 1.1e-3 (peak 3.21 V): met |
| T5 | Still rotor against existing solvers on the merged mesh: (a) `solve_magnetostatics` with magnets and coils; (b) `solve_transient_eddy_current` with a driven stator conductor and the shorted rotor | ≤ 1e-10 | (a) 1.1e-12; (b) A 4.9e-15, currents 9.3e-15: met |
| T6 | SV steady state (mean over the last turn) against the Bessel closed form (−1.8014e-2 N m, 4.936 W), and `T Omega + P` | ≤ 1e-2 each | 2.5e-5; 2.2e-3: met |
| T7 | Time orders on SV, 8, 4, 2, 1 pitches per step | BDF2 ≥ 1.8; backward Euler ≥ 0.9 | BDF2 2.34 (torque), 1.93 (A); BE 0.96, 1.01: met |
| T8 | CG cogging sweep. (a) periodicity over 15°; (b) odd symmetry about the aligned position; (c) mean over one period; (d) peak convergence | (a) ≤ 1e-8; (b), (c) ≤ 2e-2 of the peak; (d) the 384 → 768 change is smaller than the 192 → 384 change | (a) 5.0e-14: met. **(b) 0.70, (c) 0.34: registered, not met**. (d) 0.30 then 0.10: met (peaks 0.730, 0.431, 0.327 N m) |
| T9 | RL step of the SL winding, 1 V through 0.1 Ω, `L` from the sweep | ≤ 1e-4 at 1, 2, 5 τ | 6.1e-6, 3.3e-7, 1.6e-7: met |
| T10 | Energy balance of SL turning with the winding shorted through 1 Ω and a conducting sleeve: `int -T Omega dt = int R I^2 dt + int P dt + Delta W` | ≤ 1e-2 (BDF2) | **−5.3e-2: registered, not met** (backward Euler −5.2e-2, reported) |
| T11 | Injections: rotation sign; Arkkio denominator; magnet sign; circle shift off by one pitch; BDF2 coefficient 1.45 | each detected | 2.0, 0.92, 2.0, 6.5e-2 (13× gate), orders 0.63 and −0.84: met |
| T12 | Identical bytes in one process and in a fresh process | identical | met |
| T13 | Refusals | named errors | 22 cases: met |
| T14 | Zero sources with the rotor turning and a conductor present | exactly 0 | met |

**The unmet gates share one cause.** The Arkkio torque carries an offset that depends on the mesh's orientation.
These polar meshes split every quadrilateral along the same diagonal, so they are not mirror-symmetric.

*Post hoc* (after the judged results), solving each machine on its mirror image (`y -> -y`) gives these torques at
the aligned position, where the exact torque is 0 by symmetry:

| Case | N | Torque | On the mirror image |
|---|---|---|---|
| SL | 96 | 6.23e-3 | −6.23e-3 |
| SL | 192 | 1.57e-3 | −1.57e-3 |
| SL | 384 | 3.94e-4 | −3.94e-4 |
| CG | 192 | 0.424 | −0.424 |
| CG | 384 | 0.152 | −0.152 |
| CG | 768 | 0.054 | −0.054 |

The sign flips exactly, so the offset is a discretization artefact of the mesh orientation, not a physical torque.
It falls about 4 times per mesh halving on SL and about 2.8 times on CG. On CG it is smaller with a band in the
middle of the gap (24.5–25.5 mm: 0.057 and 0.014 N m at N = 384 and 768).

- **SL torques (T2, T3, T10).** On SL, the offset is what separates Arkkio from the closed form (T2) and from the
  shell moment (T3).
- **T10.** It shifts the mean torque of T10 by about 5%: the offset at N = 192 is 1.6e-3 N m, against a mean torque
  of 3.1e-2 N m.
- **CG cogging (T8, T3).** It dominates the CG cogging values, whose co-energy derivative has peaks of 0.321, 0.283
  and 0.274 N m (N = 192, 384, 768).
- **Fields unaffected.** The fields, flux linkages and back-EMF are not affected (T1, T4).
- **Co-energy derivative.** The co-energy derivative has no such offset: its mean over a cogging period is exactly
  zero, and it is 1.1e-3 of `T_max` from the closed form on SL.

**Alternating-diagonal meshes remove the offset.** With `diagonals="alternating"` each quadrilateral takes the other
diagonal when its ring and sector indices have an odd sum. The mesh is then mapped onto itself by the reflection about
every node line, and the orientation offset cancels. The same cases and gates were re-judged with both meshes built
this way (registered before the code; `tests/galerkin/test_rotating_machine_alternating.py`). The uniform-mesh
verdicts above stand as recorded.

| Id | Gate (unchanged) | Measured on alternating meshes |
|---|---|---|
| T2 | max error / `T_max` ≤ 5e-3 at N = 192; error falls ≥ 3 times 192 → 384 | 4.65e-3, **1.17e-3**, 2.92e-4 (N = 96, 192, 384); ratio 4.00: met |
| T3 | (a) SL ≤ 1e-2 of `T_max`; CG ≤ 3e-2 of the peak at N = 384, smaller at 384 than at 192. (b) ≤ 1e-2 | (a) SL 2.6e-4; CG 7.9e-2 (192), 8.4e-3 (384): met. (b) 8.7e-5: met |
| T8 | (a) ≤ 1e-8; (b), (c) ≤ 2e-2 of the peak; (d) the 384 → 768 change is smaller than the 192 → 384 change | (a) 3.2e-13, (b) 3.1e-13, (c) 2.3e-14 at N = 384: met. (d) 0.040 then 0.0094: met (peaks 0.322, 0.283, 0.273 N m) |
| T10 | ≤ 1e-2 (BDF2) | −2.3e-3: met (backward Euler −7.3e-4) |
| T1, T4–T7, T9 | as above | all met: T1 7.1e-4 at N = 192 (order 2.00); T4 λ 3.7e-4, e 1.1e-3; T5 (a) 1.1e-12, (b) 2.5e-15 and 6.1e-15; T6 1.0e-3 and 1.1e-3; T7 BDF2 2.34 and 1.93, BE 0.96 and 1.02; T9 6.1e-6, 3.3e-7, 1.6e-7 |

Two new checks were registered with these. N1 compares Arkkio with the co-energy's central difference over one CG
cogging period, pointwise, against the co-energy peak; its gate (≤ 1e-2 at N = 384, and smaller than at 192) was set
after a probe. Measured: 5.6e-2 at N = 192 and 4.3e-3 at N = 384, met. N2 checks that the alternating meshes are mirror-invariant and the uniform ones are
not: met. The default meshes are unchanged, byte for byte (`tests/galerkin/test_polar_mesh_defaults.py`).

The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.

**Changes from the registration (no gate changed):**

- The torque band argument is named `integration_annulus_radii` (a registry name) instead of `torque_band`.
- T7 runs to 3.82 ms, twice the coarsest step, because 4 ms is not a whole number of coarse steps.
- The CG radial divisions scale with N (2 + 2 in the gap at N = 384).
- The T10 sleeve is iron (`mu_r = 1000`) with `sigma = 1e6 S/m`.
- T5's machine conductor currents are formed in the test from its potentials with the same BDF2 differences.

## Limits

- **Angles.** Whole pitches only (locked step); no interpolation (mortar or moving band) between pitches. **Do not hold the
  rotor for some steps to make the time step finer than a pitch:** the whole change of flux then falls into the steps in which it
  turns. The solver does not refuse it, but it gives a [warning](#rotor-steps). Holding it for 2, 4 or 8 steps per pitch made the peak back-EMF of SL, its
  winding shorted through 1 Ω, 2.4, 4.5 and 7.4 times too large and put its current wrong by 1.4, 3.6 and 6.4 times the peak
  (N = 96, alternating meshes, BDF2). Turn the rotor by the same number of pitches in every step; for a finer step, use more nodes on the
  circle.
- **Current steps.** A current step into a winding gives an impulse in `induced_voltage`, and with BDF2 a false one of the opposite
  sign in the second step: 1 and −0.5 of `L I/dt` after a step at `time[0]`, 1.5 and −0.5 after a later one (checked on SL at rest);
  backward Euler gives 1 and 0. See the [transient solver's limits](transient_eddy_current.md#limits).
- **Torque accuracy.** On the default (uniform) meshes the Arkkio torque has the mesh-orientation offset described
  above; build both meshes with `diagonals="alternating"`. The [documents](../simcase/em_rotating_machine2d.md#cell-diagonals) do
  so by default. The mesh functions keep `"uniform"`: alternating diagonals halve the rotational symmetry of a disk (from
  C_n to C_(n/2)), which other uses rely on, and an odd `n_theta` cannot take them. The exact cancellation needs a machine that is itself
  symmetric about a node line; for any other design
  no exact cancellation is claimed. The mesh is symmetric about node lines only: a magnet or slot that spans an odd number of
  cells has its middle between two node lines, and a symmetric machine then gets a false torque
  ([measured](../simcase/em_rotating_machine2d.md#cell-diagonals)). Use twice the `n_theta`.
- **Not modelled.** Nonlinear iron, mechanical dynamics (the angle is prescribed), skew, end effects, external
  circuits beyond one resistance per winding (use [`galerkin.circuit_rotating_machine`](circuit_rotating_machine.md)), P2 elements and axisymmetric machines.
- **Not validated against outside tools.** No commercial or third-party machine tool has been compared. The
  absolute cogging torque of a slotted machine has no external reference here.
