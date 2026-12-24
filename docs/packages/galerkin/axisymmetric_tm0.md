# Axisymmetric TM0 in the frequency domain

**English** | [한국어](../../locales/ko/pages/packages/galerkin/axisymmetric_tm0.md)

`galerkin.axisymmetric_tm0.solve_axisymmetric_tm0` computes the scattering parameters,
port impedances and fields of a body of revolution excited without azimuthal variation:
a via through a plate pair, a coaxial step, an open-ended coax on a flange. The fields
are `E = (E_r, 0, E_z)` and `H = H_phi e_phi`, and they follow `exp(-i omega t)`.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0

base = rectangle_mesh(3e-3, 1.2e-3, 60, 24)                # the (r, z) half plane in metres
r, z = base.nodes[base.triangles].mean(axis=1).T
# a coaxial via, then two plates
filled = ((z < 1e-3) & (r > 0.15e-3) & (r < 0.35e-3)) | ((z > 1e-3) & (r > 0.15e-3))
kept, triangles = np.unique(base.triangles[filled], return_inverse=True)      # the metal is left out of the mesh
nodes, edges = base.nodes[kept], base.boundary_edges
new = np.full(base.num_nodes, -1)
new[kept] = np.arange(len(kept))
ports = {"coax": new[edges["bottom"]], "rim": new[edges["right"]]}
mesh = Mesh(nodes, triangles.reshape(-1, 3), {}, {tag: e[(e >= 0).all(axis=1)] for tag, e in ports.items()})

result = solve_axisymmetric_tm0(mesh, frequency=[1e9, 5e9, 10e9], ports=("coax", "rim"),
                                relative_permittivity=4.0)
result.scattering_parameter[:, 1, 0]       # S21 at each frequency
```

## Formulation

The unknown is E in the (r, z) plane on lowest-order Nédélec (edge) elements. There is one
unknown per mesh edge, the line integral of E along it. With
`curl E = (dE_r/dz - dE_z/dr) e_phi`, the kernel solves (in `exp(+i omega t)`, converted
once on entry and exit by `galerkin._conventions`)

    int (1/mu) curl E . curl F 2 pi r dr dz - omega^2 int eps_c E . F 2 pi r dr dz
        - i omega int (n x H) . F dS = 0,      eps_c = eps0 eps_r - i sigma/omega.

Gradients of P1 functions lie in the edge space, so static fields and the TEM field
`E_r ~ 1/r` are represented without spurious stiffness. The 2 pi r weight keeps the axis
regular: edges on the axis carry `E_z` and take no condition.

**Low frequency.** The curl-curl part vanishes on gradients. Solving for the edge values
directly therefore loses digits roughly as `1/(k h)^2`: on a 1 mm patch the error was
2.3e-4 at 1 MHz and 9.2e-2 at 100 kHz, and the solve failed at 10 kHz. The solver instead
uses the change of variables `e = C a' - G phi` with these parts:

- `phi` is one value per vertex of the mesh graph contracted along the conducting walls, so
  its gradient vanishes there.
- `a'` lives on the cotree of a spanning forest of the free edges (tree-cotree gauge).
- The `phi` columns are scaled by `s/omega`, with `s^2` balancing the curl and Laplace
  diagonals.
- A symmetric diagonal equilibration is applied.

The map is one to one, so the discrete solution is the same, but as `omega -> 0` the
system splits into a gauged curl-curl block and a Laplace block. Every solve estimates the
1-norm condition number `kappa_1 = ||A||_1 onenormest(A^-1)` and is refused when
`kappa_1 eps > 1e-3`.

- **Conductors.** Perfect conductors are holes in the mesh. Every boundary edge that is not
  a port, the open boundary, a magnetic wall or on the axis holds tangential E = 0. A
  magnetic wall (`magnetic_walls`) is the natural condition `n x H = 0`.
- **Coaxial port.** A segment z = const between radii `a > 0` and `b`. The tangential E is
  projected on the TEM profile `1/r`, so `V = int_a^b E_r dr` and `Z0 = eta ln(b/a)/(2 pi)`.
  S uses voltage waves, `a = V_in / sqrt(2 Z0)`, referred to Z0 or to a real
  `reference_impedance`. Other profiles see a magnetic wall there, so evanescent TM0n
  modes decay back; place the port where they are small. `higher_mode_error` (F, P, P) estimates what they add to the
  error of S at each port, and `higher_mode_attenuation_constant` (F, P) in 1/m how fast it falls with the distance d, as exp(−2αd).
  The wall doubles the mode that it throws back, so the estimate is up to about twice the error.
- **Radial port.** A segment r = R between two plates. `E_z = V/d` is projected on the
  radial TEM mode, the incoming and outgoing Hankel waves `H_phi ~ H_1(k r)`. The waves are
  normalised to unit power: `a = N A` and `b = -N B` for the incoming and outgoing
  amplitudes A and B, with `N^2 = 2 eta d / k`. The sign makes S reciprocal, and the phase
  is that of the Hankel amplitudes.
- **Open boundary.** An arc of a sphere centred on the axis (axis to axis), or a hemisphere
  on a conducting plane (odd degrees) or a magnetic plane (even degrees). Outside it, space
  is homogeneous and unbounded. The boundary uses the exact Dirichlet-to-Neumann map of the
  outgoing TM_n0 multipoles `h_n(k rho) P_n^1(cos theta)`, degree by degree, with one
  degree per arc edge.

The result reports the power entering through the open boundary (`radiated_power`) and the
loss in the volume (`joule_power`) from the same discrete forms. The power balance
`sum |a|^2 - sum |b|^2 = P_rad + P_loss` and reciprocity `S = S^T` therefore hold to
solver precision.

The pre-registered first formulation used a nodal P1 unknown `h = H_phi`. P1 cannot hold
the curl-free field `H_phi = C/r`, so it carries a spurious stiffness: the error of a 10 mm
coax was 1.1 with six cells across the gap. That error grows as frequency falls. Edge
elements were adopted instead, recorded as post-hoc amendment 3 of the registration. The cases and gates did
not change.

## Contract

- `mesh`: a conforming triangle mesh of the (r, z) half plane in metres, `r >= 0`,
  covering the dielectric only.
- `frequency`: Hz > 0, a scalar or a 1D array.
- `ports`: boundary-edge tags in S-matrix order. A coaxial port needs a uniform medium
  next to it and a frequency below the first TM0n cutoff of its cross-section. A radial
  port needs a uniform, lossless medium and `k d < pi`.
- `relative_permittivity`, `relative_permeability`: scalars or exact region tables. Complex
  values follow `exp(-i omega t)` with `Re > 0` and `Im >= 0`.
- `electrical_conductivity`: S/m >= 0, scalar or table; None is 0.
- `open_boundary`: the tag of the spherical arc (see above).
- `magnetic_walls`: boundary-edge tags.
- `reference_impedance`: `{coaxial port tag: Ohm > 0}`; not allowed with radial ports.

`AxisymmetricTM0Result` holds the following, with F frequencies, P ports and M triangles:

| Field | Shape | Contents |
|---|---|---|
| `frequency` | (F,) | Hz |
| `scattering_parameter` | (F, P, P) | `S[f, i, j] = b_i/a_j` |
| `input_impedance` | (F, P) | `Z_ref (1 + S_jj)/(1 - S_jj)` on coaxial ports, nan on radial ports |
| `characteristic_impedance` | (F, P) | Z0, or V/I of the outgoing radial wave |
| `propagation_constant` | (F, P) | k of the port medium, 1/m |
| `magnetic_field` | (F, P, M) | `H_phi`, A/m, at triangle centroids |
| `electric_field` | (F, P, M, 2) | `(E_r, E_z)`, V/m, at triangle centroids |
| `incident_power` | (F, P) | power of the unit incident wave, `Re Z0/|Z0|` (1 on lossless ports) |
| `radiated_power` | (F, P) | W |
| `joule_power` | (F, P) | W |
| `ports` | — | the port tags |

Excitation j is a unit incident wave at port j with the other ports matched. A str for a
quantity raises TypeError.

## Limits

- TM0 only: no field varies with phi, so returns that are not axisymmetric (rings of
  ground vias) are approximated by cylinders.
- Lowest-order edge elements, NumPy, a direct sparse solve per frequency.
- Single-mode ports only.
- Re-entrant conductor corners slow the convergence (observed orders 1.3 to 1.6 below).
- Plate-pair resonances are physical and not refused; avoid them when comparing values.
- Low frequency is covered down to 1 Hz on the cases below. A solve whose estimated
  condition number times eps exceeds 1e-3 is refused with a ValueError naming the
  frequency.

## Validation

The cases (T1–T6) and gates were registered before any result. References are written in
`tests/galerkin/test_axisymmetric_tm0_solver.py` without the engine. Lengths are in mm. Levels
halve every cell; material interfaces are mesh lines.

| Case | Reference | Gate | Measured (finest level 3, 78,449 nodes for T1) |
|---|---|---|---|
| T1 coax a = 0.2, b = 0.5, L = 10: air 30 GHz, ε_r = 4(1 + 0.02i) 15 GHz, μ_r = 2 21.2 GHz | `S21 = exp(i k L)`, `S11 = 0` | finest ≤ 2e-3, order ≥ 1.8, Richardson ≤ 2e-4 | 4.0e-5, 3.8e-5, 4.0e-5; orders 2.00; Richardson 3.6e-8, 3.4e-8, 3.6e-8; abs(S11) ≤ 1.8e-6 |
| T2 ε_r = 4 slab, 3 mm, in the T1 coax, 30 GHz | TEM cascade (ABCD) | as T1 | S11 3.0e-5, S21 5.5e-5; orders 2.00; Richardson 2.5e-8, 4.4e-8 |
| T3 coax step b 0.5 → 1.0 (a = 0.2), ports at ±2, 10/50/100 GHz | mode matching, TM0n, 800 modes (change from 400: ≤ 4.4e-7, gate 1e-6) | finest ≤ 3e-3; extrapolated (observed order) ≤ 5e-4 | 6.0e-5, 1.9e-4, 4.7e-4; orders 1.73, 1.52, 1.45; extrapolated 8.0e-6, 4.2e-5, 3.1e-5 |
| T4 radial line d = 0.2, r 0.5 → 5, 30 GHz | matched: S11 = 0; shorted: `S11 = H0^(1)(kR)/H0^(2)(kR)` | as T1 | matched 2.0e-6, shorted 1.4e-6; orders 2.00; Richardson 2.2e-10 |
| T5 via (ε_r = 4; coax 0.15/0.35 below a plate pair d = 0.2 to R = 3, barrel shorted) | (a) closed rim, (b) radial rim; reciprocity, power, low-frequency L and C | reciprocity, power ≤ 1e-10; low-frequency ≤ 2e-3 | reciprocity 2.2e-14, power 3.6e-14, closed abs(S11) = 1 to 1.1e-15; at 0.05 GHz `Z_in/(-i omega L)` 2.9e-5 against the axisymmetric inductance (0.2893 nH), `Z_in (-i omega C)` 4.8e-6 against the axisymmetric capacitance (0.3368 pF, barrel ending 0.1 below the top plate) |
| T6 patch: TM_10 + TM_30 multipoles held on ρ = 1, hemisphere ρ = 3, 100 GHz | exact multipoles | L2 order ≥ 1.8, finest ≤ 2e-3 | 1.6e-3 at level 4; orders 2.08, 2.01, 2.00, 2.00 |
| T6 open coax 0.2/0.5 on a flange, hemisphere ρ = 3, 10/30/60/100 GHz | power balance; independent tool (separate comparison) | power ≤ 1e-10 | ≤ 3.8e-12 at every level |

Reciprocity and the power balance hold to ≤ 1e-10 in every lossless case. Measured: T3
3.0e-13 and 2.4e-12, T1 to T4 ≤ 2e-11.

**The axis.** On an 8 x 8 cell patch r, z in [0, 1] mm with interior nodes moved at
random, triangles touch the axis by edges and by vertices. Two checks were asked with
amendment 3; neither is a registered gate.

- The edge interpolant of `grad V` for random nodal V has zero discrete curl to 1.6e-16
  relative.
- With tangential E of V = z held off the axis, the solve gives `E = -z_hat` to 1.1e-6 at
  100 MHz, which is the `(k L)^2` term. The two-frequency extrapolation in `omega^2`
  removes that term and leaves 3.0e-8.

The 2 pi r weight alone handles the axis.

**Against refsol.** `tests/galerkin/test_axisymmetric_tm0_refsol.py` repeats T1–T4 and the
T6 patch against `refsol.axisymmetric_tm0`, the independent references, with the same gates:

- On coaxial ports refsol's pseudo-wave S equals the engine's voltage-wave S, because both
  ports share one Z0, complex included.
- For the radial port, the engine's Hankel-amplitude S11 is converted to refsol's input
  impedance at r1 in closed form. Relative errors at levels 0–3: shorted 3.4e-4 to 5.3e-6,
  matched 1.9e-4 to 3.0e-6, orders 2.00.
- The T6 patch's radiated power against refsol's TM_l0 power converges at order 2.00, to
  1.9e-3 at level 4.

That file imports `refsol.axisymmetric_tm0` ([page](../galerkin-refsol/axisymmetric_tm0.md)).

**Low-frequency piece** (registered before results; `tests/galerkin/test_axisymmetric_tm0_lowfreq.py`):

| Case | Gate | Measured |
|---|---|---|
| L1 axis patch, V = z, f = 1 Hz to 1 GHz | after the `omega^2` extrapolation ≤ 1e-8; direct ≤ 2 (kL)^2 + 1e-8 | 3.6e-15 to 3.7e-12 up to 100 MHz; **registered, not met: 3.7e-8 > 1e-8 at 1 GHz** (the O((kL)^4) remainder of the field); direct within the bound everywhere |
| L2 A–φ against the E formulation, T1/T3/T4/T5(b)/T6, levels 0–2 (T3 at 50 GHz) | ≤ 1e-9; reciprocity, power ≤ 1e-10 | 1.8e-11 to 6.1e-10; ≤ 9.9e-12 |
| L3 closed via, `L_eff = Z_in/(-i omega)` against the axisymmetric inductance, 1 kHz to 50 MHz | ≤ 2e-3 | 2.9e-5 to 3.4e-5 |
| L4 open via, `C_eff = 1/(-i omega Z_in)` against the axisymmetric capacitance, 1 kHz to 50 MHz | ≤ 2e-3 | 2.5e-6 to 5.0e-6 |
| L5 coax at 1 kHz and 1 MHz | ≤ 2e-3; reciprocity, power ≤ 1e-10 | `S21` 1.3e-12, 1.3e-9; `S11` 6.5e-12, 6.5e-9; ≤ 1.0e-14 |
| Refusal `kappa_1 eps > 1e-3` | predicted for the E formulation: 1 MHz accepted, 100 kHz and 10 kHz refused | all three refused (`kappa_1` 2.2e14, 2.2e16, 1.5e22): **registered, not met: at 1 MHz refused, `kappa_1 eps` about 4.9e-2 > 1e-3, where acceptance was predicted** (not asserted); the estimate is about 200 times the measured error there; A–φ: `kappa_1 eps` ≤ 5.2e-7, nothing refused |

The E formulation in that row is internal only (the equivalence check). Every public solve goes through A–φ, so no user-visible refusal list changes. A diagnosis made after the results, not a registered finding: the estimate is of the unscaled matrix, whose rows and columns differ in scale. A scaled estimate would need a new registration.

Two implementation changes were made after a gated run, as post-hoc items:

- The symmetric diagonal equilibration. Without it the open via at 1 kHz was refused at
  `kappa_1` = 4.0e14, because the port's rank-one term grows as `1/(omega C Z0)` against the
  Laplace block.
- A symmetric minimum-degree ordering in the factorisation, chosen for fill. SuperLU's symmetric mode was off with it
  until 2026-12-24, and SuperLU stored mostly zeros: 4.9 million entries instead of 0.7 million at 28,025 unknowns of a
  graded mesh, and 319 to 364 s for one frequency at 107,836. On 139 solves from 1 Hz to 600 GHz the change moved S by at most
  `3.0e-12`, and the same frequencies beside the resonances of a closed patch were refused.

Rules and thresholds did not change.

Two registered clauses are not met:

- **Criterion 3, truncation.** The registration asked that doubling the multipole count
  change the result by ≤ 1e-10. Registered, not met: 5.7e-4 > 1e-10 (level 0) down to
  1.1e-6 > 1e-10 (level 4), and it is not asserted. The tangential trace of edge elements is
  constant on each arc edge, so its multipole coefficients decay only algebraically, and
  the truncation is part of the mesh error. On the T6 patch the relative change of the
  field from doubling is 5.7e-4, 5.7e-5, 1.5e-5, 4.0e-6 and 1.1e-6 at levels 0 to 4. Adding
  degrees until the terms fall below 1e-12 (the registered rule for N) still changed the field
  by 1e-2 at 10,048 degrees. The clause stays recorded as not met. The test that checks the
  difference shrinks is a post hoc check, added after the results, not a replacement for the gate.
- **T6 convergence order.** For the open coax, the largest change of S11 between levels is
  0.063, 0.023, 0.0086 and 0.0033 (observed order 1.40). The re-entrant edges of the inner
  conductor and the flange cause this.

T5 and T6 values for the independent-tool comparison, finest level and extrapolation with
the observed order:

| Case | f (GHz) | S at level 4 | Extrapolated |
|---|---|---|---|
| T5(a) S11 | 1, 3, 10 | −0.98977−0.14268i, −0.90863−0.41760i, −0.07089−0.99748i | −0.98977−0.14268i, −0.90863−0.41760i, −0.07090−0.99748i (order 1.34) |
| T5(b) S11, abs(S21) | 1, 5, 10, 20 | −0.95270−0.17962i, 0.24515; −0.61793−0.59945i, 0.50875; −0.12767−0.74349i, 0.65645; 0.50224−0.34875i, 0.79128 | −0.95270−0.17962i, 0.24515; −0.61792−0.59946i, 0.50875; −0.12767−0.74350i, 0.65644; 0.50227−0.34879i, 0.79124 (order 1.56) |
| T6 S11 | 10, 30, 60, 100 | 0.61922+0.78521i, −0.90825+0.41720i, 0.65488−0.74559i, −0.89690+0.31906i | 0.61943+0.78505i, −0.90797+0.41780i, 0.65394−0.74643i, −0.89629+0.32098i (order 1.40); `P_rad/P_inc` 1.3e-5, 1.0e-3, 0.0152, 0.0936 |

Level 3 of T1 takes about 3 s per frequency. Level 4 of T6 (200,729 nodes, four
frequencies) takes about 2 minutes.

Refusals are tested:

- the frequency is zero, complex, infinite, boolean or text;
- a permittivity or permeability is active (`Im < 0`) or has `Re <= 0`; a conductivity is negative;
- a port list is empty or repeats a tag; a tag is unknown; ports is given as a plain string;
- a frequency is above the coax TM01 cutoff, or `k d >= pi` at a radial port;
- a radial port's medium is lossy, or a reference impedance is given with a radial port;
- a coaxial port reaches the axis;
- a region table does not match the mesh; a reference impedance names an unknown port or is not > 0;
- the open boundary does not lie on a circle centred on the axis.

## Frequency sweeps by model reduction

`sweep_axisymmetric_tm0(mesh, *, frequency, ports, ..., relative_tolerance=1e-8, iteration_limit=30)`
takes the inputs of `solve_axisymmetric_tm0` and returns S over many frequencies from a reduced model.
`frequency` is a strictly increasing array of at least three values, each admissible for the ports.

Every term of the kernel operator is a fixed matrix times a scalar function of ω: the curl part, −ω² ε0
times the permittivity mass, iω times the conductivity mass, the coaxial and radial port terms (iω/Z0 and
the Hankel ratios) and the degree-wise open-boundary terms. Each sample frequency is one full solve by the
public solver's path, tree-cotree gauge included. The real and imaginary parts of the drives' edge
solutions form a real orthonormal basis; a part is left out only when the relative residual the model keeps
without it is at most a hundredth of `relative_tolerance`. The reduced system is its congruence projection, so S = Sᵀ to
rounding. The samples start at both ends and the middle and are added where the relative residual of the
reduced solution is largest, until it is at most `relative_tolerance` or `iteration_limit` samples are
solved. Unlike the 3D sweep, no derivative moments are used. The residual is an estimate, not a bound.
In a band that starts at a low frequency (below about 10 MHz in the tested structures) it can stop at its
rounding floor above the tolerance and report `converged = False` although S is right: 1 MHz to 40 GHz on the
via into a radial line stopped at 1.4e-6 with S within 1.0e-10 of the per-frequency solver.

`AxisymmetricTM0SweepResult` holds `frequency`, `scattering_parameter` (with `reference_impedance` as in
the per-frequency solver), `relative_residual`, `sample_frequency`, `basis_size`, `greedy_residuals` and
`converged`; `evaluate(frequency=...)` gives S of the reduced model inside the band. Fields and powers
are not part of the sweep result.

Validation (`tests/galerkin/test_axisymmetric_tm0_sweep.py`,
`tests/galerkin/test_crosscheck_skfem_axisymmetric_tm0_sweep.py`,
`tests/galerkin/test_crosscheck_skfem_axisymmetric_tm0_sweep_lossy.py`):

- Level 1 meshes, 41 frequencies: coax with an ε_r 4 section (1–80 GHz), the same with σ = 0.5 S/m, the
  via into a radial line (1–40 GHz) and the open coax on a flange (10–120 GHz) agree with the
  per-frequency solver within 1e-6, with |S − Sᵀ| ≤ 1e-10, the largest singular value ≤ 1 + 1e-8 and, on
  the lossless closed cases, |1 − Σ|S|²| ≤ 1e-8.
- Blind stored values from an independent scikit-fem 12.0.2 axisymmetric Nédélec sweep of the level-2
  coax section (41 frequencies): the reduced model 1.6e-9 and 1.3e-9 (criterion 1e-6). The public direct
  solve differs by 4.0e-9 and 3.5e-9 over the 41 frequencies (1.4e-9 and 1.1e-9 at the three the test
  solves); the registered 1e-9 is **not met** and is reported, not asserted (the public solver goes through
  the a–φ gauge, the generator solves for the edge values directly; the cause of the difference was not
  measured).
- The conducting case converges with 11 samples and a residual estimate of 4.1e-10; its S is within 1.3e-9 of
  the stored values. Before 2026-12-23 a part was left out when it was below 1e-10 of its field, and this sweep
  stopped with the estimate at 1.9e-8, above the default tolerance.
- Level 2 meshes, 401 frequencies, against the per-frequency solver at every frequency: coax section
  7.0e-9 (11 samples, basis 22), the same with σ = 0.5 S/m 6.5e-9, a radial step in the coax (1–120 GHz)
  1.6e-9, the via into a radial line 7.0e-10, the open coax on a flange 2.9e-10, the via over 10 MHz–1 GHz
  4.4e-11 (3 samples). Largest singular value 1 + 3.5e-13, |1 − Σ|S|²| ≤ 7.0e-13 on the lossless closed
  cases, and the three |S11| minima of the ε_r 4 section found on the reduced model within a relative
  5.5e-5 of βd = nπ. The open flange at level 2 stopped unconverged, with its residual estimate at
  1.2e-6 after 9 samples; since 2026-12-23 it converges with 11 samples (2.7e-9), its S unchanged within 1e-14.
- Run time and memory (open flange, level 3, 99,776 triangles, 401 frequencies, one run each in a fresh
  process, one thread): reduced model 1151 s and peak 1130 MiB, per-frequency solver 3070 s and 5821 MiB,
  a ratio of 2.7; the registered ratio of at least 5 is **not met**. The two agree within 1.2e-8.

## Platform limits

Recorded from the report-only platform run 49356487510 (main `edf38e58d`); the threshold is unchanged and the
test stays as it is, so on the platforms named below it fails in report-only runs.
`tests/galerkin/test_axisymmetric_tm0_lowfreq.py::test_l1_static_field_on_the_axis_patch[1.0]` asserts that
the static field on the axis patch is within 2(kl)^2 + 1e-8 of (0, -1), kl = 2.096e-11 at 1 Hz, so about
1.0e-8. Measured largest difference: Linux 3.6e-15; macOS-15 2.033e-8. Windows-2022 met it in that run. The
higher frequencies of the same test met it on both.
