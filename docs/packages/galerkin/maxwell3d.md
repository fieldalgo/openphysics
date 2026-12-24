# Driven 3D time-harmonic electric field

[한국어](../../locales/ko/pages/packages/galerkin/maxwell3d.md)

`galerkin.maxwell3d` solves for the complex electric field amplitude E (V/m) on
Nédélec edge elements of order 1 (Whitney) or 2 on a linear tetrahedral `Mesh3D`:

∇×∇×E − k0² ε_r E = 0,  k0 = ω/c.

Complex amplitudes follow galerkin's public convention exp(−iωt). μ_r = 1, and n is
the outward normal.

## API

- `solve_time_harmonic_electric_field_3d(mesh, *, frequency, relative_permittivity,
  port_faces, driven_port, absorbing_faces=None)` drives a unit TE10 wave into
  `driven_port`. It returns `TimeHarmonicElectricField3DResult` with three fields:
  - `electric_field_line_integral` (V): one value per edge of `EdgeSpace3D(mesh)`,
    along the edge from its lower to its higher node id;
  - `electric_field` (V/m): the field at the tetrahedron centroids;
  - `scattering_parameter`: the column S_qd of the driven port.
- `scattering_matrix_3d(mesh, *, frequency, relative_permittivity, port_faces,
  absorbing_faces=None)` returns the (P, P) matrix S[q, d]. It factorizes once and
  drives each port in turn.
- Both take `element_order=1` (Whitney edges, the default) or `2` (second-order
  Nédélec). The results have the same fields for both orders.
- Both also take `solver="direct"` (the default) or `"gmres"` with `relative_tolerance=1e-10`
  ([iterative solver](#iterative-solver-gmres) for order 1; [with a layer](#iterative-solve-with-a-layer) for both orders; order 2
  without a layer is refused).

`frequency` is in Hz. `relative_permittivity` is a real or complex number with
Im ≥ 0 (passive under exp(−iωt)), or a `{region name: value}` map.

| Face tag in | Condition |
|---|---|
| `port_faces` | TE10 port: n×∇×E = −iβ E_t + 2iβ E_inc,t |
| `absorbing_faces` | first-order Silver–Müller: n×∇×E = −ik0 E_t |
| any other exterior face | perfect electric conductor, E_t = 0 |

A port must be a planar rectangle perpendicular to a coordinate axis, with sides
a > b. Its mode is e10 = sin(π(ξ − ξ0)/a) ŝ, where ξ runs along the long side from its
lower edge ξ0 and ŝ is the unit vector of the short side. Then β = sqrt(k0² − (π/a)²).
E_inc = e10 at the driven port and zero at the others.

The scattering parameters project the tangential field on each port plane onto e10:

P_q = ∫ E_t·e10 dS / (ab/2),  S_qd = P_q − δ_qd.

The incident amplitude is 1, and the phase reference is each port plane.

The following inputs are refused:

- a frequency outside a port's single-mode band π/a < k0 < min(2π/a, π/b);
- no port;
- a non-planar, non-rectangular or square port;
- material other than vacuum touching a port or absorbing face;
- Im ε_r < 0;
- a tag given two conditions;
- text where a number is expected.

A lossless system that is singular to rounding is refused with "singular Maxwell
system", using the same LU pivot test as `acoustics3d`.

## Discretization

The weak form is bilinear and complex symmetric:

∫ ∇×E·∇×F − k0² ε_r E·F dV − ik0 ∫_absorbing E_t·F_t dS − iβ ∫_ports E_t·F_t dS
= −2iβ ∫_driven E_inc·F_t dS.

- **Volume matrices:** the closed-form curl-curl and mass matrices of `edge3d`, with
  complex ε_r assembled as its real and imaginary parts.
- **Face matrices:** the exact tangential Whitney face mass.
- **Port load and projections:** these integrals contain sin(πξ/a), so they use the
  7-point degree-5 triangle rule.
- **Solve:** SuperLU, direct; or, with `solver="gmres"`, preconditioned GMRES (below). A resonance is
  refused by a pivot at rounding level; the pivots, whose reading copies the whole factor, are read only when a
  condition estimate from three solves is at most 1e-9 (guide, m = 12, 92,460 free unknowns: peak 2.58 GiB, before
  4.17 GiB).

Every admitted problem has a port with k0 > π/a. The low-frequency limit, where the
gradient null space of curl-curl makes the system singular, is therefore never
reached, and no gauge stabilization is used. Nédélec elements have no nonzero spurious
modes.

## Validation

The criteria (a)–(f) were registered before the code. The registration includes a
hand derivation of the boundary terms and of the reflection of the absorbing
condition.

- **Guide:** a = 0.02 m, b = 0.01 m, L = 0.04 m.
- **Meshes:** `box_mesh(a, b, L, 2m, m, 4m)` with m = 3, 6, 12. The cross-section is
  refined together with the axis.
- **Judged orders:** "last order" is the single ratio m = 6 → 12. The ratio 3 → 6 is
  reported only, because m = 3 was flagged as possibly pre-asymptotic.
- **Exact solutions:** E = ŷ sin(πx/a) g(z), with g and g′ continuous at material
  planes. The absorbing end reflects with R = (β − k0)/(β + k0).
- **Hash:** an order-free canonical mesh hash, the same as in `acoustics3d`, lets an
  independent tool rebuild the meshes.

`tests/galerkin/test_maxwell3d.py` asserts every criterion; all are met.

| Criterion | Threshold (last order, m = 6 → 12) | Result (orders 3 → 6, 6 → 12) |
|---|---|---|
| (a) empty guide, E L2 / curl norm | 1 ± 0.2 | met: 1.00, 1.00 / 1.00, 1.00 |
| (a) S21 relative error | 2 ± 0.3 | met: 1.99, 1.98 (1.8e-3 at m = 12) |
| (a) \|S11\| | ≥ 1.7 | met: 2.00, 2.00 (1.3e-3 at m = 12) |
| (b) dielectric section ε_r = 2.0, S11 / S21 relative error | 2 ± 0.3 | met: 2.05, 2.01 / 2.11, 2.01 |
| (b) ε_r = 2.0, E L2 | 1 ± 0.2 | met: 1.03, 1.01 |
| (b) ε_r = 2.0 + 0.1i, S11 / S21 relative error | 2 ± 0.3 | met: 2.04, 2.01 / 2.10, 2.01 |
| (b) ε_r = 2.0 + 0.1i, E L2 | 1 ± 0.2 | met: 1.02, 1.01 |
| (c) shorted guide with lossy slab, absolute S11 error at f_r(1 − 0.02), f_r, f_r(1 + 0.02) | 2 ± 0.3 | met: 1.98, 1.97, 1.97 (last) |
| (d) absorbing end, S11 relative error at 9, 10, 12 GHz | 2 ± 0.3 | met: 2.02, 1.99, 2.00 (last) |
| reciprocity \|S12 − S21\|/\|S21\|, every level | ≤ 1e-10 | met: at most 2.9e-14 |
| (e) refusals, (f) canonical hashes | as listed | met |

Reported:

- **Energy, empty guide:** |1 − |S11|² − |S21|²| is 4.5e-2, 1.1e-2 and 2.9e-3. It
  decreases at order 2. It is not an identity of the discretization, because the
  discrete port field is not pure TE10.
- **Energy, lossy section:** 1 − |S11|² − |S21|² minus the absorbed power
  ω ε0 ε″ ∫|E_h|² dV / (2 P_inc), relative to the absorbed power, is 2.2e-1, 5.9e-2 and
  1.5e-2 (orders 1.92, 1.98).
- **Resonance:** f_r = 8.029141 GHz from the closed form, where |S11| = 0.32452. The
  computed |S11_h(f_r)| is 0.31917, 0.32243 and 0.32394.
- **Absorbing-end reflection:** R = (β − k0)/(β + k0) is −0.2873, −0.2034 and −0.1230 at
  9, 10 and 12 GHz.

## Second order

`element_order=2` uses first-kind Nédélec elements of degree 2: 20 functions per
tetrahedron, two per edge and two per face. They are defined from global node ids,
with W_ab = λ_a∇λ_b − λ_b∇λ_a for a < b:

- each edge (a < b) carries λ_a W_ab and λ_b W_ab;
- each face (a < b < c) carries λ_c W_ab and λ_b W_ac.

No orientation signs are needed. The edge line integral reported in
`electric_field_line_integral` is the mean of the edge's two coefficients.

Integration:

- **Volume matrices:** a degree-5 rule, exact for constants per tetrahedron.
- **Face matrices, port load and projections:** a collapsed 6 × 6 Gauss–Legendre
  rule, exact to degree 10.

The matrix of both orders is factorized in SuperLU's symmetric
mode, which prefers diagonal pivots. The unknowns are eliminated in a nested-dissection order made
from the mesh positions, which fills the factor less than SuperLU's minimum degree. With plain partial pivoting the
fill-reducing ordering was lost. First order without a layer took this factorization on 2026-12-23: its results no longer agree with the
earlier ones bit for bit. On well-conditioned problems they agree within the registered 1e-10 (largest measured difference 1.7e-13).
On ill-conditioned ones both are less accurate and differ by more: 2.6e-9 for a radiation problem in a box of about 1/1000 of a
wavelength, and more than 1e-6 at lower frequencies. Each second-order solve with the symmetric-mode factor takes one step of iterative
refinement: without it, flat second-order meshes (1:100) lost two to three digits at some frequencies. When the symmetric-mode factor meets an exact zero pivot, has a pivot at rounding level of the largest, or a
check solve has a backward error above 1e-10 (measured 8e-16 to 6e-15 on well-conditioned problems, 1e-11 on flat second-order elements), the matrix is factored again with
partial pivoting in SuperLU's minimum-degree ordering: without pivoting, a matrix can meet a zero pivot under one platform's
floating-point order and not another's. The fallback is tested by injecting the failure; it has not been observed on Linux.

The second-order criteria were registered before the second-order code.

- **Meshes:** m = 2, 4, 8. "Last order" is the ratio 4 → 8.
- **Predictions:** order 2 for E and curl E, and about 4 for the S errors.
- **Thresholds:** E and curl E 2 ± 0.3; S errors ≥ 3.0; reciprocity ≤ 1e-10.
- **Tests:** `tests/galerkin/test_maxwell3d_p2.py`.

| Criterion | Threshold (last order, m = 4 → 8) | Result (orders 2 → 4, 4 → 8) |
|---|---|---|
| (a) S21 relative error / \|S11\| | ≥ 3.0 | met: 3.94, 3.99 / 3.75, 3.92 |
| (b) ε_r = 2.0, S11 / S21 relative error | ≥ 3.0 | met: 3.91, 4.00 / 3.90, 4.00 |
| (b) ε_r = 2.0 + 0.1i, S11 / S21 relative error | ≥ 3.0 | met: 3.92, 4.00 / 3.90, 4.00 |
| (c) absolute S11 error at f_r(1 − 0.02), f_r, f_r(1 + 0.02) | ≥ 3.0 | met: 4.01, 4.01, 4.01 (last) |
| (d) S11 relative error at 9, 10, 12 GHz | ≥ 3.0 | met: 3.99, 3.98, 4.01 (last) |
| reciprocity, every level | ≤ 1e-10 | met: at most 2.4e-14 |
| order 1 bit-unchanged, refusals, hashes | as listed | met |
| (a), (b) E L2 and curl relative errors | 2 ± 0.3 | **not met as run**: 1.00–1.01 for each (see below) |

The E L2 and curl rows are not met as run. These are the tests that assert them as
registered, in a separate commit.

**Post-hoc diagnosis.** This came after the results and does not change any criterion.
As first run, the error helper evaluated the order-2 basis at points in sorted-vertex
order but placed the physical points in the original vertex order. The field and the
closed form were therefore compared at different points, which gave the E L2 and curl
orders of 1.00–1.01 above.

The corrected helper reports an error at rounding level for a field that lies in the
space. Rerun with it, the E L2 orders are 1.98, 1.99 in (a), 1.99, 1.99 in (b) with
ε_r = 2.0, and 1.98, 1.99 in (b) with ε_r = 2.0 + 0.1i. The curl orders are 1.98–2.00.
These values are reported here and do not turn the rows into passes.

**Measured cost.** At m = 8 the order-2 system has 164 720 unknowns. One symmetric-mode
factorization takes about 90 s and 3.7 GB.

**Order 2 against order 1, lossy section (b), S21 relative error:**

| Order 1 | Order 2 |
|---|---|
| m = 6 (13 650 edges): 1.2e-2 | m = 4 (21 752 unknowns): 5.3e-4 |
| m = 12 (102 900 edges): 3.0e-3 | m = 8 (164 720 unknowns): 3.3e-5 |

**Other reported values:**

- **Energy, empty guide:** |1 − Σ|S|²| is 7.2e-4, 3.9e-5 and 2.3e-6.
- **Energy, lossy section:** the balance against the absorbed power differs by 3.4e-3,
  2.0e-4 and 1.2e-5 (orders 4.10, 4.03).

## Modal (TEM) ports

`solve_modal_ports_3d(mesh, *, frequency, relative_permittivity, port_faces, modes,
absorbing_faces=None)` drives each port in turn with a TEM mode that the caller
supplies, on Whitney edges (order 1 only). A port is any set of tagged exterior faces;
it need not be a rectangle or perpendicular to an axis.

- `modes` is a real (P, E) array. Row p holds the line integrals of port p's tangential
  mode field along the edges of `EdgeSpace3D(mesh)`, from the lower to the higher node
  id, and is zero off the port's faces. For a coaxial port this is the edge difference
  φ(lower) − φ(higher) of a 2D Laplace potential on the port face.
- The port medium is the permittivity of the tetrahedra touching the port. It must be
  one real positive value; vacuum is not required. β_p = k0 √ε_r.
- `frequency` is a number or a strictly increasing 1-D sequence in Hz. The curl-curl and
  mass matrices are assembled once; each frequency is one factorization shared by all
  drives.

With B_p the exact tangential face mass of port p (`tangential_face_mass_3d(mesh, tags)`,
the same matrix as the conductor-wall terms) and n_p = e_pᵀB_p e_p, the port condition
is n×∇×E = −iβ_p E_t + 2iβ_p e_d,t at the driven port d, and

P_q = e_qᵀB_q x / n_q,  S_qd = (P_q − δ_qd) √(β_q n_q / (β_d n_d)).

S is normalized to power waves, so the scale of a mode does not change S; its sign sets
the port's reference direction. The result `ModalPorts3DResult` holds `frequency`
(F,), `scattering_parameter` (F, P, P), `electric_field_line_integral` (F, E, P) in V for
an incident tangential field whose edge line integrals are the given mode in volts, and
`relative_residual` (F, P). Complex amplitudes follow exp(−iωt): a matched line of length
L gives S21 = exp(+iβL). A caller on exp(+jωt) takes the complex conjugate of the field
and S (real ε_r).

Validation (`tests/galerkin/test_maxwell3d_modal.py`,
`tests/galerkin/test_crosscheck_skfem_maxwell3d_modal.py`):

- **Analytic coax line** (inner radius 0.25 mm, outer 1 mm, length 5 mm, ε_r 4, 1 GHz):
  |S21 − exp(iβL)| is 4.39e-3, 1.68e-3 and 5.24e-4 on three refinements (criterion: decreasing,
  < 0.02 on the finest); |S11| < 0.02, reciprocity and residual ≤ 1e-8.
- **Independent scikit-fem 12.0.2 assembly**, stored values, same mesh (canonical hash) and
  the generator's own Laplace port mode, ε_r 4 with and without a lossy 2.2 + 0.05i slab,
  1 and 3 GHz: max |ΔS| 2.3e-13, 7.6e-14, 3.5e-13 and 2.8e-13; edge integrals 4.6e-12 of
  the largest (criterion 1e-9).
- **Port mode energy**: e B e of the coax mode tends to 2π / ln(b/a) on three refinements
  (6.5e-2, 1.8e-2, 4.7e-3).

## Frequency sweeps by model reduction

`sweep_scattering_3d(mesh, *, frequency, relative_permittivity, port_faces, modes=None,
absorbing_faces=None, relative_tolerance=1e-8, iteration_limit=30)` returns S over many
frequencies from a reduced model, on Whitney edges. `modes=None` takes rectangular TE10
ports under the rules of `scattering_matrix_3d`, and every frequency must lie in every
port's single-mode band. Given modes, it takes the TEM ports of `solve_modal_ports_3d`.
`frequency` is a strictly increasing sequence of at least three values in Hz.

The system is affine in the coefficient functions 1, −k0², −ik0 and −iβ_p(k0), where
β_p = √(k0² − (π/a)²) for a TE10 port. At each sample frequency, one factorization gives
the field and its k0-derivative for every drive (multipoint Hermite moment matching).
Their real and imaginary parts form a real orthonormal basis V; a part is left out only when
the relative residual the model keeps without it is at most a hundredth of
`relative_tolerance` (before 2026-12-23, when it was below 1e-10 of its field, which could stop a
sweep above its tolerance). The reduced system is
the congruence VᵀA(k0)V. This keeps it complex symmetric, so S = Sᵀ to rounding, and keeps
the semidefinite structure of every term. The samples start at the two ends and the middle
of the requested frequencies. The greedy then adds the frequency where the relative
residual |b − AVy| / |b| of the reduced solution is largest, until that residual is at
most `relative_tolerance` or `iteration_limit` samples have been factorized. The residual
is an estimate, not a bound: the Helmholtz operator is indefinite.

`ScatteringSweep3DResult` holds `frequency`, `scattering_parameter` (F, P, P) with the
definition of the per-frequency solver, `relative_residual` (F,), `sample_frequency`,
`basis_size`, `greedy_residuals` (the largest residual after each step) and `converged`.
`result.evaluate(frequency=...)` returns S of the reduced model at other frequencies inside the
swept band without a full solve.

Validation (`tests/galerkin/test_maxwell3d_sweep.py`,
`tests/galerkin/test_crosscheck_skfem_maxwell3d_sweep.py`):

- **Waveguide with a dielectric slab** (ε_r 4, and 4 + 0.2i; m = 3; 41 frequencies in
  7.6–14.9 GHz): max |S − S_direct| 5.6e-14 and 5.2e-14 against `scattering_matrix_3d` at
  every frequency (criterion 1e-6), |S − Sᵀ| ≤ 1e-10, largest singular value ≤ 1 + 1e-8. The
  reduced model adds no error against the closed-form slab cascade beyond the direct solve's
  (criterion 1e-6).
- **Coax with a dielectric section**, blind stored values from an independent scikit-fem
  12.0.2 direct sweep (ε_r 10 and 10 + 0.5i, 41 frequencies in 0.5–20 GHz, resonances at
  9.48 and 18.96 GHz): max |S − S_stored| 2.5e-12 and 4.0e-12 (criterion 1e-6); the direct
  modal-port solve 1.4e-11 and 1.2e-11 (criterion 1e-9). The record also stores the generator's mesh (node
  coordinates and tetrahedra, added 2026-12-16 by a recorded rebaseline whose S values are
  byte-identical to the first ones), so the test accepts the recipe's mesh when its hash matches
  or when the tetrahedra are the same and every node is within 4 machine epsilon of the stored
  coordinates: Windows rounds r cos t, r sin t differently in the last bits.

The registered study (criteria fixed before the code; Linux x86_64, Python 3.13.18, NumPy 2.5.5,
SciPy 1.18.1, 4 CPUs) ran six cases on 401 frequencies against the per-frequency solvers: the
empty guide (W1), an ε_r 4 slab (W2), a 4 + 0.2i slab (W3) and an absorbing end (W4), all at
m = 6, and the coax section with ε_r 10 (C1) and 10 + 0.5i (C2).

| Criterion | Threshold | Result |
|---|---|---|
| max \|S − S_direct\| over 401 frequencies | 1e-6 | met: ≤ 1.8e-11 in every case |
| \|S − Sᵀ\| | 1e-10 | met: ≤ 3.8e-14 |
| largest singular value of S | 1 + 1e-8 | met in every case |
| lossless TE10 energy, against the direct solve | 1e-6 | met: ≤ 6.3e-14 |
| lossless coax C1: \|1 − Σ\|S\|²\| | 1e-8 | **registered, not met**: 1.2e-5, the same value as the direct solve and the independent scikit-fem sweep |
| resonance of \|S11\| against the closed form, W2 | 5e-2 relative | met: 3.5e-3 |
| resonances of C1 (9.48, 18.96 GHz) | 5e-3 relative | **registered, not met**: 8.0e-3 and 1.4e-2; the direct solve has its minimum at the same frequency (discretization, not reduction) |
| closed form: reduced error minus direct error | 1e-6 | met: ≤ 3e-13 |
| error decrease from the first to the last model | 4 decades | met for W2 (11.3); **registered, not met** for C1 (2.3: the three-sample model is already at 4e-9) |
| residual at stop ≤ 1e-8 with the S criterion met | — | met in every case |
| time, W2 at m = 8 (31,416 edges), 401 frequencies | ratio ≥ 5 | met: 92 s against 2,379 s (25.9) |

The 1 − Σ|S|² of the lossless coax is power at the port faces outside the projected TEM mode: the
discrete model does not conserve the projected power exactly, so the registered criterion assumed an
identity that does not hold. The direct solves differ from the closed forms by 0.036 (W1), 0.14 (W2)
and 0.18 (C1) at these meshes; that is discretization error, unchanged by the reduction. Peak memory of
the m = 8 run was 1,144 MiB for the sweep and 1,023 MiB for the direct sweep, each in a fresh process;
the cause of the difference was not measured.

## Iterative solver (GMRES)

With `solver="gmres"` and order 1 without a [layer](#iterative-solve-with-a-layer) each drive is solved by right-preconditioned restarted
GMRES (restart 300, at most 3,000 iterations, zero start) on the free edges. The preconditioner is the real
auxiliary-space (Hiptmair–Xu) operator of the 3D eddy-current solver, applied to the real and imaginary parts and
built on the positive definite K + k0² M_|ε| (curl-curl plus the edge mass with |ε_r|): one symmetric Gauss–Seidel
sweep, one PyAMG V-cycle on the nodal vector space and one on the vertex gradients, the last subtracted (on discrete
gradients the system acts as −k0² M, the opposite sign of K + k0² M; since 2026-12-20). A solve is accepted when the
recomputed residual ‖b − A x‖ ≤ `relative_tolerance` ‖b‖; otherwise a ValueError names the residual and suggests the
direct solve. It needs the optional PyAMG extra (`pip install "galerkin[amg]"`), otherwise `AMGUnavailableError`.
`sweep_scattering_3d` and `solve_modal_ports_3d` keep the direct solve. There is no size limit; the largest size
measured is below.

The cases and gates (M1–M4) were registered before the code; probes before that are not counted. Linux container,
4 vCPUs, 15 GiB, one BLAS thread, a fresh process per measured run. The guide is that of Validation
(0.02 × 0.01 × 0.04 m, `box_mesh(a, b, L, 2m, m, 4m)`). Tests: `tests/galerkin/test_maxwell3d_gmres.py` (M1, M4 and
the refusals); M2 and M3 are study runs.

| Check | Gate | Measured |
|---|---|---|
| M1 against the direct solve, m = 6: empty at 1.3 and 1.7 f_c, slab ε_r = 4, slab 4 + 0.5i, absorbing end | field relative difference and \|S − S_direct\| ≤ 1e-8 | field ≤ 6.5e-10, S ≤ 4.0e-11; 140–457 iterations — met |
| M2 mesh dependence, empty guide at 1.5 f_c, m = 6, 12, 24 | it(24)/it(12) ≤ 1.5 | 157, 268.5, 929.5 iterations (mean of the two drives): 1.71, then **3.46: registered, not met** (predicted 1.6–2.0) |
| M3 size, m = 24 (756,888 unknowns) | 13 GiB, 3,600 s, max \|S − S_exact\| ≤ 1.1 times the m = 12 direct solve's (2.01e-3) | 2,597 s, 8.06 GiB, 928 and 931 iterations; max \|S − S_exact\| 5.1e-4 — met |
| M4 without the gradient correction, m = 6 | ≥ 2 times the iterations | 393 against 157 (2.5 times) — met |
| M2 with the gradient correction subtracted (2026-12-20) | it(24)/it(12) ≤ 1.5 | 123.5, 153, 271 iterations (mean of the two drives): 1.24, then **1.77: registered, not met** (predicted 1.6–1.8); fewer than before at every level |
| M1, M3, M4 re-run (2026-12-20) | as above | M1: field ≤ 4.8e-11, S ≤ 2.1e-11, 104–254 iterations — met; M3: 729 s (before 2,597 s), 7.41 GiB, 271 iterations, max \|S − S_exact\| 5.1e-4 — met; M4: 393 against 124 (3.2 times) — met |

**Gradient sign (2026-12-20).** Registered after M2 was missed and before the change. The correction on the vertex
gradients was first added with the sign of the definite K + k0² M; on gradients the system acts with the opposite
sign, so the preconditioned spectrum had a cluster at −1. Subtracting it moves that cluster to +1 and cuts the
iterations at every level (table). The remaining growth follows the auxiliary-space approximation of
(K + k0² M)⁻¹ itself: its preconditioned conjugate-gradient count on that definite operator rises from 25 (m = 12) to
34 (m = 24), and with an exact inverse GMRES takes 66 and 88 iterations at m = 6 and 12 (measured on a random right
side before the registration). The direct solve remains the default.

**Where it does not converge (measured 2026-12-23).** A guide with conducting walls converges as above. A cube open on
five sides did not, at either size tried: vacuum, a 0.02 × 0.01 m TE10 port in the middle of z0, the rest of z0 conducting, the
other five faces absorbing, 1.5 f_c, cells of 2.5 mm (10.7 per wavelength).

| Edge of the cube | `solver="gmres"` | `solver="direct"` |
|---|---|---|
| 0.04 m (1.5 wavelengths) | refused after 3,000 iterations at a residual of 2.3e-2 (237 s) | not run |
| 0.06 m (2.2 wavelengths, 100,332 free edges) | refused after 3,000 iterations at a residual of 4.9e-2 (773 s) | 791 s, 6.1 GiB |

Times are from runs side by side with others. No field is returned; the call raises, for the 0.06 m cube:

```text
ValueError: GMRES stopped after 3000 iterations at a relative residual of 4.893e-02, above relative_tolerance (1.0e-10), on 100,332 free edges; no field is returned and the cause was not determined. Use solver="direct", which needs more memory: near 100,000 free edges its measured peak was 2.6 GiB for a waveguide and 6.1 GiB for a cube
```

Near a resonance of a closed structure the iteration also stops this way; with five absorbing faces that is unlikely here, and
the cause is not established. For such an open domain use `solver="direct"`: a compact shape takes more memory than a guide
of the same size (6.1 GiB at 100,332 free edges here). Or replace the absorbing faces by a perfectly matched layer: the option
then uses [another preconditioner](#iterative-solve-with-a-layer), which solved this shape in vacuum in 10 to 14 iterations. The smaller cube fails too, so fewer wavelengths is no remedy; whether material
loss helps was not measured.

## Perfectly matched layer

`pml=PMLBox(...)` on `solve_time_harmonic_electric_field_3d` and `scattering_matrix_3d` (orders 1 and 2)
adds a Cartesian perfectly matched layer around an inner box. `PMLBox` is the class of
[`galerkin.acoustics3d`](acoustics3d.md), re-exported as `galerkin.maxwell3d.PMLBox`: beyond the inner box
along axis j, s_j = 1 + iσ_j/ω with σ_j = σ_max (ξ/d)², and edges and corners take every stretching. The
layer is the anisotropic medium ε = μ = Λ, Λ = diag(s_y s_z/s_x, s_x s_z/s_y, s_x s_y/s_z):

- ∫ (Λ⁻¹ ∇×E)·∇×F − k0² (ΛE)·F dV in the layer; the system stays complex symmetric.
- Tetrahedra with every vertex in the inner box keep the exact matrices; the others are integrated
  with the Grundmann–Moeller degree-5 rule. The PML system is factored in SuperLU's symmetric mode
  and the same order, with the partial-pivoting fallback of the second-order system.
- The layer's tetrahedra must be vacuum, its outer faces are perfect conductors, and ports and
  absorbing faces must lie in the inner box. Otherwise the call is refused.
- `pml=None` (the default) never runs the layer's code: when the layer was added its results stayed bit-identical
  (sha256 of nine result sets, OpenBLAS Haswell and SkylakeX). Since the factorization of 2026-12-23 they agree with those
  within the registered 1e-10 on well-conditioned problems.
- Not offered: modal ports, `sweep_scattering_3d` (the layer is not affine in k0), and media inside the
  layer. `solver="gmres"` is offered with [its own preconditioner](#iterative-solve-with-a-layer).

A layer of thickness d at normal incidence reflects exp(−2βσ_max d/(3ω)) in the continuum; choose
σ_max from that target.

**Validation** (registered before the layer was written). Guide a × b = 0.02 × 0.01 m, TE10 at
10 GHz (β = 138.75 1/m), meshes `box_mesh(a, b, 0.06, 2m, m, 6m)`, inner box z ≤ 0.04 m, layer
d = 0.02 m on z1, port z0. R_c is the target continuous reflection; the continuous
S11_c = −exp(2iβ(0.04 + d)) R_c. `tests/galerkin/test_maxwell3d_pml.py` and
`test_crosscheck_skfem_maxwell3d_pml.py` assert every row.

| Id | Criterion | Gate | Result |
|---|---|---|---|
| W0 | first-order absorbing end, \|S11\| vs (k0 − β)/(k0 + β) = 0.2034, m = 6 | ≤ 5e-3 | met: 0.20331 |
| W1a | R_c = 0.1: \|\|S11\| − R_c\|/R_c, m = 6; 12 | ≤ 3e-2 | met: 2.45e-2; 6.47e-3 |
| W1b | R_c = 0.1: \|S11 − S11_c\|/\|S11_c\|, m = 12; order 6 → 12 | ≤ 5e-2; ≥ 1.5 | met: 1.70e-2; 1.99 |
| W2 | R_c = 1e-8: \|S11\|, m = 6; m = 12 | ≤ 1.0e-2; ≤ half of m = 6 | met: 5.92e-3; 1.48e-3 |
| W3 | order 2: W1a at m = 3, 6; W2 at m = 3 | ≤ 3e-2; ≤ 1.0e-2 | met: 2.2e-4, 1.4e-5; 1.8e-4 |
| W4 | order 2 / order 1 W1b error, m = 6 | ≤ 0.25 | met: 1.1e-3 |
| X1 | stored scikit-fem 12.0.2 (BSD-3-Clause) values, W1 at m = 3 | ≤ 1e-8 | met: S11 2.7e-13, edges 6.4e-14 |
| Y1 | max \|A − Aᵀ\|/max \|A\|, orders 1 and 2 | ≤ 1e-14 | met: 1.1e-16, 3.8e-16 |

Reported: \|S11\| at m = 3, 6, 12 for R_c = 0.1 is 0.0924, 0.0976, 0.0994; for R_c = 1e-8 (the
discrete reflection of a steep layer) 2.3e-2, 5.9e-3, 1.5e-3, falling as h². The X1 record solves the
same stretched form with scikit-fem's own assembly and the same quadrature points.

Injected defects, each run once and not committed: a flipped sign of σ (W1a 97), Λ in the curl term
(W1a 1.03) and an unstretched mass term (W1a 11.4) all fail W1a and W2; the default path assembled
through the layer code with no layer changes the B0 hashes.

### Iterative solve with a layer

`solver="gmres"` with a layer, orders 1 and 2, solves each drive by right-preconditioned restarted GMRES (restart 100, at
most 1,000 iterations, zero start). It needs NumPy and SciPy only. `solver="direct"` stays the default. Order 2 *without* a layer is
refused (last table row below).

- **Preconditioner:** the mesh is cut into slabs across its longest axis, each four local elements thick and extended by one
  element layer on both sides. On the cut faces a slab carries the first-order impedance condition
  n×∇×E = −ik0√ε_r E_t, stretched inside the layer. The slabs are factored in single precision and solved one after the
  other, forward and then backward.
- **Acceptance:** first the recomputed residual, ‖b − A x‖ ≤ `relative_tolerance` ‖b‖. A small residual does not bound the error
  near a resonance, so ‖A⁻¹‖ is then estimated by three steps of inverse iteration, and the call is refused when
  ‖A⁻¹‖ ‖b − A x‖ / ‖x‖ exceeds 1000 `relative_tolerance` or 1 %, whichever is smaller. The estimate costs 1.2 to 3 times
  the iteration itself in vacuum and up to 5 times with a lossless dielectric; the times below include it.
- **Refusals:** a ValueError, never a field and never a silent direct solve. It names the residual or the resonance and what to do next:
  `solver="direct"`, a coarser mesh, a frequency shifted by 1 % or more, or a larger `relative_tolerance` when rounding is the limit (it is near 1e-14).
  A refusal for lack of convergence comes after 1,000 iterations, so it costs far more than a solve (table on dielectrics below).
- **Memory:** up to 3.2 kB per unknown for the stored vectors (100 iterations before a restart), besides the slab factors.

**When it pays in vacuum** (one BLAS thread, 4 vCPUs, 15 GiB, each run alone, one port; time from the call to the field, without the mesh). Shapes:
*ended guide* as in Validation above; *open cube* with the 0.02 × 0.01 m port in the middle of z0 and a layer of four
elements on the other five sides, 1.5 f_c, inner edge as given; *long guide* with 0.32 m in front of the layer.

| Case | Free unknowns | `solver="direct"` | `solver="gmres"` | Iterations |
|---|---|---|---|---|
| ended guide, order 1, m = 6 | 16,236 | 5.3 s, 0.30 GiB | 2.7 s, 0.24 GiB | 12 |
| open cube 0.04 m, order 1 | 76,184 | 83 s, 2.9 GiB | 36 s, 1.0 GiB | 10 |
| long guide, order 1, m = 6 | 92,004 | 11 s, 1.0 GiB | 20 s, 0.7 GiB | 19 |
| ended guide, order 1, m = 12 | 137,448 | 217 s, 5.3 GiB | 49 s, 1.4 GiB | 23 |
| open cube 0.06 m, order 1 | 192,432 | 521 s, 10.7 GiB | 81 s, 2.0 GiB | 11 |
| open cube 0.10 m, order 1 | 690,272 | not run | 447 s, 8.3 GiB | 14 |
| ended guide, order 2, m = 3 | 10,728 | 1.9 s, 0.16 GiB | 6.4 s, 0.25 GiB | 7 |
| long guide, order 2, m = 3 | 60,792 | 8.0 s, 0.6 GiB | 21 s, 1.1 GiB | 15 |
| ended guide, order 2, m = 6 | 92,088 | 60 s, 2.0 GiB | 53 s, 1.2 GiB | 11 |
| open cube 0.04 m, order 2 | 110,492 | 157 s, 3.4 GiB | 68 s, 1.7 GiB | 7 |
| open cube 0.08 m, order 2 | 422,604 | above 13 GiB | 446 s, 8.1 GiB | 9 |

So in vacuum it pays for compact shapes from the smallest size measured, about 80,000 unknowns. For an ended guide of order 2 the times
are about even at 90,000, with 40 % less memory. It does not pay for a long narrow guide, whose direct factor stays small. Every further port adds the iteration and most of the estimate again.
Up to four elements along the longest axis give one slab, that is a direct solve in single precision, and up to eight give two that
overlap over most of the mesh: little or no memory is saved.

**With a dielectric it can be far slower, or fail.** The guide has order 1 at m = 4 or order 2 at m = 3, 11 GHz, 0.01 m of vacuum in front of and
behind the dielectric, then the layer. The cube is the open cube 0.04 m of order 1 with a dielectric block of 0.02 m edge in its middle. Measured as above.

| Case | Free unknowns | `solver="direct"` | `solver="gmres"` | Iterations |
|---|---|---|---|---|
| guide, ε_r = 4 over 0.08 m, order 1 | 9,072 | 0.6 s | 2.7 s | 32 |
| guide, ε_r = 4 over 0.32 m, order 1 | 27,216 | 1.5 s | 20 s | 77 |
| guide, ε_r = 10 over 0.08 m, order 1 | 9,072 | 0.6 s | 5.7 s | 58 |
| guide, ε_r = 10 over 0.16 m, order 1 | 15,120 | 1.0 s | **refused** after 26 s, residual 0.61 | 1,000 |
| guide, ε_r = 10 + 1i over 0.16 m, order 1 | 15,120 | 1.0 s | 1.9 s | 10 |
| guide, ε_r = 4 over 0.16 m, order 2 | 35,760 | 4.7 s | 30 s | 38 |
| guide, ε_r = 10 over 0.16 m, order 2 | 35,760 | 5.7 s | 68 s | 81 |
| open cube, vacuum | 76,184 | 82 s | 30 s | 10 |
| open cube, block ε_r = 4 | 76,184 | 101 s | 35 s | 15 |
| open cube, block ε_r = 10 | 76,184 | 121 s | 67 s | 33 |

The iterations grow with the length and the permittivity of a lossless dielectric; material loss removes the growth. For a guide filled with a lossless
dielectric use `solver="direct"`. Every field returned here agreed with the direct solve to 1.1e-10. The cause is not established.

**Validation.** Cases and gates were registered before the code, and every judged run was made with two kernels (OpenBLAS and
NumPy as detected, and Haswell without AVX-512). The table gives the worse of the two.

| Check | Gate | Measured |
|---|---|---|
| H1 against the direct solve: ended, long, compact and unstructured meshes | field relative difference and \|S − S_direct\| ≤ 1e-8 | field ≤ 1.7e-11, S ≤ 2.9e-12 — met. Where the direct solve did not fit or was not run (0.08 m and 0.10 m), runs at tolerances 1e-10 and 1e-12 agree to 1.3e-11, which is no comparison with a direct solution |
| H2 near a resonance: a cavity behind an iris (order 2, no layer) and a closed box beside the guide, at (1 + d) times the discrete resonance | refused, or within 1e-6 of the direct field; a field at d = 1e-2 | d = 1e-2 and 1e-3: errors ≤ 1.3e-10; from d = 1e-4 refused; the closed box refused at d = 0 — met |
| H3 iterations | ≤ 300 | ≤ 23 on the registered cases (vacuum, and a slab of 0.02 m in a guide at order 2) — met. Longer lossless dielectrics, found by a review afterwards, take more (table above) |
| H4 one halving of the elements, open cube 0.04 m, order 1 | ratio ≤ 1.5 | 8, 10: 1.25 — met |
| H5 ended guide 0.32 m against 0.16 m long | ratio ≤ 2.5 | 1.27 (order 1), 1.25 (order 2) — met |
| H7 time against the direct solve, ended guide, order 1, m = 12 | ≤ 0.5 | 0.24 — met; the size had been seen before the code |
| H4 order 2 without a layer, cube 0.04 m with absorbing faces, elements of 5 and 2.5 mm | ratio ≤ 1.5 | 7, 11: **1.57: registered, not met**. Order 2 without a layer therefore stays refused with `solver="gmres"`, although its fields agreed with the direct solve |

Injected defects: with the sign of the impedance condition reversed the open cube does not converge in 1,000 iterations (10 without the defect); one slab's
correction reduced by 1,000 still gives the right field, in 34 iterations. The long guides show the sign defect hardly at all.

Limits of this option:

- A lossless dielectric over a long path converges slowly or not at all (table above).
- Near a resonance it refuses good answers too: at d = 1e-4 to 1e-6 the refused fields were within 9e-10 to 7e-9 of the direct one.
- On the ended guide of order 1 the iterations grew from 12 to 23 (1.92 times) from m = 6 to m = 12. This was known when the gates
  were set and is not one of them.
- Tested on meshes of nearly even elements; graded up to 1:4 along the axis only for order 2 without a layer. Elements that vary across the axis are not tested.

## Limits

- Edge elements of order 1 and 2 on straight-sided tetrahedra only; no curved geometry.
- μ_r = 1 only. No magnetic materials.
- `port_faces` ports of the order-1 and order-2 solvers carry the TE10 mode of rectangular
  guides only; the field direction is inferred from the geometry. Modal ports carry a
  caller-supplied TEM mode (β = k0 √ε_r) on Whitney edges only; dispersive modes and
  order 2 are not offered.
- The port condition is first order. Higher modes reaching a port are absorbed with
  the TE10 β, so ports must be far enough from discontinuities for those modes to have
  decayed. `scattering_matrix_3d` returns `higher_mode_error`, (P, P): what each port adds to the error of S by it, estimated
  from the modes on the port. Above about 0.03 in all, lengthen the guide; no mesh mends it (0.54 was measured).
- The absorbing condition is first order; the optional perfectly matched layer is Cartesian, with
  vacuum inside it, and not offered for modal ports or sweeps.
- A perfectly matched layer needs at least 6 cells through its thickness on order-1 elements; `AbsorbingLayerWarning` says when it has
  fewer ([measured errors](radiation3d.md#limits)). Order 2 with a thin layer was not measured and is not reported.
- Material constants are constant per tetrahedron.
- The direct solve limits the problem size. `solver="gmres"` (order 1 without a layer) reaches larger meshes (756,888 unknowns measured in 2,597 s and 8.1 GiB), but its
  iteration count grows with the mesh faster than registered (M2: 1.77 from m = 12 to 24 after the 2026-12-20 fix), and a cube
  with five absorbing faces did not converge in 3,000 iterations ([measured](#iterative-solver-gmres)).
- With a layer, `solver="gmres"` is slow or refused for long lossless dielectrics ([measured](#iterative-solve-with-a-layer)).
- `sweep_scattering_3d` takes frequency-independent materials and Whitney edges only; its
  residual is an error estimate, not a guaranteed bound.
