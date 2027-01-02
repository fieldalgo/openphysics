# Time-harmonic 3D acoustics

[한국어](../../locales/ko/pages/packages/galerkin/acoustics3d.md)

New here? Start with the guided example: [First acoustics calculation: a muffler](acoustics3d_tutorial.md).

`galerkin.acoustics3d` solves the scalar Helmholtz equation for the complex pressure
amplitude p (Pa) on linear (`Mesh3D`) or ten-node (`QuadraticMesh3D`) tetrahedra:

−∇·((1/ρ)∇p) − ω²/(ρc²) p = 0.

Complex amplitudes follow galerkin's public convention exp(−iωt). n is the outward
normal of the fluid.

## API

- `solve_acoustic_pressure_3d(mesh, *, frequency, mass_density, speed_of_sound,
  prescribed_acoustic_pressure=None, outward_normal_velocity=None,
  specific_acoustic_impedance=None, pml=None, solver="direct", relative_tolerance=1e-10,
  narrow_regions=None, porous_regions=None, interior_impedances=None, bonded_walls=(),
  sliding_walls=(), surface_mass_density=None, frame_contact=None)` returns
  `AcousticPressure3DResult.acoustic_pressure`, an (N,) complex array on every node of
  the mesh's space.
- `solve_acoustic_sample_3d(mesh, ...)` gives what a finite sample in or on a hard floor absorbs of plane waves from many directions; see [A finite absorber sample](acoustic_sample3d.md).
- `solve_acoustic_modes_3d(mesh, *, mass_density, speed_of_sound, mode_count=1,
  prescribed_acoustic_pressure=None)` returns the lowest eigenfrequencies in Hz,
  ascending, with real mode shapes of unit modal mass. Below the highest one the modes are counted from a factorization and any that the
  search skipped are looked for again: until 2026-12-24 equal rooms that do not touch could lose a copy of a shared frequency without a word (13 of
  792 solves).
- `solve_acoustic_transient_3d(mesh, *, mass_density, speed_of_sound, time,
  initial_acoustic_pressure=None, outward_normal_velocity=None, specific_acoustic_impedance=None)` returns
  `AcousticTransient3DResult` with `time` (s), `acoustic_pressure` (Pa, real, one row per time) and
  `acoustic_energy` (J); see [Transient waves](#transient-waves-time-domain-with-absorbing-boundaries).
- `NarrowDuct(*, cross_section, radius=None, gap=None, dynamic_viscosity, thermal_conductivity,
  specific_heat_capacity, ambient_temperature)`: a narrow circular tube (`radius`) or slit (`gap`, the full
  width) of a gas. Its `effective_fluid(*, frequency, mass_density, speed_of_sound)` returns the complex
  effective density and bulk modulus. `narrow_regions={region name: NarrowDuct}` puts that fluid in mesh
  regions; see [Narrow tubes and slits](#narrow-tubes-and-slits-viscous-and-thermal-losses).
- `porous_regions={region name: material}` puts a foam or fibrous sound absorber in mesh regions, and the result then has
  `porous_dissipation` (W); see [Porous sound absorbers](porous_acoustics.md).
  With a `MovingFrame` there, on ten-node tetrahedra, `bonded_walls`, `sliding_walls`, `surface_mass_density` and `frame_contact` say how its frame is held and covered, and the
  result has `frame_displacement` (m) and `frame_dissipation` (W); see [moving frames](moving_frame.md#in-three-dimensions).
- `interior_impedances={tag: PerforatedPlate or complex Z}` puts a thin layer, across which the pressure jumps by Z v_n, on named
  faces inside the mesh. The nodes there are doubled, so `acoustic_pressure` has more values than the mesh has nodes; see
  [Perforated plates](perforated_plates.md#in-three-dimensions).

`frequency` is in Hz. `mass_density` (kg/m³) and `speed_of_sound` (m/s) are positive
real scalars or `{region name: value}` maps.

Boundary values are constant per exterior face tag:

| Input | Condition |
|---|---|
| `prescribed_acoustic_pressure` | p fixed (Pa) |
| `outward_normal_velocity` v_n (m/s) | ∂p/∂n = iωρ v_n |
| `specific_acoustic_impedance` Z = p/v_n (Pa s/m, nonzero) | ∂p/∂n = iωρ p/Z |

A face that is not tagged is rigid (v_n = 0). Z = ρc is the first-order absorbing
condition ∂p/∂n = ikp for a wave leaving along n. A tag may carry only one condition.

`pml=PMLBox(lower_corner_position=..., upper_corner_position=..., pml_thickness={side: m},
pml_absorption_rate={side: 1/s})` adds a Cartesian perfectly matched layer around the
inner box between the two corners (m). The sides are `x0`, `x1`, `y0`, `y1`, `z0` and `z1`,
the lower and upper face per axis, as `box_mesh` tags them. Both maps name the sides that
carry a layer, with positive values. On those sides the mesh must extend beyond the inner
box by exactly the thickness, and on the others not at all. `pml_absorption_rate` is σ_max.
At normal incidence the continuous layer backed by a rigid wall reflects
|R| = exp(−2σ_max d/(3c)).

Prescribed-pressure and impedance faces may not lie in a layer. A velocity face may cross
layers tangential to it, but not lie in the layer along its own normal. Its load there is
∫ iω v_n s_t1 s_t2 q dS, weighted by the two tangential stretchings, so that a field
independent of the tangential coordinates stays a solution.

A lossless system that is exactly singular, for example when the frequency is a
resonance, is refused with "singular acoustic system". The test is a LU pivot at
rounding level. The pivots, whose reading copies the whole factor, are read only when a condition estimate from
three solves is at most 1e-9; the refusal is always decided by the pivots.
[Beside a resonance](#beside-a-resonance) the direct solution is corrected, or refused in the same words.

`solver="gmres"` replaces the sparse LU by right-preconditioned restarted GMRES (restart 300, at most 3,000
iterations, zero start) on the free block. The preconditioner is one PyAMG smoothed-aggregation V-cycle for complex
symmetric matrices (every option explicit, no random draw) on the shifted operator
K − (1 + i) ω² M − iω B_Z, built from the system's own K and M (with the PML stretching when there is one); the
imaginary part of the shift has the sign of the boundary damping. With P2 elements the preconditioner is a two-level
cycle instead: one forward Gauss–Seidel sweep on the P2 shifted operator, the coarse correction on the P1 vertex
space (P2 interpolation R of vertex values, one such V-cycle on Rᵀ P R) and one backward sweep. The result is accepted when the recomputed
residual ‖b − A x‖ ≤ `relative_tolerance` ‖b‖ (default 1e-10); otherwise a ValueError names the iterations,
the residual and the free nodes, says that the cause was not determined, and points to the direct solve with its measured
memory (1.7 GiB for a room with 45,325 P1 nodes); no field is returned. Two causes are measured: a frequency next to a
resonance of a closed cavity (A6), and many wavelengths across the domain (A3).
It needs the optional PyAMG extra (`pip install "galerkin[amg]"`), otherwise `AMGUnavailableError`. It has no size
limit; the largest size measured is in [Validation](#iterative-solver-gmres). The iteration count grows with the
frequency (about four times per doubling of the wavelengths across the domain) and does not converge in 3,000
iterations at 8 wavelengths across a room at 10 elements per wavelength, where the direct solve is the choice.

## Discretization

The weak form is

∫ (1/ρ)∇p·∇q − ω²/(ρc²) p q dV − ∫ (iω/Z) p q dS = ∫ iω v_n q dS.

- **P1:** the stiffness and mass of `assembly3d`.
- **P2:** the ten-node basis of `_thermal3d_p2`. The element mass is integrated exactly
  from barycentric monomials, ∫λ^a dV = 6V a!/(|a|+3)!.
- **Faces:** exact 3-node and 6-node face mass and load.

All of these are exact for coefficients constant per element and per face. The
geometry is straight-sided, so a curved boundary is polygonal for both orders. The
sparse system is solved directly with SuperLU. Modes use shift-invert just below the
spectrum, so a rigid cavity's constant mode at 0 Hz comes first.

**PML:** outside the inner box along axis j the coordinate is stretched,
s_j = 1 + iσ_j/ω with σ_j = σ_max (ξ/d)². Here ξ is the distance beyond the inner box's
face and d the layer's thickness on that side. A point beyond the box on two or three
axes (edges and corners) takes every stretching. The weak form becomes

∫ (1/ρ)∇p·Λ∇q − ω² s_x s_y s_z/(ρc²) p q dV, Λ = diag(s_y s_z/s_x, s_x s_z/s_y, s_x s_y/s_z).

Tetrahedra with every vertex in the inner box keep the exact matrices. The others are
integrated with the 15-point Grundmann–Möller rule of degree 5, because their
coefficients vary inside the element. Velocity faces touching a layer are integrated
with the 7-point Radon rule of degree 5: weight 9/40 at the centroid, (155 − √15)/1200 at
the three permutations of ((6 − √15)/21, (6 − √15)/21, (9 + 2√15)/21), and (155 + √15)/1200
at those of ((6 + √15)/21, (6 + √15)/21, (9 − 2√15)/21), in barycentric coordinates with
weights summing to 1. Without `pml` the matrices are bit-for-bit those of the code before the
PML. The solution was too until 2026-12-23; since then, on all but small or slender meshes, it
changes by rounding.

The largest measured differences, relative to the largest pressure, are
8.2e-11 in the tests, except the narrow ducts of R3-C5 on their finest meshes at 1 kHz: 1.0e-9 with
the rigid end and 2.3e-10 with the anechoic one in P2, 3.8e-10 with the rigid end in P1. The
criterion registered for the change, 1e-10, is **registered, not met** there. Those meshes sit on
the rounding floor of the previous solve (below): against an iteratively refined solution the
previous one is off by 1.0e-9, 2.1e-10 and 3.8e-10, the new one by 3.1e-11, 1.4e-11 and 5.5e-12.

The direct solve factors the complex-symmetric matrix with diagonal pivots, in a
nested-dissection order made from the mesh positions: always with `pml`, and without it from a
certain mesh size on (a cube of 13 first-order or 7 second-order cells a side; the cells are
counted along each axis, whatever their shape). On smaller or more slender meshes making the order takes longer than it saves, and the
factor and the solution stay bit-for-bit those of before. A factor with a zero or rounding-sized
pivot, or with a backward error above 1e-10 on a check solve, is made again with SciPy's default
ordering and partial pivoting. Each solve with the accepted factor takes one step of iterative
refinement: without it some frequencies away from any resonance lost two to three digits.
A system within 1e-12 of singular (its estimated reciprocal condition number), as beside an undamped
resonance, is factored in the former order with partial pivoting, so it is refused, or solved to the
bit, as before. Rounding still decides there whether a solve is refused as singular, and a solution
returned there is not accurate.

## Validation

Criteria (a)–(d) were registered before the code with these settings:

- Medium: c = 343 m/s, ρ = 1.2 kg/m³, v0 = 1e-3 m/s.
- M-box: `box_mesh`, Kuhn split.
- M-oct: an octant shell built from cube-corner patches mapped to the sphere, with
  each hexahedron split into 12 tetrahedra around its centre.
- An order-free canonical hash (each tetrahedron's vertices sorted by (x, y, z), rows
  sorted, (T, 12) float64 SHA-256) lets an independent tool rebuild the meshes.

`tests/galerkin/test_acoustics3d.py` holds the criteria that are met. The tests that
assert the unmet ones as registered are in a separate commit.

| Criterion | Reference | Threshold | Result |
|---|---|---|---|
| (a) rigid box 1.0 × 0.8 × 0.6 m, first 10 modes, M-box (10,8,6)·s (P1), (5,4,3)·s (P2), s = 1, 2, 4 | f = (c/2)√(l² + (m/0.8)² + (n/0.6)²) | order (s 2 → 4) P1 2 ± 0.2, P2 4 ± 0.4; every frequency ≥ exact | met: P1 orders 1.97–1.99, finest errors 2.6e-4 to 2.2e-3; P2 orders 3.88–3.94, finest 4.1e-7 to 2.1e-5; all above exact. Closest pair (2.06 %) far larger than the finest error |
| (b) tube 1 × 0.1 × 0.1 m, f = 343 Hz, Z = ρc, 2ρc, ρc(0.5 + 0.5i) | p = A e^{ikx} + B e^{−ikx} | nodal L2 order P1 2 ± 0.2 (N 80 → 160), P2 ≥ 2.7 (N 40 → 80) | **not met**: P1 1.12, 1.41, 1.18; P2 2.50, 2.57, 2.47 |
| (b) matched end Z = ρc | R = 0 | order of the fitted R_h ≥ 1.8; P1 at N = 160 ≤ 1e-3 | met: P1 1.99, 5.8e-5; P2 2.00 |
| (c) pulsating sphere, M-oct a = 0.1, R = 0.5 m, kR = 5, 10, s = 1, 2, 4 | truncated closed form (absorbing outer face) | order (s 2 → 4) ≥ 1.8 | met: P1 2.03 (kR 5), 1.82 (kR 10); P2 1.96, 1.96 |
| (c) same, against the free field | p = ρc v0 (ika/(ika − 1)) (a/r) e^{ik(r−a)} | finest P2 within 0.5–2 × 1/(2kR) | met: 0.160 (kR 5, predicted 0.10), 0.077 (kR 10, predicted 0.05) |
| (d) pollution, tube Z = ρc, kh fixed (P1 2π/16, P2 element 2π/8), k = 2π·1, 2, 4 | — | error grows with k, each ratio > 1.5 (2 ± 0.4 reported) | P1 met: ratios 1.89, 1.76; **P2 not met**: 1.35, 1.62 |
| refusals, resonance | — | named exceptions | met |

Diagnosis after the results, which does not replace the criteria: the registered tube mesh
(N, 1, 1) has a one-cell cross-section. Its triangulated end faces load the four corner
nodes unequally, so the discrete field varies across the section: relative variation
0.034, 0.0087 and 0.0022 at N = 40, 160 and 640 (P1). That variation decays only as h,
so it caps the observed order of (b) and the P2 ratios of (d). The matched-end reflection,
which averages over the section, converges at second order.

An independent scikit-fem solve on the same meshes with the same discretization agrees
within 1e-13: eigenfrequencies and complex nodal pressures, all mesh hashes matched
(`tests/galerkin/test_crosscheck_skfem_acoustics3d.py`).

## Second registration R2: the tube criteria on refined cross-sections

R1's (b) order and (d) P2 criteria are not met. They stay on the record and are
asserted as registered in a separate commit. R2 is a new registration, made after R1's
results. It checks R1's diagnosis of a one-cell cross-section by refining the
cross-section too; its results do not turn R1 into a pass.

The tests are `tests/galerkin/test_acoustics3d_r2.py`, with the unmet criterion in a
separate commit.

| Criterion | Threshold | Result |
|---|---|---|
| R2-b tube, (N, N/10, N/10), P1 N = 20–160 | last order 2 ± 0.2 | met: 2.00, 2.00, 2.01 (Z = ρc, 2ρc, complex) |
| R2-b same, P2 N = 10–80 | last order ≥ 2.7 (prediction 4) | met: 3.42, 3.44, 3.43 |
| R2-d pollution, (N, N/8, N/8), P1 | each ratio > 1.5 (2 ± 0.4 reported) | met: 1.95, 1.99 |
| R2-d same, P2 | each ratio > 1.5 | **not met**: 1.07, 1.56. The first ratio, on the one-cell cross-section N = 8, was flagged at risk before running |

Reported quantities:

- **Cross-section variation (P1):** 0.043 down to 0.0014, with orders 1.56, 1.67, 1.74
  rising toward 2.
- **Cross-section variation (P2):** 6.6e-3 down to 1.5e-5, with orders up to 2.99.
- **Matched-end |R_h|:** P1 6.4e-5 at N = 160 (order 1.99); P2 2.8e-10 (order 5.1).

With the cross-section refined, the registered orders of (b) appear. This is consistent
with R1's diagnosis.

## Cartesian PML: registration and results

The PML was registered before its code, with four revisions made before any result: the
eigensolver's random start (criterion (d) compares matrices, not mode frequencies), the rounding
floors of the independent check, velocity faces across tangential layers, and the registry names of
the API. The settings, mesh hashes, closed forms and the bit-unchanged record of the code without a
PML were committed first. The tests are `tests/galerkin/test_acoustics3d_pml.py`.

- Case (a): a tube x ∈ [0, 1] m with an end layer to 1.25 m (d = 0.25 m) and
  σ_max = 3c ln(100)/(2d), so the continuous reflection is |R_c| = 1e-2. v0 on `x0`, other faces
  rigid; meshes `box_mesh(1.25, 0.1, 0.1, 25m, 2m, 2m)`.
- Case (c): the same tube with layers on x1, y1 and z1 (d = 0.05 m on the sides), so edges and a
  corner overlap; the velocity face `x0` crosses the side layers. Reference: the plane field in the
  stretched coordinate X(x), independent of y and z in every layer.
- |R_h| comes from a three-parameter fit (A, B and the discrete wavenumber k_h, golden section over
  [0.95k, 1.05k]) of the nodal pressure on x ∈ [0.2, 0.8]; e = (|R_h| − |R_c|)/|R_c| is signed.

| Criterion | Threshold | Result |
|---|---|---|
| (a) end layer, 343 and 686 Hz, P1 m = 2, 4, 8, P2 m = 1, 2, 4 | finest \|e\| ≤ 0.1; last-pair order P1 2 ± 0.3, P2 ≥ 3.0; no sign change in the judged pair (an acceptance condition: a sign change makes the order not judgeable) | met: orders P1 1.99 (343 Hz), 2.08 (686 Hz); P2 3.99, 3.97. Finest e: P1 −0.0155, +0.0042; P2 −3.9e-5, −4.4e-5 |
| (c) box layer with edges and corner, 343 Hz, relative nodal L2 over all nodes (layers included) against the continuous solution at the exact k (no fit) | last-pair order P1 2 ± 0.3, P2 ≥ 2.7 | met: P1 2.22 (finest 3.3e-3), P2 3.34 (finest 1.6e-5) |
| (d) without `pml`: tube pressures (P1, P2) and the mode solver's matrices, SHA-256 | equal to the base commit's on Linux x86_64, CPython 3.12, one thread | met |
| injections: σ negated, σ = 0, mass-only and stiffness-only stretching (P1 m = 2, 343 Hz) | each breaks (a-i) | caught |
| injection: the velocity face's tangential stretching dropped ((c) P1) | (c) fails | caught: order 0.011 |
| independent check: an independent scikit-fem implementation, blind (written from the registration and its approval only, its values sealed before ours were seen), case (a) P1 343 Hz m = 4 on the same mesh and layer rule | B/A at k and nodal pressure (relative to the largest) 1e-10; k_h, B/A at k_h and \|R_h\| max(1e-10, 10 × both rounding floors) = 1e-10, 2.71e-9, 2.66e-9 | met: B/A at k 5.2e-12, k_h 1.1e-14, B/A at k_h 4.9e-12, \|R_h\| 2.5e-12, nodal pressure 7.6e-13 |

Reported, not judged: the signed e per level of (a) P1 343 Hz is −0.238, −0.0615, −0.0155 and at
686 Hz +0.0837, +0.0177, +0.0042 (the sign differs between the frequencies, not within a judged
pair); (k_h − k)/k falls from −1.0e-3 to −6.4e-5 (P1, 343 Hz). At P2 m = 2 the degree-9 layer rule
changes e by about 1e-3 of itself (343 Hz: −6.238e-4 against −6.245e-4; 686 Hz: −6.924e-4 against
−6.929e-4), so at P2 m = 2 the degree-5 rule is not the limit.

## Arithmetic without a PML: independent assembly

Since PML criterion (d) stopped comparing digests (see Limits), the code without a PML is held by
values, not bytes. Before the new check, 37 small changes of that code were tried against the
acoustics tests: 1e-6 relative factors on each term, sign flips, dropped or lumped boundary terms,
shifted quadrature weights of the shared P2 kernels, and wrong handling of inputs. The scikit-fem
cross-check (1e-10) caught every factor and sign change. Twelve changes passed every fast
acoustics test, because no test used their inputs: a complex wall velocity, a prescribed pressure
(its value, its lift into the right-hand side, the P2 edge nodes), density and speed of sound per
region, several tags with the same kind of condition, and, in the mode solve, pressure-released
faces and the unit modal mass.

`tests/galerkin/test_acoustics3d_independent_assembly.py` was registered before it was run. It
assembles the same discrete problem itself, with NumPy only: P1 element and face matrices from
their closed forms, P2 element and six-node face matrices by exact integration of barycentric
monomials, each edge node identified by its coordinates. The case is a 1.0 × 0.5 × 0.4 m box
(`box_mesh` 6 × 3 × 2) with two regions (ρ 1.2 and 2.5 kg/m³, c 343 and 600 m/s) at 200 Hz, complex
velocities on two faces, complex impedances on two faces and a complex prescribed pressure on a
third; the mode solve takes four modes, rigid and with two released faces; P1 and P2.

| Check | Threshold | Result (three NumPy SIMD levels, one thread) |
|---|---|---|
| reference self-checks: volume, constants, the energy of x (P1) and x² (P2), face areas, the textbook P2 mass table | 1e-13 (table 1e-14) | met |
| driven: normwise backward error ‖Ap − b‖∞ / (‖A‖∞‖p‖∞ + ‖b‖∞) on the free rows of the independent system | ≤ 1e-12 | met: at most 1.2e-16 |
| driven: pressure on the prescribed nodes | equal to the value | met |
| modes: residual ‖Kφ − ω²Mφ‖∞ / ((‖K‖∞ + ω²_max‖M‖∞)‖φ‖∞), ω² against the Rayleigh quotient (relative to ω²_max), \|φᵀMφ − 1\| | ≤ 1e-10 each | met: at most 4.3e-15 |
| modes: shapes on released nodes | exactly 0 | met |
| the 37 changes, against this file alone | each caught | met: 37 of 37. The smallest margin is a 1e-6 change of one P2 vertex mass entry (driven backward error 4.0e-10) |

The thresholds are ratios of norms, so they do not follow the last bits of a CPU's kernels: a
backward-stable LU leaves a backward error near n ε, and ARPACK at machine-precision tolerance an
eigen-residual of the same order. The file also runs in CI with OpenBLAS forced to the Haswell and
Sandybridge kernels (met there by hand too: at most 1.2e-16 and 4.3e-15).

## Beside a resonance

The rounding of the assembled stiffness moves the resonances of a long duct, and the pressure beside a resonance changes by that
shift over the distance to it. Without a sign of it, a duct 1000 times as long as wide was up to 5.1e-5 wrong at 1e-5 from its first or
third resonance, and one 5000 times as long 9.6e-4.

The direct solve therefore judges its solution by the pressure gradient of each element, from the differences to the element's first
node, which leaves out the rounded sums of the assembled matrix. With a perfectly matched layer it uses the matrix without its
diagonal, `(K p)_i = Σ_j K_ij (p_j − p_i)`. When the correction this still asks for is at most 1e-8 of the largest pressure, the
solution is returned as solved. Otherwise it is corrected with the same factor (a few steps of GMRES) until it settles. The
frequency is refused when rounding can still move the pressure by more than 1e-6 of itself. Narrow and porous regions are
corrected in the same way. Solves with
`interior_impedances` or a `MovingFrame` are corrected too ([below](#with-layers-and-moving-frames)).

Criteria registered on 2026-12-24 before the implementation, for closed ducts of 5 to 5000 widths, P1 and P2, driven by a
pressure or a velocity, rigid or with an impedance of 1e9 Pa s/m at the end, in metres and millimetres, ±1e-3 to ±1e-7 from the
first and third resonance of the mesh, on OpenBLAS's SkylakeX, Haswell and Prescott kernels, against the same mesh with pressure
gradients in 80-bit arithmetic:

| Check | Criterion | Measured |
|---|---|---|
| Error of an accepted pressure | `<= 1e-6` | met by all 6321: 1.5e-7. Before: up to 3.8e-2 |
| Refusals up to 1000 widths, 1e-4 or more from the resonance | none | met. Elsewhere 15 of 6336, all at 5000 widths and 1e-7; those that used to be solved were more than 1e-6 wrong |
| Solutions without a correction | same bits | met |
| Time without a correction, 11,849 and about 44,000 nodes | at most 10 % more | met: at most 6.3 % and 4.9 %, P1 and P2 |
| Metres and millimetres | same decision | **registered, not met**: 3 of 3168 pairs differ (4 and 2 in two earlier runs) |

These ducts all lie along an axis. A review found that in P1 ducts askew to the axes the first version, which used the matrix without its
diagonal everywhere, was up to 5.7e-5 wrong while it said 1e-6: flat elements that lie askew cancel within the assembled entries.
The table is that of the present version, with the elements' gradients. New criteria were registered before it was judged on new
random ducts, turned and moved at will: 10 to 5000 widths long, 20 to 60 cells, some widening, driven by a pressure or a velocity, 1e-8 to
1e-2 from one of the first three resonances, 5992 solves on the three kernels:

| Check | Criterion | Measured |
|---|---|---|
| Error of an accepted pressure | `<= 1e-6` | met by all 5919: 1.7e-7. Before any correction: up to 1.9e-2 |
| Error over what the solve says rounding can still do | `<= 10` | met: 0.59 |
| Refusals up to 1000 widths, 1e-4 or more from the resonance | none | met. Elsewhere 73, all within 7.2e-8 of the resonance |

Both tables were measured again on 2026-12-24 with the choice of order above; all these ducts keep SciPy's default ordering. The frequencies change in
their last digits from run to run, and the counts with them. With the nested-dissection order asked of every matrix (partial pivoting where that is within
1e-12 of singular), half of the askew ducts gave 986 accepted, 1.4e-7 at most, and 14 refused, all within 5.9e-8 of the resonance. On 92 more solves
within 1e-8 of it both orders refused the same 48, and the others were right to 2.0e-7.

### With layers and moving frames

A solve with `interior_impedances` has the pressures and the differences across the layers as unknowns; the forces of the gas come from the same
pressure gradients, those of the layers from the differences themselves. Registered on 2026-12-24 before it was measured: 210 random ducts, 10 to 5000
widths long, along the axes or askew, P1 and P2, with one or two layers of ±1j to ±1e6j Pa s/m, some with a small resistance, 1e-8 to 1e-2 from a
resonance, against the same cut mesh in 80-bit arithmetic with the layers' terms written in the pressures:

| Check | Criterion | Before | Measured on three kernels |
|---|---|---|---|
| Error of an accepted pressure | `<= 1e-6` | 230 of 703 above, up to 0.11 | met by all 2084: 4.0e-8 |
| Error of the power lost in the layers, of the largest | `<= 1e-6` | up to 5.1e-2 | met: 4.3e-7 |
| Refusals up to 1000 widths, 1e-4 or more from the resonance | none | none | met. Elsewhere 5 |
| Solutions without a correction | same bits | | met |
| Time without a correction, 11,664 to 31,250 nodes | at most 10 % more | | met: at most 8.0 % |

About 9 % of the solves are left out, because the reference did not settle.

In a `MovingFrame` the elastic forces come from the strains of the elements in the same way, and the pressure and the displacement are each judged. With the flow
resistivities of real absorbers the answers were right before; a nearly lossless frame that fills much of a long duct was not. Against the same matrices in exact and
80-bit arithmetic (300 ducts, 300 to 5000 widths long, 30 to 100 % of them frame, 0.01 to 100 Pa s/m², loss factors 0 to 1e-6, at the largest response and 1e-7, 1e-5 and 1e-3
beside it) the pressure and the displacement are within 1.1e-8 in all 1189 answers that have a reference, with none refused. With the gas alone corrected, 27 of 579 were
above 1e-6, up to 1.1e-5, and 21 were refused; without a correction up to 4.7e-5 on ducts that end in a slab. Right answers keep their bits,
and the time does not change measurably.

`solver="gmres"` keeps its own tolerance and is not corrected: up to 1000 widths it was right to 6e-9 or stopped without a field.

## Iterative solver (GMRES)

`solver="gmres"` was registered before its code (A1–A6). Linux container, 4 vCPUs, 15 GiB, one BLAS thread, a
fresh process per measured run; probes before the registration chose the shift and are not counted. Room R is
2 × 1.5 × 1 m with a velocity patch on x0 (0.6 ≤ y ≤ 0.9, 0.35 ≤ z ≤ 0.65), Z = 2ρc on z1 and rigid elsewhere.
Tests: `tests/galerkin/test_acoustics3d_gmres.py` (A1, A5, A6 and the refusals); A2–A4 are study runs.

| Check | Gate | Measured |
|---|---|---|
| A1 against the direct solve: tube with impedance end (P1, P2), rigid box 1 × 0.7 × 0.5 driven by a patch at 0.8 f₁ and between modes 5 and 6 (P1, P2), room R at 2 wavelengths (P1, P2), PML monopole | relative 2-norm difference ≤ 1e-8 | ≤ 2.0e-10, 20–92 iterations |
| A2 mesh dependence, room R at 3 wavelengths across x | iterations per halving of h ≤ 1.5 | P1 (8, 16, 32 elements per wavelength): 137, 151, 192 — 1.10, 1.27, met. P2 (4, 8, 16), single V-cycle (2026-12-19): 194, 261, 424 — 1.35, then **1.62: registered, not met**; P2 two-level cycle (2026-12-20): 115, 142, 154 — 1.23, 1.08, **met** |
| A1 re-run for P2 with the two-level cycle (2026-12-20), and the PML case lifted to P2 | relative 2-norm difference ≤ 1e-8 | ≤ 6.5e-11; PML P2 3.4e-11 (207 iterations) |
| A3 frequency dependence, room R, P1, 10 elements per wavelength | converges within the cap up to 4 wavelengths | 1, 2, 4 wavelengths: 25, 63, 241 iterations, met; 8 wavelengths: not converged in 3,000 (residual 5.4e-6, reported) |
| A4 size: tube, P1, 1,632,765 nodes | 13 GiB, 1,800 s, residual ≤ 1e-10, L∞ order against the plane wave ≥ 1.8 from the mesh with twice the spacing | 217 s, 9.31 GiB (mostly the 300 GMRES basis vectors), 116 iterations, residual 9.4e-11; L∞ error 6.6e-3 of ρc against 2.6e-2 on 210,743 nodes: order 2.00 — met |
| A5 no shift, room R, P1, 3 wavelengths, 16 per wavelength | ≥ 2 times the iterations or no convergence | not converged in 3,000 (residual 1.6) against 151, met |
| A6 rigid box driven at 1 + 1e-7 times its first non-zero discrete eigenfrequency | ValueError | refused: residual 1.6e-8 after 307 iterations, met |

**P2 two-level cycle (2026-12-20).** Registered after A2 was missed and before the change: smoothed aggregation
built directly on the P2 node graph (edge midpoints as nodes) coarsened poorly. With the two-level cycle the room R
at 16 elements per wavelength (346,969 nodes) takes 154 iterations and 52 s, against 424 iterations and 281 s
before. P1 keeps the single V-cycle and its results are unchanged bit for bit.

## Narrow tubes and slits: viscous and thermal losses

In a duct whose width is comparable with the viscous and thermal boundary layers, as in the vents and
gaps of MEMS microphones and small loudspeakers, the walls take energy out of the sound. `NarrowDuct`
models such a duct as an equivalent fluid (Zwikker and Kosten 1949; M. R. Stinson, J. Acoust. Soc. Am. 89,
550, 1991). `narrow_regions` puts that fluid in named mesh regions.

```python
import numpy as np
from galerkin import QuadraticMesh3D
from galerkin.acoustics3d import NarrowDuct, solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, box_mesh

air = dict(dynamic_viscosity=1.81e-5, thermal_conductivity=0.0257, specific_heat_capacity=1005.0,
           ambient_temperature=293.15)
vent = NarrowDuct(cross_section="slit", gap=20e-6, **air)          # a 20 um slit
rho_eff, k_eff = vent.effective_fluid(frequency=2e3, mass_density=1.2, speed_of_sound=343.0)

# a 10 mm duct: the first half is the slit's equivalent fluid, the second half plain air; rigid far end
box = box_mesh(10e-3, 0.4e-3, 0.4e-3, 32, 1, 1)
x = box.nodes[box.tets].mean(axis=1)[:, 0]
mesh = QuadraticMesh3D.from_mesh(Mesh3D(box.nodes, box.tets, regions=(x > 5e-3).astype(int),
                                         region_names=["vent", "air"], tagged_faces=box.tagged_faces))
result = solve_acoustic_pressure_3d(mesh, frequency=2e3, mass_density=1.2, speed_of_sound=343.0,
                                    outward_normal_velocity={"x0": 1e-3}, narrow_regions={"vent": vent})
p = result.acoustic_pressure
print(f"rho_eff = {rho_eff:.4g} kg/m^3, K_eff = {k_eff:.4g} Pa, |p| from {abs(p).min():.4g} to {abs(p).max():.4g} Pa")
```

`tests/galerkin/test_acoustics3d_narrow.py` runs this block from the English and Korean pages and compares
`p` with the exact two-segment solution of the same equivalent fluids.

### Model

- **Viscous and thermal problems.** Across the section, the axial velocity and the temperature
  fluctuation diffuse with ∇²w + β² w = 1 and w = 0 on the wall (no slip, isothermal wall), with
  exp(−iωt):
  - β² = iωρ/η for the velocity;
  - Pr β² for the temperature, with Pr = η c_p/κ.
- **Equivalent fluid.** The cross-section averages ⟨w⟩ give ρ_eff = η/(iω⟨w⟩) and
  1/K_eff = 1/P0 − iω⟨w_t⟩/(κ T0).
- **Closed forms.**
  - circle of radius r: ⟨w⟩ = (1 − 2 J1(βr)/(βr J0(βr)))/β²;
  - slit of gap g = 2h: ⟨w⟩ = (1 − tan(βh)/(βh))/β².

  Below |βr| or |βh| = 2 the cancelling leading terms of the numerators are removed and the rest is
  summed as a series. The closed forms lose the inertial (real) part of ρ_eff there: 2.5 × 10⁻³ relative
  at a shear wavenumber of 10⁻³.
- **Ideal gas.** P0 = ρc²/γ and γ = 1 + c²/(c_p T0). ρ and c are the region's `mass_density` and
  `speed_of_sound`.
- **Assembly.** In a narrow region the matrices use 1/ρ_eff and 1/K_eff in place of 1/ρ and 1/(ρc²).
  The weak form's boundary terms are unchanged, so a velocity face and an impedance face keep their
  meaning. The region need not have the duct's cross-section: the model replaces it. In particular, the
  test ducts below are meshed as square boxes but use the circle model. That is a modelling choice, and C5
  checks the finite-element assembly of a given equivalent fluid, not the section's shape.
- **Limits.** The model holds when the duct is narrow and short compared with the wavelength (low reduced
  frequency).

### Criteria and results

The criteria were registered before the code. Air: ρ = 1.2 kg/m³, c = 343 m/s, η = 1.81e-5 Pa s,
κ = 0.0257 W/(m K), c_p = 1005 J/(kg K), T0 = 293.15 K. s is the shear wavenumber, r√(ωρ/η) or h√(ωρ/η).
"rel" is the largest |error| over the largest |reference|.

| | Criterion | Bound | Measured | Verdict |
|---|---|---|---|---|
| C1 | ⟨w⟩ and ⟨w_t⟩ from the public effective fluid against a Chebyshev collocation solve of the section problem (circle and slit, s = 0.01 … 100) | rel ≤ 1e-8 | worst over OpenBLAS's Haswell, Nehalem, SkylakeX and Sandybridge kernels: 5.0e-11 (viscous), 1.8e-10 (thermal) | met |
| C2 | at s = 1e-3: ω Im ρ_eff against Hagen–Poiseuille 8η/r² (circle), 12η/g² (slit); Re ρ_eff/ρ against 4/3, 6/5; K_eff against P0 | 1e-6; 1e-5; 1e-6 | 4e-16 / 1.6e-15; 3.4e-10 / 3.9e-12; 2.5e-8 / 6.7e-8 | met |
| C3 | attenuation Im k against Kirchhoff's (1/(rc))√(ωη/(2ρ))(1 + (γ − 1)/√Pr), s = 100 … 800 | ≤ 5 % at s = 100; order in 1/s ≥ 0.9 | 1.04 %; order 1.00 | met |
| C4 | `narrow_regions=None` against no argument; η = κ = 1e-16 (s > 1e6) against the lossless solve | bit for bit; rel ≤ 1e-4 | identical; 2.1e-7 | met |
| C5 | 3D duct (10 × 0.4 × 0.4 mm, one cell across, circle r = 0.2 mm) against the exact 1D solution with the same fluid, 1 and 10 kHz, rigid and anechoic end | P2 order ≥ 2.8 and error(n = 32) ≤ 1e-4; P1 order ≥ 1.8 | P2 error ≤ 4.2e-6, order 2.14–2.17; P1 order 0.85–1.13 | **order: registered, not met**; P2 error: met |
| C6 | decay fitted to log\|p\| of the finite-element field, 20 µm slit, 2 kHz, anechoic end | rel ≤ 1e-3 | 181.369 1/m against 181.369 1/m, 1.7e-7 | met |
| C7 | half narrow, half plain air, against the exact two-segment solution | rel ≤ 1e-4 | 1.5e-9 | met |
| C8 | repeated solves and effective fluids | bit-identical | identical | met |
| C10 | 10,000 `effective_fluid` calls; the non-slow tests of this section | ≤ 0.5 s; ≤ 60 s | 0.16 s; under 2 s | met |

**C5, not met.** The meshes refine along the duct only, with one cell across, and the lossless solve
shows the same orders on them (P2 about 2.3, P1 about 1). The error across the section, fixed by the
single transverse cell, dominates.

Post hoc, and not a criterion: refining in all three directions (about 25 cells along per cell across)
gives the following orders on successive pairs:

- P2: 1.94, then 2.87, at both frequencies;
- P1: 1.59, then 1.63, at 1 kHz, and 1.29, then 1.54, at 10 kHz.

The test asserts the met P2 error bound and prints the orders. Next step: register the orders again on duct meshes refined in all three directions.

**Error injections.** Each was applied to a temporary copy, and the tests of the named criteria were
run:

- the sign of the time convention flipped: C1–C4 fail (C5 does not, since its reference uses the same
  effective fluid);
- the Prandtl number omitted: C1, C3 and C4 fail;
- J0 and J1 swapped: C1 and C3 fail;
- the gap used as the half-gap: C1 and C2 fail;
- the narrow fluid applied to every region: C7 fails.

**Not in this step.** These are refused or absent:

- the full linearized thermoviscous formulation (in 2D and axisymmetric geometry it is in
  [thermoviscous acoustics](thermoviscous_acoustics.md));
- rectangular and other cross-sections;
- slip and temperature-jump walls, the Knudsen regime of very small gaps;
- `pml` and `solver="gmres"` together with narrow regions (refused);
- narrow regions in the mode solver.

**Fixed: wall losses on large P1 meshes.** From the release that added narrow regions (commit 1e1b0c5c,
2026-12-20) until this fix, a P1 mesh with more than 131,072 tetrahedra lost the imaginary parts of 1/ρ_eff
and 1/K_eff: the chunked assembly used above that size (commit 7a8b738f, 2026-12-18) stored only real values,
with a ComplexWarning as the only sign. The wall losses were then missing from the field. This affected
`solve_acoustic_pressure_3d(..., narrow_regions=...)` and the simcase document kind `acoustics.pressure3d` with
`narrow_ducts`, on P1 meshes of that size only; P2 meshes and smaller P1 meshes were not affected. Results of
such runs should be recomputed. Since 7a8b738f the same applied to `galerkin.kernels.assemble_stiffness_3d`
and `assemble_mass_3d` called with complex coefficients on meshes of that size.

## Transient waves: time domain with absorbing boundaries

`solve_acoustic_transient_3d` integrates the wave equation (1/(ρc²)) ∂²p/∂t² − ∇·((1/ρ)∇p) = 0 in time on
the same P1 and P2 meshes, for pulses, impulse responses and other broadband signals.

```python
import numpy as np
from galerkin import QuadraticMesh3D
from galerkin.acoustics3d import solve_acoustic_transient_3d
from galerkin.mesh3d import box_mesh

# a 0.5 m duct, driven at x = 0 by a 0.5 ms sin^2 velocity pulse of 1 mm/s peak, anechoic at x = 0.5 m
mesh = QuadraticMesh3D.from_mesh(box_mesh(0.5, 0.025, 0.025, 20, 1, 1))
time = np.linspace(0.0, 2e-3, 141)                 # c dt = 0.196 element lengths
pulse = lambda t: 1e-3 * np.sin(np.pi * t / 5e-4) ** 2 if t <= 5e-4 else 0.0
result = solve_acoustic_transient_3d(mesh, mass_density=1.2, speed_of_sound=343.0, time=time,
                                     outward_normal_velocity={"x0": pulse},
                                     specific_acoustic_impedance={"x1": 1.2 * 343.0})
print(f"peak |p| = {abs(result.acoustic_pressure).max():.4g} Pa against rho c V0 = {1.2 * 343.0 * 1e-3:.4g} Pa")
```

`tests/galerkin/test_acoustics3d_transient.py` runs this block from the English and Korean pages and compares
it with d'Alembert's solution p(x, t) = −ρc v_n(t − x/c).

### Transient inputs

- `time` (s): at least two values, strictly increasing and uniformly spaced to 1e-9 of the step. The field
  is returned at each value.
- `initial_acoustic_pressure` (Pa): None (zero), a number or an (N,) array on the nodes of the mesh's
  space. The fluid starts at rest, ∂p/∂t = 0.
- `outward_normal_velocity`: {face tag: v_n in m/s, a number or a callable of t returning a real number}.
  It is the boundary's outward normal velocity, (1/ρ)∂p/∂n = −∂v_n/∂t.
- `specific_acoustic_impedance`: {face tag: Z in Pa s/m, real and positive}. It is the first-order absorbing
  condition (1/ρ)∂p/∂n = −(1/Z)∂p/∂t; Z = ρc absorbs a plane wave leaving along the normal.
- A tag carries one condition; untagged faces are rigid. Text, quantities with units and complex values are
  refused.

### Time stepping

- **Semi-discrete system.** With the matrices of the frequency-domain solve, the system is
  M p″ + C p′ + K p = −F′(t). Here F(t) = ∫ v_n φ dS and C = ∫ (1/Z) φφ dS. It is the time-domain form of
  (K − ω²M − iωC) P = iωF with exp(−iωt).
- **Integration.** The system is integrated once in time, M p′ + C p + KΦ = −F(t) + C p(0) + F(0) with
  Φ′ = p. It is stepped with the trapezoidal rule (Crank–Nicolson; Newmark's average acceleration):
  second order and unconditionally stable. One sparse LU factorization of M/dt + C/2 + dt K/4 is reused at
  every step, and F enters as the average of its values at the two ends of the step. From about 250 cells in the
  section of the mesh on, that matrix is factored with diagonal pivots in the nested-dissection order of the
  [direct solve](#discretization): 100 steps on 42,315 nodes went from 25 to 7.5 s and from 0.97 to 0.49 GB.
  Results changed by rounding on 2026-12-24, by at most 2.1e-12 of the largest pressure in the compared cases.
- **Energy.** `acoustic_energy` is E = ½ pᵀMp + ½ ΦᵀKΦ (J), the discrete acoustic energy. On rigid
  and velocity faces it is conserved exactly while the drive is off. On absorbing faces it decreases by
  dt p̄ᵀC p̄ per step, with p̄ the mean of the two ends.
- **Discrete identity.** The discrete Fourier transform of the response equals the frequency-domain
  solve at ω̃ = (2/dt) tan(ωdt/2). The phase error of the scheme is that of the substitution ω → ω̃, about
  (ωdt)²/12 relative.

### Transient criteria and results

The criteria were registered before the code (air, ρ = 1.2 kg/m³, c = 343 m/s). "rel" is the largest
|error| over the largest |reference| over the compared nodes and steps.

- **C1, the duct.** The duct is 0.5 × 0.025 × 0.025 m, with n cells along and n/20 across each side. It is
  driven by v_n = V0 sin²(πt/τ) on x = 0 (V0 = 1 mm/s, τ = 0.5 ms), anechoic at x = 0.5 m, to 2 ms, against
  d'Alembert. The ladders are P1 n = 40, 80, 160 at c dt/h = 0.5 and P2 n = 20, 40, 80 at 0.25.
- **C3, the box.** A rigid box of 0.3 × 0.2 × 0.1 m starts from a Gaussian p0 = exp(−|x − x0|²/σ²)
  (σ = 0.03 m, x0 = (0.12, 0.09, 0.05)). The reference is its cosine-mode series, with coefficients from
  Gauss–Legendre quadrature of the separable Gaussian. The P2 ladder is box_mesh(3m, 2m, m), m = 2, 4, 8,
  dt = h/(2c), compared at 0.5 and 1 ms at every vertex.
- **C5.** The duct (P2, n = 40), driven by the C1 pulse, is recorded for 0.3 s. The transfer function at
  the node nearest (0.25, 0, 0) is compared with `solve_acoustic_pressure_3d` at 500, 1000, 2000 and 3000 Hz.

| | Criterion | Bound | Measured | Verdict |
|---|---|---|---|---|
| C1-a | order of rel on the last pair | ≥ 1.8 (P1 and P2) | P1 1.17, 1.34; P2 1.46, 1.25 | **registered, not met** |
| C1-b | rel at P2 n = 80 | ≤ 1e-2 | 7.3e-3 | met |
| C2 | max \|p\| at 3.5 ms (P2 n = 80), after the pulse has left | ≤ 1e-3 ρcV0 | 3.9e-4 ρcV0 | met |
| C3-a | order of rel on the last pair | ≥ 1.8 | 0.88, 1.28 | **registered, not met** |
| C3-b | rel at m = 8 | ≤ 2e-2 | 0.39 | **registered, not met** |
| C4-a | drift of `acoustic_energy` over 1000 steps, rigid box (m = 4) | ≤ 1e-10 | 3.7e-12 | met |
| C4-b | energy loss per step against dt p̄ᵀC p̄ after the pulse, duct P2 n = 40 | ≤ 1e-10 of the peak energy | 6.8e-14 | met |
| C5-a | transfer function against the frequency solve at ω̃, record until \|p\| < 1e-14 of its peak | rel ≤ 1e-6 | the record cannot reach 1e-14 (2.3e-4 of the peak at 0.3 s); rel 8.1e-7 … 5.0e-6 (dt = 4 µs), 5.9e-7 … 3.3e-6 (2 µs) | **registered, not met** |
| C5-b | transfer function against the frequency solve at ω | rel ≤ 2e-2 at dt = 2 µs; order ≥ 1.8 from 4 to 2 µs | 1.6e-3 at most; orders 2.00–2.01 | met |
| C6 | repeated solves; C1, C3, C4 under OpenBLAS Haswell and SkylakeX, one thread | bit-identical; same verdicts | bit-identical; same verdicts, values within 2.5e-11 relative (C4 at round-off: 3.2e-12 to 3.7e-12, 6.0e-14 to 6.8e-14) | met |
| C8 | one step of P2 n = 80 after the factorization; the non-slow tests; the slow ladders | ≤ 50 ms; ≤ 60 s; ≤ 10 min | 11 ms; 4 s; 3.5 min | met |

**C1-a, not met.** The registered pulse sin²(πt/τ) has a jump in its second derivative at t = 0 and τ.
Its spectrum falls only as k⁻³. The phase errors of the space and time discretizations, which grow with
k, then add up to a max-norm error close to first order in h at these resolutions. The P2 error bound
(C1-b) holds.

Post hoc, and not a criterion: with sin⁴(πt/τ), which has a continuous third derivative, the same
ladders give P1 1.08e-1, 3.19e-2, 8.59e-3 (orders 1.75, 1.89) and P2 1.03e-1, 2.74e-2, 6.98e-3 (orders
1.90, 1.97). The test asserts these with the registered bounds. Next step: register the duct ladders again
with a pulse whose third derivative is continuous.

**C3, not met.** At dt = h/(2c) the trapezoidal phase error dominates. The Gaussian's significant
wavenumbers reach about 3/σ, where ωdt ≈ 0.6 at m = 8, and after 1 ms that phase error is of order one.

Post hoc, and not a criterion: at dt = h/(8c) the errors are 1.40, 0.334, 0.048 (orders 2.07, 2.79). The
spatial error is then resolved, but 4.8e-2 at m = 8 is still above 2e-2. The test asserts the order ≥ 1.8
and rel ≤ 6e-2 at m = 8, both set post hoc. Next step: register the box again with a time step that
resolves the phase, dt = h/(8c), and a finer level, m = 16.

The modal reference keeps the 59,038 modes whose product of coefficients is at least 1e-9 of the largest.
The registered cut was 1e-14 of the largest coefficient per axis, which keeps every one of the 400
computed terms. The modes left out sum to at most 9.9e-7 in amplitude, and the series reproduces the
initial Gaussian to 9.4e-6. This is a stated deviation, made for run time; it is 2e-3 of the C3-b bound.

**C5-a, not met.** With the registered anechoic end alone, transverse modes trapped between the rigid side
walls touch the absorbing end only through its small area. They keep |p| near 2e-4 of its peak after
0.3 s, so the premise "record until |p| < 1e-14 of its peak" cannot be met and the truncated record limits
the identity to 5.0e-6.

Post hoc, and not a criterion: with Z = ρc on the four side walls as well, the record falls to 2.9e-14 of
its peak, and the identity holds to 1.2e-9 (dt = 4 µs) and 5.0e-9 (2 µs). A P1 box absorbing on every face
but the driven one meets it to 1e-10 in a non-slow test. C5-b is unaffected: it uses the registered setup.
Next step: register the identity again on the duct with absorbing side walls.

**Error injections.** Each was applied to a temporary copy, and the tests of the named criteria were run:

- (a) the impedance term's sign flipped: C2 and C4-b fail (the field grows to 3.5e111 ρcV0; balance 1.16);
- (b) the drive load taken at the start of the step instead of the mean of both ends: C1-b fails (1.74e-2),
  and the post hoc sin⁴ ladders fall to first order (P1 1.15, P2 1.34). C1-a, which fails without the fault
  as well, gives 1.11 and 1.18;
- (c) the mass matrix built with 1/ρ instead of 1/(ρc²): C1 (0.77) and C3 (1.58; post hoc 1.47) fail;
- (d) the step matrix with dt/2 K instead of dt/4 K: C4-a (0.93) and C3 (0.70; post hoc 0.26) fail;
- (e) the velocity drive with the wrong sign: C1 fails (2.0).

**Stated deviations.**
- The registration wrote the semi-discrete system as M p″ + C p′ + K p = F′(t). The sign that matches the
  frequency-domain solve, and d'Alembert, is −F′(t). This was a sign slip in the registration text.
- The C3 mode cut is described above.

**Not verified here.** These are left for later:

- macOS and Windows;
- oblique incidence on the first-order absorbing boundary, which reflects: that reflection is not quantified;
- very long runs, where the phase error grows with time;
- meshes from external meshers.

## Third registration R3: the unmet criteria with a documented next step

The criteria above that were registered as not met and named a next step were registered again, with the
thresholds they had, before any of the new runs. The next steps had partly been run post hoc already. So each R3
verdict rests on a level not run before, and the values already known are not counted for or against it. The old
verdicts above stand as they are; the R3 verdicts answer whether the named next step reaches the registered
threshold.

- **R3-C5, the narrow duct.** As C5, but on box_mesh(10, 0.4, 0.4 mm) with 25k × k × k cubic cells: P2 k = 1, 2,
  4, 8 and P1 k = 1, 2, 4, 8, 16. The last pairs, k = 4 → 8 (P2) and 8 → 16 (P1, 614,400 tetrahedra), are new.
  The P1 level k = 16 is run on the chunked assembly with complex coefficients (see "Fixed: wall losses on large
  P1 meshes" above).
- **R3-C1-a, the duct ladders.** As C1, with the drive V0 sin⁴(πt/τ), whose third derivative is continuous, and
  one level more: P1 n = 80, 160, 320 and P2 n = 40, 80, 160.
- **R3-C3, the box.** As C3, at dt = h/(8c), with m = 4, 8, 16. R3-C3-b is rel at m = 16 ≤ 2e-2. It asks a
  different question from C3-b: C3-b (m = 8) stays not met, at 4.8e-2 even with the smaller step, and R3-C3-b
  asks whether one more refinement reaches 2e-2. m = 16 is a study run, not a repository test: the factorization
  of its step matrix alone takes about 24 minutes and 11.9 GB.
- **R3-C5-a, the identity.** As C5-a, with Z = ρc on the four side walls as well as the end, dt = 4 µs and a
  0.6 s record, twice the post hoc one, so that the premise "|p| < 1e-14 of its peak" can hold.

| | Criterion | Bound | Measured | Verdict |
|---|---|---|---|---|
| R3-C5 | P2 order on k = 4 → 8; rel at k = 8 | ≥ 2.8; ≤ 1e-4 | 10 kHz: 2.99 (rigid), 2.98 (anechoic); 1 kHz: −3.94, −0.19; rel at most 1.6e-8 | **R3-C5 registered, not met** (the P2 order at 1 kHz); met at 10 kHz; the error bound met |
| R3-C5 | P1 order on k = 8 → 16 | ≥ 1.8 | 1.74 (1 kHz rigid), 1.72 (1 kHz anechoic), 1.72 (10 kHz rigid), 1.74 (10 kHz anechoic) | **registered, not met** |
| R3-C1-a | order of rel on the last pair | ≥ 1.8 | P1 1.91 (rel 8.59e-3 → 2.29e-3); P2 2.01 (6.98e-3 → 1.74e-3) | met |
| R3-C3-a | order on m = 8 → 16 | ≥ 1.8 | 2.79 (4 → 8), then 1.74 (rel 0.334, 4.81e-2, 1.44e-2) | **R3-C3-a registered, not met** |
| R3-C3-b | rel at m = 16 | ≤ 2e-2 | 1.44e-2 | met |
| R3-C5-a | the premise; rel against the frequency solve at ω̃ | tail < 1e-14; ≤ 1e-6 | tail 2.0e-15 at 0.6 s; rel 1.1e-12 (500 Hz) … 1.7e-8 (3 kHz) | met |

**R3-C5, not met.** Two clauses miss, for two different reasons.

- **P2 at 1 kHz.** The error falls to 7.0e-11 (rigid) and 2.2e-10 (anechoic) at k = 4, then rises to 1.1e-9 and
  2.5e-10 at k = 8. Post hoc evidence points to the solve's rounding floor: solving the k = 8 rigid case again
  with the nodes renumbered moves the field by 4.3e-10 of its peak, against an error of 1.1e-9 (a ratio of 0.4:
  the same order, not larger than the error). The lossless solve on the same meshes rises the same way, 3.4e-10 to 4.1e-9. At 10 kHz, where the error
  is 1.5e-8 at k = 8, the orders are 2.99 and 2.98. The 1 kHz order cannot be measured on this ladder.
  With the factorization order of 2026-12-23 the k = 8 errors at 1 kHz are 6.1e-10 and 1.6e-10 (orders −3.13 and 0.44,
  against ≥ 2.8): the verdict above is unchanged.
- **P1.** The max-norm orders rise along the ladder (1.59, 1.63, 1.70, 1.74 at 1 kHz, rigid) and stay below 1.8
  at k = 16. Post hoc, rigid end: the RMS nodal error converges at order 1.94–2.02 at both frequencies, and the
  largest error sits at a corner node of the far end, on two side walls. The lossless solve gives the same orders,
  1.69–1.75, so the equivalent-fluid model is not the cause. **At that corner the P1 error falls as h² ln(1/h), not as h²**
  (measured 2026-12-24 on a unit cube with −Δu + u = 0, u a function of x alone, k = 4 to 64). There e/h² grows by the same 0.073
  to 0.074 with every halving, so the max-norm order creeps up, 1.66, 1.72, 1.77, 1.80, while e/h² at the centre stays at 0.025.
  An order of 1.8 in the max norm therefore needs a mesh far finer than k = 16.

**R3-C3-a, not met: the initial pressure breaks the wall condition.** The order falls from 2.79 (4 → 8) to 1.74 (8 → 16) while R3-C3-b
is met. The Gaussian (σ = 0.03 m, centred 0.05 m from the walls z = 0 and 0.1 m) does not vanish at those walls: it is 0.062 of its peak
there, and its slope towards the wall, which a rigid wall holds at 0, is 0.21 of the peak per σ. The exact field then has a kink that
travels from the walls, and elements across a kink converge slowly. Measured 2026-12-25, post hoc, with the steps solved
by conjugate gradients instead of a factorization (they give the registered 0.334, 4.81e-2 and 1.44e-2 again):

| Initial pressure, dt = h/(8c) | m = 4 | m = 8 | m = 16 | Orders |
|---|---|---|---|---|
| the registered Gaussian | 0.334 | 4.81e-2 | 1.44e-2 | 2.79, 1.74 |
| the same with its mirror images in the walls, slope 0 there | 0.343 | 4.04e-2 | 6.38e-3 | 3.09, 2.66 |

Shorter steps do not help the registered one: h/(16c) gives 5.42e-2 at m = 8 and 1.80e-2 at m = 16, so there the
scheme's phase error hides part of the space error. At m = 8 the mesh alone leaves 5.7e-2 (h/(64c)), above the 2e-2 of C3-b.

**R3-C5-a, the record.** |p| falls exponentially to 2.9e-14 of its peak at 0.3 s, passes 1e-14 at about
0.35 s, and then stays at a rounding floor of 1.6e-15–3.5e-15 up to 0.6 s. The identity holds to 1.7e-8 at
3 kHz; at 0.3 s, the post hoc value was 1.2e-9. The longer record adds the floor's noise to the transform, still
below the bound.

`tests/galerkin/test_acoustics3d_reregistration.py` asserts the met clauses, prints the unmet ones and pins the
P1 errors and the C3 levels m = 4, 8 post hoc (not the gates). The study runs are not part of the repository.
The R3 runs used OpenBLAS one thread on Linux.

**After R3:** factoring the transient step matrix in SuperLU's symmetric mode (`galerkin.core.solve.spd_splu`) took
348 s against 1,431 s for C3 at m = 16, with a similar peak (11.4 GB). Since 2026-12-24 the solve uses a
nested-dissection order instead (above); C3 at m = 16 was not run again with it.

## Limits

- Straight-sided geometry only: P2 on a curved boundary is limited by the O(h²)
  geometry error.
- Coefficients are constant per tetrahedron and boundary values constant per face tag.
- PML criterion (d) was judged on SHA-256 digests recorded on Linux x86_64, CPython 3.12 with one thread.
  Those bytes follow the CPU's numpy and BLAS kernels (on a CI runner even the matrices differed), so since
  2026-12-10 the test suite no longer compares them. It checks instead, on any platform, that neither the
  driven solve nor the mode solve calls the PML functions without a PML, and that `pml=None` equals no
  argument bit for bit. The arithmetic of the code without a PML is checked against an independent
  assembly instead (above).
- The PML is a Cartesian box with a quadratic σ profile; the modes solver takes no PML.
  Layer tetrahedra are integrated with a degree-5 rule, not exactly.
- **The time step delays the waves, and the delay grows with the time they stay in the domain.** A wave of angular frequency ω is late by the phase
  ω T (ω dt)²/12 after a time T; the pressure is wrong by about that part of its size. The scheme is stable at any step, so nothing fails
  visibly. The first mode of a rigid 1 m duct is wrong by 0.32 of its amplitude after 10 periods at 25 steps per period, 0.37 after 3 periods at 12, and
  0.06 after 10 periods at 60. For N steps per period and M periods the part is about 21 M/N²: a short record can do with 20 steps per
  period, a long one in a closed room cannot. A sin² pulse eight elements long is off by 0.39, 0.12 and 0.03 of its largest value after one round
  trip at `h/(2c)`, `h/(4c)` and `h/(8c)`; for one half as long `h/(8c)` still leaves 0.11.
- **The cells do the opposite: they advance the waves.** In 1D linear cells of length h lead by (kh)²/24 per radian travelled, quadratic ones by
  (kh)⁴/1440. The two errors partly cancel, so **refining only the time step can make the result worse**. Linear tetrahedra with 8 cells per
  wavelength over 10 wavelengths are wrong by 0.53 of the amplitude at 15 steps per period and by 1.32 at 100. Refine both, or use
  `QuadraticMesh3D`: with 8 quadratic cells per wavelength and 100 steps the same wave is wrong by 0.015.
- `AcousticDispersionWarning` states both parts when either reaches 0.1, says which dominates, and names the step and the cell length that
  leave about 0.05 each, once per solve; the result is not changed. They are averaged over the spectrum of the computed
  pressure, for the length of the record or, with absorbing faces, the mean time until they have taken the energy. Unconnected
  parts of the mesh, and with absorbing faces up to ten parts of the record, are judged separately, each by its share of the largest pressure. The part of the
  cells is computed along the directions in which the waves of the result travel. Compared with exact solutions the part of the step was within 25 %
  for standing waves; that of the cells was up to 30 % too high for modes of a box, and up to twice for quadratic cells in a thin duct or on a Gmsh mesh.
  The local error of the field between the nodes is not in it: modes with 4 to 5 quadratic cells per wavelength were off by 0.11 to 0.15 at single nodes with a drift below 0.1,
  and the mode (2,2,2) of a cube with 3.5 cells per wavelength by 0.37 (0.12 in the root mean square), all silent.
- **It can warn where nothing is wrong:** a field that does not travel, such as a duct driven below its cut-on frequency, is taken for a wave.
  At 40 steps per period over 20 periods it stated 0.26 where the error of the time step was below 0.005.
- **The error of a source switched on abruptly is not in it either:** a tone started at full strength in an absorbing duct is wrong by 0.18 at 24 steps per period
  and 0.11 at 48, without a warning. Raise such a source over a few periods, or compare two time steps.
- No flow; viscous and thermal losses only through equivalent fluids (narrow ducts above, [porous regions](porous_acoustics.md))
  and [perforated plates](perforated_plates.md); no structural
  coupling. The time domain (above) has rigid, velocity and first-order absorbing faces only: no PML, narrow
  regions or prescribed pressure.
- The direct solve limits the problem size. `solver="gmres"` reaches larger systems (1,632,765 P1 nodes measured in 9.3 GiB), but its iteration
  count grows with the frequency.
