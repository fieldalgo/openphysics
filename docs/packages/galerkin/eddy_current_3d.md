# 3D eddy currents and impedance

**English** | [한국어](../../locales/ko/pages/packages/galerkin/eddy_current_3d.md)

Time-domain solves on the same unknowns and gauge: [3D transient eddy currents](transient_eddy_current_3d.md).

## Formulation and conventions

`galerkin.eddy_current3d` solves the time-harmonic, quasi-static (no displacement current) problem
for the modified vector potential A on lowest-order Nedelec tetrahedra, in metres,

```text
curl(nu curl A) + j omega sigma A = -sigma V grad phi0,   E = -j omega A - V grad phi0,   nu = 1/(mu0 mu_r)
```

computing in `exp(+j omega t)`, so that `Z = R + j omega L` (a public surface would convert to the
repository's `exp(-i omega t)` at its boundary). Peak phasors; the loss is `P = 1/2 int sigma |E|^2`.

- **Drives.** A solid conductor is driven at its terminal voltage V between two terminal face sets
  on flux walls; `phi0` is its unit-voltage DC potential from
  [3D magnetostatics](magnetostatics_3d.md)' conduction solve. Its current is the variationally
  consistent `I = int sigma (j omega A + V grad phi0) . grad phi0`. k conductors driven one at a time
  at 1 V give the admittance matrix Y and `Z = Y^-1`. Alternatively a complex field is imposed as the
  tangential A of the flux walls (an applied AC field).
- **Stranded coils and current drive.** A stranded coil is a region with `sigma = 0` (no eddy
  current) carrying a given divergence-free current density w per ampere; its load is
  `I int w . W_e`, its flux linkage `lambda = b_w . a` and its voltage `V = R_dc I + j omega lambda`
  with a given DC resistance (losses inside the strands are not modelled). Each port is solved once
  — a solid conductor at 1 V, a stranded coil at 1 A — and the hybrid matrix
  `[I_solid; V_stranded] = H [V_solid; I_stranded]` gives the impedance Z with every port current
  driven and `Y = Z^-1` with every port voltage driven. There is no bordered solve: a voltage-driven
  stranded coil is available only through `Y = Z^-1`, and a current-driven solid conductor through Z.
  Y is omitted (`admittance` is `None`) when Z is numerically singular,
  `sigma_min(Z) <= 1e-10 sigma_max(Z)`: dependent ports, such as two coils on one winding without
  resistance, have no voltage drive, and `port_coefficients(voltages=...)` raises `ValueError`.
  Before, Y was always `Z^-1`: such a Z gave entries of order 1e18 on Linux, and LAPACK refused the
  inverse (`LinAlgError`) on some platforms. Z, the fields and every current drive stay available.
  `port_coefficients` turns port currents or voltages into the column weights of the superposed field
  and `port_values` reads the port currents and voltages back.
- **Boundaries** as in magnetostatics: flux walls (`n x A` given) and natural `n x H = 0` faces.
- **Gauge.** `j omega sigma M` removes the gradient kernel inside conductors: a gradient is in the
  kernel only if its potential is constant on every connected group of conductors and flux walls.
  The tree of magnetostatics is reused with the edges of the conducting tetrahedra joined into those
  super nodes, so the tree runs through air edges only and every conductor edge stays an unknown;
  no parameter is involved. Tests check that the tree size equals the dimension of the null space
  of `K + sigma M` on the free edges for a block, a square ring with and without walls, a bar
  joining two walls and a block with one wall. The air around a ring conductor has a loop, but a
  field circulating around the wire's surface cannot be curl-free in the air and zero in the metal,
  so it is not in the kernel. A void shaped like a ring is different: a stranded coil through it is refused, unless a
  flux wall or a conductor closes it all around ([holes through the mesh](magnetostatics_3d.md#holes-through-the-mesh)).
  With a conductor the real part of the impedance tends to the DC resistance of its loop as `omega` goes to 0. At very
  small `omega` the reactance is lost in the rounding of the resistance (at 1e-6 rad/s in the test model).
- **Low frequency.** The conductor block's conditioning grows like `1 / (omega sigma mu h^2)`; the
  DC limit case below holds at `a/delta = 0.05` to `0.01`.

## API (internal module)

`solve_eddy_current_3d(mesh, *, angular_frequency, electrical_conductivity, relative_permeability=1.0,
flux_walls=(), conductors=(), stranded_coils=(), wall_vector_potential=None, tree="bfs", solver="direct", motion=(),
accept_peclet=False)` with
`conductors=[Conductor(regions, (inflow faces, outflow faces)), ...]`,
`stranded_coils=[StrandedCoil(current_density, resistance), ...]` (current density (T, 3) per
ampere, for example from `curl_current_density`) and
`electrical_conductivity` a scalar or per-tetrahedron array (`region_conductivity`). Returns
`EddyCurrent3DResult`: `vector_potential` and `electric_field` edge dofs (E, k), `magnetic_flux_density`
(T, 3, k), `dissipated_power` (k,) W, `current` (n, k) A, `admittance` and `impedance` (p, p) over the
p = n + m ports (solid conductors first; `admittance` is `None` for dependent ports), `hybrid`, `stranded_voltage` (m, k), the stranded loads
and resistances, their `compatibility`, the unit potentials and the matrices. Columns: the n solid
conductors at 1 V, the m stranded coils at 1 A, then the wall field if any. `solver="hx-pcg"` solves
iteratively instead (see [iterative solve](#iterative-solve-hx-pcg)) and reports `solver_info`; the
default `"direct"` factors the cotree block with SuperLU ([factorization order](#factorization-order)). Without PyAMG it raises `galerkin._amg.AMGUnavailableError`, an
`ImportError` that names `solver="hx-pcg"` and the extra.

Refused: `omega < 0` (`omega = 0` only as the steady problem of [moving conductors](#moving-conductors)); `sigma < 0`, complex or a mapping; a driven conductor with a terminal on, or sharing nodes with, the metal of another; undriven metal in contact with a driven conductor that meets a flux wall; a driven conductor with a non-conducting
tetrahedron or terminals off the flux walls; a driven conductor whose current has no way back (below); a stranded current density that does not vanish where
`sigma > 0` (to 1e-9 of its largest value) or is not divergence free on the mesh (compatibility above
1e-10); a negative or non-finite DC resistance; no excitation.

### The way back of a conductor's current

On an exterior face that is no flux wall, n × H = 0, so by Ampère's law no net current crosses a cut through the model that only such
faces bound. A conductor between two flux walls therefore needs something that leads its current back. That is a flux wall that joins the two (a
side of the box, a wall the conductor touches elsewhere), or other metal between them that is not in `conductors`. Without either no
impedance exists, and the solve is refused with the conductor's name. Before, a post between `z0` and `z1` with every side left natural got
7.8e8 Ω, where its DC resistance is 2.5e-5 Ω. Walls count as joined when they share a node. The [transient engine](transient_eddy_current_3d.md)
and the [circuit coupling](circuit_eddy_current_3d.md) apply the same rule to the currents that are prescribed.

## Validation

Cases and criteria were registered before any code (2026-12-07), with each threshold set at two
to three times the error predicted for the finest mesh inside the size budget. Relative error is
`x / reference - 1`; orders are between neighbouring meshes in the common size scale s; the
extrapolation fits `Q = Q_inf + C s^p` to the last three meshes. One Linux container (4 cores,
Python 3.13, SciPy 1.18.1).

| Case | Reference | Meshes | Finest error | Observed orders | Extrapolated | Criterion | Verdict |
|---|---|---|---|---|---|---|---|
| E1 sphere a = 0.1 m, a/delta = 0.5 | `refsol.eddy_current_3d.sphere_response` | s = 1 → 0.5 | P -6.0e-3; m 6.1e-3 | P 1.98, 1.98, 1.96 | P -1.9e-4 | P ≤ 3e-2, m ≤ 2e-2, order ≥ 0.8, extrapolated ≤ 1e-2 | met |
| E1, a/delta = 2 | as above | s = 1 → 0.5 | P 2.4e-3; m 5.7e-3 | P 1.83, 1.60, 1.97; m 1.95, 1.92, 1.98 | P -3.8e-3 | as above | met |
| E1, a/delta = 5 | as above | s = 1.6 → 0.8 (budget rule) | P 2.58e-2; m 1.03e-2 | P 1.56, 1.58, 1.68; m 1.48, 1.46, 1.59 | P -7.8e-3 (reported only) | P ≤ 8e-2, m ≤ 5e-2, order ≥ 0.8 | met |
| E2 wire a/delta = 1, perfect return b = 3a | `Z' = k J0(ka)/(2 pi a sigma J1(ka)) + j omega mu0 ln(b/a)/(2 pi)` | s = 1 → 0.18 | R' 4.1e-4; L' -9.6e-5 | R 1.96, 1.94, 1.99, 1.96; X 1.68, 1.58, 1.59, 1.70 | R 1.7e-5; X 2.4e-5 | ≤ 5e-3, order ≥ 1.5, extrapolated ≤ 2e-3 | met |
| E2, a/delta = 3 | as above | s = 1 → 0.18 | R' 3.2e-4; L' -2.5e-4 | R 2.13, 2.37, 1.52, **0.40**; X **1.35, 1.30, 1.20, 1.36** | R 3.1e-4; X 1.5e-4 | ≤ 1e-2, order ≥ 1.5, ≤ 2e-3 | final and extrapolation met; **order not met** (R levels off near 3e-4; the 2D solver on the same cross-section levels off at 2.7e-4, so the floor is the polygonal circle, not the 3D formulation) |
| E2, 2D twin (`galerkin.eddy_current.impedance_matrix` on the z0 cross-section) | 3D value | s = 1 → 0.18 | 3D − 2D at s = 0.18: R 9.4e-5, L 5.9e-5 (a/delta = 1); R 4.6e-5, L -1.5e-5 (a/delta = 3); 2D errors R 3.2e-4 / 2.7e-4 | — | — | difference ≤ the larger error | met on every mesh |
| E3 DC limit, E2 mesh s = 0.5 at a/delta = 0.05 | stage-1 `inductance_matrix_3d`; `length / (sigma area_h)` | one mesh | L -1.2e-8; R +1.3e-7 | ω² scaling: 3.2e-10 / 3.4e-9 at 0.02, 2.0e-11 / 2.1e-10 at 0.01 | — | ≤ 1e-6 | met |

The moment is `m = 1/2 int r x J dV` over the sphere (4-point rule). refsol works in
`exp(-i omega t)`; the wall potential and moment used here are its complex conjugates.

**E2's mesh height was fixed after seeing results.** The registration set one or two layers but no
length. With a fixed 0.002 m slab, refining only the cross-section left R stuck at 1.7 % for
a/delta = 3: the in-plane parts of the vertical-edge basis functions leave an `O((dz/delta)^2)`
floor. The height is now one layer equal to the skin mesh size `delta/4 * s` (Z' is per length, so
the reference is unchanged). Exploration on the registered series: a/delta = 1, R 1.18e-2 → 4.1e-4
and L 1.6e-3 → 9.6e-5; a/delta = 3, R 6.2e-3 → 3.2e-4 and L 2.3e-3 → 2.5e-4. The mesher's size field
first refined the outer return circle instead of the wire surface; the numbers are after that fix.

Structural checks: the tree size equals the null-space dimension of `K + sigma M` (five
geometries); `Z12 = Z21` and `1/2 Re(V I*)` = loss to 1e-10; a breadth- and a depth-first tree give
the same B to 1e-10. scikit-fem `ElementTetN0` with `eps M` on the air edges, on E2 at a/delta = 3,
s = 1, agrees to 1.1e-14 (R), 7.5e-12 (X) and 1.5e-11 (loss)
([reference comparisons](../../reference-comparisons.md#3d-eddy-currents)).

## Stranded coils and current drive

Registered before any code (2026-12-07), with one
erratum recorded before the judged runs: the registration gave the smallest mesh size both as a
formula `min(delta_min/4, a/20) s` and as the number 0.003125 s (S1; 0.00125 s for S2, formula
`min(delta_min/4, r_w/20) s`); the formula evaluates to 0.0025 s and 0.001 s. The written numbers,
which also match the independent point's mesh text, are the registered meshes. Meshes s = 1, 0.8,
0.63, 0.5 (disks graded towards the conductor surface, one layer as high as the smallest size);
orders are of the error magnitude between neighbouring meshes; three-mesh extrapolations are
reported only (registered so before results, because they were unstable in earlier pieces).

| Case | Reference | Finest error | Last orders | Extrapolated (reported) | Criterion | Verdict |
|---|---|---|---|---|---|---|
| S1 infinite solenoid (winding 0.06–0.07 m, n = 1000 /m), core a = 0.05 m with sigma = 0 | `j omega mu0 n^2 (...)` (X' only; R' = 0 exactly) | X' 5.1e-4 | 1.69, 1.90 | X' 3.1e-4 | ≤ 1e-2, orders ≥ 1.0 | met |
| S1, sigma = 1e6 S/m, delta/a = 1 | Bessel core flux `2 pi a B0 I1(gamma a)/(gamma I0(gamma a))` | Z' 5.0e-4 (R' 2.4e-4, X' 5.0e-4) | 1.67, 1.89 | R' 4.3e-6, X' 3.3e-4 | Z' ≤ 1e-2; R', X' ≤ 3e-2; orders ≥ 1.0 | met |
| S1, delta/a = 0.5 | as above | Z' 5.9e-4 (R' 2.2e-4, X' 6.1e-4) | 1.61, 1.87 | R' -5.0e-8, X' 5.4e-4 | as above | met |
| S1, delta/a = 0.25 | as above | Z' 9.5e-4 (R' 1.1e-3, X' 9.4e-4) | 1.71, 1.90 | R' 1.3e-4, X' 5.8e-4 | as above | met |
| S2 current transformer: mutual Z21 (wire r_w = 0.02 m, return wall b = 0.1 m, stranded toroid N = 100 in 0.04–0.075 m), delta/r_w = 4, 1, 0.25 | `j omega M'`, `M' = mu0 N/(2 pi) int f/r dr`, independent of omega | 1.7e-5 (all three) | 7.32, 4.66 | 4.7e-5 | ≤ 1e-2, orders ≥ 1.0 | met |
| S2 wire Z11, current-driven | `k J0(ka)/(2 pi a sigma J1(ka)) + j omega mu0 ln(b/a)/(2 pi)` | 1.6e-4, 2.2e-4, 3.2e-4 (R ≤ 1.6e-3, X ≤ 2.9e-4) | 1.99, 2.01 / 1.55, 1.61 / 1.77, 1.88 | R -4.6e-6 / -6.7e-7 / -1.2e-3 | as S1 | met |
| S2 toroid Z22 | `j omega L'_t`, `L'_t = mu0 N^2/(2 pi) int f^2/r dr` | 4.3e-3 (all three) | **0.48, 1.13** | no fit | ≤ 1e-2, orders ≥ 1.0 | final met; **orders not met** |

The mutual impedance is independent of frequency to 2.1e-9 across the three frequencies (the
reference is exact: the wire's field in the air is `I/(2 pi r)` whatever its current distribution,
because the toroid encloses the wire, its field stays inside 0.04–0.075 m, and the coaxial return
passes outside it; the end flux walls make the toroid infinitely long). The toroid's own error is
the same at all three frequencies (its field never reaches the wire), so its order miss is a
property of the discretised winding shells (0.005 m thick, coarse against `h_f = 0.005 s`), not of
the eddy currents.

Structural checks on every mesh and frequency: stranded-load compatibility ≤ 6.0e-15; Z symmetric to
4.9e-17; `1/2 Re(I^H Z I)` equals the loss to 7.3e-16; superposed fields reproduce the driven port
currents and voltages to 1.1e-14; with `sigma = 0` the impedance is `j omega L` of
`inductance_matrix_3d` on the same mesh to 2.2e-12 (criteria 1e-12, 1e-10, 1e-10, 1e-12, 1e-10);
the current-driven wire equals `1/Y11` of the voltage-driven solve to 3.8e-15. Largest mesh 70,260
complex unknowns, 9.3 s and 0.50 GB (S1, s = 0.5); 44,777 unknowns, 12.4 s with nine solves and
0.57 GB (S2).

Outside the registration, solved first (not used for the verdicts): one development run at s = 2,
and the whole series on the formula meshes (0.0025 s and 0.001 s): S1 finest 3.6e-4 to 6.9e-4 with
orders 1.56–1.91; S2 mutual 1.8e-5, wire 1.1e-4 to 2.6e-4, toroid 4.3e-3 with orders 0.48, 1.12 —
the same verdicts.

The criterion not met is asserted unchanged by `tests/galerkin/test_eddy_current3d_stranded_registered.py`,
which fails on purpose and sits in its own commit at the tip of the branch.

## Iterative solve (hx-pcg)

`solver="hx-pcg"` solves `K + j omega M_sigma` on every edge off the flux walls (no tree gauge), one
column at a time, by COCG (conjugate gradients with the unconjugated product `r^T z`, for the complex
symmetric matrix; `galerkin._curl_iterate`), with the power-of-two scaling, relative tolerance 1e-13
and iteration cap of the 3D magnetostatic iterative solve. The preconditioner is the auxiliary-space
(Hiptmair–Xu) form built on the real matrix `K + omega M_sigma` and applied to the real and imaginary
parts alike, so it is real symmetric: one symmetric Gauss–Seidel sweep, the nodal vector
interpolation with one smoothed-aggregation V-cycle (PyAMG, `galerkin[amg]`), and a gradient V-cycle on
the vertices of conducting tetrahedra off the walls. The kernel of the system is the gradients that are
constant on each conductor-and-wall group; the residual and the preconditioner output are projected
off it each iteration, and before each correction the residual projection accepts at the larger of the
load's kernel measure and `64 * 2**-52`. A correction is accepted on B (`max |curl e| <= 1e-12 max |B|`).
A breakdown (`|r^T z|` or `|p^T A p|` at most 1e-30 of its scale), the cap, or no accepted correction in
any column sends every column to the direct solve; `solver_info["path"]` says which ran.

Registered before any code (the pre-registration), with its meshes and frequencies fixed by their
hashes before any solve; the floor constant followed a rule fixed in advance from a measurement on
earlier meshes (64 kept). Gates against the direct solve on the same mesh and frequency: (a)
`max |dB| / max |B| <= 1e-10` per column; (b) `max |dZ| / max |Z| <= 1e-10` and the loss per column within
1e-10; (c) no fallback and at least one correction per column; (d) bitwise determinism of two fresh
single-thread processes; (e) the default eddy-current and magnetostatic iterative paths unchanged byte
for byte; (f) refusals and the fallback; and injection checks of the kernel projection and a breakdown.
(e) was judged on bytes recorded on Linux x86_64, CPython 3.12 with one thread. Those bytes follow the
CPU's numpy and BLAS kernels (they differed on a CI runner), so since 2026-12-10 the test suite checks
instead, on any platform, that the default eddy-current solve never runs the hx-pcg code, equals
`solver="direct"` bit for bit and imports no PyAMG, and that the magnetostatic hx-pcg runs stay on the
hx-pcg path with one correction. Since 2026-12-14 their iteration counts are upper bounds, pre-registered
and then approved: the recorded 48 (H1 n = 14) and 67 (H2 s = 1) also follow the BLAS kernel and thread
count, since the last bit of a dot product can move the stopping test by one iteration when it ends close to
its target (H2 took 68 with OpenBLAS's Sandybridge or Nehalem kernel, or Haswell with four threads, in 57
measured configurations; NumPy's SIMD level moved nothing). Each bound is ceil(1.1 x the measured maximum),
53 and 75; a weakened smoother (+10 to +75 iterations, or a fallback) fails them.

| Case | Free edges | delta / size | dB | dZ | Loss | Iterations per column | hx-pcg time, memory | direct time, memory |
|---|---|---|---|---|---|---|---|---|
| S1 solenoid, conducting core, no walls, s = 0.4 | 122,692 | 20, 2, 0.6, 0.3 | 1.9e-12 – 3.4e-12 | ≤ 2.4e-13 | ≤ 4.8e-13 | 216 – 248 | 102 – 114 s, 0.52 – 0.53 GB | 2.9 – 3.3 s, 0.53 – 0.54 GB |
| S1, s = 0.3 | 212,830 | 0.6 | 8.4e-12 | 1.9e-14 | 5.5e-14 | 253 | 221 s, 0.85 GB | 7.6 s, 0.94 GB |
| G5 solenoid, side flux wall, s = 0.6 | 72,651 | 3, 0.8, 0.3 | 2.0e-12 – 3.2e-12 | ≤ 2.8e-13 | ≤ 5.4e-13 | 237 – 242 | 72 – 74 s, 0.34 GB | 1.8 – 2.0 s, 0.35 – 0.36 GB |
| S2 transformer (wire at 1 V, toroid at 1 A), s = 0.4 | 67,528 | 20, 3, 0.6, 0.2 | ≤ 4.5e-13 | ≤ 1.7e-14 | ≤ 1.2e-13 | 121 – 156 | 25 – 31 s, 0.53 – 0.54 GB | 2.7 – 2.9 s, 0.50 – 0.52 GB |
| Wire a = 0.006 m, b = 0.02 m, s = 0.7 | 3,043 – 12,523 | 2, 0.5, 0.2 | ≤ 1.7e-13 | ≤ 1.8e-14 | ≤ 3.7e-14 | 59 – 111 | 0.5 – 2.1 s | 0.1 – 0.4 s |

Every gate was met: every column on the hx-pcg path with one correction, (d) on the S1 s = 0.4,
delta/a = 2 and S2 delta/r_w = 3 runs, (e), (f) and the injection checks. G5: core 0.035 m (sigma =
1e6 S/m), winding 0.045–0.058 m (n = 1000 /m), outer 0.1 m. Times are the solve call alone, one process
at a time, one BLAS thread; memory is the peak of the whole process; times depend on the machine.
The direct solve's own rounding of the loss, reported only: a second process gave the same bytes, and a
relative 2^-52 perturbation of its right-hand sides changed the loss by at most 2.9e-15.

Performance, reported only (not a gate): on these single-layer meshes the direct solve is 4 to 41
times faster and the peak memory is similar (hx-pcg over direct 0.90–1.12). On graded 3D meshes
the comparison reverses (see the size limits below): the iterative solve is several times faster and
needs a fraction of the memory.

Fault injection, after the results: three faults were patched into the iterative solve in turn and
the judged tests (four configurations) were run unchanged. A wrong sign on the nodal auxiliary block
made every run reach the iteration cap and fall back, caught by gate (c). Multiplying the accepted
solution by a small factor gave a wrong answer on the hx-pcg path, caught by gate (a). A much looser
stopping tolerance made one configuration fall back, caught by (c); the other three were accepted after
their correction rounds and agreed with the direct solve as closely as the unmodified solve, because a
correction is accepted on B, not on the stopping tolerance.

The analytic references, reported only, agree with the direct solve to 5e-6 – 9e-3 except on G5, where
the infinite-solenoid formula assumes no return flux; the flux wall on the outer cylinder forces the
total flux through the cross-section to zero. With that condition added (a uniform shift of B, an I0
mode in the core), the direct solve agrees to 1.2e-3 – 1.6e-3 (diagnosis after the results). The
compared Z11 is in ohms for the mesh's one layer: the per-length formula Z' (ohm/m) times the layer
height h = a/16 · s (1.3125e-3 m for G5 at s = 0.6). Neither formula is a gate:
the gates compare the iterative solve with the direct solve on the same mesh.

## Moving conductors

**A moving conductor with μr ≠ 1 is validated in a narrow range only**: μr up to 50, a rotating sphere, inside a
concentric spherical flux wall. There its loss and in-phase moment agree to 2.1 %; its quadrature moment, 0.3–1.3 % of
the in-phase one, misses its order criterion at μr = 10 and its value and order criteria at μr = 50. TEAM problem 9b
was not reconstructed (see below). As a document: [3D steady moving conductors
(`em.moving_conductor3d`)](../simcase/em_moving_conductor3d.md).

`motion=[Translation(regions, velocity)]` or `[Rotation(regions, axis_point, axis_direction, angular_velocity)]`
(`galerkin._eddy3d_motion`) moves conducting regions through the mesh: the sources (coils, wall fields) are at rest,
the conductor moves, and J = σ(E + v×B) in that fixed (Eulerian) frame. Velocity in m/s, angular velocity in rad/s
(not rpm), right-handed about the axis direction. The mesh does not move, so only motions that leave the conductor's
shape unchanged are taken:

- **Translation**: every face between the moving body and the rest of the mesh must be parallel to the velocity
  (|v̂·n| ≤ 1e-9); faces on the domain boundary are exempt, so a plate, a bar or a tube runs through the domain
  boundary with a constant cross-section. Leave the faces where it leaves the domain **natural** (n × H = 0): a flux
  wall there pins the tangential A where the conductor carries its field out and a thin layer forms (measured on a
  10 mm plate at 2.5 w in a ±50 mm box: drag +98.8 % with flux walls there, +12 % with natural faces). The solve warns
  (`MovingConductorBoundaryWarning`) and counts those faces in `motion_info["flux_wall_exits"]`.
- **Rotation**: a body of revolution about the axis. A face is accepted while |v·n| ≤ Ω ℓ_F at its vertices (ℓ_F its
  longest side; a facet of a surface of revolution reaches ℓ_F/(2r) on a polygon prism and about ℓ_F/(√3 r) on a
  sphere) and |v̂·n| ≤ 0.3; its faces on the domain boundary are checked too, so a body cut by the boundary (half a
  cylinder on a symmetry plane through the axis) is refused. A cube, a square bar and a tilted axis are refused. The
  check is a faceting tolerance, not a proof of symmetry: an axis offset of 0.15 of the radius or an elliptic section
  of axis ratio 1.15 passed on a coarse mesh, and the loss was then 8 to 14 % off.
- A moving body may not touch a conductor at rest or another motion, not even along an edge or at a node (no sliding
  contact): air or a non-conducting region must separate them. A contact along an edge alone would let current cross
  where the velocity jumps (a bar moving under two blocks it touched along its top edges had its drag 1.6 times that
  with one cell of air between them).
  Giving the moving body its own nodes on the contact gets past this rule; the solve then sees a gap with
  n × H = 0 on both sides, and warns ([boundary faces that share no nodes](#boundary-faces-that-share-no-nodes)).
- There is no permanent-magnet input: give a magnet as its equivalent current curl M (a stranded coil with
  σ = 0, `curl_current_density` of magnetostatics), at rest.

Two formulations:

- **ω > 0**: the A* system gains the motional matrix C_ij = ∫σ(v × curl W_j)·W_i dV (exact: v is linear on each
  tetrahedron), S = K + jω M_σ − C. C annihilates gradients, so the gauge is unchanged.
- **`angular_frequency=0`** (steady motion with DC coils or a static wall field; new): A on the magnetostatic
  tree–cotree gauge and a nodal potential φ on the conductors, J = σ(−∇φ + v×curl A). φ is one constant on each
  connected flux wall, and separate walls float (they are not shorted to each other), as they do at ω > 0; one value
  is fixed in each group of conductors and the walls they touch. Two separate walls give the steady force of the
  ω → 0 limit. Without motion it gives magnetostatics with idle conductors.

Both systems are not symmetric and are solved directly by SuperLU (`solver="hx-pcg"` is
refused with motion; a voltage-driven conductor at ω = 0 is refused). A zero velocity is no motion: the bytes of the
result are those without `motion`. At ω > 0, at ω = 0 without motion, and with motion on a small, thin or slender mesh, the unknowns are in the COLAMD order.

At ω = 0 with motion a larger mesh is factored in the nested-dissection order of its points, with diagonal pivots preferred and one
step of iterative refinement in every solve. On 18 systems of 5,928 to 79,989 unknowns (plates, discs, spheres, a bar; Pe from 0.01 to 250)
this took 0.04 to 0.38 of COLAMD's time on those above one second, and 0.15 to 0.57 of its entries, but 0.77 and 0.84 on two spheres
turning at 800 and 3000 rad/s. The fields of the two agree to 1e-9 of their largest value, and to 3e-11 but for those two spheres. The net force of a body that symmetry
leaves almost without one is rounding in both, and there the two differ by up to 1e-5 of that small force. When the factor fails its
checks, the COLAMD order follows, and the solve takes both times: of two systems far past any use of this page (a bar at
2,000 m/s, Pe 117, and a plate at 20,000 m/s, Pe 63) the first took 1.7 times as long as before, the second 1.4 times.

**The magnetic Péclet number** Pe = μσ|v|h/2, h the element's extent along v, sets what a Galerkin solution of the
advection can resolve. **Above Pe = 1 the solve is refused** (the error names the largest Pe, how many elements exceed
1 and the refinement along v that would bring them to 1) unless `accept_peclet=True`; then it runs, issues
`MovingConductorPecletWarning` and records the numbers in `motion_info`. There is no stabilisation (upwinding): past
Pe ≈ 2 the drag falls fast while lift and other quantities barely move, so a run can look converged in one quantity and
be badly wrong in another (M8 below). Pe ≤ 1 does not resolve the layer across the thickness either: a 50 mm copper
plate at 30 m/s with two layers had its lift 72 % low. `motion_info["skin_cells"]` gives the fewest cells per
estimated skin layer (the smaller of sqrt(2/(ωμσ)) and the motional layer sqrt(2L/(μσ|v|)); for a translation L is
the extent along v of the source currents (stranded coils and driven conductors at rest) or of the body, whichever is
shorter, the body's alone with a wall field only; for a rotation the body's largest extent), and fewer than two warn.
The flux-wall warning uses the shape check's tolerances: the faceted side of a rotating body of revolution may lie on
a flux wall. For a plate of thickness d, Pe = (v/w)(h/d) with w = 2/(μ0σd): the cell size
**along the motion** sets it, not the layers across the thickness.

Results add `motion_info` (Pe, the shape-check ratios, the formulation), `lorentz_force` and `lorentz_torque` per moving
body and column (∫J×B at ω = 0, ½Re∫J×B* for ω > 0; torque about the axis point, or the origin for a translation) and
`body_loss`. With μr ≠ 1 in a moving body these are the Lorentz force only, without the force on the magnetisation,
and the solve warns.

**Validation (registered before the code, 2026-12-23, with two amendments before the judged runs).** Lengths: a loop
of radius b = h/2 (h = 20 mm) at height h over a plate of thickness d = h/2 moving along x through the domain, the half
y ≥ 0 with a symmetry flux wall, outer flux walls 4h away; a strip (d = 10 mm) under a wire, one layer in y, against an
independent 2D solve (scikit-fem P2 at Pe ≤ 0.1); a sphere rotating in a static transverse field against twice the
loss of E1's sphere in a linear field at ω = Ω (a rotating field is two linear ones in quadrature); TEAM problem 9b on
an axisymmetric wedge. The plate's reference is the exact force on the modelled coil over a moving slab of any
thickness (one 2D wavenumber quadrature; it reproduces Votyakov–Thess at low speed and the Reitz/Liu–Belcher thin
sheet). One thread, Haswell kernel; the finest mesh of each series the largest under 3.5 GiB.

| Case | Criterion | Measured | Verdict |
|---|---|---|---|
| No motion; zero velocity | bytes of the base commit; of no motion (Haswell, SkylakeX) | identical | met |
| ω = 0, v = 0, against magnetostatics | B ≤ 1e-10 | 2.8e-14 | met |
| ω → 0 against ω = 0 | falls ≥ 2× per step, ≤ 1e-2 | drag 5.5e-8, lift 1.1e-4 at a/δ = 0.01 (against twice the AC force: its time average is half the DC force at the same amplitude; the comparison was corrected after the run) | met |
| Power: loss = −F·v, −Ω·T; coil power = loss + F·v | ≤ 1e-10 | ≤ 2.4e-14 | met |
| Plate, v = 0.01, 0.03 w: drag | finest ≤ 3e-2, order ≥ 0.8 | 3.4e-4, 4.2e-4; orders erratic (the error changes sign) | finest met; **order not met** |
| Plate, v = 0.01, 0.03 w: lift (0.8–2.3 % of the drag) | finest ≤ 3e-2 | −71 %, −29 % (0.54, 0.66 % of the drag) | **not met** |
| Plate, v/w = 1.4–2.6 (Pe ≤ 0.96): lift/drag; the drag maximum | ≤ 3e-2; ≤ 5e-2 | −17 … −61 %; 1.59 w against 1.95 w | **not met** |
| Strip, steady (v = w): drag, lift, loss; B_z on a line | finest ≤ 1e-2, order ≥ 0.8 | +0.48, −0.85, +0.48 %; 2.2e-2; orders 0.10–0.27 | values met; **line and orders not met** |
| Strip, AC (d/δ = 1): lift, loss; drag (3 % of the lift) | finest ≤ 1e-2, order ≥ 0.8 | −0.66, +0.78 %; +10.3 % | lift, loss met; **drag and orders not met** |
| Sphere, a/δ = 0.5: loss | finest ≤ 3e-2, order ≥ 0.8 | +0.41, +0.27, +0.23 %; orders 2.11, 0.78 | finest met; **second order not met** |
| Sphere, a/δ = 2 (Pe 0.66–0.95): loss | finest ≤ 3e-2 | +7.0, +6.0, +5.3 % | **not met** |
| TEAM 9b: \|V(v)\|/\|V(0)\| and the phase change | ≤ 5e-2, ≤ 3° | μr = 1: 0.90 … 0.21 against 1.10 … 10.45; μr = 50 (5, 10, 20 m/s): 0.66, 0.44, 0.20 against 1.37, 1.86, 3.38 | **not met** |
| Péclet above 1 | refused unless accepted; warned when accepted | as stated | met |
| Rotating permeable sphere in a cubic box (±2a), μr = 10, 50, a/δ = 0.5 (a third amendment, before its runs): loss; in-phase moment | finest ≤ 3e-2, order ≥ 0.8 | loss −20.7, −25.0 %; moment −11.4, −13.9 %; orders 0.14–0.32 | **not met** |
| The same sphere inside a concentric spherical wall at 3a against the exact bounded solution (a fourth amendment, before its runs), μr = 1, 10, 50: loss; in-phase moment | finest ≤ 3e-2, order ≥ 0.8 | +0.17, −1.65, −2.08 %; −1.97, −1.28, −1.49 %; orders 1.71–1.95 | met |
| The same, quadrature moment (0.3 % of the in-phase one at μr = 50) | finest ≤ 3e-2, order ≥ 0.8 | −0.60, −2.73, −4.70 %; orders at μr 10: 2.98, 0.79; at μr 50: 7.5, −3.45 | μr = 1 met; **μr = 10, 50 not met** |
| TEAM problem 30a (three-phase induction motor, rotor steel μr 30), one extruded layer, n_sector 192, 288, 384 (a fifth to seventh amendment, before the judged runs): sign of the torque at Ω = 0 … 1200 rad/s | as Table I | as Table I at all seven speeds | met |
| The same: steel / rotor loss, torque / rotor loss, V(Ω)/V(0) against Table I (ratios free of the unstated peak or rms reading) | finest ≤ 3e-2 at each speed | ≤ 0.65 % at 0, 200, 600 … 1200 rad/s; at 400 rad/s +0.56 %, −4.94 %, −3.66 % | six speeds met; **400 rad/s not met** (torque, voltage) |
| The same, Table II′ at 200 rad/s: Br(x)/Br(r3), Hθ μ0/\|Br(r3)\| | finest ≤ 3e-2 | 3.2 %, 3.1 % (5.7, 4.0 % and 4.1, 4.0 % on the coarser meshes) | **not met** |
| The same, layer thickness t against 2t (the 2D assumption) | ≤ 1e-3 | 5.8e-4 at Ω = 0; steel loss 2.0e-3 at 200 rad/s | Ω = 0 met; **200 rad/s not met** |
| A disc brake: copper disc (R 0.1 m, d 2 mm) rotating under a circular pole (a 20 mm, centre c 60 mm) between flux walls 1 mm off each face, Rm 1e-3, steady, n_θ 96, 136, 192 (registered before its runs): torque against a 2D thin-sheet solve (scikit-fem P2) on the 3D solve's own mid-plane field | finest ≤ 1e-2, decreasing | +3.83, +2.33, +1.22 % | decreasing; **finest not met** |
| The same, the pole near the rim (c 75 mm) | finest ≤ 2e-2 | +4.45, +2.50, +1.53 % | met |
| The same: disc loss against −TΩ; T(2Ω)/T(Ω) − 2 | ≤ 1e-10; ≤ 1e-3 | ≤ 5.1e-14; ≤ 6.5e-8 | met |
| The same, the thin-sheet reference with a sharp pole against the closed form T = −(σdΩB₀²πa²c²/2)[1 − a²R²/(R² − c²)²] (derived here by the image method; the problem Smythe treated in 1942, the formula itself not checked against that paper) | ≤ 1e-3 | −4.6e-5 (c 60 mm), −5.9e-5 (75 mm) | met |

- **The disc brake's torque converges from above** (+3.83, +2.33, +1.22 % as h falls by 1/√2 each time; observed
  orders 1.4 and 1.9) but misses 1e-2 on the finest mesh that fits the direct solve: the pole's edge on the walls is
  sampled at the wall edges of a polar mesh that does not follow it. Against the sharp-pole closed form the 3D torque
  is 10 % lower at g/a 0.2 and 23 % lower at g/a 0.4 (reported): the field fringes between the walls, which the
  closed form leaves out. At Rm 0.1 and 1 the torque stays linear in Ω within 7e-5 for this thin disc (reported).
- **The plate at speed misses by far.** Moving the outer walls from 4h to 6h changed the drag at 1.9 w by −12 % and
  lift/drag by +17 % (at 0.03 w: +1.2 % and +5.4 %); at 6h the drag is still 21 % above the exact slab. Both the
  truncation and the mesh at Pe near 1 contribute. After the judged runs (not judged): the judged runs had flux walls
  on the faces where the plate leaves the domain. With those faces natural, the drag at 1.9 w was 5.4, 6.0 and 6.2 %
  above the exact slab with the outer faces at 4h, 6h and 8h (with flux walls there: 38, 21 and 14 %), and on M4's mesh
  lift/drag was −10 … −14 % instead of −17 … −61 % (drag +3.7 … +8.0 %, lift −7 %, the maximum at 2.27 w against
  1.95 w). The exit faces were the main error and the walls' distance a small one; the rest is the mesh, which has
  1.0–1.3 cells per skin layer there. Leave the faces where a moving body leaves the domain natural.
- **Lift at low speed** is a second-order quantity (0.8–2.3 % of the drag): its error, 0.5–0.9 % of the drag, is what a
  relative criterion on it measures. The same holds for the strip's AC drag.
- **TEAM 9b**: the measured voltage falls with speed where the published one rises. Run the other way (the pickup coil
  behind the driver; a check after the results, not judged) the trend matches, with ratios 1.12, 1.27, 1.65, 3.97, 13.19
  against 1.10, 1.22, 1.52, 3.35, 10.45 (μr = 1), so Fig. 2's direction was read the wrong way round; the absolute
  voltage at rest is 4.7 (μr = 1) and 2.5 (μr = 50) times the published one and its phase 11° and 89° away. The coil
  position, peak or rms and the voltage convention of the benchmark were not reconstructed. μr = 50 at 50 and 100 m/s
  were not judged: refused (Pe 2.1 and 4.2 on the finest mesh).
- **Péclet (M8)**: on a coarse strip (x spacing 0.95 d, wake 40 d at the same Pe) the drag error was −0.1, 0.0, +0.3,
  +1.0, +0.1, −18.5, −39.9 % at Pe 0.01, 0.25, 0.5, 1, 2, 4, 8, while lift stayed within −2.2 … −3.1 % (−7.0 % at
  0.01, the coarse mesh's own error). This checks stability and the trend on a coarse mesh, not accuracy.
- **The rotating permeable sphere** (amendment 3): the reference is the closed-form sphere in a linear AC field at
  ω = Ω (the in-phase moment Re m and the loss Ω B0 Im m); with μr = 1 the same runs gave the loss to 0.23 % and the
  quadrature moment to 0.65 %, so the frame mapping holds. With μr = 50 the moment is about 55 times larger and the
  box's flux walls, 2a from the sphere's centre, image it: after the runs (not judged), on one mesh, the loss error was
  −25.7, −11.1 and −6.9 % with the box at 2a, 3a and 4a, and the moment's −14.5, −6.4 and −4.2 %. A permeable body
  needs its outer walls farther than a non-magnetic one. With the walls inside the reference instead (a concentric
  spherical wall at 3a and the exact solution of that bounded problem, l = 1 with one more coefficient; checked by a
  numerical integration of the radial equation to 1.7e-13 and against the open-space form as the wall recedes), only
  the mesh is measured: the loss and the in-phase moment converge at second order (1.7–2.0) for μr = 1, 10 and 50.
  The quadrature moment, which misses at μr = 10 and 50, is 1.3 % and 0.3 % of the in-phase one there, so its error
  barely changes the total moment in use.
  A moving body with μr ≠ 1 warns when its walls are close (χ(ρ/d)² > 0.03, χ = (μr − 1)/(μr + 2), ρ its radius, d the
  distance to the nearest wall; `motion_info["wall_image"]`); the estimate gives 0.24, 0.10, 0.06 for the box at 2a,
  3a, 4a, against loss errors of 0.26, 0.11, 0.07.
- **TEAM problem 30a**: the source states neither whether 310 A/cm² is a peak or an rms value nor the condition outside
  r5, so only ratios free of both were judged. Near the field's speed (400 rad/s, rotor loss 120 W/m) the torque ratio
  converges but stays 4.9 % off, and the voltage ratio is −3.6 % on every mesh, so that difference is not the mesh's.
  After the runs (not judged): read as rms, the torque and losses are 5–7 % low; air from r5 to 2r5 instead of a flux
  wall at r5 raises them 4–5 %, so most of that lies in the outer condition;
  with that air the voltage ratio at 400 rad/s is −1.3 % instead of −3.7 %. The Lorentz torque is within 0.13 % of the
  air-gap (Arkkio) torque on the finest mesh: the torque on the magnetised rotor steel is small there.
- Fault injections: a flipped motional matrix, φ dropped and the wall rows of φ dropped are caught (by the plate at
  speed, the sphere and the strip); the rotation velocity taken at the centroid in C alone is not caught by the power
  identity, which holds whatever C is, and moves the sphere's loss by only 0.2 points.

## Boundary faces that share no nodes

Two bodies meshed with their own nodes on a common face leave that face on the mesh boundary twice, once per body.
Each copy then gets the natural condition n × H = 0, so no current and no tangential field cross the face: the
solve sees a gap there. `solve_eddy_current_3d` (every ω, with or without motion), `solve_transient_eddy_current_3d`
and `solve_circuit_eddy_current_3d` check the mesh once per call and warn with `CoincidentBoundaryFacesWarning`
(importable from `galerkin.eddy_current3d`). The message gives the number of such faces, the regions on their two
sides (up to three pairs) and their bounding box. It is a warning, not a refusal, as the gap may be intended; merge
the nodes if the bodies touch. The results are the same with the warning ignored or recorded.

- Two boundary nodes coincide when they are closer than 1e-9 of the mesh's bounding-box diagonal. A boundary face
  counts when another boundary face has its three vertices at the same points, including faces that share one or
  two of their nodes.
- Two copper bars end to end in a uniform 50 Hz field (1 cm Kuhn cells): with shared nodes the loss is 36.6 mW, with
  bar2's joint nodes duplicated 27.1 mW and the warning (128 faces: 64 between the bars, 64 between bar2 and air),
  with a 1 µm air layer at the joint 32.9 mW and no warning.
- A moving body with its own nodes on a conductor at rest passes the contact rule of
  [moving conductors](#moving-conductors) and gets this warning instead.
- The check costs about 66 ms per 140,000–150,000 tetrahedra, one thread, against a registered 5 % of building
  the mesh. On the rotating sphere of 136,325 tetrahedra built through simcase in 18 s it is 0.37 % (met). On the
  structured TEAM 30a mesh of 152,928 tetrahedra built in 0.18 s it is 36 %: **registered, not met**, because that
  builder is far cheaper than the check. A direct solve of an 18,000-tetrahedron mesh takes about 1 s, against
  3–4 ms for the check.

## Factorization order

Without motion the cotree block is complex symmetric. When the mesh has at least about 5 cells through its thinnest
direction and 100 in the section of its two shorter ones (a cube of 10 cells a side; the cells are
counted along each axis, whatever their shape), the direct solve factors it
with diagonal pivots in a nested-dissection order made from the edge midpoints: for 102,731 unknowns in
a cube, 60 instead of 145 million factor entries and 23 s instead of 136 s. A factor with a
rounding-sized pivot, or with a backward error above 1e-10 on a check solve, is made again in SuperLU's
minimum-degree order without pivoting. That is also the factor of smaller, thinner and slender meshes,
whose results are bit-for-bit those before 2026-12-23. A system within 1e-12 of singular goes back to it too, after the
first factor has been made. That happens to very small bodies at very low frequency, where the estimate falls as the
frequency times the size squared: an iron core of 1 mm with relative permeability 5,000 at 0.1 Hz took 87 s instead of
19 s and gave the previous result.

The other results changed by rounding: by at most 5.8e-11 of the largest value in the tests, except a
conductor around a void at 1e-3 rad/s, close to the static problem that has no solution there. Its
potential, electric field and impedance differ by 6.3e-10 and its flux density by 3.5e-9: the criterion registered for the change,
1e-10, is **registered, not met** there. Against an iteratively refined solution the previous factor is
off by up to 7.7e-10 in the potential and 2.7e-9 in the flux density, the new one by 2.4e-10 and 9.6e-10.

## Size limits

Complex SuperLU on the cotree block in the minimum-degree order, before the order above; peak memory of the whole process. The planned meshes were
counted before solving against a 250,000-unknown cap for graded meshes; E1 at a/delta = 5 exceeded it
at s = 0.63 (365,083) and 0.5 (711,060), so that series moved to s = 1.6 → 0.8 as registered.

| Mesh | Cotree unknowns | Peak memory |
|---|---|---|
| E1 a/delta = 2, s = 0.5 | 73,533 | 4.3 GB |
| E1 a/delta = 5, s = 1 | 96,978 | 4.4 GB |
| E1 a/delta = 5, s = 0.8 | 183,625 | 11.8 GB |

The registration predicted about 8 GB at 250,000 complex unknowns; 183,625 already took 11.8 GB, so
on 16 GB the practical limit of a graded 3D eddy-current mesh is near 2e5 unknowns. Wall times were
measured with other solves running on the same 4 cores, which slowed SuperLU many-fold (one E1 mesh
of 51,745 unknowns took 677 s that way and a few seconds alone), so no times are recorded.

**Large meshes with the iterative solve.** A second registered study (before any solve: the meshes
fixed by their hashes, the sizes predicted, the gates and a memory guard set) used the conducting sphere
of E1 at a/delta = 3 with the wall-field excitation, on graded meshes chosen by their cotree size, one
process at a time and one BLAS thread. On the three meshes the direct solve still fits, `solver="hx-pcg"`
was compared with it (B within 1e-10, loss and dipole moment within 1e-10, no fallback, and on the
largest the iterative peak memory at most half the direct one); on the two larger meshes only the
iterative solve ran, judged against the analytic sphere (loss within 8e-2, moment within 5e-2) with its
peak memory at most 12 GB. Every gate was met, and two fresh processes gave the same bytes on the
smallest mesh.

| Mesh s | Cotree unknowns (direct) | Free edges (hx-pcg) | dB | Loss, moment vs analytic | hx-pcg time, memory | direct time, memory |
|---|---|---|---|---|---|---|
| 0.75 | 58,939 | 60,719 | 1.4e-12 | 1.7e-2, 1.0e-2 | 15 s, 0.36 GB | 89 s, 2.4 GB |
| 0.62 | 100,681 | 103,757 | 2.7e-12 | 1.2e-2, 7.0e-3 | 29 s, 0.55 GB | 316 s, 5.9 GB |
| 0.55 | 141,934 | 146,318 | 2.7e-12 | 9.4e-3, 5.5e-3 | 42 s, 0.72 GB | 613 s, 8.7 GB |
| 0.40 | 352,826 | 364,148 | — | 5.1e-3, 3.0e-3 | 139 s, 1.6 GB | not run |
| 0.355 | 498,785 | 514,991 | — | 4.0e-3, 2.4e-3 | 229 s, 2.3 GB | not run |

The loss and moment agree with the direct solve to 3e-14 on the first three meshes; one correction and
145 to 184 iterations per solve. Here the iterative solve is 6 to 15 times faster and uses 0.08 to 0.15
of the direct solve's memory; times depend on the machine. The direct solve on the two larger meshes was
predicted from the earlier records at 24 to 55 GB and was not attempted.

## Limits

- **A moving conductor with μr ≠ 1 is validated in a narrow range only**: μr up to 50, a rotating sphere, a concentric
  spherical flux wall (loss and in-phase moment to 2.1 %; the quadrature moment misses at μr = 10, 50); TEAM problem
  9b was not reconstructed ([moving conductors](#moving-conductors)).
- **TEAM problem 30a misses near the field's speed** (400 rad/s: torque ratio −4.9 %, voltage ratio −3.7 %), and its
  Table II′ field profile (3.2 %) and the layer-thickness check at 200 rad/s (2.0e-3) miss narrowly
  ([moving conductors](#moving-conductors)). With flux walls on the z faces of an extruded layer and a 2D field the
  walls' image estimate χ(ρ/d)² does not apply (those walls are the 2D field's own condition): its warning fires
  without meaning that a wall is too close.
- **E2 at a/delta = 3 misses its registered order bound** (orders ≥ 1.5; measured X 1.20–1.36, last
  R pair 0.40) while meeting its error and extrapolation bounds. Diagnosis made after the results:
  R levels off near 3e-4 because the cross-section is a polygon, not the 3D formulation — the 2D
  solver (`galerkin.eddy_current`) on the same cross-section levels off at 2.7e-4. The registered
  judgement is asserted unchanged by `tests/galerkin/test_eddy_current3d_registered_orders.py`, which
  fails on purpose and sits in its own commit at the tip of the branch.
- E1 at a/delta = 5 used the coarser series the size-budget rule gave; its extrapolation (-7.8e-3)
  is reported only.
- A 16 GB machine holds about 2e5 complex unknowns for the direct solve (183,625 took 11.8 GB, above
  the ~8 GB the registration predicted for 250,000). The opt-in iterative solve was judged up to
  514,991 free edges (2.3 GB) on a graded mesh; it is slower than the direct solve on single-layer
  meshes.
- **S2's toroid self-impedance misses its registered order bound** (last orders 0.48, 1.13 against
  ≥ 1.0) while its finest error, 4.3e-3, meets ≤ 1e-2; see the stranded-coil section.
- Stranded coils: losses inside the strands (proximity, skin) are not modelled; the DC resistance
  is an input. The validated cases are z-invariant; no closed form checks a winding that turns in 3D.
  A voltage-driven stranded coil is available only through `Y = Z^-1` (no bordered solve).
- The check for [boundary faces that share no nodes](#boundary-faces-that-share-no-nodes) finds faces whose vertices
  match. Two faces that coincide as surfaces but are triangulated differently on the two sides are not found, nor
  are cracks along an edge or at a node alone (tetrahedra that touch there without sharing the edge or node).
- Not offered: nonlinear B–H, displacement current, external circuit coupling, motion that changes a
  conductor's shape, sliding contacts, stabilised advection, a coil over a conducting plate (Dodd–Deeds) reference.
  Moving conductors: see [their section](#moving-conductors) for what misses its criteria.
