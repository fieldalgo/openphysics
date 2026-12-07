# 3D eddy currents and impedance

**English** | [한국어](../../locales/ko/pages/packages/galerkin/eddy_current_3d.md)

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
  tangential A of the flux walls (an applied AC field). Stranded coils, current-driven conductors
  and nonlinear B–H are not offered.
- **Boundaries** as in magnetostatics: flux walls (`n x A` given) and natural `n x H = 0` faces.
- **Gauge.** `j omega sigma M` removes the gradient kernel inside conductors: a gradient is in the
  kernel only if its potential is constant on every connected group of conductors and flux walls.
  The tree of magnetostatics is reused with the edges of the conducting tetrahedra joined into those
  super nodes, so the tree runs through air edges only and every conductor edge stays an unknown;
  no parameter is involved. Tests check that the tree size equals the dimension of the null space
  of `K + sigma M` on the free edges for a block, a square ring with and without walls, a bar
  joining two walls and a block with one wall. The air around a ring conductor has a loop, but a
  field circulating around the wire's surface cannot be curl-free in the air and zero in the metal,
  so it is not in the kernel; a domain with a hole through the mesh raises at the factorisation.
- **Low frequency.** The conductor block's conditioning grows like `1 / (omega sigma mu h^2)`; the
  DC limit case below holds at `a/delta = 0.05` to `0.01`.

## API (internal module)

`solve_eddy_current_3d(mesh, *, angular_frequency, electrical_conductivity, relative_permeability=1.0,
flux_walls=(), conductors=(), wall_vector_potential=None, tree="bfs")` with
`conductors=[Conductor(regions, (inflow faces, outflow faces)), ...]` and
`electrical_conductivity` a scalar or per-tetrahedron array (`region_conductivity`). Returns
`EddyCurrent3DResult`: `vector_potential` and `electric_field` edge dofs (E, k), `magnetic_flux_density`
(T, 3, k), `dissipated_power` (k,) W, `current` (n, k) A, `admittance` and `impedance` (n, n),
the unit potentials and the matrices.

Refused: `omega <= 0`; `sigma < 0`, complex or a mapping; a driven conductor with a non-conducting
tetrahedron or terminals off the flux walls; no excitation.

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

## Size limits

Complex SuperLU on the cotree block, peak memory of the whole process. The planned meshes were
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

## Limits

- **E2 at a/delta = 3 misses its registered order bound** (orders ≥ 1.5; measured X 1.20–1.36, last
  R pair 0.40) while meeting its error and extrapolation bounds. Diagnosis made after the results:
  R levels off near 3e-4 because the cross-section is a polygon, not the 3D formulation — the 2D
  solver (`galerkin.eddy_current`) on the same cross-section levels off at 2.7e-4. The registered
  judgement is asserted unchanged by `tests/galerkin/test_eddy_current3d_registered_orders.py`, which
  fails on purpose and sits in its own commit at the tip of the branch.
- E1 at a/delta = 5 used the coarser series the size-budget rule gave; its extrapolation (-7.8e-3)
  is reported only.
- A 16 GB machine holds about 2e5 complex unknowns (183,625 took 11.8 GB, above the ~8 GB the
  registration predicted for 250,000). No iterative or AMS-preconditioned solve.
- Not offered: stranded coils, current-driven conductors, nonlinear B–H, displacement current.
