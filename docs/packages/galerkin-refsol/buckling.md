# refsol.buckling — closed-form elastic buckling

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/buckling.md)

[galerkin-refsol overview](overview.md)

References for grading linear buckling: Euler columns with four end conditions, shear-deformable columns in the
Engesser and Haringx forms, and simply supported rectangular plates (Bryan). Derived independently of the
buckling solver.

## Functions

All arguments are keyword-only and SI.

| function | case | result |
|---|---|---|
| `euler_column` | `youngs_modulus`, `second_moment_of_area`, `length`, end `kind` | `ColumnBuckling`: `critical_force`, `mode_symmetry` |
| `shear_column` | the same plus `shear_modulus`, `cross_section_area`, `shear_correction_factor` κ, `shear_model` ("engesser" or "haringx") | `ColumnBuckling` |
| `euler_column_mode`, `shear_column_mode` | the mode at `points` x in [0, L] | (N, 2) array: w (max \|w\| = 1, the largest deflection positive) and ψL (w′L for Euler) |
| `cowper_shear_correction` | `poisson_ratio`, `kind` "rectangle" or "circle" | κ |
| `plate_simply_supported` | `youngs_modulus`, `poisson_ratio`, `thickness`, `length = (a, b)`, `load_ratio` β = N_y/N_x | `PlateBuckling`: `critical_force_per_length` N_x,cr, `plate_buckling_coefficient` k, `half_wave_count` (m, n) |
| `plate_mode` | `points` (N, 2), `length`, `half_wave_count` | w = sin(mπx/a) sin(nπy/b) |

The end conditions are `kind` = "pinned-pinned", "clamped-free" (clamped at x = 0), "clamped-clamped" and
"clamped-pinned" (clamped at x = 0).

## Derivations

- **Shear-deformable column.** With G = κ·shear_modulus·cross_section_area, rotation ψ and deflection w, the
  energy is `Pi = 1/2 int EI psi'^2 + 1/2 int Gt (w' - psi)^2 - 1/2 int P w'^2`.
  - **Engesser** takes Gt = G; **Haringx** takes Gt = G + P.
  - The Euler–Lagrange equations are `EI psi'' + Gt (w' - psi) = 0` and `(Gt (w' - psi) - P w')' = 0`. In the
    second, the bracket Q is a constant: the transverse end reaction.
  - With ε = P/Gt and μ² = P/(EI(1 − ε)), the equations reduce to `psi'' + mu^2 psi = -mu^2 Q/P` and
    `w' = (psi + Q/Gt)/(1 - eps)`.
- **Characteristic equations** (z = μL):
  - pinned–pinned: z = π;
  - clamped–free: z = π/2;
  - clamped–clamped: z = 2π (symmetric), or `tan(z/2) = (z/2)(1 - eps)` (antisymmetric);
  - clamped–pinned: `tan z = z (1 - eps)`.

  For a given z the force is explicit, with P_z = EI z²/L²: `P = P_z/(1 + P_z/G)` (Engesser) or
  `P (1 + P/G) = P_z` (Haringx). The first three cases are therefore the familiar formulas with the Euler load of
  the effective length. The clamped–pinned root and the antisymmetric clamped–clamped root come from a bracketed
  root search at full double precision. For a fixed ε the antisymmetric root exceeds 2π, so the symmetric
  clamped–clamped mode is always the lower one; `mode_symmetry` records it.
- **Engesser and Haringx differ at second order.** With x = P_E/G, the two forms give
  `P_Haringx − P_Engesser = c1 x² P_E (1 + O(x))`, with Haringx the larger. The coefficient is c1 = 1 for the
  three effective-length cases and c1 = 1 + 2/z0² ≈ 1.0991 for clamped–pinned. Both tend to Euler as G → ∞.
- **Euler.** Without shear the critical force is `EI z^2/L^2`, with z = π, π/2, 2π or z0. Here
  z0 = 4.493409457909064… is the first positive root of tan z = z.
- **Cowper.** κ = 10(1 + ν)/(12 + 11ν) for a rectangle and 6(1 + ν)/(7 + 6ν) for a solid circle.
- **Bryan plate.** `N_x,cr = pi^2 D min (m^2/a^2 + n^2/b^2)^2 / (m^2/a^2 + beta n^2/b^2)` with
  D = Et³/(12(1 − ν²)), taken over the modes with a positive denominator.
  - The denominator is at most `max(1, beta)(m^2/a^2 + n^2/b^2)`, so only modes with
    `m^2/a^2 + n^2/b^2 <= max(1, beta) f_best` can win. The search is therefore finite and exact.
  - Ties go to the smaller (m, n).

## Sources

The formulas are derived here. Timoshenko and Gere, *Theory of Elastic Stability* (the chapters on columns and
on plates), Cowper (1966) and Bažant and Cedolin, *Stability of Structures* (the section on shear in columns) were
not consulted for this page; they are named only as the usual references for the same results.

## Self-checks

`tests/refsol/test_buckling.py`. The bounds were fixed before the results.

- **Governing equations.** The test rebuilds each mode in mpmath (50 digits) from the general solution, taking
  only the critical force from refsol.
  - Fourth-order central differences (h = L/2000) of the original coupled equations, and of
    `EI w'''' + P w'' = 0` for Euler, leave at most 1e-7 of the largest term; measured 3.2e-12.
  - For plates, `D nabla^4 w + N_x w_xx + N_y w_yy = 0` is checked the same way.
  - refsol's double modes match within 1e-12.
- **Boundary conditions.** At refsol's force the mpmath boundary matrix is singular: the ratio
  σ_min/σ_max ≤ 1e-12, measured at most 2e-16. Every condition, including Q = 0 at a free end, holds within
  1e-12.
- **Classic values:**
  - the Euler factors π², π²/4, 4π² and z0², with z0 checked against mpmath's root;
  - Bryan's k = 4 at integer a/b, 6.25 at a/b = 0.5 and 4.5 at a/b = √2;
  - equal k for m and m + 1 at a/b = √(m(m + 1));
  - k = 2 for a square under equal biaxial compression;
  - Cowper's κ.

  All agree within 1e-13.
- **Shear:**
  - **Independent eigen solve.** A Chebyshev collocation solve of the coupled equations covers every end
    condition, both forms and x = 0.01, 0.1 and 0.5. Its double eigenpair is refined against the collocation
    matrices built in 50 digits. It agrees within 1e-10 (measured 1.1e-16), and N = 40 and 60 agree within 1e-11.
  - **Euler limit.** At G = 10⁸ P_E the force is within 2e-8 of Euler.
  - **Second-order difference.** `(P_H − P_Eng)/(P_E x²)` is within 5x of 1 for the effective-length cases, and
    within 10x of c1 for clamped–pinned. Measured 1.0534, 1.0943 and 1.0986 at x = 1e-2, 1e-3 and 1e-4.
- **Refusals:**
  - non-positive stiffness or geometry;
  - ν outside (−1, 0.5);
  - unknown `kind` or `shear_model`;
  - non-finite numbers, booleans and text.

## Limits

Linear elastic, small deflections. Prismatic columns and isotropic plates. Conservative, axial or in-plane loads.
The plate has simple supports only.
