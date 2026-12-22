# refsol.poroelasticity — closed-form Biot consolidation

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/poroelasticity.md)

[galerkin-refsol overview](overview.md)

References for grading quasi-static Biot consolidation solvers: Terzaghi's laterally confined column and
Mandel's plane-strain specimen between rigid frictionless plates. They are written from the published series and
do not import any engine.

**Signs and symbols.** Tension is positive. The pore pressure p is positive when the fluid is in compression.
- Total stress `sigma = C eps(u) − alpha p I`, with C drained and isotropic (`youngs_modulus` E, `poisson_ratio` ν).
- Fluid content `zeta = alpha div u + S p`, with S the `storage_coefficient` (1/M).
- Darcy flux `q = −(kappa/mu) grad p`, with `permeability` κ and `dynamic_viscosity` μ.
- Mass balance `d zeta/dt + div q = 0`.
- Moduli: `G = E/(2(1 + ν))`, `lambda = E ν/((1 + ν)(1 − 2ν))`, the drained bulk modulus `K = lambda + 2G/3` and
  the constrained modulus `K_v = lambda + 2G`.

The load is a step at t = 0, and `time = 0` returns the undrained response.

## Functions

The first argument is `points` (N, 2); every other argument is keyword-only and SI.

| function | case | result |
|---|---|---|
| `terzaghi_consolidation` | column 0 ≤ y ≤ H (`length`), base fixed and impermeable, lateral rollers, top drained under `traction` (0, −σ0) | `TerzaghiConsolidation`: `pore_pressure`, `displacement`, `settlement` of the top, `initial_pore_pressure` p0, `consolidation_coefficient` c_v, `terms` |
| `mandel` | quarter [0, a] × [0, b] (`length` = (a, b)), plate force `force_per_depth` (0, −F) on the quarter (2F on the whole plate), x = a drained and traction-free | `MandelConsolidation`: `pore_pressure`, `displacement`, `initial_pore_pressure`, `consolidation_coefficient` c, `skempton_coefficient` B, `undrained_poisson_ratio` ν_u, `roots` |

## Solutions

- **Terzaghi.** With `D = S K_v + alpha²`, `xi = H − y` and `m_k = (2k + 1) π/2`:
  - undrained pressure `p0 = alpha σ0/D` and consolidation coefficient `c_v = (κ/μ) K_v/D`;
  - `p = Σ_k (2 p0/m_k) sin(m_k xi/H) exp(−m_k² c_v t/H²)`;
  - `u_y = (−σ0 y + alpha Σ_k (2 p0 H/m_k²) cos(m_k xi/H) exp(…))/K_v`, `u_x = 0`;
  - the settlement runs from `σ0 H S/D` (undrained) to `σ0 H/K_v` (drained).

  S = 0 (incompressible fluid and grains) is allowed.
- **Mandel** (Abousleiman, Cheng, Cui, Detournay and Roegiers, *Géotechnique* 46, 1996; Cheng and Detournay,
  *Int. J. Numer. Anal. Methods Geomech.* 12, 1988).
  - Constants: Skempton's `B = alpha/(S K + alpha²)` and ν_u from `K_u = K + alpha²/S`;
    `c = 2 (κ/μ) B² G (1 − ν)(1 + ν_u)²/(9 (1 − ν_u)(ν_u − ν))`.
  - The roots α_n solve `tan α_n = (1 − ν)/(ν_u − ν) α_n`, one in each (nπ, nπ + π/2). Write
    `e_n = exp(−α_n² c t/a²)` and `d_n = α_n − sin α_n cos α_n`.
  - `p = (2 F B (1 + ν_u)/(3a)) Σ_n (sin α_n/d_n)(cos(α_n x/a) − cos α_n) e_n`.
  - `u_x = [F ν/(2Ga) − F ν_u/(Ga) Σ_n (sin α_n cos α_n/d_n) e_n] x + (F/G) Σ_n (cos α_n/d_n) sin(α_n x/a) e_n`.
  - `u_y = [−F (1 − ν)/(2Ga) + F (1 − ν_u)/(Ga) Σ_n (sin α_n cos α_n/d_n) e_n] y`.
  - At t = 0, the undrained state: `p = F B (1 + ν_u)/(3a)`, `u_x = F ν_u x/(2Ga)` and
    `u_y = −F (1 − ν_u) y/(2Ga)`.

**Series.** Terms are summed until the next is below 1e-16 of the first at that time, at most 200,000. A
dimensionless time `c t/H²` (or `c t/a²`) below 1e-9 that is not 0 is refused.

## Self-checks

`tests/refsol/test_poroelasticity_reference.py`. Each check compares the series with something they do not share:
- **Terzaghi limits.** p0, the undrained and drained settlements, and c_v are checked against their closed forms to
  1e-14. At 50 T_c the settlement is drained to 1e-12 and p is below 1e-12 p0. S = 0 gives `p0 = σ0`.
- **Terzaghi asymptotes.**
  - At T = 1e-6 and 1e-4, near the drained face, the pressure equals the half-space solution
    `p0 erf(xi/(2 sqrt(c_v t)))` to 1e-9 p0, and the settlement equals `s_u + (s_∞ − s_u) 2 sqrt(T/π)` to 1e-9.
  - At T = 2 the pressure is one mode to 1e-12.
- **Terzaghi strain.** `du_y/dy = (−σ0 + alpha p)/K_v` (equilibrium of the column), by differences, to 1e-5 of
  `σ0/K_v`.
- **Mandel roots.**
  - Each root solves its equation to 1e-11 (20,000 roots).
  - The undrained identity `Σ sin α_n cos α_n/d_n = (ν_u − ν)/(2(1 − ν_u))` holds to 1e-4 with 6400 roots, and its
    error falls as 1/N (registration gate R1 of the 2D poroelasticity work).
  - The two forms of c agree to 1e-12.
- **Mandel states.**
  - Early times: the interior pressure rises uniformly above p0 as sqrt(t) (the start of the Mandel–Cryer effect).
  - Drained limit at T = 40: p is below 1e-12 p0, and the displacements match the drained plane-strain values to
    1e-12.
- **Mandel equilibrium.** From u and p at T = 0.01, 0.05, 0.2 and 1:
  - `∫_0^a sigma_yy dx = −F` to 1e-6;
  - `sigma_xx = 0` on the drained face to 1e-5 of F/a.
- **Mandel–Cryer peak.** The centre pressure peaks at 1.10595 p0 at T = 0.0725 (ν = 0.2, M = 1e9 Pa,
  E = 1e7 Pa).
- **Refusals:**
  - text for a quantity;
  - a tensile or tangential load;
  - points outside the domain;
  - a dimensionless time below 1e-9 that is not 0;
  - `biot_coefficient` outside [0, 1], or both alpha and S zero.
