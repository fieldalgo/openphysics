# refsol.beams — closed-form Timoshenko beams

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/beams.md)

[galerkin-refsol overview](overview.md)

References for grading beam elements: the end-loaded cantilever, the uniformly loaded simple span, and Timoshenko
natural frequencies. They are derived independently of `galerkin.frame3d`, which is graded against them.

## Functions

The section enters through EI = `youngs_modulus` × `second_moment_of_area` and
kGA = `shear_correction_factor` × `shear_modulus` × `cross_section_area`.

- `cantilever_tip(*, ..., length, force)` → (tip deflection m, tip rotation rad) of a cantilever clamped at x = 0
  with an end force: v(L) = P L³/(3 EI) + P L/kGA and θ(L) = P L²/(2 EI).
- `simply_supported_midspan(*, ..., length, line_force_density)` → midspan deflection under a uniform line force:
  5 q L⁴/(384 EI) + q L²/(8 kGA).
- `frequencies(*, ..., mass_density, length, kind, mode_count, method="closed")` → the lowest `mode_count` bending
  frequencies (Hz), with rotary inertia ρI.
  - `kind="pinned-pinned"` with `method="closed"`: the lower root of
    (ρA w − kGA k²)(ρI w − EI k² − kGA) − (kGA k)² = 0 for k = nπ/L, w = ω².
  - Both kinds with `method="determinant"`:
    1. For a trial ω, the general solution is built from the two roots s² of the characteristic polynomial
       (cosh and sinh for s² > 0, cos and sin for s² < 0).
    2. The four boundary conditions give a real 4 × 4 determinant. For `kind="clamped-free"` they are
       v = θ = 0 at x = 0 and EI θ' = kGA (v' − θ) = 0 at x = L (Huang, J. Appl. Mech. 28 (1961) 579).
    3. Its roots are bracketed on a fine grid and refined with brentq.

  The determinant route follows the first spectrum only. A mode above the cutoff √(kGA/(ρI)) is refused.

## Checks

`tests/refsol/test_beams.py` checks the following:
- the two cantilever and span formulas;
- the determinant route against the pinned–pinned closed form at L/h = 3, 5 and 20, rel ≤ 1e-12;
- both kinds against Euler–Bernoulli (βL = nπ, and 1.8751, 4.6941, 7.8548) at L/h = 5000, rel ≤ 1e-6;
- the cutoff refusal and the argument refusals.
