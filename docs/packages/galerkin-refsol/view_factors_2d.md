# refsol.view_factors_2d — closed-form 2D view factors

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/view_factors_2d.md)

[galerkin-refsol overview](overview.md)

References for grading diffuse view factors between infinitely long (2D) surfaces, including the occlusion by a
convex cylinder. Derived independently of the enclosure-radiation engine.

**Definition.** `view_factor[i, j]` is the fraction of the diffuse radiation leaving surface i that reaches
surface j first: dimensionless, in [0, 1]. `perimeter[i]` is the length of surface i per metre of depth.
Reciprocity `perimeter[i] view_factor[i, j] = perimeter[j] view_factor[j, i]` holds, and the rows of a closed
enclosure sum to 1.

## Functions

All arguments are keyword-only, with lengths in m and angles in rad.

| function | case | result |
|---|---|---|
| `concentric_cylinders` | `radius = (r1, r2)`: the outside of a cylinder and the inside of a concentric one | `ViewFactors` inner, outer |
| `concentric_arc` | `radius = (r1, r2)`, `arc_angle` β in (0, 2π]: an arc of the outer circle around the cylinder; the rest of the circle is the opening | `ViewFactors` cylinder, arc, opening |
| `eccentric_cylinder_arc` | `radius = (rc, R)`, centre distance `offset` e, `arc_angle = (α1, α2)` measured at the circle's centre from the direction of the cylinder | `PairViewFactor` cylinder → arc, arc → cylinder |
| `parallel_cylinders` | `radius = (r1, r2)`, surface `gap` s ≥ 0 | `PairViewFactor` 1 → 2, 2 → 1 |
| `cylinder_strip` | cylinder `radius`, plane at `separation` from its axis, strip `offset = (x_lo, x_hi)`; `offset=None` is the infinite plane | `PairViewFactor` cylinder → strip, strip → cylinder |
| `parallel_strips` | `length = (w1, w2)`, `separation` h, strip 2 centred at `offset` | `ViewFactors` strip_1, strip_2, opening_left, opening_right |
| `wedge` | `length = (a, b)` with a common edge, `included_angle` α in (0, π) | `ViewFactors` plate_1, plate_2, opening |
| `strips_with_cylinder` | two opposed strips of width `length` at y = ±`separation`/2, a cylinder of `radius` at `position` between their planes | `PairViewFactor` bottom → top, top → bottom |
| `strips_with_cylinder_enclosure` | the same with the cylinder inside the rectangle | `ViewFactors` bottom, top, cylinder, opening_left, opening_right |

The physmat registry takes finite numbers only, so the infinite plane is a separate call (`offset=None`), not an
infinite offset.

## Derivations

- **Line measure.** In 2D, diffuse emission is the invariant measure of lines, so `L1 F12 = mu/2`, where mu is
  the measure of the lines that meet both surfaces unobstructed. For flat or convex surfaces
  `mu = (crossed strings) - (uncrossed strings)` (Hottel). For two disjoint circles the strings are the crossed
  belt and the convex hull.
- **A convex obstacle.** A line that misses a disc passes it on its left or on its right. For each side the
  strings are the shortest paths that keep the disc on that side: a straight segment, tangent–arc–tangent, or a
  full loop between the two coincident ends of adjacent sides when their common vertex lies on the disc's side.
  The two sides add.
- **Surface to cylinder.** A surface element with normal n sees a whole disc of radius a centred at c with
  `dF = a n·(c − x)/|c − x|^2`. This integrates in closed form along a strip, to `atan` differences, and around an
  eccentric circle, to `alpha + atan2(E sin alpha, 1 − E cos alpha)` with E = e/R. The latter is the continuous
  branch of the catalogue's `tan^-1` in C-67.
- **Concave arc.** The arc's self factor is `1 − (taut lid)/(arc length)` for arcs up to a half circle. The lid is
  the chord, or tangent–arc–tangent around the cylinder once the chord meets it (β > 2 acos(r1/r2)). Beyond a
  half circle the remaining arc (the opening) takes this formula, and reciprocity with the row sums gives the rest.

## Sources

The Howell catalogue web edition (<https://www.thermalradiation.net/sectionc/C-1.html> and its neighbours, read
2026-12-07). Only its formulas are used, as independent checks: C-1, C-2, C-4, C-5 (the formula image C-5a, read
as `A = a/b` from source plate A1 of length b to plate A2 of length a; the double integral fixed this direction
before the comparison), C-62, C-63, C-64, C-65, C-67, C-68 and C-69. In C-69, s is the gap between the
surfaces.

## Self-checks

`tests/refsol/test_view_factors_2d.py`. The bounds were fixed before the results.

- **Catalogue:** the transcribed formulas agree within 1e-13 (relative).
- **Reciprocity and row sums:** both hold within 1e-12, for the concentric arc over β up to 2π (both branches of
  the lid and the branch boundary β = 2 acos(r1/r2) ± 1e-3) and for every enclosure.
- **Double integral:** an independent quadrature, `tests/_support/view_factor_quadrature.py`, integrates
  `cos theta1 cos theta2/(2 rho)` with exact visibility. It splits at the shadow boundaries and at the common
  tangents. It agrees within 1e-9 (relative), and its orders n and 2n agree within 1e-12. Measured: the closed forms and
  the integral differ by at most 2.4e-15 and the orders by at most 4.1e-15 (absolute), on:
  - the concentric arc;
  - the eccentric cylinder;
  - parallel cylinders;
  - a cylinder and a strip;
  - offset strips and a wedge;
  - five occlusion cases;
  - the adjacent sides of an enclosure with a cylinder.
- **Limits:**
  - **Touching cylinders:** (π/2 − 1)/π; at s = 1e-8 r the difference is 1.6e-9.
  - **Distant cylinders:** `F pi d/r2 → 1`, with the error O(1/d^2).
  - **Strips:** F → 1 as h → 0, and the overlap fraction for offset strips; as h → ∞, `F 2h/w2 → 1`.
  - **Wedge:** F12 → min(a, b)/a as α → 0, and → 0 as α → π.
  - **Wide strip:** F → 1/2.
  - **Disc between strips:** 2a > w blocks every line. As h → ∞, `F/F_free → (1 − 2a/w)^2`, the uniform
    limiting line measure.
- **Small disc (measured, unmet registered check):** the registered check "the difference from the free strips at
  most halves when a halves" is not met. The measured ratios are 0.5105 and 0.5052, because the blocked measure is
  concave in a. The added check confirms the first-order term `a 2 atan(w/h)/w`: its relative correction halves
  with a (0.040, 0.020, 0.010).
- **Refusals:** non-positive or crossing geometry, angles out of range, an infinite offset, NaN, booleans and
  text.

## Limits

Grey diffuse surfaces, infinitely long (2D). At most one convex cylinder obstacle. Strips and openings are flat.
