# refsol.mindlin_plate — exact plate bending fields

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/mindlin_plate.md)

[galerkin-refsol overview](overview.md)

Exact Reissner–Mindlin fields of isotropic plates under a uniform load, and Kirchhoff
Navier series, for grading plate solvers. No engine imports.

## Conventions

w is the deflection along +z and β the section rotation with in-plane displacement
u_a = −z β_a (β → ∇w for thin plates). `gauge_pressure` p acts on the top face, so the
load per area along +z is q = −p. D = E t³/(12(1 − ν²)), shear stiffness k G t with
k = `shear_correction_factor`. Each field function returns `PlateFields`:
`deflection` (n,) m, `rotation` (n, 2), `curvature` [κ_xx, κ_yy, κ_xy] = sym ∇β (1/m),
`moment_per_width` [M_xx, M_yy, M_xy] = −D[(1 − ν)κ + ν tr(κ) I] (N m/m) and
`shear_force_per_width` [Q_x, Q_y] = k G t (∇w − β) (N/m).

## Functions

| function | case |
|---|---|
| `simply_supported_rectangle` | hard simply supported rectangle [0, a] × [0, b] (`length` = (a, b)), uniform p |
| `circular_plate` | circular plate of `radius` R at the origin, uniform p, `kind` "clamped" or "simply_supported" |
| `navier_uniform` | Kirchhoff deflection of the simply supported rectangle, uniform p (double series, `terms`) |
| `navier_point_force` | Kirchhoff deflection under a point `force` (N, +z) at `position` (double series, `terms`) |

## Derivations

- **Hard simply supported polygons.** With the Kirchhoff solution w_K and the Marcus
  moment M_K = −D Δw_K (ΔM_K = −q, M_K = 0 on the edges), the Mindlin solution is
  w = w_K + M_K/(kGt), β = ∇w_K, the same moments and Q = ∇M_K. Substitution proves it:
  the bending equation D∇Δw_K + kGt(∇w − β) = −∇M_K + ∇M_K = 0, the shear equation
  kGt(Δw − div β) = ΔM_K = −q, and on each edge w_K = M_K = 0, β · τ = ∂w_K/∂τ = 0,
  M_nn = 0 (C. M. Wang, J. N. Reddy and K. H. Lee, *Shear Deformable Beams and Plates*,
  Elsevier 2000, chapter 7).
- **Rectangle.** M_K = qφ and w_K = (q/D)ψ with Δφ = −1, Δψ = −φ, both zero on the
  boundary, summed as Lévy single series in sin(αx), α = mπ/a (m odd), with the
  y-independent parts summed in closed form (x(a − x)/2 and (x⁴ − 2ax³ + a³x)/24). Each
  point uses the expansion along the side farther from it, so every remaining term
  decays at least like exp(−αd), d the distance to the nearer pair of edges; terms are
  added until that factor is below 1e-18 (at most `MAX_TERMS` = 20001).
- **Circle.** Clamped w_K = q(R² − r²)²/(64D); simply supported
  w_K = q(R² − r²)((5 + ν)/(1 + ν)R² − r²)/(64D); in both w = w_K + q(R² − r²)/(4kGt),
  β = ∇w_K. The axisymmetric field has β · τ = 0 and M_rθ = 0, so hard and soft simple
  support share it.
- **Navier.** w = (4P/(abDπ⁴)) Σ sin(mπx₀/a) sin(nπy₀/b) sin(mπx/a) sin(nπy/b)/(m²/a² + n²/b²)²;
  uniform load (16q/(π⁶D)) Σ_odd sin sin/(mn(m²/a² + n²/b²)²) (S. Timoshenko and
  S. Woinowsky-Krieger, *Theory of Plates and Shells*, 2nd ed., McGraw-Hill 1959, chapter 5).

## Checks

`tests/refsol/test_mindlin_plate_reference.py`: the Lévy series equal the Navier double
series within 1e-8 (the square's centre 0.00406235 q a⁴/D within 1e-11); central
differences of the returned fields satisfy div M = Q, div Q = −q, Q = kGt(∇w − β) and
κ = sym ∇β; the supports hold on the edges (w, β · τ, M_nn to 1e-15); the circular closed
forms likewise, with the centre values; the point-force centre 0.01160 P a²/D.
