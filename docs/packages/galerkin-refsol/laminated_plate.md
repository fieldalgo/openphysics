# refsol.laminated_plate — laminate stiffness and exact laminated-plate fields

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/laminated_plate.md)

[galerkin-refsol overview](overview.md)

Laminate stiffness matrices and exact first-order shear deformation (FSDT) fields for grading
laminated-plate solvers. No engine imports.

## Functions

| function | result |
|---|---|
| `layer(thickness, youngs_modulus=(E1, E2), poisson_ratio, shear_modulus=(G12, G13, G23), linear_expansion_coefficient=(α1, α2), rotation=θ)` | one orthotropic layer (a record); θ in rad from x to the fibre axis |
| `isotropic_layer(thickness, youngs_modulus, poisson_ratio, linear_expansion_coefficient)` | one isotropic layer |
| `laminate(layers, shear_correction_factor)` | `Laminate`: `extensional_stiffness` A, `coupling_stiffness` B, `bending_stiffness` D, `transverse_shear_stiffness` A_s |
| `cross_ply_navier(points, layers, length=(a, b), shear_correction_factor, gauge_pressure, temperature_change, temperature_gradient, distribution, terms, kirchhoff)` | `LaminateFields` of a simply supported (SS-1) cross-ply rectangle: deflection, rotation, in-plane displacement, curvature, reference-surface strain, membrane forces, moments, shear forces |
| `free_plate_thermal(layers, temperature_change, temperature_gradient)` | (strain, curvature) of a free laminate under a uniform temperature change |

Layers are listed from the bottom (z = −h/2); the reference surface is the middle. The
conventions are those of `galerkin.laminated_plate`: u_a(z) = u_a − z β_a,
N = A ε⁰ − B κ − N_T, M = B ε⁰ − D κ − M_T (M = ∫ z σ dz), Q = A_s (∇w − β),
B = ½ Σ Q̄ (z²ₖ₊₁ − z²ₖ) (J. N. Reddy, *Mechanics of Laminated Composite Plates and Shells*,
2nd ed., CRC 2004, eq. 3.3.17). `gauge_pressure` acts on the top face (q = −p along +z).

## Derivations

- **Stiffness.** Q̄ = Tᵀ Q T with T the engineering-strain transformation to the fibre axes;
  Q̄ₛ = Rᵀ diag(G13, G23) R; α in plate axes = T⁻¹ (α1, α2, 0). The layer integrals of 1, z,
  z² (and for the thermal resultants of ΔT0 + g z) are exact.
- **Cross-ply Navier (SS-1).** Every layer at 0° or 90°, so A16 = A26 = B16 = B26 = D16 = D26 = 0
  and A_s is diagonal. On x = 0, a: w = 0, β_y = 0, u_y = 0, N_xx = M_xx = 0 (and the same on
  y = 0, b). The modes u_x = U cos αx sin γy, u_y = V sin αx cos γy, w = W sin αx sin γy,
  β_x = X cos αx sin γy, β_y = Y sin αx cos γy (α = mπ/a, γ = nπ/b) satisfy these supports
  and decouple; each amplitude vector solves the 5 × 5 system from the energy of one mode.
  Loads and temperatures are one sine mode (`distribution="sinusoidal"`) or uniform (odd
  modes up to `terms`, coefficient 16/(π² m n)). `kirchhoff=True` sets β = ∇w (classical
  lamination theory).
- **Free plate.** Uniform ΔT on a free laminate gives constant ε⁰ and κ with N = M = 0:
  [A, −B; B, −D] [ε⁰; κ] = [N_T; M_T].

## Checks

`tests/refsol/test_laminated_plate_reference.py`:

- **Printed values.** A, B and D of a [0/90] graphite/epoxy laminate against the values printed
  in D. Roylance, *Laminated Composite Plates*, MIT 3.11 course notes (2000), Example 2, each
  within half a unit of the last printed digit.
- **Symmetric stacks** have B = 0.
- **Single isotropic layer** under uniform load: equals `refsol.mindlin_plate` within 1e-8, with
  series truncation at 399 terms.
- **Plate equations.** Central differences of the cross-ply fields satisfy div N = 0, div M = Q and
  div Q = −q, for pressure, a temperature gradient and a mean temperature.
- **Symmetric cross-ply under a mean temperature** does not bend.
- **Free bimetal curvature.** With equal Poisson ratios it is Timoshenko's (`refsol.bimetal`), with
  the opposite sign convention: the moduli enter both layers as E/(1 − ν) and the curvature
  depends on their ratio only.
