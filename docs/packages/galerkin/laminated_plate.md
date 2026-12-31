# Laminated plates and thermal bending

**English** | [한국어](../../locales/ko/pages/packages/galerkin/laminated_plate.md)

`galerkin.laminated_plate.solve_laminated_plate` bends and stretches a flat laminate
meshed by its mid-surface: a stack of isotropic or orthotropic plies at any fibre
angle, under pressure, point forces and a temperature change. Unsymmetric stacks
couple stretching and bending, so the in-plane displacement is solved together with
the deflection and rotations. It extends [Reissner–Mindlin plates](mindlin_plate.md)
(same element, same supports, no shear locking).

```python
import numpy as np
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, laminate_stiffness, solve_laminated_plate
from galerkin.mesh import rectangle_mesh

cfrp = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
            linear_expansion_coefficient=(-0.5e-6, 30e-6))
layers = [OrthotropicPly(thickness=0.125e-3, rotation=np.deg2rad(a), **cfrp) for a in (0, 90)]
stiffness = laminate_stiffness(layers)            # A, B, D, A_s
result = solve_laminated_plate(rectangle_mesh(0.1, 0.1, 40, 40), layers=layers, temperature_change=-100.0,
                               held={840: ("deflection", "rotation_x", "rotation_y",
                                           "displacement_x", "displacement_y"),
                                     860: ("displacement_y",)})
result.curvature                                  # cool-down warping of an unsymmetric laminate
```

## Section

Plies are listed from the bottom (z = −h/2) to the top; the reference surface is the
geometric middle. `IsotropicPly(thickness, youngs_modulus, poisson_ratio,
linear_expansion_coefficient)`; `OrthotropicPly(thickness, youngs_modulus=(E1, E2),
poisson_ratio=ν12, shear_modulus=(G12, G13, G23), linear_expansion_coefficient=(α1, α2),
rotation=θ)`, θ in rad from x to the fibre axis 1. All keyword-only; the plies' constructors
check positivity and ν12² E2/E1 < 1.

`laminate_stiffness(layers, shear_correction_factor=None)` returns `LaminateStiffness`:
`extensional_stiffness` A (N/m), `coupling_stiffness` B (N), `bending_stiffness` D (N m),
each 3 × 3 for [xx, yy, engineering xy], and `transverse_shear_stiffness` A_s (N/m, 2 × 2
for (xz, yz)):

A = Σ Q̄ₖ (zₖ₊₁ − zₖ), B = ½ Σ Q̄ₖ (zₖ₊₁² − zₖ²), D = ⅓ Σ Q̄ₖ (zₖ₊₁³ − zₖ³),
A_s = k Σ Q̄ₛ,ₖ (zₖ₊₁ − zₖ) when a factor k is given,

with Q̄ the rotated plane-stress stiffness, Q̄ₛ the rotated (G13, G23) and k one shear
correction factor for the whole section. Without a factor, which is the default since the version after 0.0.2, A_s comes from the equilibrium of the plies.

### Shear stiffness from the equilibrium of the plies

k = 5/6 is right for one material through the thickness. **Stiff skins on a soft core carry nearly all of Σ Q̄ₛ t and nearly none
of the shear**: 1 mm of aluminium on each side of 30 mm of foam (70 MPa) has 1/50 of the shear stiffness that 5/6 gives, and a panel
1 m square sags by 0.192 mm in place of 0.109 mm. So the stiffness is taken from the plies in every
solver of laminates (static, frequencies, buckling, large deflection, ply discount, crack band; plates and shells), and
`equilibrium_shear_stiffness(layers)` returns it (N/m, 2 × 2).

Without an in-plane force the stress of a moment is known at every height. Equilibrium with ∂M_xx/∂x = Q_x and ∂M_yy/∂y = Q_y, the other
derivatives of M taken as zero, turns it into the shear stress F(z) Q, and A_s⁻¹ = ∫ Fᵀ Q̄ₛ⁻¹ F dz has its energy (Whitney 1973,
Rohwer 1988). One material gives 5/6 of the sum, to the bit.

- **How good it is:** 800 random stacks on simple supports, up to 0.2 of the span thick, against a harmonic solution of 3D elasticity:
  sandwiches with a core down to 1e-5 of the skins, unsymmetric stacks, cross-ply, honeycomb cores, angle-ply. On the 676 whose skins
  hardly bend on their own (D_own π²/(A_s L²) below 0.05, D_own the plies' stiffness about their own middles) the deflection was
  within 3.4 % and the frequency within 3.1 %. In a second sample, of an independent review, the deflection was up to 6.9 % off.
  5/6 left deflections up to 98 % too small there. [Where it answers worse than 5/6](../simcase/mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers): 25 of 1200 further stacks.
- **Buckling:** where the in-plane force stays below 95 % of the shear stiffness, the load of 268 random symmetric stacks was never more than 4 %
  too low. Above that it is, in sandwiches by 29 % in the median. Skins that wrinkle in waves of a few of their thicknesses are not in the
  theory: 13 of 421 buckled more than 10 % below its load. `galerkin.kernels.face_wrinkling` finds that load ([simcase](../simcase/mechanics_laminate.md#skins-that-wrinkle)).
- **Where first-order theory ends:** with a very soft core the skins bend each on its own and carry a part of the shear. The theory is
  then too flexible, by about the part `galerkin.kernels.layer_shear_effect` gives as `beyond`. Above 5 % solve a body
  ([3D elasticity](elasticity3d.md)). Neither does the theory know a core that is squeezed: on thick plates of unsymmetric soft plies
  that made up to 9 % under a sine load.
- **Registered, not met:** for angle-ply the result depends a little on the axes. Turning a stack and its axes together was to
  turn A_s to 1e-12; the entries differ by 5 % (median) and at most 19 %, because which derivatives of M vanish is an assumption
  about the axes. The deflections stayed within 3.1 % of 3D elasticity either way. Stacks of isotropic plies are not affected.

## Model

In-plane displacement u_a(z) = u_a − z β_a; membrane strain ε⁰ = sym ∇u, curvature
κ = sym ∇β, shear γ = ∇w − β. Resultants

N = A ε⁰ − B κ − N_T, M = B ε⁰ − D κ − M_T, Q = A_s γ,

with M = ∫ z σ dz (a single isotropic layer has M = −Dκ, as in the Mindlin plate). A
temperature change ΔT(z) = `temperature_change` + `temperature_gradient` · z gives the
thermal resultants N_T = Σ ∫ Q̄ α ΔT dz and M_T = Σ ∫ Q̄ α ΔT z dz exactly (α rotated,
engineering shear).

## Inputs

| Keyword | Meaning |
|---|---|
| `layers` | the plies, bottom to top |
| `shear_correction_factor` | k; `None`, the default, for the shear stiffness from the [equilibrium of the plies](#shear-stiffness-from-the-equilibrium-of-the-plies) |
| `gauge_pressure`, `force` | as in the Mindlin plate: pressure on the top face (q = −p along +z) and point forces along +z |
| `temperature_change` | K at the reference surface: a scalar or `callable(points) -> (Q,)`. With a temperature every ply needs its `linear_expansion_coefficient`; give 0 for one that does not expand |
| `temperature_gradient` | K/m through the thickness, dT/dz: a scalar or a callable |
| `supports` | w and β, as in the Mindlin plate: `"clamped"`, `"simply_supported"`, `"simply_supported_soft"` |
| `membrane_supports` | `{tag: "fixed" | "normal" | "tangential"}`: hold u, u · n or u · τ on those edges (tangents as for the hard simple support, the recorded circle's where `mesh.boundary_curves` has one) |
| `prescribed` | `{tag: (deflection, rotation[, displacement])}` callables for every node of those edges |
| `held` | `{vertex: names}`: hold those components at zero, names from `HELD_COMPONENTS` (`"deflection"`, `"rotation_x"`, `"rotation_y"`, `"displacement_x"`, `"displacement_y"`), for example to remove the rigid motions of a free plate |

The supports must stop the three bending rigid motions and, when u is solved, the three
in-plane ones (two translations and a rotation), on every connected part; otherwise
`ValueError` names the part. When B = 0 and nothing loads or holds u (no thermal membrane
resultant, no `membrane_supports`, no prescribed or held u), u would be zero and is not
solved: the result then carries u = 0 and ε⁰ = 0.

## Results

`LaminatedPlateResult`: `deflection` (N,) m; `rotation` and `displacement` (N + E, 2):
vertices, then the midpoints of `edges`; per element at the centroid `curvature` and
`strain` [xx, yy, xy] (tensor components), `membrane_force_per_width` [N_xx, N_yy, N_xy]
(N/m), `moment_per_width` [M_xx, M_yy, M_xy] (N m/m), `shear_force_per_width` (N/m) and
`transverse_shear_strain`; `applied_force` and `reaction_force` (N,) vertical, N;
`strain_energy` = ½ uᵀKu (J), the mechanical quadratic form (with a temperature load it
does not include the thermal terms); `rounding_error_estimate`, what rounding still leaves
([plates](mindlin_plate.md#solving-and-rounding)).

## Method

The Mindlin plate's Durán–Liberman type triangle (β P2, w P1, shear through the
lowest-order Nédélec reduction, here with the full A_s matrix in the Whitney mass) plus u
in P2: 27 unknowns per triangle. Membrane, coupling and bending energies
½∫ε⁰·Aε⁰ − ∫ε⁰·Bκ + ½∫κ·Dκ are integrated exactly; the thermal load
∫ε⁰(δu)·N_T − ∫κ(δβ)·M_T exactly for constant temperatures and with a seven-point degree-5
rule for callables. The shared assembly lives in a private module that `galerkin.mindlin_plate`
also uses; its results did not change (byte-identical on three representative solves). The
shared solve later gained compensated-residual refinement ([Reissner–Mindlin plates](mindlin_plate.md#method)),
which changed results by at most 1.4e-12 of a field in the cases checked.

## Validation

The criteria were fixed before results; "registered, not met" marks a criterion measured and
reported, not asserted, that stays as registered; "not applicable" marks a registered case found
degenerate; "post hoc" marks a change made after a first result. Material M1: E2 = 1 MPa,
E1 = 25 E2, G12 = G13 = 0.5 E2, G23 = 0.2 E2, ν12 = 0.25, α = (1, 3)·10⁻⁶ /K, equal plies,
k = 5/6; unit square. Errors are relative L2 (w, u) and H1-seminorm (β) errors on a seven-point
rule; orders from `rectangle_mesh` n = 32 → 64. Exact fields: `refsol.laminated_plate`.
Tests: `tests/galerkin/test_laminated_plate*.py` (convergence rows with
`OPENPHYSICS_LAMINATED_PLATE_FULL=1`), `tests/refsol/test_laminated_plate_reference.py`.

| Case | Reference | Result |
|---|---|---|
| A, B, D, A_s of [0/90], [0/90/90/0], [45/−45], [30/−60/15], a bimetal and one isotropic ply | a second implementation in `refsol.laminated_plate` (same author: not independent) | within 7e-16 of the largest entry; symmetric stacks B ≤ 3e-17 of A h |
| [0/90] graphite/epoxy (E1 = 230 GPa, E2 = 6.6 GPa, ν12 = 0.25, G12 = 4.8 GPa, two 0.5 m plies) | values printed in D. Roylance, *Laminated Composite Plates*, MIT 3.11 notes (2000), Example 2 | every printed entry within half a unit of its last digit (B11 and D12 at 0.97 and 0.94 of it); printed zeros below 6e-17 of A11 |
| One isotropic ply against `galerkin.mindlin_plate`, t = 0.1 and 1e-3 | the same mesh and loads | identical at t = 0.1; **registered, not met at t = 1e-3: 6.8e-11 (bound 1e-12)**, rounding of the thin-plate shear cancellation in a different operation order |
| Coupled patch: constant ε⁰ and κ on [0/90], with and without a temperature change, a disturbed and a meshine mesh | exact | w, β, u within 2e-14, N and M within 9e-15 |
| Unsupported [0/90] stiffness, five meshes, h = 0.1 and 0.01 | six rigid modes | exactly 6 eigenvalues below 1e-9 of the largest, spanning the rigid modes within 7.8e-9 rad |
| Simply supported (SS-1) cross-ply [0/90] and [0/90/90/0], a/h = 10, 100, 1000, sinusoidal and uniform pressure | exact FSDT Navier fields | orders e_w 1.93–1.98, e_β 0.96–0.99, e_u ([0/90]) 1.99–2.00; e_w and e_β vary at most 1.8 and 1.2 times over a/h (no locking); centre at n = 64: [0/90] 7.8e-4 to 9.2e-4; **registered, not met: [0/90/90/0] 2.4e-3, 4.1e-3, 3.9e-3 (bound 2e-3)**, converging at order 2 |
| Same supports, sinusoidal through-thickness gradient and sinusoidal mean temperature, a/h = 10, 100 | exact FSDT Navier fields | gradient: orders e_w 2.00–2.01, e_β 0.96–2.0, centre ≤ 1.1e-4; mean ΔT on [0/90]: e_β 0.97–0.99, e_u 1.96–1.99 (the exact w is zero on the square, so its relative error is not applicable; w_h falls to 3.9e-11 at order 2); a symmetric stack under a mean ΔT does not bend (w/u below 6e-16) |
| Free bimetal (steel-like 0.6 mm on aluminium-like 0.4 mm, ν equal and 0.3/0.33) on a meshine square and disk, ΔT = 100 K | Timoshenko's curvature (`refsol.bimetal`) and the exact free-plate solution | **registered, not met: κ within 2.6e-10 to 1.2e-9 (bound 1e-10), κ_xy 1.4e-10 to 4.8e-10 (bound 1e-12), N, M, Q within 2.1e-8 (bound 1e-9)** on a/h = 1000: rounding. Post hoc row: the same bimetal at a/h = 10 is within 1.7e-13 and κ_xy 7e-14 |
| Independent scikit-fem 12.0.2 model (all-P2 FSDT, full integration), values stored before this solver's: [45/−45] clamped with u = 0 under pressure | nine-point w, two-point u, Richardson-extrapolated | w within 1.1e-3, u within 7.6e-4 of the largest value (bounds 5e-3, 1e-2) |
| Same tool: [0/90] SS-1 under pressure (report) | as above, and the Navier solution | 7.0e-4 (scikit-fem itself 1.5e-8 from Navier) |
| Same tool: a clamped bimetal (60 mm on 40 mm) under ΔT = 100·x K | as above | **registered, not met: 1.8e-2 at n = 64 (bound 5e-3)**; the solver converges to the stored value at order 2 (1.6e-2 at n = 64, 4.1e-3 at n = 128, post hoc) |
| Same tool: a clamped bimetal under a uniform ΔT | — | not applicable: uniform thermal resultants give no load on a fully clamped plate (exact solution zero) |
| Digits of the section (2026-12-23): a stiff film on a soft core, modulus ratio up to 1e12, film down to 1e-6 of the thickness; D − B²/A | the same in 80-bit arithmetic | met: 3.8e-10 (bound 1e-9). It was 5e-5 when the ply integrals came from the heights of the faces, and `rounding_error_estimate` does not see errors of the section |
| Same, whole solves: such films on a plate, a tilted flat shell and a cylinder panel, h/L = 0.1 and 0.01, 8 × 8 cells: 112 frequency, buckling and static answers | the same equations and section in 80-bit arithmetic | within 1e-6: met, 3.4e-7 (5e-5 before). Within twice `rounding_error_estimate` + 1e-9: **registered, not met in 10 of 112**, all at a modulus ratio of 1e12, at most 6.3e-9 off: the estimate does not see what the section still loses |
| Same: A, B, D and thermal resultants of 2,000 random laminates of 1 to 40 plies | same, relative to the sum of the plies' shares | **registered, not met: 1.004e-14 (bound 1e-14)**, one moment of a through-thickness gradient; the others within 8.1e-15 |
| Same: static, frequency and buckling answers of eight real laminates before and after the change, h/L = 0.05 and 0.01 | the earlier answers | **registered, not met: 40 of 96 differ by more than 1e-12**, at most 2e-9 (a steel film on rubber). Post hoc: changes of the section in the last bit move the answers as much; the static answers of all but that laminate agree within 2e-15 |

The shared assembly moved to a private module without changing `galerkin.mindlin_plate`:
SHA-256 of all result arrays of three representative stage-one solves are unchanged.

## Limits

- Rounding grows like (span/thickness)², as in the Mindlin plate: at a/h = 1000 curvatures and
  resultants of a thermally loaded free plate carry errors of about 1e-9 of their size, and
  results of thin plates differ from `galerkin.mindlin_plate` near 1e-10.
- A clamped plate under a temperature that varies in the plane converges at order 2 but with a
  large constant (1.6 % at n = 64 in the case above); refine further for such loads.
- One section for the whole plate (no region-wise layups), one shear correction factor, no
  interlaminar stresses or ply stresses, no membrane edge loads, no geometric nonlinearity.
  [Natural frequencies](plate_shell_modes.md) and [linear buckling](plate_shell_buckling.md) use the same element.
