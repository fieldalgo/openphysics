# Natural frequencies of a 3D solid under static load

**English** | [한국어](../../locales/ko/pages/packages/galerkin/prestressed_modes3d.md)

New here? Start with the guided example: [First vibration under load: a strip that changes pitch](prestressed_modes3d_tutorial.md).

`galerkin.prestressed_modes3d.solve_prestressed_modes_3d` returns the lowest natural
frequencies and mode shapes of a supported solid that carries the stress of static loads.
Tension raises the bending frequencies of a bar, compression lowers them, and the lowest
one reaches zero at the buckling load.

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

mesh = QuadraticMesh3D.from_mesh(box_mesh(0.2, 0.01, 0.01, 40, 2, 2))
clamp = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0)
for pull in (0.0, 100e6):
    modes = solve_prestressed_modes_3d(mesh, prescribed_displacement=clamp, mode_count=4,
                                       traction={"x1": (pull, 0.0, 0.0)}, **steel)
    print(pull, modes.frequency)
```

The mesh is a `Mesh3D` or a straight-sided `QuadraticMesh3D` in metres. Linear tetrahedra
lock in bending: use the quadratic mesh for slender members. `youngs_modulus` (Pa),
`poisson_ratio` and `mass_density` (kg/m³) are scalars or region mappings. The loads are
those of the static solvers: `traction` (Pa, by face tag), `body_force_density` (N/m³), and
a nodal `temperature` (K) with `stress_free_temperature` (K) and
`linear_expansion_coefficient` (1/K). Without a load the result is that of the unstressed
solid ([structural modes](structural_modes3d.md)).

`prescribed_displacement` gives the supports of the vibration, all zero.
`prestress_displacement` gives those of the static solve (default: the same); use it when
the vibration supports would hold back the static stress, as for a bar pulled between
two pinned ends.

`frequency` is in Hz, ascending. `mass_normalized_displacement` has shape
`(mode, node, 3)`, units kg⁻¹ᐟ², and unit generalized mass. The sign of a mode and the basis of
a repeated frequency are arbitrary. `relative_residual` compares the unbalanced force of
each pair with the nodal forces |K||φ| + |K_σ||φ| from which it cancels.

`relative_rounding_estimate` tells how far rounding can move each frequency
([slender bodies](structural_modes3d.md#slender-bodies)): a warning above 1 %, a refusal above 10 %.
It does not contain the error of the mesh; a `LockingWarning` tells when linear tetrahedra are much too stiff. It also grows towards the buckling load, where the frequency vanishes, and the refused gap below that load grows with slenderness. A pinned bar with a load of
(1 − 1e-6) times the buckling load has an estimate of 0.02 % and an error in ω² of 0.001 %. At
(1 − 1e-10) times that load the solve is refused; **earlier versions returned a value of ω² that was
40 % wrong there**. The estimate does not include the error of the static stress.

`unstable_static_modes` tells whether the loads have already buckled the solid on
`prestress_displacement` alone, before the vibration's supports hold it: the number of
negative eigenvalues of K + K_σ on the components that the static solve leaves free. Above 0
the linear static stress is not a state that the solid can keep, and the frequencies belong
to no real one. The call does not refuse it. The count takes one more factorization (4.1 s of
28.7 s for a slender bar with 69,333 components), and none when the static supports hold all
that the vibration's do.

`static_displacement` (nodes, 3) in m and `static_stress` (tetrahedra, 3, 3) in Pa are the static
solution that gives σ₀; on ten-node tetrahedra the stress is the volume mean of each element, while
K_σ uses its values inside. Both are zero without a load.

## Method

The problem is (K + K_σ(σ₀)) φ = ω² M φ, with the static stress σ₀ and
K_σ = ∫ ∇Nᵀ σ₀ ∇N dV of [linear buckling](buckling3d.md) and the consistent mass M. The
matrices are scaled by the diagonal of K, so the size of the part does not matter. The
modes come from ARPACK around ω = 0 (dense below 97 free components). A factorization
just below the highest returned frequency counts how many modes lie under it; if a copy of a
repeated frequency is missing, the search runs again without the modes already found.

A factorization of K + K_σ also counts its negative eigenvalues. If there is one, the
loads are at or above the buckling load and the call is refused.

## Validation

Steel, E = 200 GPa, ν = 0.3, ρ = 7850 kg/m³, square bar b = 10 mm pinned at both ends. The
reference is a pinned Timoshenko beam under an axial force, solved in closed form; its
load at zero frequency is Engesser's buckling load P_cr. Criteria were fixed before the first
run. Tests: `tests/galerkin/test_prestressed_modes3d.py` and
`tests/galerkin/test_crosscheck_skfem_prestressed_modes3d.py`.

| Case | Reference | Measured | Criterion |
|---|---|---|---|
| L/b = 20, P/P_cr = +2, 0, −0.5, −0.9, four lowest modes, P2 with 4 cells across | beam ω², relative to the unloaded ω² | ≤ 0.070 % | ≤ 1 % |
| The same with 1, 2, 4 cells across | observed order and Richardson tail of ω² | order ≥ 3.4, tail ≤ 1.3e-4 | ≥ 3, ≤ 1e-3 |
| L/b = 50 at 1 % tensile strain, six lowest modes, 2 cells across | beam frequencies (1.6 % to 14 % above the string (n/2L)√(P/ρA)) | ≤ 0.006 % | ≤ 0.5 % |
| Two-material clamped block under an oblique end load, P1 and P2, six modes | scikit-fem's own static solution, K, K_σ and M | within the criterion | 1e-8, MAC ≥ 1 − 1e-8 |
| Compression at (1 − 1e-6) of the load of `solve_linear_buckling_3d` | ω²/ω²(0) → 0; refused at (1 + 1e-6) | 1.00e-6 | ≤ 2e-6 |
| Bar held axially and warmed to 0.5 P_cr | the same axial force | 2.4e-11 | ≤ 1e-6 |
| No load, P1 | `solve_structural_modes_3d` | 9e-13 | ≤ 1e-9 |
| Length 1e-9 to 1e3 m, force unit 1e-9 to 1e3, P1 and P2 | the same bar at 1 m | 3.6e-12 | ≤ 1e-8 |
| Two and five separate equal bars | every copy of each frequency | 2.1e-13 | 1e-8 |
| Bar pressed as a cantilever at 0.99, 1.01 and 9.5 times its buckling load, then held at both ends, P1 and P2 (added after a review, fixed before it was written) | negative eigenvalues of a dense solve | the same counts, 0 at 0.99 and at least 1 above | equal |
| σ₀ × 1.05, K_σ with its sign flipped, M × 1.05 | the first criterion | all three exceed it | must fail |

The buckling, warm-bar, no-load and unit rows check consistency, not accuracy.

One support was changed after the first results: the bar was first held axially at a corner of
its end. The whole bar then bounces axially on that point, and one mode of each bending pair
couples to the bounce (ω² 2.5 % low without a load). It is now held at the centre of its middle
section. The criteria did not change.

## Limits

- Without a load, a part that meets the rest only along a line or at a point must be held by its supports. With a load
  the stress may hold it, as the weight of a pendulum does.
- Undamped, small vibrations about the undeformed geometry with σ₀ from linear statics:
  large static displacements, follower loads and contact are not modelled.
- A point support is a soft spring in a 3D solid and adds modes of its own, as above.
- Tetrahedra only.

[Harmonic response under static load](prestressed_harmonic3d.md) · [Linear buckling](buckling3d.md) · [Structural modes](structural_modes3d.md) · [As a simcase document](../simcase/mechanics_prestressed_modes3d.md)
