# Harmonic response of a 3D solid under static load

**English** | [한국어](../../locales/ko/pages/packages/galerkin/prestressed_harmonic3d.md)

`galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d` returns the steady response
of a supported solid to loads that vary as exp(−iωt), while static loads hold it under
stress. The resonances stand where the static loads have moved them: tension raises the
bending resonances of a bar, compression lowers them.

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

mesh = QuadraticMesh3D.from_mesh(box_mesh(0.2, 0.01, 0.01, 40, 2, 2))
clamp = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0)
for pull in (0.0, 100e6):
    response = solve_prestressed_harmonic_3d(
        mesh, prescribed_displacement=clamp, frequency=[0.0, 150.0, 200.0, 250.0],
        static_load={"traction": {"x1": (pull, 0.0, 0.0)}}, body_force_density=(0.0, 1e5, 0.0),
        mass_proportional_damping_coefficient=20.0, **steel)
    print(pull, np.linalg.norm(response.displacement, axis=2).max(axis=1))
```

The mesh, materials and supports are those of
[natural frequencies under static load](prestressed_modes3d.md). `prescribed_displacement`
holds the vibrating solid, `prestress_displacement` the static solve (default: the same).

**Two sets of loads.** `static_load` is a mapping of the loads that stay constant and give the
stress: `traction`, `body_force_density`, `temperature`, `stress_free_temperature` and
`linear_expansion_coefficient`. The arguments `traction` (Pa, by face tag) and
`body_force_density` (N/m³) are the amplitudes of the harmonic loads, real or complex.

**Damping.** `mass_proportional_damping_coefficient` α (1/s) and
`stiffness_proportional_damping_coefficient` β (s) are optional. β multiplies the elastic
stiffness only. A loss inside the material comes from its strain; the restoring force of a
static stress has none.

The result holds, in the order of the given frequencies, the complex `displacement`
(frequencies, nodes, 3) in m, `stress` (frequencies, tetrahedra, 3, 3) in Pa,
`reaction_force` (frequencies, nodes, 3) in N, which includes inertia and damping, and
`relative_residual`; above 1e-6 the call fails. **They belong to the vibration alone.** The static
solution is `static_displacement` and `static_stress`; add it yourself for the total at an
instant, u(t) = u_static + Re[u exp(−iωt)]. On ten-node tetrahedra a stress is the volume mean of
an element. `unstable_static_modes` is that of the
[modes](prestressed_modes3d.md): above 0 the loads have buckled the solid on the static
supports alone, and the response belongs to no real state.

Refused: static loads at or above the buckling load on `prescribed_displacement`, and an
undamped frequency at which the system is numerically singular.

## Method

[K + K_σ(σ₀) − ω²M − iω(αM + βK)] u = f on the free components, with σ₀ and K_σ of
[linear buckling](buckling3d.md) and the consistent mass M. One fill-reducing order serves every
frequency. Each frequency is one complex sparse factorization, scaled by the sizes of the
stiffness and the inertia, and one step of iterative refinement. A factorization of K + K_σ first
counts its negative eigenvalues.

## Validation

Steel, E = 200 GPa, ν = 0.3, ρ = 7850 kg/m³, square bar b = 10 mm, L/b = 20, pinned at both ends and
shaken by an even lateral load. The reference is a pinned Timoshenko beam under an axial force,
solved as a sine series; a material loss makes its E and G complex and leaves the axial force real.
P_cr is its buckling load. Criteria were fixed before the first run. Tests:
`tests/galerkin/test_prestressed_harmonic3d.py`, and
`tests/simcase/test_crosscheck_skfem_prestressed_harmonic3d_documents.py` for scikit-fem.

| Case | Reference | Measured | Criterion |
|---|---|---|---|
| P/P_cr = +2, 0, −0.5, −0.9 with mass or with stiffness damping, at 0, 0.5, 0.9, 1.1 and 2 times the first loaded frequency, P2 with 2 cells across | complex deflection of the beam at the middle | ≤ 0.98 % in amplitude, ≤ 0.50° in phase | ≤ 2 %, ≤ 2° |
| The same with 1, 2, 4 cells across | the beam | falls, finest ≤ 0.55 % | finest ≤ 2 % |
| No static load, P1, complex loads and both dampings | `solve_structural_harmonic_3d` | 1.2e-12 | ≤ 1e-10 |
| Two materials, uneven temperature, every load, both dampings, P1 and P2, 0, 2 and 9 kHz | scikit-fem's own static solution, K, K_σ, M and solve: displacement and reactions | 1.1e-12 | ≤ 1e-8 |
| Work of the load over a cycle, P1 and P2 | the energy that damping takes | within the criterion | ≤ 1e-9 |
| Reactions and loads together, P1 and P2 | the mass times its acceleration, with mass damping | within the criterion | ≤ 1e-9 |
| Damping ratio 0.5 %, a sweep of ±3 % in steps of 0.1 % | one peak, at the first frequency of `solve_prestressed_modes_3d` | on it | within 0.1 % |

The rows without a beam or scikit-fem check consistency, not accuracy.

The first comparison with the beam used one cell across, coarser than intended. At 0.9 of the
buckling load it was 5.8 % off near the resonance, where 0.6 % in the squared frequency becomes ten
times that in the amplitude. The table is for two cells; the criteria did not change.

## Limits

- Small vibrations about the undeformed geometry, with σ₀ from linear statics: large static
  displacements, follower loads and contact are not modelled.
- Close to a resonance with little damping the amplitude is as uncertain as the damping, and the
  error of the mesh in ω² grows as the inverse of the distance to the resonance.
- Tetrahedra only. Linear tetrahedra lock in bending: use the quadratic mesh for slender members.
- Harmonic tractions are constant per face tag; a temperature that varies in time is not taken.

[Modes under static load](prestressed_modes3d.md) · [Harmonic response](structural_harmonic3d.md) · [As a simcase document](../simcase/mechanics_prestressed_harmonic3d.md)
