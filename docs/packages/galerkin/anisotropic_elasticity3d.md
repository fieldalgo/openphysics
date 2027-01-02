# Orthotropic and anisotropic 3D solids

**English** | [한국어](../../locales/ko/pages/packages/galerkin/anisotropic_elasticity3d.md)

[galerkin overview](overview.md)

The static 3D solves take a full stiffness tensor in place of Young's modulus and Poisson's ratio:
`solve_elasticity_3d`, `solve_thermoelasticity_3d`, `ThermoelasticOperator3D` and
`solve_thermoelasticity_history_3d` have the argument `elasticity_tensor`. Everything else in their
contracts ([elasticity](elasticity3d.md), [thermoelasticity](thermoelasticity3d.md),
[temperature histories](transient_thermoelasticity3d.md)) is unchanged: linear and straight-sided ten-node
tetrahedra, supports, loads, perfect bonds, elastic interfaces, section and bond resultants, the iterative
solve and its AMG preconditioner. Without `elasticity_tensor` the results are the same bytes as before.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.anisotropic_material import (orthotropic_elasticity_tensor, rotate_elasticity_tensor,
                                           rotate_expansion_tensor)
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

carbon = orthotropic_elasticity_tensor(youngs_modulus=(140e9, 10e9, 10e9), poisson_ratio=(0.3, 0.3, 0.45),
                                       shear_modulus=(5e9, 5e9, 3.4e9))        # axis 1 is the fibre
c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
fibre_at_30_degrees = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])              # columns: axes 1, 2, 3
stiffness = rotate_elasticity_tensor(elasticity_tensor=carbon, orientation=fibre_at_30_degrees)
expansion = rotate_expansion_tensor(linear_expansion_coefficient=[0.5e-6, 30e-6, 30e-6, 0, 0, 0],
                                    orientation=fibre_at_30_degrees)
mesh = box_mesh(20e-3, 10e-3, 2e-3, 8, 4, 2)
held = {(int(i), k): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0) for k in range(3)}
result = solve_thermoelasticity_3d(mesh, elasticity_tensor=stiffness, linear_expansion_coefficient=expansion,
                                   temperature=np.full(mesh.num_nodes, 393.0), stress_free_temperature=293.0,
                                   prescribed_displacement=held)
```

## Conventions

- **Components** are ordered xx, yy, zz, yz, xz, xy, as in `piezoelectric3d` and `homogenization`, so the
  tensor of a 3D [unit cell](homogenization.md) can be passed as it is.
- **Shear strain is engineering strain**: γ_yz = 2 ε_yz, and the fourth expansion component is 2 α_yz. Then
  σ = C ε for the six components. The `strain` and `stress` of a result stay (T, 3, 3) tensor components.
- **`orientation`** is a proper orthogonal matrix R whose columns are the material axes 1, 2, 3 in global
  coordinates. Both rotate functions go from material to global axes: C_abcd = R_ai R_bj R_ck R_dl C_ijkl and
  α → R α Rᵀ.
- **`shear_modulus`** is (G12, G13, G23), the order of `laminated_plate.OrthotropicPly`; these go to the
  components xy, xz, yz. **`poisson_ratio`** is (ν12, ν13, ν23) with ν12 = −ε22/ε11 under tension along axis 1,
  so ν12/E1 = ν21/E2.

`elasticity_tensor` (Pa) is one (6, 6) tensor, a mapping that gives one to every region name, or (T, 6, 6) in
tetrahedron order, for example for fibres that follow a curved wall. With it, `linear_expansion_coefficient`
(1/K) is a scalar, which is an **isotropic expansion**, six components, a mapping whose regions all have the
same one of these forms, or (T, 6). `thermal_strain` (linear tetrahedra) is (T,), isotropic, or (T, 6).

## Refusals

Every refusal is a `ValueError` that names the argument, the region or tetrahedron, and the values.

- A tensor that is not symmetric: |C − Cᵀ| above 1e-12 of its largest entry; the message gives the pair of
  components and both values. A smaller difference is rounding, and the mean of C and Cᵀ is used.
- A tensor that is not positive definite, with its smallest eigenvalue: one that is not above 1e-12 of the largest entry.
- Orthotropic constants no material can have: a modulus ≤ 0, |ν_ij| ≥ √(E_i/E_j), or
  1 − ν12ν21 − ν13ν31 − ν23ν32 − 2ν21ν32ν13 ≤ 0. The last can fail when every pair is allowed: equal moduli with
  ν = (0.6, 0.6, 0.6).
- A material given twice (`elasticity_tensor` with either modulus) or not at all; six expansion components
  with `youngs_modulus` (use `isotropic_elasticity_tensor`); a mapping that mixes scalars and six components.
- An `orientation` that is not orthogonal to 1e-12 or is left-handed.
- A `CurvedMesh3D`: its elements take an isotropic solid.
- JAX and PyTorch values together with `elasticity_tensor` (`TypeError`): this path has no derivatives.

## What the stresses mean

- Stress components are on the **global** axes. The stress along a fibre is a component of Rᵀ σ R.
- The result has no von Mises stress. Von Mises stress measures yielding of isotropic ductile metals. In an
  anisotropic material it is only the size of the stress deviator: it knows nothing of the strength in each
  direction and must not be used to judge yielding or failure. Direction-dependent criteria (maximum stress,
  Tsai–Wu, Hashin) are not provided.
- Linear tetrahedra give one stress per element and ten-node ones the element mean. The interlaminar stress at
  the free edge of a laminate is singular and does not converge with the mesh.

**Not covered:** dynamics, buckling, contact, plasticity, viscoelasticity, topology optimization, derivatives,
temperature-dependent tensors, curved ten-node elements, plane and shell models. simcase documents take orthotropic
materials with their axes ([`mechanics.elasticity3d`](../simcase/mechanics_elasticity3d.md)), not a full tensor.

## Validation

The criteria were fixed before the implementation and judged once on it. References are
[`refsol.anisotropic_elasticity`](../galerkin-refsol/anisotropic_elasticity.md) and
`refsol.laminated_plate`; errors are the largest difference over the largest reference value. "Triclinic" is an
orthotropic solid, E (140, 20, 10) GPa, turned 0.7 rad about [1, 2, 3], so that all 36 entries are nonzero.
"Carbon" is the material of the example. Tests: `tests/galerkin/test_anisotropic_elasticity3d.py`,
`test_anisotropic_elasticity3d_convergence.py` and `test_crosscheck_skfem_anisotropic_elasticity3d.py`. The
registered ladders of A7–A10 run with `OPENPHYSICS_ANISOTROPIC_FULL=1` (about 27 s on one thread); the default
run takes shorter ones with the same limits.

| | case | criterion | measured |
|---|---|---|---|
| A0 | solves without `elasticity_tensor`: P1 and P2, heated, bonded, spring interface, iterated, AMG, histories, sections; 150 arrays before and after the change on one machine | the same bytes | the same bytes |
| A1 | isotropic tensors in two regions against the two moduli, P1 and P2, heated and loaded | ≤ 1e-11 | 1.5e-15 |
| A2 | six uniform strains, triclinic, distorted meshes, P1 and P2 | displacement ≤ 1e-11, stress ≤ 1e-10 | 7.6e-16, 3.2e-15 |
| A2 | a different tensor in every element: element order shuffled, vertices renumbered in either orientation | the same solution to 1e-11 and 1e-10; tensors left in the old order must differ | 5.3e-15, 1.9e-15; over 1 % off in the old order |
| A3 | uniform heating with a turned anisotropic expansion | free: stress ≤ 1e-10 of the clamped one, strain ≤ 1e-10; clamped: σ = −C α ΔT to 1e-11 | ≤ 3.7e-14; 5.2e-16 |
| A4 | mesh, loads, supports and material turned together | ≤ 1e-10 | 2.0e-14 |
| A5 | off-axis tension of carbon at 15°, 30°, 45° and 60°: modulus and shear coupling | ≤ 1e-10 | 1.9e-11 (the closed forms are written to 11 digits) |
| A6 | silicon along [100], [110], [111]: 130.13, 169.10, 187.85 GPa | ≤ 1e-10 | 8.9e-13 |
| A7 | pure bending of a triclinic prism (quadratic displacement) | P2 displacement ≤ 1e-9, stress ≤ 1e-8; P1 L2 order ≥ 1.8 | 3.0e-15, 3.3e-15; 2.00 |
| A8 | Stroh's exponential field, triclinic, traction on one face | P1 L2 ≥ 1.8, H1 ≥ 0.9 (12 → 24); P2 L2 ≥ 2.7, H1 ≥ 1.8 (6 → 12) | 2.00, 1.00; 2.99, 1.99 |
| A9 | cylindrically orthotropic tube under internal pressure, one tensor per element, P1, 8, 16, 32 cells across the wall | decreasing, finest ≤ 1 %, last order ≥ 1.6 | 6.93 %, 2.05 %, 0.58 %; 1.81 |
| A10 | [0/90] carbon laminate cooled by 100 K, 40 × 40 × 2 mm, P2: both curvatures over the central half | within 1 % of 1.25757 1/m | +0.17 %, +0.18 % |
| A11 | two heated anisotropic materials against a scikit-fem 12.0.2 weak form, P1 and P2: displacement, stress, reactions | ≤ 1e-10 | ≤ 6.5e-15 (P1), 1.4e-14 (P2) |
| A12 | above 10,000 unknowns, triclinic: the iteration and AMG against the factorization | ≤ 1e-9 | 1.3e-13 |
| A13 | force and moment balance of A1, A2, A5–A7; section resultants of A2, A3 and A7 | ≤ 1e-10; ≤ 1e-9 | met |
| A14 | five faults injected: yz and xy swapped, tensor shear read as engineering shear, Rᵀ for R, shear moduli in the wrong order, the thermal load without the off-diagonal stiffness | each is caught | each is caught |
| A15 | the refusals above | exception and message | met |

**Iterative solve.** Strong anisotropy slows the diagonal preconditioner more than AMG. On cubes held on one
face (13,872 unknowns, cap 2,403 iterations; one thread, 2026-12-23), triclinic and carbon take 1,898 and 2,039
iterations, AMG 80 and 82. At E1/E2 = 50, 200 and 1,000, and at a shear modulus of E2/50, the diagonal
iteration is not accepted and the solve factors; AMG is accepted with 107, 134, 151 and 207 iterations. Every
solve that stopped early (at three fifths of the cap) was also not accepted when it was let run to the cap,
so no acceptable solve was cut short. Accepted results were within 5.3e-12 (displacement) and 5.0e-11 (stress)
of the factorization, also for a 28 × 28 × 7 plate, a 1:1:3 column and ten-node cubes.
