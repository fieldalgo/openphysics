# Electrostatic force

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatic_force.md)

[Documentation home](../../README.md)

`galerkin.electrostatic_force` computes the force an electric field exerts on conductors and on rigid dielectric
bodies: per metre of depth in 2D, over the full revolution when axisymmetric, and in 3D.

```python
from galerkin import annulus_mesh
from galerkin.electrostatic_force import solve_electrostatic_force

mesh = annulus_mesh(1.0, 3.0, 16, 96)                       # metres; shift the inner circle for a net force
r = solve_electrostatic_force(mesh, relative_permittivity=1.0,
                              conductors={"rod": (mesh.boundary["inner"], 100.0)}, ground=mesh.boundary["outer"])
r.force_per_depth["rod"]        # (F_x, F_y) in N/m
r.applied_force_per_depth       # the force on every node, the load a structure takes
```

## Method

At fixed potentials, moving the points of the mesh by w changes the co-energy ½∫ε|∇V|² by exactly −∫σ:∇w, with the
Maxwell stress σ = ε(E⊗E − ½|E|²I). That is the work of the electric force.

- **Force on a body** (`force_per_depth`, `force`): w = e φ. The weight φ is 1 on and near the body and 0 on and near
  everything that stays in place. The strip where it falls does not shrink when the mesh is refined.
- **Nodal forces** (`applied_force_per_depth`, `applied_force`): w = e N_i, one vector per degree of freedom.

Do not add up the nodal forces to get the force on a body that has corners. See
[the limits of the one-layer sum](#corners-and-the-one-layer-sum).

**How the weight is built.** A surface parallel to e_k does not change when it slides along e_k. So, for component k:

- the body's surfaces with a normal component along e_k must move, φ = 1;
- the same surfaces of the other conductors, the permittivity interfaces away from the body and the insulated exterior
  boundary must stay, φ = 0;
- between them, with s = d_move/(d_move + d_stay), φ falls linearly in s across `weight_band`.

**When it does not exist.** The solve raises `ValueError` and names the body and the axis when

- a surface that must move touches one that must stay. A body that runs out of the model has no defined force along
  that direction; ask for the others with `components`;
- only one element layer lies between them.

It never returns the one-layer sum instead. `weight_layers` reports the smallest number of layers used.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh`, `relative_permittivity`, `conductors`, `ground`, `coordinate_system`, `element_order`, `curved_edges` | as in [2D electrostatics](electrostatics.md) and [P2](electrostatics_p2.md); conductors must be named, the permittivity real |
| `bodies` | `{body: conductor name, region name, or a list that moves together}`; every conductor but the ground by default |
| `components` | `"x"`, `"y"` (`"z"` when axisymmetric; `"x"`, `"y"`, `"z"` in 3D); every one by default. One that was not asked for is nan |
| `weight_band` | the two values of s between which φ falls, `(0.25, 0.75)` |

`solve_electrostatic_force_3d` takes a `Mesh3D` (P1 tetrahedra) and the arguments of
[3D electrostatics](electrostatics_3d.md). The field solution is in `electrostatics`; those solvers are unchanged.

## Validation

The criteria were registered before the code. One exception: the numbers of A6 had been seen in an independent
scikit-fem probe. Measured on Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| A1, parallel plates, P1, P2 and 3D | relative error ≤ 1e-12 | below 1e-12 | met |
| A2, force against differences of the discrete energy, at fixed voltage and at fixed charge | ≤ 1e-6 | ≤ 6.6e-9 | met |
| A2, one node moved along each axis, against its nodal force; planar and axisymmetric, P1 and P2 (added after a review) | ≤ 1e-6 of the largest nodal force | ≤ 5.2e-8 | met |
| A3, eccentric cylinders (radii 1 and 3, offset 0.8), closed form, n = 4, 8, 16 | P1 order ≥ 1.8, ≤ 1e-2; curved P2 order ≥ 3.4, ≤ 1e-4 and 50 times below P1 | P1 4.5e-2, 1.1e-2, 2.7e-3 (order 2.02, 2.01); P2 3.3e-4, 2.4e-5, 1.2e-6 (3.79, 4.32) | met |
| A4, eccentric spheres, image series, axisymmetric | as A3 | P1 1.5e-1, 3.6e-2, 9.0e-3 (2.06, 2.02); P2 1.0e-3, 3.5e-5, 2.1e-6 (4.90, 4.10) | met |
| A4, the same in 3D, P1, 1458, 10914 and 74298 nodes | order ≥ 1.5, ≤ 3 % | 5.7 %, 1.4 %, 0.38 % (2.01, 1.89) | met |
| A5, nodal forces against ½εE², coaxial cylinders and concentric spheres, largest error | order ≥ 0.9 | 5.2e-4 (1.70, 1.85) and 1.7e-2 (0.96, 1.01) at n = 32 | met |
| A6, plate end in a channel (below) | see below | see below | met |
| A7, square block off centre in a box; scikit-fem on corner-graded meshes | force order 4/3 ± 0.2 | P1 1.22 and 1.26, P2 1.336 and 1.335 at n = 32; finest error 4.3e-3 and 8.1e-4 | met |
| A8, dielectric slab pulled between plates, ½ε₀(ε_r − 1)V²/g | ≤ 1e-12 | below 1e-12 | met |
| A9, sum of all nodal forces (axisymmetric: the axial sum only) | ≤ 1e-12 of the magnitudes | below 1e-12 | met |
| A10, lengths 1e-9 to 1e3 m, voltages 1e-3 to 1e3 V | same nondimensional force to 1e-10 | below 1e-10 | met |
| A11, scikit-fem on the same mesh, P1 and P2, nodal and total | ≤ 1e-10 | ≤ 5.0e-14 | met |
| A13, one element layer, touching surfaces | refused, never replaced | refused | met |
| A14, `weight_band` (0.25, 0.75) against (0.1, 0.9) on A3 and A7 | the difference falls on every refinement | A3: 2.1e-3 to 9.9e-5 (P1), 2.3e-4 to 1.9e-6 (P2); A7: at most 1.4e-4 (P1), 7.7e-7 (P2) at n = 32 | met |

Fault injections: a reversed sign, a missing ½, a missing permittivity, exchanged field components, a missing 2πr, a
missing hoop term and an accepted single layer. Each fails at least one test.

A9 was corrected after an independent review. As registered it also covered the radial sum of an axisymmetric model,
which is not zero: a uniform radial motion stretches the rings and does work.

### Corners and the one-layer sum

At a metal corner the field is singular, E ~ r^(π/ω − 1), where ω is the angle of the field region. A sum of nodal
forces uses only the elements at the surface, so its error is O(h^(2π/ω − 1)) for P1 and P2 alike. A6 measures it
on a semi-infinite plate that ends midway in a grounded channel with gap 1. The exact axial force on its upper half is
εV²/2 whatever the shape of the end.

| Plate end | Predicted order | One-layer sum, element size 1/8, 1/16, 1/32 | Body force φ, element size 1/2, 1/4, 1/8 |
|---|---|---|---|
| 90° corners, P1 | 1/3 | −5.1 %, −4.2 %, −3.4 % (order 0.29, 0.31) | −2.6e-6, −5.1e-7, −1.2e-7 |
| 90° corners, P2 | 1/3 | −4.8 %, −3.8 % at 1/8, 1/16 (0.35) | −1.2e-8, −3.6e-10, 9e-12 |
| zero thickness, P1 | 0 | −13.0 %, −12.9 %, −12.9 %: **does not converge** | −9.0e-8, −1.1e-8, −2.1e-9 |
| zero thickness, P2 | 0 | −19.7 %, −19.4 % at 1/8, 1/16: **does not converge** | below 1.1e-10 |

The body force is this accurate here because the uniform field far from the end fixes it. In general the corner still
pollutes the field elsewhere and the body force converges at order 2π/ω, 4/3 at a 90° corner; A7 shows it. The channel is
32 gaps long; 16 gaps leave a truncation error of 1.7e-7, which hides the P2 order.

Tests: `tests/galerkin/test_electrostatic_force.py` (the 74298-node level is slow, about two minutes) and
`tests/galerkin/test_crosscheck_skfem_electrostatic_force.py`.

## Limits

- Nodal forces near a corner carry the slow convergence above. Refine the mesh there, or round the corner.
- A dielectric that is glued to a body and moves with it must be listed in `bodies`. One that is not listed and touches
  a moving conductor is treated as a medium that the conductor pushes aside.
- No free charge, complex permittivity, open boundary, torque, or electrostriction. NumPy only.
- 3D is P1 on flat faces: curved surfaces carry the O(h²) error of their facets.
