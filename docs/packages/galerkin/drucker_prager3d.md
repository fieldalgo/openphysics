# 3D Drucker–Prager plasticity

[한국어](../../locales/ko/pages/packages/galerkin/drucker_prager3d.md)

`galerkin.drucker_prager3d.solve_drucker_prager_3d` follows a small-strain body of soil, rock or concrete, whose
strength grows with confining pressure, along a path of load factors. The dilation angle may differ from the
friction angle. Stress is positive in tension.

```python
import numpy as np
from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.mesh3d import box_mesh

mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
fixed = {(int(n), c): 0.0 for c, face in enumerate(("x0", "y0", "z0")) for n in mesh.boundary[face]}
fixed |= {(int(n), 2): -0.005 for n in mesh.boundary["z1"]}
result = solve_drucker_prager_3d(
    mesh, youngs_modulus=1e9, poisson_ratio=0.3, friction_angle=np.deg2rad(25), dilation_angle=np.deg2rad(10),
    cohesion=1e6, prescribed_displacement=fixed, load_factors=[0.25, 0.5, 0.75, 1.0])
result.stress                        # (T, 3, 3) Pa: -3.139 MPa along z, the Mohr-Coulomb strength
```

## Model

With the mean stress `p` and the second deviatoric invariant `J2`:

    sqrt(J2) + eta p = xi (c + H kappa),    d eps_p = d lambda (s/(2 sqrt(J2)) + etabar/3 I),    d kappa = xi d lambda

- `friction_angle` and `dilation_angle` are in radians, with `0 <= dilation_angle <= friction_angle`. Together with
  `cohesion` they are the Mohr–Coulomb constants. `cohesion_hardening_modulus` is H (≥ 0). Each is a scalar or a
  mapping from region names.
- `cone` chooses where the cone matches the Mohr–Coulomb surface: `"compression"` (triaxial compression, the default),
  `"tension"` (triaxial extension) or `"plane_strain"`.
- The update is backward Euler, in closed form: to the cone, or to its apex when the cone return would pass it. The
  tangent is consistent and, with unequal angles, not symmetric.
- `result.cohesion` is the current `c + H kappa`. `result.apex_points` counts the integration points of each element
  whose last return went to the apex. `plastic_strain` includes the plastic volume strain.
- Mesh, supports, loads, `load_factors`, `load_cases`, `curved_faces`, Newton iteration, the other results and
  `PlasticityConvergenceError` are those of [`solve_j2_plasticity_3d`](plasticity3d.md).

## Constant and changing loads together

Confining pressure first, then a rising axial load (`supports` holds the zeros of `fixed` above):

```python
result = solve_drucker_prager_3d(
    mesh, youngs_modulus=1e9, poisson_ratio=0.3, friction_angle=np.deg2rad(25), dilation_angle=np.deg2rad(10),
    cohesion=1e6, prescribed_displacement=supports,
    load_cases={"confinement": {"traction": {"x1": (-3e6, 0, 0), "y1": (0, -3e6, 0), "z1": (0, 0, -3e6)}},
                "axial": {"traction": {"z1": (0, 0, -7e6)}}},
    load_factors={"confinement": [1, 1, 1, 1], "axial": [0, 0.5, 0.8, 1]})
result.stress                        # -10 MPa along z, -3 MPa across; the block fails at an axial load of 7.53 MPa
```

The first step applies the whole confining pressure on a straight line from zero. That is enough here because the
pressure alone does not make the block yield. If the first load does, such as gravity on a slope, reach it in several steps.
The rules are in [Loads with their own factors](plasticity3d.md#loads-with-their-own-factors). A
[runnable triaxial test](../../../examples/galerkin/triaxial_test_3d.py) controls the axial strain instead.

## Choosing the cone

One cone cannot match Mohr–Coulomb in every state. For a friction angle of 25°, a dilation angle of 10° and c = 1 MPa, the
uniaxial strengths are:

| Cone | Compression (MPa) | Tension (MPa) |
|---|---:|---:|
| `compression` | 3.139 | 1.589 |
| `tension` | 2.110 | 1.274 |
| `plane_strain` | 1.999 | 1.233 |
| Mohr–Coulomb | 3.139 | 1.274 |

`"plane_strain"` is meant for plane strain, not for these uniaxial states. There it matches Mohr–Coulomb at collapse when
both angles are equal. With a dilation angle of 10° the plane-strain strength is 1.7 % below Mohr–Coulomb in compression
and 0.7 % below in tension.

## Validation

Criteria were registered before the solver existed. Unless stated, E = 1 GPa, nu = 0.3, c = 1 MPa, friction 25°, dilation
10°, compression cone. Tests: `tests/galerkin/test_drucker_prager3d.py` and
`tests/galerkin/test_crosscheck_skfem_drucker_prager3d.py`.

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| P1 | uniaxial strength in compression and tension, matching cones, against Mohr–Coulomb; load beyond it | ≤ 1e-10, never above; stops below it | 4.4e-16; stops | met |
| P2 | uniaxial strain (friction 15°, dilation 5°), 1 and 7 steps, P1 and P2, closed form | ≤ 1e-10 | 3.7e-16 | met |
| P3 | return to the apex, with and without shear, H = 0 and 50 MPa | ≤ 1e-10 | 7.2e-16 | met |
| P4 | 20 three-step paths per cone, every node prescribed, against a general root finder on the tensor equations | ≤ 1e-10 | 2.3e-13 | met |
| P5 | both angles 1e-6 rad against von Mises perfect plasticity | ≤ 1e-5 | uniaxial stress 2.8e-6; simple shear with every node held: stress 2.2e-5, other fields ≤ 2.3e-6 | **registered, not met** (shear stress) |
| P6 | plane-strain strength, both angles 25°, 2 % strain in 20 steps | ≤ 1e-7, never above | 3.3e-9 compression, 1.3e-13 tension | met |
| T1 | point tangent against central differences, elastic, cone and apex states | ≤ 1e-6 | 1.5e-9 | met |
| T2 | assembled tangent on a curved sphere, n = 4 | ≤ 1e-6 | 1.5e-10 | met |
| T3 | Newton order estimated from three successive residuals, sphere n = 4 | ≥ 90 % with order ≥ 1.8 | 78 % of 18, smallest 0.85 | **registered, not met** |
| G2 | thick sphere under inner pressure, plastic to 1.2a and 1.5a, curved P2, n = 4, 6, 8: u(a), u(b) against the closed-form stress field and its displacement | at n = 8 ≤ 2e-2; falling; order ≥ 1 | largest 2.8e-2, 1.0e-2, 4.9e-3; order ≥ 2.4 | met |
| X1 | sphere n = 3 with unloading against stored scikit-fem 12.0.2 values, own point update | ≤ 1e-8 | 6.1e-15 | met |

P5: the solver is not at fault. At 1e-6 rad the flow still dilates a little. With every node held this builds a pressure
`K etabar lambda` of 2.2e-5 of the shear stress, which is what was measured. At 1e-7 rad the difference is 2.2e-6. The registered
angle was too large for the registered threshold. Both are kept.

T3: post hoc, the last residual pair of every load factor falls quadratically, with a factor of at most 1.3. Earlier
pairs fall unevenly because the set of yielding points still changes. The threshold is kept.

The G2 threshold was set from the J2 solver's results, before this model was measured. Its n = 8 row runs only with
`OPENPHYSICS_PLASTIC_MODELS_GATES=1` (about half a minute).

## Limits

- **Parts that nothing holds are refused before the solve.** Every separate part, and every part that meets the rest only
  along a line or at a point, must be held by its supports; the `ValueError` gives the number of free motions. The rule
  is that of the [linear solve](elasticity3d.md).
- With unequal angles (nonassociative flow) the solution near the limit load may not be unique and can depend on the
  mesh. Compare meshes before quoting a limit load.
- With `dilation_angle = 0` the flow rule has no volume change and cannot reach the apex. A point past the apex is then cut
  to the apex stress and the removed volume strain becomes plastic. That is a tension cut-off, not dilatancy. Hardening is
  refused in this case.
- The initial state is free of stress and there is no input for in-situ stress. Gravity as a first load case builds a stress
  state, but its displacements stay in the result: subtract those of that step.
- Small strain. No cohesion softening, compression cap, separate tension cut-off, Mohr–Coulomb corners, pore pressure or
  rate dependence.
- Dilation continues without limit under continued shear.
- [`mechanics.plasticity3d`](../simcase/mechanics_plasticity3d.md#other-models-model) documents take this model; Studio does not. JAX and PyTorch values are refused.
- Verified on Linux.

[Runnable strength example](../../../examples/galerkin/soil_strength_3d.py)
