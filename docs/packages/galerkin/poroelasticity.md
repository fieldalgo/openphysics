# 2D quasi-static poroelasticity (Biot), plane strain

**English** | [한국어](../../locales/ko/pages/packages/galerkin/poroelasticity.md)

`galerkin.poroelasticity` solves Biot's quasi-static consolidation of a fluid-saturated porous solid. It works in
plane strain, per metre of depth, in SI units, with the skeleton and the pore fluid fully coupled:

```text
-div(sigma) = f,                 sigma = C eps(u) - alpha p I
d/dt(alpha div u + S p) + div q = Q_f,        q = -(kappa/mu)(grad p - rho_f g)
```

Stresses are positive in tension, and the pore pressure `p` is positive in compression. `C` is the isotropic
plane-strain elasticity (`E`, `nu`), `alpha` the Biot coefficient, `S` the storage coefficient, and `kappa`, `mu`,
`rho_f g` and `Q_f` are as in [`galerkin.porous_flow`](porous_flow.md). Displacement and pressure use the
Taylor–Hood pair: P2 for `u`, P1 for `p`. The pair is inf-sup stable, so the undrained limit `S = 0, dt → 0` has
no pressure oscillation (gate B3). Each step solves the coupled system in one block, with backward Euler or BDF2.

```python
from galerkin.poroelasticity import solve_poroelasticity
```

As a document: [`mechanics.poroelasticity2d`](../simcase/porous2d.md).

## Inputs

| Argument | Meaning |
|---|---|
| `youngs_modulus`, `poisson_ratio` | `E > 0` in Pa and `-1 < nu < 1/2`; scalars or region tables. |
| `biot_coefficient` | `alpha`, `0 <= alpha <= 1`; a scalar or a region table. `alpha = 0` uncouples the fields. |
| `storage_coefficient` | `S` in 1/Pa, `>= 0`. `S = 0` means incompressible constituents. |
| `permeability`, `dynamic_viscosity` | As in `galerkin.porous_flow`: a scalar or SPD `(2, 2)` tensor in m², per region; `mu` in Pa s. |
| `time`, `time_integration` | Increasing instants in s. `"bdf2"` (the default) takes one backward-Euler step, then BDF2, on a uniform grid ([to rounding](transient_eddy_current.md#time-grid)). `"backward_euler"` accepts any grid. Data are sampled at the end of every step. |
| `prescribed_displacement` | `{(tag, component 0 or 1): m or callback}`. A callback takes `(points)`, `(points, t)` or `(t)`. The supports must hold both shifts and the rotation, otherwise the solve is refused. Two tags that hold the same edge may not both prescribe one component, nor both a pressure: the reported reaction or flow would be split between them. |
| `prescribed_pore_pressure` | `{tag: Pa or callback}`: the drained faces. |
| `traction` | `{tag: (2,) Pa or callback (points, outward_normals[, t]) or (t)}`. A tag may not prescribe a displacement component and give a traction with that component, unless that traction component is a constant zero. The same holds for two tags on one edge, and two tags on one edge may not both have a traction. |
| `inward_volumetric_flux` | `{tag: m/s or callback}`. A tag may not also have a prescribed pressure. Untagged edges are impermeable. |
| `body_force_density` | `(2,)` N/m³ or a callback. The fluid weight in the flux comes from `fluid_mass_density` and `gravitational_acceleration`; the body force is separate. |
| `fluid_source_density` | `Q_f` in 1/s: a scalar, a region table or a callback. |
| `initial_displacement`, `initial_pore_pressure` | `(N + E, 2)` m at the P2 dofs and Pa (a scalar or `(N,)`). Both default to 0. |
| `plane` | `"strain"` only. Plane stress and axisymmetric forms are refused. |

The shared-corner rule is the one of `galerkin.porous_flow`, applied to the pressure and to each displacement
component. The reaction of a row prescribed by several tags is split equally among them.

## Results

`PoroelasticityResult` stores index 0 as the initial state:

| Field | Meaning |
|---|---|
| `displacement` | `(S+1, N+E, 2)` m at the P2 dofs: the nodes, then the midpoints of `edges`. |
| `pore_pressure` | `(S+1, N)` Pa at the nodes. |
| `effective_stress`, `total_stress` | `(S+1, M, 3)` Pa at each triangle's centroid as `[xx, yy, xy]`: `C eps(u)` and `C eps(u) − alpha p I`. |
| `volumetric_strain`, `fluid_content` | `(S+1, M)`: `div u` and `alpha div u + S p` at the centroids. |
| `darcy_velocity` | `(S+1, M, 2)` m/s. |
| `reaction_force_per_depth` | `{tag: (S+1, 2)}` N/m: the force a support exerts on the body. |
| `applied_force_per_depth` | `{tag: (S+1, 2)}` N/m: the integrated traction of each traction tag. |
| `applied_body_force_per_depth` | `(S+1, 2)` N/m. |
| `outward_volumetric_flow_rate_per_depth` | `{tag: (S+1,)}` m²/s. |
| `fluid_source_rate_per_depth`, `fluid_volume_per_depth` | m²/s and m² (`int zeta`). |
| `fluid_balance_residual` | `(S+1,)`: the scheme's own balance over the largest sum of absolute values of its terms in the run. Gate B6 requires it ≤ 1e-10. |
| `force_balance_residual` | `(S+1,)`: the largest component of the summed reactions, tractions and body force over the largest sum of their absolute values. Gate B6 requires it ≤ 1e-10. |

## Limits and guidance

- Plane strain, linear isotropic skeleton, small strains, and a single saturated phase.
- Constant material per region.
- Every separate part of the mesh, and every part that meets the rest only at a point, must be held against its two shifts and its rotation. A part
  that is not is refused before the solve, with its region and place.
- So is a separate part whose pressure level nothing sets: it has no prescribed pressure, `S = 0`, and no skeleton that a uniform pressure would
  move (all its boundary is held, or `alpha = 0`). A level that storage alone carries is checked in every step, [as in porous flow](porous_flow.md#refusals).
- The step residual is refined in double-double arithmetic, the same on every platform. See
  [the note on the refinement](porous_flow.md#numerics).

**Early-time overshoot.** Taylor–Hood is inf-sup stable, but it is not monotone. Next to a drained face, the
boundary layer `sqrt(c dt)` can be thinner than one cell. A very small first step then overshoots the undrained
pressure. Measured on this solver (Terzaghi, `S = 0`, ny = 16, h = H/16, one backward-Euler step; `max p / sigma0 − 1`):

| dt / T_c | 1e-8 | 1e-6 | 1e-4 | 1e-3 | 3e-3 | 1e-2 |
|---|---|---|---|---|---|---|
| overshoot | 0.414 | 0.413 | 0.328 | 4.6e-3 | 0 | 0 |

`h²/(4 c)` is 9.8e-4 T_c here. Take the first step at a few times `h²/(4c)` or more (3e-3 T_c, about 3 h²/(4c),
removes it), or refine next to the drained face. The undrained response away from the two cells next to the face
is not affected (gate B4). No test asserts this table.

## Validation

`tests/galerkin/test_poroelasticity.py` and `test_reference_poroelasticity2d.py`. All gates were registered before
any solver code, against [`refsol.poroelasticity`](../galerkin-refsol/poroelasticity.md):

| Gate | Check | Bound | Measured |
|---|---|---|---|
| T1 | Terzaghi, BDF2 2000 steps to T_v 0.5; p error / p0 at ny = 32 at T_v 0.01, 0.1, 0.5 | ≤ 5e-3, 1e-3, 1e-3; order ≥ 1.8; settlement ≤ 2e-3, 5e-4, 5e-4 | 1.64e-3, 3.76e-4, 1.03e-4; 2.01, 2.00; 6.4e-4, 1.2e-4, 5.8e-5 |
| T2 | Terzaghi time, ny = 32 | BE order ≥ 0.9; BDF2 400 steps ≤ 3e-4 | 0.93; 1.02e-4 |
| T3 | drained limit, 20 T_c | settlement ≤ 1e-5; p ≤ 1e-5 p0 | 8.2e-14; met |
| M1 | Mandel, p on y = 0 at t = 0.05, 0.1, 0.5 a²/c | n = 16 ≤ 6e-3; n = 32 ≤ 2e-3 | 2.49e-3, 2.49e-3, 1.07e-3; 7.7e-4, 6.6e-4, 3.1e-4 |
| M2 | Mandel–Cryer peak at the centre, n = 32 | > 1.05, within 2e-3 of 1.10595, time within 5% of 0.0725 a²/c | 1.10634 at 0.0725 |
| M3 | plate force at the last step, n = 32 | ≤ 1e-3 of F | 2e-5; reported per step from −1.0020 at the first step |
| B1 | manufactured space orders, n = 8 … 64 | p, u L2 ≥ 1.9 | 2.00, 2.01 |
| B2 | manufactured time orders, n = 4 | BE ≥ 0.9; BDF2 (80 → 160) ≥ 1.8 | 1.00, 1.00; u 1.98, p 1.94 |
| B3 | undrained inf-sup, S = 0, n = 8, 16, 32 | p L2 at n = 32 ≤ 1e-3; p order ≥ 1.9; u order ≥ 2.8 | 4.6e-4; 2.16; 3.09 |
| B4 | undrained Terzaghi, one step of 1e-8 T_c | `|p − sigma0| / sigma0` away from the face ≤ 0.1 | 0.043 |
| B5 | fixed skeleton vs `solve_transient_darcy`; `alpha = 0` vs `solve_elasticity(element_order=2)` | ≤ 1e-12 | met; 1.5e-14 |
| B6 | fluid and force balances, every step, on T, M, the manufactured runs and SK | ≤ 1e-10 of the step's own absolute sum (registered) | under the registered normalization T3's drained steps read 1.0 (every term at rounding): **registered, not met** for those steps, met everywhere else; with the run-wide normalization of `fluid_balance_residual`, chosen after this result (post hoc), all within the bound |
| SH | every corner shared, BE and BDF2 | tag sums ≤ 1e-12 | met |
| SK | stored [scikit-fem](../../stored-reference-values.md) values, two regions, anisotropic, gravity, BE 3 steps and BDF2 4 steps | ≤ 1e-9 of the span | u 2.0e-14, p 1.9e-14 |
| G1, G2 | determinism (in process and in a fresh process); named refusals | identical; named errors | met |

Fault injections, each in a scratch copy, each required to fail its gate by a registered factor:

- I1 coupling dropped: T1 × 2155.
- I2 the `alpha p` sign flipped, required to fail T1 or M1 by ≥ 10×: **registered, not met** (no factor measurable; caught by refusal: both T1 and M1 refuse the first step as singular).
- I3 equal-order P1/P1: B3 × 18, B4 × 25.
- I4 the BDF2 3/2 → 1.45: B2 order −1.2.
- I5 the tensor not rotated: D2 order −0.02.
- I6 gravity dropped: D3 × 1e12.
- I7 storage dropped: D4 × 1.5e5, T1 × 349.
- I8 the Mandel face impermeable: M1 × 683.
