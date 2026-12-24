# 2D Darcy flow in porous media, steady and transient

**English** | [한국어](../../locales/ko/pages/packages/galerkin/porous_flow.md)

`galerkin.porous_flow` solves single-phase Darcy flow through a rigid porous body. It works in 2D, per metre of
depth, in SI units:

```text
S dp/dt + div q = Q_f,        q = -(kappa/mu)(grad p - rho_f g)
```

`p` is the pore pressure, `q` the Darcy velocity (the volume flux per unit area), `kappa` the permeability (a
scalar or a symmetric positive definite tensor, per region), `mu` the dynamic viscosity, `S` the storage
coefficient, `Q_f` a volumetric source and `rho_f g` the fluid weight. The steady solver drops `S dp/dt`. The
pressure lives on P1 or P2 triangles. For a deforming skeleton, see
[`galerkin.poroelasticity`](poroelasticity.md). As a document: [`flow.darcy2d`, `flow.darcy_transient2d`](../simcase/porous2d.md).

```python
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
```

## Inputs

| Argument | Meaning |
|---|---|
| `permeability` | `kappa` in m²: a scalar `> 0`, a symmetric positive definite `(2, 2)` array, or `{region name: one of them}`. |
| `dynamic_viscosity` | `mu` in Pa s, `> 0`: a scalar or a region table. |
| `prescribed_pore_pressure` | `{tag of mesh.boundary_edges: Pa or callback}`. Two tags that hold the same edge may not both have one: the reported flow would be split between them. The value is held at every pressure dof on the tag's edges (the nodes, and with P2 the edge midpoints). A callback takes the points `(Q, 2)`. In the transient solver it may also take `(t)` or `(points, t)`. |
| `inward_volumetric_flux` | `{tag: m/s or callback}`, positive into the body. A callback takes `(points, outward_normals)`, or in the transient solver `(t)` or `(points, outward_normals, t)`. A tag may not have both a pressure and a flux. Untagged exterior edges are impermeable. Two tags that hold the same edge may not both have a flux, nor one a pressure and the other a flux. |
| `fluid_source_density` | `Q_f` in 1/s (fluid volume per volume per second): a scalar, a region table or a callback; `None` is 0. |
| `fluid_mass_density`, `gravitational_acceleration` | `rho_f` in kg/m³ (scalar or region table) and `g` as a `(2,)` vector in m/s². They make up the gravity part of the flux. Give both or neither. |
| `element_order` | `1` (P1, the default) or `2` (P2). |
| `storage_coefficient` | Transient only: `S` in 1/Pa, `>= 0`, a scalar or a region table. |
| `time`, `time_integration` | Transient only: increasing instants in s (at least two). `"bdf2"` (the default) takes one backward-Euler step, then BDF2, and needs a uniform grid ([to rounding](transient_eddy_current.md#time-grid)). `"backward_euler"` accepts any grid. Data are sampled at the end of every step. |
| `initial_pore_pressure` | Transient only: Pa, a scalar, or `(n,)` at the pressure dofs (`n = N`, or `N + E` with P2). |

**Shared corners.** Two tags that meet at a node may both prescribe the pressure there only if their values agree
to 1e-12 of the larger of the two (an exact zero agrees only with zero). Otherwise the solve is refused. A prescribed row's
residual is split equally among the tags that prescribe it. A flux tag reports its integrated given flux. So the
per-tag flow rates always sum to the source rate (steady) or to the source rate minus the storage rate
(transient).

## Results

`DarcyResult`:

| Field | Meaning |
|---|---|
| `pore_pressure` | `(n,)` Pa at the pressure dofs: the nodes, then with P2 the midpoints of `edges` (`None` for P1). |
| `darcy_velocity` | `(M, 2)` m/s at each triangle's centroid. |
| `outward_volumetric_flow_rate_per_depth` | `{tag: m²/s}`, positive out of the body. A pressure tag gives minus the residual of its rows. A flux tag gives minus the integral of its given inward flux. |
| `fluid_source_rate_per_depth` | m²/s, the integral of `Q_f`. |
| `balance_residual` | (sum of the tag flow rates − source rate) / (sum of their absolute values). When nothing flows, for example in a hydrostatic state, every term is rounding and the ratio is not small; read it together with the flows. |

`TransientDarcyResult` stores index 0 as the initial state. It holds `time`, `pore_pressure (S+1, n)`,
`darcy_velocity`, the per-tag flow rates `(S+1,)`, `fluid_source_rate_per_depth` and `fluid_volume_per_depth` (the
stored fluid, `int S p`). It also holds `fluid_balance_residual`, the scheme's own balance
`(a0 Z^{n+1} + a1 Z^n + a2 Z^{n-1})/dt + Q_out − Q_src`, divided by the largest sum of absolute values of its terms
over the run. Backward Euler uses `a = (1, −1, 0)` and BDF2 uses `(3/2, −2, 1/2)`. Under BDF2 a plain difference of
`fluid_volume_per_depth` differs from that balance by `(Z^{n+1} − 2 Z^n + Z^{n−1})/(2 dt)`.

## Refusals

- Text, units strings and non-NumPy arrays are refused.
- A permeability tensor that is not symmetric positive definite is refused, and so are `mu <= 0` and `S < 0`.
- So are a tag that is both prescribed and a flux tag, and shared corners with different prescribed values.
- So is a non-uniform grid under BDF2.
- So is a separate part of the mesh whose pressure level nothing sets, before the solve and with its region and place: a part without a
  prescribed pressure in a steady solve, or without both a prescribed pressure and a region of `S > 0` in a transient one. Parts that share a
  node share its pressure and count as one.
- So is a time step in which storage, the only thing that carries the pressure level of a closed part, is lost in rounding: `S h²` far below
  `dt k/mu`. The rows of the part add up to its stored fluid, so their residual gives the error of the level; the errors of the steps add up with their
  signs, and above 1e-6 of the pressure the step is refused, with the part and the time step. Before, a closed block at 5 Pa read 728 Pa after a step of 1e7 s.
- So is a pressure behind a layer of next to no permeability, when rounding has lost it. The solve is refined with residuals in double-double arithmetic; from its last two steps
  follows what is left of the error, and above 1e-6 of the largest pressure the solve is refused, with the place. A layer of 1e-13 times the permeability around it
  still solves; at 1e-15 the pressure behind it used to read 18,787 to 99,945 Pa for 1e5 Pa.
  This check looks at each step alone: behind such a layer the errors of many steps can add up where
  `S h²/(dt k/mu)` is below 1e-12 (to 4.8e-4 after 500 steps in one example).

## Numerics

Element matrices of the conductance are built with their diagonal set to minus the sum of the off-diagonal entries,
so constants are in the kernel exactly. The step is solved after symmetric diagonal equilibration. Then it is
refined in double-double arithmetic, with the conductance product in difference form `sum_j H_ij (p_j − p_i)`. That way a large
absolute pressure level (for example 1e5 Pa) does not enter the flow rates through rounding.

**Double-double refinement.** The residual of each step is computed with pairs of doubles (error-free sums and
products, about 106 bits), so it has the same bits on every platform. An earlier version used `np.longdouble`, which
is plain double on Windows and on macOS on ARM. There the fluid balance of poroelasticity's undrained gate B3
(dt = 1e-10) read 5.6e-9 (macOS on ARM) for its bound of 1e-10. The storage of the last step, on the right-hand side,
is a pair too: in doubles its rounding, divided by a small `dt`, enters the balance. It cancels on a symmetric mesh on
some machines only (macOS on ARM still read 3.6e-9; on Linux B3 renumbered at random read 2.0e-9). B3 now reads
2.4e-14 on Linux, and at most 3.8e-14 renumbered. No bound was changed.

## Validation

`tests/galerkin/test_porous_flow.py`, all gates registered before any solver code:

| Gate | Check | Bound | Measured |
|---|---|---|---|
| D1 | two layers in series and in parallel, P1 and P2 | nodal p and flow rate ≤ 1e-12 | met (exact in the space) |
| D2 | anisotropic `kappa = R(30°) diag(1, 0.1) R^T`, gravity, manufactured p, n = 8 … 64 | last-pair order P1 L2 ≥ 1.9, H1 ≥ 0.95; P2 L2 ≥ 2.9, H1 ≥ 1.9 | P1 2.00, 1.00; P2 3.00, 2.00 |
| D3 | hydrostatic closed box, gravity, P1 and P2 | p ≤ 1e-12 of `rho_f g H`; `|q|` ≤ 1e-12 | 0, 0 |
| D4 | 1D diffusion against the series at `c t/L² = 0.05, 0.2`, BDF2 400 steps, ny = 32 | P2 ≤ 5e-5, 5e-6; P1 ≤ 3e-3, 1.5e-3 of p_init | P2 1.15e-5, 1.16e-6; P1 8.3e-4, 3.5e-4 |
| D4 | time orders on a p inside the P1 space, 10 … 160 steps | BE ≥ 0.9; BDF2 ≥ 1.8 | 1.00; 2.05 |
| D5 | BE equals `solve_transient_heat` with `k = kappa/mu`, `c = S` | ≤ 1e-12 | 2.6e-15 |
| D6 | balance of every solve | ≤ 1e-10 | ≤ 4.3e-15 |
| SH | every corner shared by two tags; tag sums | ≤ 1e-12 | met |
| SK | P2 transient Darcy, two regions, anisotropic, gravity, against stored [scikit-fem](../../stored-reference-values.md) values | ≤ 1e-9 of the span | 1.3e-15 |

The SK record is `tests/galerkin/reference_values/scikit-fem/poroelasticity2d.json`, made by
`generate_poroelasticity2d.py` beside it. It is code-to-code evidence for the same discretization by the same
author, not analytical evidence.

## Limits

- Single phase, a rigid skeleton, and constant `mu`, `kappa` and `S` per region.
- No unsaturated flow (see [`galerkin.richards`](richards.md)) and no Forchheimer term.
- Planar only.
