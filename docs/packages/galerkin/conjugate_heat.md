# 2D steady conjugate heat transfer (advection–diffusion)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/conjugate_heat.md)

New here? Start with the guided example: [First cooling calculation: a chip in an air channel](conjugate_heat_tutorial.md).

`galerkin.conjugate_heat` solves steady heat transport through solid and fluid regions together, in 2D, per
metre of depth, in SI units. The fluid carries heat with a given velocity, and every region conducts:

```text
rho_c u . grad T - div(k grad T) = Q
```

The temperature `T` is one continuous field over the whole mesh, so at a fluid–solid interface temperature and
normal heat flux are continuous without any interface data. The coupling is one-way: the velocity is given (for
example a [`galerkin.navier_stokes`](navier_stokes.md) result) and does not depend on the temperature, so there
is no buoyancy.

```python
from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat
```

## Inputs

| Argument | Meaning |
|---|---|
| `thermal_conductivity` | `k` in W/(m K), `> 0`: a scalar or a region table. |
| `volumetric_heat_capacity` | `rho_c` in J/(m³ K), `>= 0`: a scalar or a region table. `0` is fine in a solid, where the velocity is zero anyway. |
| `prescribed_velocity` | The flow field everywhere, in m/s (not boundary values, as it is in `galerkin.stokes`). One of: a planar `StokesResult`, `NavierStokesResult` or `MhdFlowResult` solved on the mesh or on a sub-mesh of it; a `(N + E, 2)` array at the P2 degrees of freedom of the mesh (the nodes, then the edge midpoints in the order of `edges`); a callable `(x, y) -> (..., 2)`; a constant 2-vector. |
| `prescribed_temperature` | `{boundary tag: K}` fixes every temperature dof on the tag's exterior edges (P2 midpoints included); `{dof index: K}` fixes one node, or with `element_order=2` a midpoint `N + e`. With `element_order=2`, naming both ends of an exterior edge by index and not its midpoint is refused. |
| `heat_source_density` | `Q` in W/m³: a scalar, a region table, a callback `(Q, 2) positions -> (Q,)` or an array of (triangles, quadrature points), such as a [liquid-metal flow](duct_heat.md#heat-in-a-plane-flow) gives; `None` is 0. |
| `inward_heat_flux` | `{tag: q}` in W/m², positive into the body. Scalars. Two tags on one edge may not both have one, and an edge with a prescribed temperature takes neither a flux nor a convection. A flux and a convection on one edge add. |
| `convection` | `{tag: (h, ambient_temperature)}`, `h >= 0` in W/(m² K). Scalars. |
| `element_order` | `1` (P1 temperature, the default) or `2` (P2). At equal unknowns `2` was faster, used less memory and was more accurate in all ten 2D and 3D cases measured; on the same mesh it takes 2 to 3 times as long. `temperature` then has N + E entries, the nodes first and then the edge midpoints, so `temperature.mean()` is no longer the mean over the nodes. |
| `stabilization` | `"supg"` (the default) or `"none"`. |

**A velocity that moves the solid.** The velocity acts wherever `rho_c > 0`. When one velocity moves every region with `rho_c > 0`, and there is more than one, `AdvectedRegionsWarning` names them: a solid among them is carried with the flow. Give the solid `rho_c = 0`, or a velocity that is zero there. A region with `rho_c > 0` at rest means the flow is confined, and there is no warning: two fluid gaps beside a wall at rest are not warned of. Nor is a flow result solved on a sub-mesh, which is zero outside it: `solve_buoyant_flow` and simcase pass their fluid flow this way, with `rho_c = 0` in the solids. Two fluid regions that are the whole body still warn; filter the warning if that is meant.

Exterior edges with no tag have zero conductive flux. That is an insulated wall, and at an outlet it is the
usual outflow condition (heat leaves only with the flow). Every connected part of the mesh needs a prescribed
temperature or a positive convection coefficient.

**The velocity field.** Inside every triangle the velocity is the quadratic (P2) field of its values at the six
P2 points: a callable is evaluated there, and an array is gathered. A flow result solved on a sub-mesh is matched
to the mesh by node coordinates (to `1e-12` of the mesh extent), and its velocity is zero in the triangles outside
it. A nonzero velocity (above `1e-12` of the largest speed) at a dof shared with those triangles is refused: the
fluid–solid interface must be a no-slip wall.

**`region_submesh(mesh, kept_regions, interface_tag="interface")`** returns the mesh of the named regions, for
solving the flow on the fluid alone. Exterior edge tags keep the edges that are still exterior. The edges between
the kept regions and the rest are tagged `interface_tag`, so the flow can take a no-slip condition there:

```python
fluid = region_submesh(mesh, ["fluid"])
flow = solve_navier_stokes(fluid, mass_density=1000.0, dynamic_viscosity=1e-3,
                           prescribed_velocity={"inlet": inflow, "walls": (0.0, 0.0), "interface": (0.0, 0.0)})
heat = solve_conjugate_heat(mesh, thermal_conductivity={"fluid": 0.6, "chip": 150.0},
                            volumetric_heat_capacity={"fluid": 4.18e6, "chip": 0.0}, prescribed_velocity=flow,
                            prescribed_temperature={"inlet": 300.0}, heat_source_density={"fluid": 0.0, "chip": 1e8})
```

## Results

`ConjugateHeatResult` uses the names of [`galerkin.thermal`](thermal_steady2d.md) where they mean the same thing.
Heat rates are per dof, in W/m.

- `temperature` (K, at the temperature dofs); `edges` (P2: the node pairs of the midpoints; `None` for P1);
  `element_order`, `stabilization`.
- `heat_flux` (M, 2): the conductive flux `-k grad T` at each triangle's centroid, W/m².
- `generated_heat_rate_per_depth` (the source load), `residual_heat_rate_per_depth`, `reaction_heat_rate_per_depth`
  (the heat the prescribed temperature injects), `outward_prescribed_heat_rate_per_depth`,
  `ambient_convective_heat_rate_per_depth` and `outward_convective_heat_rate_per_depth`, as in the steady heat
  result.
- `advective_heat_rate_per_depth`: the rows of the advection and SUPG terms. They sum to `int rho_c u . grad T`,
  so `sum(generated) + sum(reaction) - sum(outward_prescribed) - sum(outward_convective) = sum(advective)`.
- `outward_enthalpy_flow_per_depth`: `{tag: int rho_c T u . n}` over each `boundary_edges` tag;
  `exterior_enthalpy_outflow_per_depth` over the whole exterior.
- `velocity_divergence_heat_rate_per_depth` (`-int rho_c T div u`) and `interior_jump_heat_rate_per_depth`
  (`int [rho_c u . n] T` over interior edges, nonzero only where `rho_c` or the velocity jumps): the sum of the
  advective rates is the exterior outflow plus these two.
- `peclet_number` (M,): the cell Péclet number `rho_c |u_K| h_K / (2 k)` at each centroid.

With a linear (P1) temperature and a Taylor–Hood velocity on the fluid, the divergence term vanishes to rounding,
because the P1 temperature is in the pressure space: inflow enthalpy, wall heat and sources equal the outflow
enthalpy exactly. A P2 temperature leaves a small reported divergence term (V3c below).

## Discretization

The Galerkin form is `int rho_c (u . grad T) phi + int k grad T . grad phi` plus the boundary terms. With
`stabilization="supg"`, each triangle `K` adds

```text
tau_K int_K (u . grad phi_i) (rho_c u . grad T - k lap T - Q)
```

with `u_K` the velocity at the centroid, `h_K = 2 |u_K| / sum_a |u_K . grad lambda_a|` the streamline length,
`Pe_K = rho_c |u_K| h_K / (2 p k)` (`p` the element order) and `tau_K = h_K / (2 p |u_K|) (coth Pe_K - 1/Pe_K)`.
`lap T` is zero for P1 and the element Laplacian for P2, so the P2 form is consistent. `tau_K` is zero where
`u_K = 0` or `rho_c = 0`, so without flow the result is exactly the Galerkin one. Volume integrals use the 6×6
Gauss–Duffy rule and edge integrals five-point Gauss–Legendre; both are exact for these integrands. The
nonsymmetric system is solved by sparse LU for the rise over one anchor temperature (the mean prescribed value),
as the steady heat solver does, and the normalized free residual must be at most `1e-10`.

## Validation

The criteria V1–V6 were registered on 2026-12-15 before any run. The scikit-fem values of V5 were stored before
this engine computed that case. A criterion that was not met is recorded below with its numbers and is not
asserted by the tests; no threshold was changed. Tests: `tests/galerkin/test_conjugate_heat_manufactured.py`,
`_plates.py`, `_exponential.py`, `_balance.py` and `_chip.py`, and
`tests/galerkin/test_crosscheck_skfem_conjugate_heat.py` (stored scikit-fem values), with the cases in
`tests/galerkin/conjugate_heat_cases.py`.

| Case | Criterion | Measured |
|---|---|---|
| V1 manufactured solution, unit square, `U = 0, 1, 100`, `n = 8 … 64` | L2 / H1 orders of the last pair: P1 `>= 1.9 / 0.95` (`U = 100` SUPG `1.5 / 0.9`, none `1.8 / 0.9`), P2 `>= 2.9 / 1.9` (`U = 100` SUPG `2.5 / 1.8`, none `2.8 / 1.8`) | met in every case; e.g. `U = 100` SUPG P1 1.94 / 1.00, P2 3.00 / 2.00 |
| V1e `U = 0`: SUPG equals none | bitwise | met |
| V2a uniform wall flux between plates, exact quartic profile, `ny = 8, 16, 32` | nodal order P1 `>= 1.9`, P2 `>= 2.9`; Nusselt number at mid-length within `1e-3` (P1) / `1e-5` (P2) of 140/17 | P1 none 1.97, P2 none 2.95, P2 SUPG 3.11; Nu `8.0e-4` (P1), `4.2e-6` (P2); **P1 SUPG order 1.22: not met** |
| V2b the same with solid walls (k 200), exact linear solid field | as V2a, and the interface error at the same orders | P1 none 1.94 (interface 2.47), P2 none 2.96 (3.83), P2 SUPG 2.93 (3.91); Nu as V2a; **P1 SUPG 1.22: not met** |
| V2b with the velocity of `solve_navier_stokes` on the fluid (do-nothing outlet) | temperatures equal those with the exact profile to `1e-8` of the span | **not met: 1.3e-2** |
| V2c 1D exponential, Pe = 10 | nodal order P1 `>= 1.9` (none and SUPG), P2 none `>= 2.9` | 1.98, 1.97, 2.97 |
| V2c-2 P1 SUPG at Pe 1 to 200, `nx = 4, 8, 20` | nodally exact (`<= 1e-9`) and `0 <= T <= 1` | **not met**: errors `3.1e-5` (Pe 1) to `0.23` (Pe 200); undershoot to `-0.18` |
| V2c-3 no stabilization, Pe 200, cell Pe 12.5 | oscillates: `min T < -1e-2` | `-1.80` |
| V2c-4 P2 SUPG at the V2c-2 points | measured only | errors `1.1e-6` (Pe 1) to `0.22`; undershoot to `-0.053` |
| V3a every solve | both heat-rate identities to `1e-10` of the sum of absolute terms | met (largest `7e-12`) |
| V3b P1 with a Taylor–Hood velocity | divergence term `<= 1e-10` of the throughput; outflow − inflow enthalpy = source + inlet reaction to `1e-10` | met (`<= 3e-12`, `<= 5e-13`) |
| V3c P2 with the V6 Navier–Stokes velocity | divergence term `<= 1e-3` of the throughput on the finest mesh and shrinking | `6.7e-4, 1.3e-4, 1.9e-5`: met |
| V4 `u = 0`, and `rho_c = 0` under a velocity, against `solve_steady_heat` (two regions, source, flux, convection) | temperature and every shared rate to `1e-12` | met (`<= 4.7e-14`) |
| V5 scikit-fem 12.0.2, stored values of a blind solve of the same discretization (two regions, velocity at the P2 dofs, cell Pe up to 5.8) | `max |dT| / span <= 1e-9` for P1/P2 × none/SUPG | `4.7e-15`, `6.4e-15`, `8.3e-14`, `8.9e-14` |
| V6 heated chip in a water channel, Navier–Stokes flow at Re 50, `h = 1, 0.5, 0.25` mm | successive differences shrink by `>= 2` (P1) / `>= 3` (P2) for the chip temperature rise and the outlet bulk temperature | chip P1 160.8, 199.0, 209.1 K (ratio 3.8); P2 207.5, 211.3, 211.9 K (6.1); bulk P2 8.06, 7.74, 7.67 K (4.8); P1 bulk equal to rounding: met |
| V6 P1 and P2 chip temperature rise on the finest mesh | within 1% | **not met: 1.31%** |

**Not met: P1 SUPG order (V2a, V2b).** SUPG on linear elements drops `-k lap T` from its residual. The exact
quartic profile has `lap T != 0`, and at cell Péclet numbers near 3 that inconsistency costs an order. With P2,
where `lap T` is kept, the order is met.

**Not met: Navier–Stokes velocity equals the exact profile (V2b).** In the symmetric-gradient form of
`galerkin.navier_stokes`, the do-nothing outlet condition `sigma n = 0` does not admit Poiseuille flow: the
shear `mu du/dy` is not zero there. The flow near the outlet deviates, and the temperatures differ by `1.3e-2` of
the span. A post hoc check (added after the results) gives the outlet the traction of Poiseuille flow; the
temperatures then agree to `4e-14`.

**Not met: P1 SUPG nodally exact (V2c-2).** The registration expected the 1D argument (SUPG with this `tau` is
nodally exact in 1D) to carry over. On `rectangle_mesh` it holds in the interior rows, but the rows of the
insulated top and bottom edges are one-sided. The field becomes `y`-dependent there, with the largest error at
the outflow corners. A polynomial solution in the discrete space is reproduced to `1e-15` with the same insulated
edges at any Péclet number, so the scheme is consistent; the deviation belongs to the exponential layer.

**Mesh diagonals (V2b, V6).** The V2b and V6 meshes split each cell along the diagonal chosen before the first run so that no fluid triangle has all three vertices on the inlet or a no-slip wall; `solve_navier_stokes` refuses such a triangle (Taylor–Hood corner rule), so the flow routes of V2b and V6 cannot run with the default diagonal of every cell. With the default diagonal, the exact-profile V2b case (post hoc, not part of the verdict) gives the P2 nodal order 2.82 without stabilization, below the registered 2.9 (2.96 with the chosen diagonals); the other V2b verdicts are the same (P1 none 1.94, P1 SUPG 1.22, P2 SUPG 2.92; Nusselt numbers unchanged).

**Not met: P1 and P2 within 1% (V6).** The P1 chip temperature rise is still converging from below (ratio 3.8);
1.31% remains on the 0.25 mm mesh.

**Clarifications made after the results** (no threshold changed): the scale of the second V3a identity is the sum
of the absolute per-dof advective rates plus the absolute exterior, divergence and jump terms. Summing the
advective rates before taking the absolute value makes the scale itself rounding when every term is near zero
(V1, where the velocity is tangential on the boundary). The solve for the rise over an anchor temperature was
adopted after the first V2b measurement showed a P2 balance of `4e-10` from rounding of absolute temperatures
near 300 K; it brought every V3a value below `1e-11`.

### Causes of the criteria not met

Each stated cause above was tested on 2026-12-22, and each miss has a next action. A1, C1 and D1 were registered
before their runs. B1 is re-registered with its result known from the post hoc check above. The verdicts above
stay as recorded. Tests: `tests/galerkin/test_conjugate_heat_causes.py` (D1 is marked slow).

| Experiment | Rule or criterion | Result |
|---|---|---|
| A1 V2a plates and velocity, exact Dirichlet data on the whole boundary, P1 SUPG, `ny = 8, 16, 32`: harmonic `T_h = 300 + c (x^3 - 3 x y^2) / b^3` (`c = 10` K) and `T_h + c (y / b)^4` | cause confirmed if the last nodal order is `>= 1.9` (harmonic) and `<= 1.5` (non-harmonic); refuted if the harmonic order is `<= 1.5` | 2.08 and 2.08: not decided. The harmonic part reaches `10^4` K and the quartic part adds nothing to the error (equal to `1e-9`) |
| A2 V2a P1 SUPG on `ny = 32, 64, 128` (cell Pe 3.3, 1.6, 0.8), reported | | orders 1.47, 1.77 |
| B1 V2b with `solve_navier_stokes` and the outlet traction of Poiseuille flow (re-registered with the result known) | temperatures equal those with the exact profile to `1e-8` of the span, P1 and P2 | `4.4e-15`, `8.9e-15`: met |
| B2 the do-nothing V2b flow against Poiseuille flow | cause confirmed if B1 is met and more than 90% of the L2 velocity deviation lies within two channel heights of the outlet | all but `3e-8` of its square; the deviation falls about 4.5 times per millimetre upstream: confirmed |
| C1 V2c-2 at Pe 1, 10, 100, 200 on `nx = 4, 8, 20` with `ny = 4` (three interior rows or more), insulated against exact Dirichlet top and bottom | cause confirmed if every Dirichlet case is nodally exact (`<= 1e-9`) and within `[0, 1]` and no insulated case is | Dirichlet `<= 4.4e-16`, all bounded; insulated `3.9e-5` to `0.17`: confirmed. On the V2c-2 meshes the record is reproduced: `3.1e-5` to `0.23`, undershoot `-0.18` |
| C2 the insulated `ny = 4` runs, reported | | the error on the edge rows is 2.0 to 8.2 times the interior error |
| D1 V6 with level 3 (`h = 0.125` mm, 320 × 80 cells) | P1 and P2 chip temperature rise within 1% on level 3 | 211.36 and 212.14 K, `0.37%`: met |
| D1 ratios over levels 1, 2, 3 | `>= 2` (P1) / `>= 3` (P2) for the chip rise and the outlet bulk temperature | P1 chip 4.5, P2 bulk 6.6: met; **registered, not met: P2 chip rise ratio 2.76** (211.29, 211.91, 212.14 K) **and P1 bulk ratio 0.52**: its differences, `2.3e-12` and `4.5e-12` K, are rounding |
| D1 cause rule | confirmed if P1 < P2 on every level and the level-3 gap is at most half the level-2 gap | P1 < P2 on levels 0–3; gaps `1.31%`, `0.37%`: confirmed |

**P1 SUPG order (A): cause not established.** A1 did not decide it. Three post hoc checks (after A1, not part
of a verdict) rule out an interior effect on these meshes:
- With exact Dirichlet data on the whole boundary, the quartic part alone (`lap T != 0`) is nodally exact
  (`<= 5e-13` K), with and without SUPG.
- The V2a error is largest on the outlet column: `7.1e-3` K at `ny = 32`, against `1.8e-4` K away from the last two
  columns.
- With the exact outlet temperature in place of the outlet flux, P1 SUPG is nodally exact (`<= 1.2e-13` K).

The error therefore arises at the outlet flux condition. Why it arises there was not tested.
Next action: a documented limit (P1 SUPG with an outlet flux condition loses the order at the outlet, Limits). A
consistent P1 residual would be an engine change for a later piece.

**The do-nothing outlet (B): cause confirmed.** The deviation from Poiseuille flow is confined to the last two
channel heights. With the outlet traction of the developed flow (B1), the temperatures equal those of the exact
profile. Next action: a setup change. Give a developed channel outlet the traction of the developed flow, not the
do-nothing condition (Limits).

**V2c-2 (C): cause confirmed.** With exact data on the top and bottom, P1 SUPG is nodally exact and bounded at
every Péclet number of V2c-2. With those edges insulated, it is not. Next action: a documented limit (P1 SUPG is
nodally exact for a 1D layer only away from insulated edges parallel to the flow, Limits). The V2c-2 verdict
stays.

**The 2D chip, P1 against P2 (D): cause confirmed.** P1 converges from below. On level 3 the two orders agree to
`0.37%`. Next action: a setup change (level 3) for the 1% criterion, met. The P2 chip rise ratio over levels 1–3
is 2.76 for 3: its successive changes are 0.62 K and 0.23 K, and why the ratio fell below 3 was not tested. The P1 bulk
ratio is 0.52 for 2. The P1 bulk is constant to rounding on levels 1–3, so the ratio of two rounding errors
decides it. The ratio criterion has no rounding floor, and none is added here.

## Limits

- Steady, planar 2D, one-way coupling: no buoyancy (Boussinesq), no axisymmetric form, no time dependence,
  radiation or `k(T)`; NumPy only, no derivatives; straight-sided triangles.
- **A cell Péclet number `rho_c |u| h / (2 k)` above 1 needs smaller cells or quadratic elements.** The linear default does not
  resolve a thin layer there, with or without SUPG. A 300 K stream over a 400 K plate falls to 282, 284, 288 and 298 K at
  cell Péclet numbers 50, 25, 12.5 and 4 and does not fall below 300 K at 2 or less; the chip's temperature rise (V6) is 24 %, 6 % and
  1.5 % too small at 32, 16 and 8. Quadratic elements give 286, 289, 294.5 and 299.9 K for the stream, so they reduce the
  undershoot but do not remove it. At cell Péclet number 1 a linear element is still 5 to 10 % off in a thin layer (V2c at 0.78 and 1.56).
- **Prefer `element_order=2` when time matters** (measured 2026-12-23, one thread; the default stays 1):

  | Case | linear: error, time | quadratic: error, time |
  |---|---|---|
  | V6 chip rise, 0.25 mm cells (flow solve 26 s) | 1.45 %, 0.55 s | 0.14 %, 1.08 s |
  | V6 chip rise, 0.5 mm cells (flow solve 4.9 s) | 6.2 %, 0.14 s | 0.43 %, 0.29 s |
  | V2c, Pe 50, 32 and 64 columns | 5.4e-2, 17 ms; 1.8e-2, 71 ms | 1.0e-2, 40 ms; 1.9e-3, 162 ms |
  | V2c, Pe 200, 16 columns, layer not resolved | 0.16, 10 ms | 0.14, 19 ms |
- `ConjugateHeatResolutionWarning`, issued once per solve, says so in two cases; the result is not changed. (1) Linear elements, a cell
  Péclet number above 1 and a temperature that changes by at least a tenth of its range inside such a cell: it names the number and
  the cell size to use. (2) A temperature more than 1 % of the range below every prescribed and ambient temperature without a heat sink, or above
  them without a heat source. A flow almost along its isotherms is not reported.
  A field outside its data does not always spoil the wall flux: in a Graetz problem at cell Péclet number 187 (3D, V2c) the field overshoots by
  1.5 % of its range and is reported, while the Nusselt number is right to 0.5 %. No warning does not mean a converged result.
- Without stabilization the solution oscillates once the cell Péclet number exceeds about 1 near a layer
  (V2c-3: `-1.80` at cell Pe 12.5).
- SUPG adds streamline diffusion only. It does not remove crosswind over- and undershoot at sharp layers, P2 SUPG
  is not monotone, and P1 SUPG loses an order where the solution has curvature at cell Péclet numbers above 1
  (V2a, V2c-2, V2c-4).
- **P2 SUPG overshoots in flat cells at a temperature step across a stream along their long side.** In a heated
  channel (inlet 300 K, walls 310 K, Poiseuille flow along the cells) it rises above 310 K at the inlet corner by 28 to
  58 % of the range with wall cells of aspect 1:50 to 1:2000 in 2D, and by 67 % at 1:100 in 3D; at 1:20 it does not.
  The SUPG parameter takes the streamline length, far larger than such a cell's height. The resolution warning (2)
  then says that the extreme lies in a cell more than 20 times longer along the flow than its height and advises
  `element_order=1`, `stabilization="none"` or cells of aspect 1:20 or less, not quadratic elements. P1 stays at
  310.00 K in all these cases; P2 without stabilization at 310.00 K in 2D and 310.79 K (7.9 %) at 1:100 in 3D. With
  the stream oblique to flat cells (1:50, 5° to 90°) a step at the inlet is missed by 4 to 17 % of the range with P1
  and P2, stabilized or not (crosswind spreading, the usual advice); the warning reports it. Two changes of the SUPG
  parameter were tried and not adopted (2026-12-24): each removed the overshoot but lost accuracy elsewhere, on
  isotropic cells or in outflow layers on cells long along the flow.
- P1 SUPG with an outlet flux condition loses the order at the outlet (A1 and its post hoc check). P1 SUPG is
  nodally exact for a 1D layer only away from insulated edges parallel to the flow (C1).
- `solve_navier_stokes`'s do-nothing outlet does not admit developed channel flow. The flow deviates within about
  two channel heights of the outlet (B2). Give a developed outlet the traction of the developed flow (B1).
- Boundary data are scalars per tag (no callbacks).
- The isothermal-wall Nusselt number 7.54 is not checked: conduction along the channel changes the limit with the
  Péclet number, which needs a Péclet-dependent reference.
