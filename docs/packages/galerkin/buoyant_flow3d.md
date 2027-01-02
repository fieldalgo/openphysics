# Buoyant flow in 3D: steady laminar natural convection (Boussinesq)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/buoyant_flow3d.md)

[Documentation home](../../README.md)

`galerkin.buoyant_flow3d.solve_buoyant_flow_3d` solves steady natural convection on tetrahedra: a fluid that moves
because its temperature changes its weight, together with heat conduction in solid regions. It is the 3D counterpart
of [`galerkin.buoyant_flow`](buoyant_flow.md) (2D), with the same names, defaults, start, stopping rule and
continuation. The flow and the temperature are solved together (two-way coupling), unlike
[`galerkin.conjugate_heat3d`](conjugate_heat3d.md), where the flow is given.

On one conforming straight-sided tetrahedral mesh in metres:

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0    (fluid regions)
    rho_c u . grad T - div(k grad T) = Q                                                       (every region)

with u = 0 in the solids and on the fluid–solid interface (no slip) and T continuous across it. rho, mu and the
isobaric expansion coefficient beta are constant per fluid region; k and rho_c per region. This is the Boussinesq
model: the density changes only in the buoyancy term, and p is the dynamic pressure (the hydrostatic rho g . x at
T_ref is not included).

```python
from galerkin.buoyant_flow3d import solve_buoyant_flow_3d
from galerkin.mesh3d import box_mesh

mesh = box_mesh(0.02, 0.02, 0.02, 4, 4, 4, "alternating")        # a 20 mm cube of air, one region: "domain"
walls = {t: (0.0, 0.0, 0.0) for t in ("x0", "x1", "y0", "y1", "z0", "z1")}
result = solve_buoyant_flow_3d(
    mesh, fluid_regions="domain",
    mass_density=1.2, dynamic_viscosity=1.8e-5, isobaric_expansion_coefficient=1 / 300,
    thermal_conductivity=0.026, volumetric_heat_capacity=1.2 * 1005.0,
    reference_temperature=300.0, gravitational_acceleration=(0.0, 0.0, -9.81),
    prescribed_velocity=walls, prescribed_temperature={"x0": 301.0, "x1": 299.0},
    solver="direct")                                  # or "gmres" (needs galerkin[amg])
result.velocity            # (n_f + e_f, 3) m/s at the P2 nodes of QuadraticMesh3D(result.fluid_mesh)
result.temperature         # (N + E,) K at the P2 nodes of QuadraticMesh3D(mesh)
result.heat                # a galerkin.conjugate_heat3d result: heat rates of the converged coupled residual
result.relative_energy_balance, result.plain_energy_balance, result.continuation, result.warnings
```

## Inputs and outputs

| Input | Meaning |
|---|---|
| `mesh`, `fluid_regions` | a `galerkin.Mesh3D` with named regions, in metres; the fluid region name(s) |
| `mass_density`, `dynamic_viscosity`, `isobaric_expansion_coefficient` | rho > 0 kg/m³, mu > 0 Pa s, beta ≥ 0 1/K: a scalar or {fluid region: value} |
| `thermal_conductivity`, `volumetric_heat_capacity` | k > 0 W/(m K), rho_c J/(m³ K) on every region: rho_c > 0 in the fluid, ≥ 0 in a solid |
| `reference_temperature`, `gravitational_acceleration` | T_ref (K) and g, a 3-vector in m/s² such as (0, 0, −9.81) |
| `prescribed_velocity`, `traction` | as `galerkin.navier_stokes3d`, on the fluid sub-mesh's face tags; a fluid face with neither is open (zero traction); the tag `"interface"` is reserved for the no-slip fluid–solid interface |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | as `galerkin.conjugate_heat3d` with `element_order=2`, on the whole mesh; `prescribed_temperature` takes {face tag: K} and {P2 dof index: K}; `convection` takes {tag: (h, T_ambient)} |
| `body_force_density` | an extra force N/m³ on the fluid besides the buoyancy: a constant 3-vector or a callable of (n, 3) points |
| `stabilization` | `"supg"` (default) or `"none"`, on the temperature |
| `initial` | an earlier `BuoyantFlow3DResult` on the same mesh and fluid regions to start from |
| `continuation_steps`, `newton_iterations` | the largest number of gravity steps (default 8) and Newton iterations per step (default 30) |
| `solver` | `"direct"` (sparse LU) or `"gmres"` (flexible GMRES with a block preconditioner; needs PyAMG, `galerkin[amg]`) |

| Result field | Meaning |
|---|---|
| `fluid_mesh`, `fluid_nodes` | the fluid regions' sub-mesh (`region_submesh_3d`, interface tag `"interface"`) and the index in `mesh` of each of its vertices |
| `velocity`, `velocity_edges` | (n_f + e_f, 3) m/s at the P2 nodes of the fluid sub-mesh: its vertices, then the midpoints of `velocity_edges` |
| `pressure` | (n_f,) Pa at the fluid vertices, the dynamic pressure |
| `fluid_parts` | one mapping per face-connected part of the fluid: `regions`, `nodes` (fluid vertex indices), `enclosed` |
| `temperature`, `edges` | (N + E,) K at the P2 nodes of the whole mesh, the Newton solution itself |
| `heat` | a `galerkin.conjugate_heat3d.ConjugateHeat3DResult` with that temperature and the heat rates (W) of the converged coupled residual |
| `temperature_agreement` | max\|T − T_block\| / range(T), T_block a temperature-block solve at the converged velocity |
| `relative_energy_balance`, `plain_energy_balance` | the two energy balances (see [Energy balances](#energy-balances)) |
| `newton_residuals` | the normalized residual after every Newton step of the last continuation step, in the rows' own scale |
| `continuation`, `continuation_requested` | one entry per step tried (fraction of g, Newton iterations, final residual, converged, stalled linear solves); the step limit asked for |
| `rayleigh_number` | the estimate g beta dT L³ / (nu alpha) per fluid region (dT its temperature range, L its extent along g) |
| `peclet_number` | the cell Péclet number per tetrahedron |
| `warnings` | strings (see [Warnings and refusals](#warnings-and-refusals)) |
| `stopped_at_rounding` | whether the last Newton stopped at the rounding level of its terms rather than at the tolerance |

Arrays are read-only. Units are in `result.units`.

## Discretization and solve

- **Spaces.** Velocity P2 and pressure P1 (Taylor–Hood) on the fluid sub-mesh; temperature P2 on the whole mesh.
  The flow terms are `galerkin.navier_stokes3d`'s; the heat terms, their SUPG stabilization and the boundary
  conditions are `galerkin.conjugate_heat3d`'s with `element_order=2`. A P1/P1 pair is not offered.
- **Buoyancy.** The Boussinesq body force −rho beta (T − T_ref) g acts on the fluid's momentum rows; T_ref changes
  only the dynamic pressure in a closed or fixed-flux domain.
- **SUPG.** With `stabilization="supg"` the SUPG parameter tau is evaluated at the current iterate and not
  differentiated; with `"none"` the Newton matrix is exact.
- **Newton.** One monolithic system in (u, p, T) for every fluid part together with the temperature of the whole
  mesh, solved by Newton's method with the full Jacobian: the convection, the buoyancy's dependence on T and the heat
  advection's dependence on u.
- **Start.** Newton starts from the prescribed velocities at rest, zero pressure, and every free temperature at the
  mean of the prescribed temperatures in its connected component (a component with none: the mean ambient
  temperature of its convection conditions). `initial=` starts from an earlier result instead.
- **Stopping rule.** It is the 2D engine's, shared through `galerkin._rounding_floor.rounding_stop`. Each group of
  rows (a fluid part's momentum rows, its continuity rows, the free temperature rows) is measured as max\|r\| over the
  largest row scale, the size of the row's terms. Newton converges when this residual in the rows' own scale reaches
  1e-10. A second, floored scale is at least 100 eps / 1e-10 times the same terms at the absolute temperature level
  (temperatures in kelvin sit at that level). Newton stops at rounding only when the floored residual is at 1e-10,
  every group still above 1e-10 in its own scale is within 1 eps of its terms' absolute size, and the own residual
  has stalled (it falls by less than half in an iteration). When `newton_iterations` are used up, the last state
  needs the same stall: a state whose residual is still falling is not a rounding stop, and that attempt is not
  converged. `stopped_at_rounding` says which stop it was. A step that has not reduced its residual 1000-fold after
  10 iterations stops early.
- **Converged velocity and temperature.** At full gravity a state that meets the stopping rule is also judged as in
  the 2D engine (`galerkin._buoyant_flow_stop`): the error that the last solve's factors estimate must be below 1e-8
  of each fluid part's largest speed and of the temperature range, else Newton goes on. A larger estimate is accepted
  only where it no longer halves and is within what the rows' rounding does to the solution, or where the speed or
  the range is itself only rounding. When the iterations run out, or three states in a row bring no smaller
  estimate, the best state is returned if its estimate is at most 1e-4; otherwise no result is returned and the
  error says that the velocity or the temperature is not converged. The smaller fractions of a gravity ramp are not
  judged; a start from `initial=` that already meets the rule is. The rows' rounding is taken from their terms as
  they are formed (the buoyancy from T − T_ref, the heat rows from T minus the mean prescribed or ambient temperature) and from
  the unknowns as stored: the absolute temperature level enters only through the stored temperatures, whose rounding
  a solve returns as it is. Taken as a rounding of the rows instead (the 2D engine's terms), that level read 2.05 of
  the speed and 0.27 of the temperature range on the air cube of [Rounding](#rounding) at Ra 2.8e5, where Newton went
  on to 1.3e-5 and the temperature's estimate settled at 3.7e-4. With `solver="gmres"` the estimates are FGMRES
  solves with the last Newton matrix, to that solve's tolerance. Where the estimate's own solve stalls, the state is
  not judged and Newton goes on; where only a solve for what rounding does stalls, the estimate stands but the state
  is not accepted. After a stalled Newton linear solve the best judged state is returned if its estimate is at most
  1e-4. If no state was judged, the error names the stalled estimate and advises `solver="direct"` or a start at a
  lower Rayleigh number. With every estimate solve forced to stall, the air cube at Ra 2.7e5 and 1e-9 K was accepted
  4.7e-3 off, where the warning states 8.6e-5, while a stall was taken as convergence; it is now refused. The
  measured cases:

  | Case (gmres, n = 2, 300 K) | No forcing | Estimate solves stall | After 1 / 5 estimates | Rounding solves stall |
  |---|---|---|---|---|
  | air, wall flux, Ra 2.7e5, 1e-9 K | 3.8e-6 off (stated 8.6e-5) | refused, names the estimate | refused | 3.8e-6 off |
  | water, wall flux, Ra 1.5e5, 1e-9 K | 1.2e-7 off (stated 8.9e-5) | refused, names the estimate | 7.4e-6 / 2.2e-8 off | 1.4e-7 off |
  | air, side heated, Ra 2e5, 1e-9 K | refused (linear solve) | refused (linear solve) | refused (linear solve) | refused (linear solve) |

  The last case never reaches an estimate, because its Newton linear solve stalls first. A start from `initial=`
  that already meets the rule, with the estimate forced to stall, is refused the same way.
- **Continuation.** If Newton does not converge at full gravity, gravity is ramped: g/2^(n−1), …, g/2, g, each step
  started from the last (`continuation_steps=n`, default 8).
- **Nothing to drive the flow.** In a fluid part where gravity times beta is 0, with no body force, no traction
  and every prescribed velocity zero, the velocity and pressure are set to exactly 0 after each Newton step (the 2D
  engine's hook, with beta added): u = 0, p = 0 solve those rows exactly, and the round-off a step leaves there
  (about 1e-24 m/s) is below what its rows' own scale, itself round-off, can judge. Gravity 0 or beta 0 then solves
  as conduction.
- **Failure.** When no path converges at full gravity, `BuoyantFlow3DConvergenceError` is raised; its message and its
  `fraction`, `residual` and `path` say how far gravity got. With several fluid parts it names the part with the
  largest residual; where the residual was met but the velocity or the temperature did not converge, it says so with
  the estimate. When Newton converged but, with `solver="gmres"`, an iterative solve of the checks after it (the
  temperature agreement, the conduction heat) did not, `BuoyantFlow3DCheckError` (a `BuoyantFlow3DConvergenceError`
  with `fraction` 1.0) is raised and advises `solver="direct"`. No result is returned.
- **Linear solves.**
  - `solver="direct"`: sparse LU (COLAMD) of each Newton matrix and one refinement step.
  - `solver="gmres"`: flexible GMRES (restart 50, at most 1,000 iterations, zero start) to the inexact-Newton
    tolerance of `galerkin.navier_stokes3d`, max(1e-12, min(1e-4, 1e-2 r)) after a normalized residual r. The
    preconditioner is block Gauss–Seidel, lower triangular in the order (u, p) then T (Kirby and Mitchell,
    arXiv:1706.01346). Per fluid part, the `navier_stokes3d` block upper-triangular preconditioner is applied once: the
    least-squares commutator for the pressure and, for the velocity, the two-level cycle of
    `velocity_block="two_level"` (block Gauss–Seidel sweeps and a P1 vertex coarse correction by one
    smoothed-aggregation V-cycle). Then the temperature block (conduction, advection and SUPG) gets one
    smoothed-aggregation V-cycle with two symmetric Gauss–Seidel sweeps before and after on every level, its right
    side updated by the T–u coupling. The coupling of the momentum to T above the diagonal is not used. Continuity
    rows are weighted as in `navier_stokes3d`, heat rows by max\|F\| / max\|A_T\|. The nonlinear stopping rule is the
    same as with `"direct"`. A linear solve that reaches the cap ends its Newton attempt as not converged; gravity
    continuation then goes on, the stall is counted in `continuation`, and the accepted last step is never one whose
    linear solve stalled. If every path fails, the error names the stall and advises `solver="direct"` or a start at a
    lower Rayleigh number, naming stretched cells where there are some. Without PyAMG, `AMGUnavailableError`.
- **Heat rates.** `heat` is built from the converged coupled residual, with no separate heat solve.
  `temperature_agreement` compares the Newton temperature with a temperature-block solve at the converged velocity
  (with `"gmres"`, FGMRES with the temperature V-cycle to 1e-12).
- **Separate fluid parts.** Each face-connected part of the fluid gets its own flow block, pressure gauge and
  residual scale; the temperature stays one field. An enclosed part (velocity prescribed on its whole boundary) holds
  one pressure node during the solve, and its pressure is then shifted to zero mean over that part; pressures of two
  enclosed parts cannot be compared. An enclosed part's prescribed velocity must carry zero net flux.

## Energy balances

Taylor–Hood's velocity is divergence-free only against P1 functions, so the P2 temperature's advection carries a
term −∫ rho_c T div u that is not zero pointwise. The result gives the balance both with and without it. Both are
divided by the same gross heat: half the sum of the absolute generated, reaction, prescribed-flux and convective
rates per dof and of the enthalpy flows through the exterior faces, plus \|∫ rho_c T div u\|. The enthalpy flows
and the divergence term in the gross heat are measured from a level inside the solution's own range, the mixed
mean temperature of the fluid entering (the fluid's mean temperature when none enters). Measured from 0 K they would
grow with the zero of temperature: a through-flow at 300 K would then hide its imbalance. Both balances are the same
whatever the zero of temperature (the weak-inflow cube below: 0.1698 at 0 K and at 300 K).

- `relative_energy_balance` = \|heat in − enthalpy out − (−∫ rho_c T div u)\| / gross heat. It is the discrete
  identity of the solved equations and closes to about the Newton tolerance on any mesh (the registered bound is
  1e-8), but only by counting −∫ rho_c T div u. It checks the solve, not the mesh.
- `plain_energy_balance` = \|heat in − enthalpy out\| / gross heat, without the divergence term. It is what a reader
  of wall heat rates sees: a mismatch here means the wall heat rates are off by about that share. It falls with mesh
  refinement. Above 1e-2 (`PLAIN_BALANCE_WARN`) it is warned.

The case: an air cube of 20 mm, the wall x0 heated by the flux k · 10 K / L, the wall x1 held at 300 K = T_ref,
Ra 1e5, SUPG. The heat out (the reactions) exceeds the heat in (the prescribed flux) by:

| n | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| heat out over heat in, minus 1 | 68 % | 10.9 % | 3.1 % | 1.2 % | 0.66 % |
| `plain_energy_balance` | 0.33 | 9.2e-2 | 2.9e-2 | 1.2e-2 | 6.5e-3 |

while `relative_energy_balance` stays at 3e-10 or below. With a weak through-flow (the same cube, z0 an inlet held at
T_ref with a profile of peak 0.01 m/s, z1 open) `plain_energy_balance` is 0.1698 at n = 2 and 0.0239 at n = 4, the
same at 0 K and at 300 K, and warned. Without SUPG it is nearly the same (74 % at n = 2). Two
held walls whose problem is symmetric about the centre cancel the divergence term (to 1e-15), whatever T_ref is,
which is why the side-heated cavities do not show it.

`heat.velocity_divergence_heat_rate` is the term itself (W), `heat.exterior_enthalpy_outflow` the enthalpy
leaving through the exterior faces and `heat.outward_enthalpy_flow` the same per face tag.

## Warnings and refusals

Warnings (strings in `result.warnings`; each starts with the prefix shown):

| Prefix | Fires when |
|---|---|
| `plain energy balance:` | `plain_energy_balance` exceeds 1e-2 (`PLAIN_BALANCE_WARN`): the wall heat rates are off by about that share; the message advises refining the mesh |
| `hydrostatic load:` | the momentum rows' scale is more than 1e4 (`HYDROSTATIC_RATIO`) times the flow's own viscous and convective terms, as when a load the pressure balances (a uniform body force such as rho g) fills it. The message states the possible velocity error, about 1e-10 times that ratio |
| `inflow without temperature:` | fluid enters through a fluid boundary tag that has no `prescribed_temperature` (inflow above 1e-9 of the largest boundary throughput); the message gives the inflow in m³/s, its share of the flow through the tag and of all entering fluid |
| `open boundary:` | fluid boundary faces have neither `prescribed_velocity` nor `traction`; the message gives their count and tags |
| `non-Boussinesq:` | beta · max\|T − T_ref\| over the fluid exceeds 0.1 |
| `rounding limits the resolution:` | the heat rows' rounding floor exceeds 1e6 times their own scale and the inputs hold a temperature difference (different prescribed or ambient temperatures, a flux or a source); it states that the velocity can be wrong by at least about eps T0 / dT, or 10 x eps T0 / dT after a stop at x eps of the terms above 0.5 eps (T0 the largest \|T\|, dT the temperature range) |
| `turbulence likely:` | a fluid region's Rayleigh estimate exceeds 1e8 |
| `cells across:` | in a fluid part, a passage blocked by the mesh or fewer than 1.5 cells across the gap between facing no-slip walls (the fluid-solid interface among them): the text of galerkin.stokes3d's `CellsAcrossWarning`, once per part (named when there are several) |
| `temperature outside its data:` | the solved temperature falls below the lowest or rises above the highest prescribed or ambient temperature where no source or inward flux allows it: a layer is not resolved (the 2D engine's rule and galerkin.conjugate_heat's words) |
| `at rest above onset:` | a fluid region heated from below (the volume mean of grad T · g is positive) has a Rayleigh estimate above its onset, `CLOSED_BOX_ONSET` at its width over its height where the region is an axis-aligned box with gravity along an axis and a no-slip wall on every face of its border (A = 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4: 201,250, 17,181, 5,637, 3,393, 2,674, 2,077, 1,847, 1,761; measured with this engine by bisection on the sign of the smallest real eigenvalue at the conduction state, corrected by the cube's mesh factor; read log–log between them, the end values outside; on six other square shapes the reading was 1.0 to 6.6 % above their own measured onsets; a box of unequal widths lies between the table at its narrower width, U, and at its wider, L (on six such boxes their own onsets all lay between): above U it is warned, and between L and U the engine measures the onset on the solved mesh at the rest state (one eigenvalue solve, the smallest gravity fraction s at which the Jacobian at rest is singular) and warns above it; the onset is not measured above 68,981 unknowns or with more than one fluid region, and the rest is then warned; on a mesh with fewer than 4 cells along g (the height over the volume-weighted mean edge length, so that a mesh refined in one place is counted by its coarse bulk) it is also measured on the mesh split into eight and the two are extrapolated with order 3.5, from 1.8 cells along g (below that neither onset is read and the rest is warned) (the cube's own onset is 1.14 times the fine one at 3 cells and 1.55 at 2, and the extrapolation gives it within 0.4 %); where the split mesh is too large to solve, the mesh's own onset bounds it: a coarse mesh raises its onset by at most the cube's factor at the cells across the region's smallest extent (1.55 at 2 cells, 1.14 at 3, 1.05 at 4), so a rest below that onset over the factor is noted as `I-REST-BETWEEN-ONSETS`, a rest above the mesh's own onset is warned, and one in between is warned as not measured; where a face of the fluid across g is not held at a temperature (a flux, a convection, or a solid between it and a held face), the band's lower bound is 0.68 of the held one (the lowest ratio measured, not a bound), and 0.40 where neither is (the layer's 1296 and 720 against 1708), and the onset measured on the mesh, with its own boundary rows, decides above it), else the unbounded layer's 1708, and either max\|u\| L / alpha < 1 or a conductance (the wall heat over the area-mean temperature difference of the region's two faces across g) at most 1 % above that of a beta = 0 conduction solve where a rest state exists (one-sided: below it is a coarse mesh's spurious flow; the conductance, not the heat, because with a heat flux held the wall heat is that of conduction whatever the flow does) (that solve's buoyancy curl-free: the volume mean of \|grad T × g\| at most 1e-6, `REST_CURL`, of that of \|grad T · g\|; a layer heated from below gives 2.1e-14, a side-heated or corner-cooled box about 1); the message gives the kick recipe (a one-roll `body_force_density` of the size rho beta dT \|g\|, then that result as `initial=`) |
| `rest between onsets:` | a closed box of unequal widths at rest with a Rayleigh estimate between the table at its wider and its narrower width, and below the onset measured on its own mesh: the rest state is stable on this mesh; a finer mesh lowers the onset, so a rest this close to it may move there (not a defect of the solve; `simcase` reports it as information) |
| `thermal layer under-resolved:` | a fluid region with a Rayleigh estimate above 1e3 has a wall cell thicker than c δ, with δ = L Ra^(-1/4) and c = 2.6674 (`THERMAL_LAYER_FACTOR`, calibrated by G13). A wall cell's thickness is h_n = 3V/A of each fluid tetrahedron with a face (of area A) on a wall held at a prescribed temperature or with convection; the message gives δ and the largest h_n. It does not catch every mesh whose wall heat is off: on the G13 test set two meshes 2.4 % and 3.0 % low stayed silent (see [Validation](#validation)). Not raised where the beta = 0 conduction field falls along g and is curl-free (a stable layer heated from above) |

A stop at rounding below the level of the rounding warning is recorded in `stopped_at_rounding` only, with no
warning.

Refusals (`ValueError` unless stated), each naming the input:

- a mesh that is not a `galerkin.Mesh3D` with named regions (the message points to the 2D engine); a `solver` other
  than `"direct"` or `"gmres"`; a `stabilization` other than `"supg"` or `"none"`;
- the face tag `"interface"` on the mesh, or in `prescribed_velocity` or `traction`; a tag in both
  `prescribed_velocity` and `traction`; a tag that is not a face tag of the mesh or of the fluid boundary; a condition
  that is not a mapping;
- `continuation_steps` or `newton_iterations` not an int ≥ 1; a gravity that is not a finite real 3-vector; text
  quantities (`TypeError`, SI numbers only);
- rho ≤ 0 or mu ≤ 0 in a fluid region, beta < 0, rho_c < 0, rho_c = 0 in a fluid region; a convection entry that is
  not an (h, T_ambient) pair or has h < 0;
- an `inward_heat_flux` or `convection` on faces held at a prescribed temperature (checked by faces, not tag names);
- two walls with different prescribed temperatures that meet on an edge: the dofs there get two temperatures. The
  message names three ways out: give them the same temperature, heat one of them by `inward_heat_flux` or
  `convection` instead, or retag the boundaries so that the two temperatures do not share an edge;
- prescribed temperatures by dof index on both ends of an exterior edge without its midpoint dof;
- a connected component with neither a prescribed temperature nor a positive convection coefficient;
- fluid parts that share a vertex or an edge but no face (the message names the point); a net flux through an
  enclosed fluid part; a fluid tetrahedron with all four vertices on the fully prescribed velocity boundary (split it);
- an `initial` that is not a result on the same mesh and fluid regions;
- more unknowns than the solver's limit: 68,981 for `"direct"` (`MAX_DIRECT_UNKNOWNS`) and 154,457 for `"gmres"`
  (`MAX_ITERATIVE_UNKNOWNS`), set by G10;
- "rounding refuses this solve": eps T0 / dT above 1e-3 (`RESOLUTION_LIMIT`) when the rounding warning would fire
  (see [Rounding](#rounding)).

## Validation

`tests/galerkin/test_buoyant_flow3d.py`, `tests/galerkin/test_buoyant_flow3d_gmres.py` and
`tests/galerkin/test_crosscheck_skfem_buoyant_flow3d.py` hold the checks that run in the test suite; the long rows
are in `studies/buoyant_flow3d.py`. The criteria were registered before the code; bounds are kept as registered.
Cases are nondimensional unless stated: the unit cube, L = 1, k = rho_c = rho = 1, mu = Pr = 0.71, beta = 1e-3,
\|g\| = Ra Pr / beta along −z, T_ref = 1/2, `box_mesh` with n cells per side and the fluid's corner tetrahedra split.
The side-heated cube has T = 1 at x = 0, T = 0 at x = 1 and the other walls adiabatic, all no-slip. The coupled
system has about 4(2n + 1)³ + (n + 1)³ unknowns (about 20,000 at n = 8, 65,000 at n = 12 and 149,000 at n = 16).
The rows from n = 6 up ran with `studies/buoyant_flow3d.py`, one row per process and one BLAS thread
(`OPENBLAS_CORETYPE=Haswell`), on a Linux machine with 4 vCPUs and 15 GiB; their lines are in
`studies/buoyant_flow3d_results.jsonl`, and [Long rows](#long-rows) gives the tables.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| Independent values | scikit-fem, the same discretization, written and stored before this engine existed: the manufactured case at n = 4 with oblique gravity, and the side-heated cube at Ra 1e4, n = 4, plain Galerkin and SUPG | max\|difference\| / range ≤ 1e-9 for u, p, T and the hot and cold heat rates | ≤ 1.2e-11 |
| G1 orders, fluid only | manufactured (u, p, T) with buoyancy coupling, n = 2, 4, 8 | last pair: L2 of u, T ≥ 2.8; H1 of u, T ≥ 1.8; L2 of p ≥ 1.8 | u L2 3.04, u H1 1.90, T L2 2.98, T H1 1.83, p L2 2.89 |
| G1 orders, fluid + solid layer | the same with a solid above z = 1/2 (k_s 4, rho_c 0), both stabilizations | as above | u L2 2.68, u H1 1.60 (gates 2.8, 1.8): registered, not met; T 3.08 and 1.91, p 3.01 met |
| G2 conduction limit | beta = 0 and g = 0; a slab and a two-layer fluid–solid slab against their closed forms, n = 2 | T within 1e-10; max\|u\| ≤ 1e-12 alpha/L; `temperature_agreement` ≤ 1e-8 | T ≤ 5.1e-15 |
| G3 flow limit | beta = 0 with a driven lid, n = 3, against `solve_navier_stokes_3d` | u, p within 1e-9 of their scales | u 1.25e-10, p 1.99e-10 |
| G9 units | the side-heated cube at Ra 1e4, n = 2, in SI (air) and nondimensional | u, T, p, Nu within 1e-9 | ≤ 5e-14 |
| G11 `"gmres"` against `"direct"` | the G1 cases, the side-heated cube at Ra 1e3, 1e4, 1e5, n = 4; the two-gap case (two fluid gaps and a solid wall, 3 × 3 × 3 cells) | final residual ≤ 1e-10; fields within 1e-7 | ≤ 4.3e-13 (iterations below) |
| G11 at n = 8 | the side-heated cube at Ra 1e3, 1e4, 1e5, n = 8 | as above | final residual ≤ 1.0e-11; fields ≤ 2.9e-10, met |
| G11 growth | mean FGMRES iterations per linear solve of the side-heated cube | it(n = 16) / it(n = 8) ≤ 1.5 at Ra 1e4; it(Ra 1e5) / it(Ra 1e3) ≤ 3 at n = 12 | 280.8 / 123.4 = 2.28: registered, not met; Ra 1e5 at n = 12 did not converge (a linear solve at the 1,000 cap, true relative residual 3.9e-10 against 1.5e-12): registered, not met |
| G12 Newton | the side-heated cube at Ra 1e4, `"none"`, n = 2 | r_k+1 ≤ 100 r_k² for r_k ≤ 1e-2 (pairs with r_k+1 ≥ 1e-14) | quadratic; with the buoyancy block left out of the Jacobian the rule breaks or Newton does not converge |
| G14 (a) | the temperature V-cycle replaced by the identity, the side-heated cube at Ra 1e4 | ≥ 3 times the mean iterations of the working preconditioner, at n = 8 | n = 4: ratio 3.40; n = 8: 8.10, met (working 123.4; with the identity two linear solves reached the 1,000 cap and Newton did not converge, counted as 1,000; over its solves before the error, 540.9, ratio 4.38) |
| G14 (b) | the (u, p) block preconditioner replaced by the identity, n = 2, Ra 1e4 | reaches the 1,000-iteration cap | reaches it |
| G18 (a)–(d) | a wall at 293.15 K with convection to 293.15 K; 1e-6 K at 300 K against the scaled nondimensional case; convection only at 310 K and 290 K; every temperature + 300 K | (a) floored residual ≤ 1e-10 and max\|u\| L / alpha ≤ 1e-10; (b) within 1e-6; (c) `relative_energy_balance` ≤ 1e-8; (d) u, T − T_ref, p and heat rates within 1e-9 | all four met |
| G7 onset | the cube heated from below with rigid adiabatic sides: the Rayleigh number at which the smallest real eigenvalue of J x = λ M x at the conduction state changes sign | within 1 % of Ra_c = 3389 (Puigjaner et al.) at n = 12 | n = 12: 3392.0 (0.09 %), met; n = 2, 3, 4, 6, 8: 5263, 3852, 3569.5, 3433.0, 3404.2, converging from above |
| G4 side-heated cube | Ra 1e3, 1e4, 1e5 at n = 8 to 24 | at n = 24, hot-wall Nu within 0.3 % of the range Lo et al. to Tric et al.; the last difference at most half the one before | no n = 24 row converged (Ra 1e3: a linear solve at the 1,000 cap at g/128 after 49 min; Ra 1e4: not run, predicted over 3 h; Ra 1e5: a linear solve at the cap at g/128 after 51 min): registered, not met at all three; [Long rows](#long-rows) |
| G5 heat identity | an asymmetric cube with a solid block (x > 3/4, k 5, rho_c 0) holding a heated patch, walls at 1 and 0.3, Ra 1e4 | the discrete identity within 1e-8 of the gross heat | n = 8: 3.0e-14, n = 12: 4.6e-12, met |
| G6 3D against 2D | the cube with slip front and back walls at Ra 1e4 against the 2D engine at h = 1/64 (Nu 2.24481) | Nu within 0.5 % at the finest n | n = 8, 12, 16: 0.17 %, 0.036 %, 0.012 % (Nu 2.24455 at n = 16), met |
| G10 size | the side-heated cube at Ra 1e4, n = 12 to 24 | reported: memory, time; sets the size limits (the largest size measured within 13 GiB and 60 min) | limits 68,981 (`"direct"`, n = 12) and 154,457 (`"gmres"`, n = 16); n = 20 `"gmres"` did not converge; table below |
| G13 thermal-layer warning | calibrated on the side-heated cube at Ra 1e5 (n = 2, 6, 12 and a wall-graded n = 8); tested on n = 4, 8, a tangentially refined n = 8 and the cube heated from below at Ra 2e4 | no silent bad mesh (Nu more than 2 % off) on the test set | c = 2.6674; n = 8 (3.0 % low) and the tangential mesh (2.4 % low) silent: registered, not met; from below only n = 6 solved (table below) |
| Warnings | at rest above onset (Ra 1e4 from below warned; Ra 1e3 from below and Ra 1e4 from above not), open faces, inflow, rounding, refusals | fire where stated, not elsewhere | as required |

FGMRES iterations per linear solve (G11; the cube and G1 cases at n = 4):

| Case | Iterations per linear solve |
|---|---|
| G1 cases | mean 33 to 36 |
| side-heated cube, Ra 1e3 | mean 63.8 |
| side-heated cube, Ra 1e4 | mean 74.6 |
| two-gap case | mean 85.4 |
| side-heated cube, Ra 1e5 | up to 569 |

A diagnosis of the preconditioner gave, as mean iterations: 11 with both blocks solved exactly, 35 with the flow
block exact, 53 with the temperature block exact, and 144 as built. The growth gates are in
[Long rows](#long-rows).

Notes:

- **G1 with a solid layer, registered, not met.** The velocity orders on n = 4 → 8 are u L2 2.68 and u H1 1.60
  against 2.8 and 1.8, with both stabilizations; the temperature and pressure orders are met. The fluid layer is half
  the height with u ∝ sin²(2πz), still preasymptotic at n = 8. The slow test holds each missed order within 0.05 of
  its recorded value, so a change either way is noticed. Post hoc, on n = 8 → 12, the orders are u L2 2.99, u H1
  1.90, T L2 3.09, T H1 1.94 and p L2 2.91 (`"none"`; `"supg"` within 0.01), all above the bounds; the registered
  n = 4 → 8 gate stays not met.
- **Independent check of the physics** (outside the test suite, on the checker's mesh): a 2D cavity extruded in z
  agrees with the 2D engine within 0.1 % at Ra 1e3 to 1e5; the side-heated cube at Ra 1e4 gives Nu 2.0519 against
  2.0542 (Tric, Labrosse and Betrouni, 2000) and 2.0537 (Lo et al., 2007), both quoted from Ravnik et al., Int. J.
  Heat Mass Transfer 51 (2008), Table 1; an oblique gravity equals the 2D engine; a change of units agrees to 4e-13.
- **Onset reference.** Ra_c = 3389 for the cube with rigid adiabatic side walls is from Puigjaner, Herrero, Simó and
  Giralt, Phys. Fluids 16 (2004) 3639.

### Long rows

**G4, the side-heated cube.** Hot-wall Nu from the residual-based heat rates; n = 8 and 12 with `"direct"`, n = 16 to
24 with `"gmres"`. The reference range is Lo et al. to Tric et al.: [1.0700, 1.0710] at Ra 1e3, [2.0537, 2.0542] at
Ra 1e4 and [4.3329, 4.3371] at Ra 1e5.

| n | unknowns | Ra 1e3 | Ra 1e4 | Ra 1e5 |
|---|---|---|---|---|
| 8 | 23,153 | 1.07050 | 2.04728 | 4.20805 |
| 12 | 68,981 | 1.07095 | 2.05318 | 4.31206 |
| 16 | 154,457 | 1.07104 | 2.05441 | did not converge (a linear solve at the 1,000 cap at g/128, 16 min) |
| 20 | 292,253 | 1.07107 | did not converge (a linear solve at the cap at g/4, 113 min) | did not converge (a linear solve at the cap at g/32, 67 min) |
| 24 | 495,041 | did not converge (a linear solve at the cap at g/128, 49 min) | not run: n = 20 did not converge and took 113 min; predicted over 3 h | did not converge (a linear solve at the cap at g/128, 51 min) |

G4 is registered, not met at all three Rayleigh numbers: no n = 24 row converged, and a row that does not solve is
a miss. The `"gmres"` iterations grow with n until a linear solve reaches the 1,000-iteration cap (see G11 below);
at Ra 1e5 that happens from n = 16. Where rows converged, Ra 1e3 is within the range at n = 8 and 12 and above it by
0.004 % at n = 16 and 0.006 % at n = 20 (1.07107), with differences 8.8e-5 (n = 12 → 16) and 2.6e-5 (16 → 20); Ra 1e4 is 0.31 % below the
range at n = 8, 0.025 % below at n = 12 and 0.010 % above at n = 16 (2.05441); Ra 1e5 is 0.48 % below 4.3329 at
n = 12, its finest converged mesh.

Reported with the same rows: the cold-wall Nu equals the hot-wall Nu within 3.1e-14 of it on every row; the
gradient-based hot-wall Nu at the finest converged n is 1.0713 (Ra 1e3, n = 20), 2.0665 (Ra 1e4, n = 16) and 4.5439
(Ra 1e5, n = 12), against 1.0711, 2.0544 and 4.3121 from the residual; the mid-plane Nu (not judged) 1.0701, 2.0533
and 4.3159. The largest velocities on the Fusegi lines, over the scale sqrt(Ra Pr) alpha / L, at the same rows: u
on x = y = 1/2 0.1326, 0.1983, 0.1417 and w on y = z = 1/2 0.1329, 0.2217, 0.2533, against Fusegi et al. 0.1314,
0.2013, 0.1468 and 0.1320, 0.2252, 0.2471. The 2D engine's square (2.24481, h = 1/64) is 9.3 % above the no-slip
cube at Ra 1e4 (2.05441, n = 16); the literature has the 2D value about 9 % higher.

**G10, size.** The side-heated cube at Ra 1e4, each row alone on the machine. Peak memory is the process's resident
peak.

| n | solver | unknowns | peak memory | wall time | outcome |
|---|---|---|---|---|---|
| 12 | `"direct"` | 68,981 | 6.06 GiB | 20.0 min | converged |
| 16 | `"direct"` | 154,457 | about 22 GiB predicted | — | not run: from n = 8 to 12 the memory grew as the unknowns to the power 1.6 |
| 12 | `"gmres"` | 68,981 | 1.26 GiB | 4.2 min | converged |
| 16 | `"gmres"` | 154,457 | 2.71 GiB | 10.6 min | converged |
| 20 | `"gmres"` | 292,253 | about 4.1 GiB at 44 min (the row raised before it reported) | 113 min | did not converge: a linear solve reached the 1,000 cap at g/4 |
| 24 | `"gmres"` | 495,041 | — | — | not run: predicted over 3 h, as n = 20 took 113 min and did not converge |

The limits follow as registered, the largest size measured within 13 GiB and 60 minutes: 68,981 unknowns for
`"direct"` and 154,457 for `"gmres"`. For comparison, Ra 1e3 at n = 20 converged with `"gmres"` in 24.5 minutes
and 5.04 GiB. The first `"direct"` n = 12 run shared the machine with other processes (21.9 min, 5.98 GiB); the
table gives the run alone.

**G11, iterations.** Mean (largest) FGMRES iterations per linear solve of the side-heated cube:

| n | Ra 1e3 | Ra 1e4 | Ra 1e5 |
|---|---|---|---|
| 8 | 109.8 (152) | 123.4 (215) | 136.0 (389; the first full-gravity solve from rest stalled at the cap, then continuation converged) |
| 12 | 156.0 (225) | 216.7 (421) | did not converge |
| 16 | 416.3 (748) | 280.8 (654) | did not converge |
| 20 | 418.3 (847) | did not converge | did not converge |

Both growth gates are registered, not met: it(n = 16) / it(n = 8) at Ra 1e4 is 2.28 against 1.5, and Ra 1e5 at
n = 12 did not converge (amendment: a row stopped by the cap misses the gate it serves), where Ra 1e3 needed 156.0.
The iterations grow with n, as the registration predicted for the flow block, so the larger meshes stall.

**G13, the thermal-layer warning.** h_n / δ is the largest wall-cell thickness h_n = 3V/A over δ = L Ra^(-1/4); a
mesh is bad when its hot-wall Nu is more than 2 % from Tric et al. (the same meshes are bad against Lo et al.).

| Set | Mesh | Ra | Nu | off Tric | h_n / δ | bad | warned (c = 2.6674) |
|---|---|---|---|---|---|---|---|
| calibration | n = 2 | 1e5, side | 3.8377 | −11.5 % | 8.89 | yes | yes |
| calibration | n = 6 | 1e5, side | 4.0353 | −7.0 % | 2.96 | yes | yes |
| calibration | n = 12 | 1e5, side | 4.3121 | −0.58 % | 1.48 | no | no |
| calibration | wall-graded n = 8 (edge ratio 4) | 1e5, side | 4.2978 | −0.91 % | 0.98 | no | no |
| test | n = 4 | 1e5, side | 3.7116 | −14.4 % | 4.45 | yes | yes |
| test | n = 8 | 1e5, side | 4.2081 | −3.0 % | 2.22 | yes | **no** |
| test | n = 8 across, 16 along y and z | 1e5, side | 4.2337 | −2.4 % | 2.22 | yes | **no** |
| test | n = 4, 8, 12 | 2e4, below | — | — | 2.97, 1.49, 0.99 | — | — (the kicked solve did not converge) |
| test | n = 6 | 2e4, below | 2.3341 | — | 1.98 | no reference | no |
| reference | n = 16, `"gmres"` | 2e4, below | — | — | — | — | — (the kicked solve did not converge, a linear solve at the cap) |

c* = 2.9638 (n = 6), so c = 0.9 c* = 2.6674. The gate is registered, not met: two bad test meshes, n = 8 and the
tangentially refined one, are silent. The cube heated from below could not be judged: its roll start (the one-roll
body force of size rho beta dT \|g\|, solved once) did not converge at n = 4, 8, 12 or for the n = 16 reference, so no
reference Nu exists. No false alarm on the test set.

**G7, the kick bracket** (reported). At n = 12 the kicked solve has Nu 2.683 at Ra 3000 and 2.884 at Ra 3800; solved
again from it, Ra 3000 returns to rest (Nu 1.0000, at most 1.001, met; warned at rest above onset) and Ra 3800 keeps
convecting (Nu 1.1203, at least 1.01, met; no warning).

### Rounding

Temperatures in kelvin sit at an absolute level T0; a difference dT among them is resolved only to about
eps T0 / dT. The cases: the 20 mm cube, n = 2, at 300 K against the same case at 0 K.

| Case | eps T0 / dT | Velocity off the 0 K case | Outcome |
|---|---|---|---|
| air, side-heated, Ra 1e4, 1e-6 K | 6.7e-8 | 1.4e-9 | accepted, no warning |
| air, side-heated, Ra 1e4, 1e-10 K | 6.7e-4 | 6.9e-5 | accepted, warned |
| water, wall flux, Ra 1e5, 1e-10 K, 30 iterations | 6.7e-4 | 9.1e-9 (a stop at rounding after 10 iterations; 1.8e-4 after 7 before the converged-state check) | accepted, warned "at least about" |
| water, wall flux, Ra 1e5, 1e-11 K | 6.7e-3 | — | refused |
| air, side-heated, Ra 1e5, 3e-12 K | 2.2e-2 | 0.17 before the refusal existed | refused |

The resolution limit, 1e-3 of eps T0 / dT (`RESOLUTION_LIMIT`), comes from water, air and mercury cubes at 300 K
heated through a wall temperature, a wall flux, a volume source or a convection, at Ra 1e3 and 1e5 and 1e-8 to
1e-12 K: up to eps T0 / dT = 3e-3 the velocity stayed within 2.2 times the stated eps T0 / dT (7e-4 at most); from
5.8e-3 it was 3 to 24 times off. Above the limit the solve is refused; at 300 K that is a difference below about
7e-11 K. The warning's numbers are no bounds, so it says "at least about".

Used-up `newton_iterations` on a residual still falling are refused as not converged. Before that rule, 14 of 264
probe states were accepted more than
5 max(eps T0 / dT, 1e-9) off; now none is. For example, water heated by a flux at Ra 1e5 and 1e-10 K with 5
iterations was accepted 8.8e-2 off (stated 6.7e-4), and is now refused.

Near the end of the steady branch a SUPG Newton falls only linearly (about 0.6 per iteration: tau is lagged), and
the stopping rule alone read it as stalled at rounding. An independent check found the air cube (rho 1.18 kg/m³,
mu 1.85e-5 Pa s, k 0.026 W/(m K), cp 1006 J/(kg K), beta 1/300 1/K; x0 heated by k dT / L, x1 held at 300 K, T_ref
300 K) accepted 5.5e-2 off at Ra 2.8e5 and 1e-10 K, where the warning states 8.6e-4. The converged-state check (see
[Discretization and solve](#discretization-and-solve)) was registered with this gate before it was measured: the
velocity at most 3 times the error the warning states, or the solve refused. The cases: air and water, wall flux
and side heating, Ra 1.5e5 to 3e5, 1e-8 to 1e-10 K, n = 2 and 3, each against the same case at 0 K and 10 K ramped
in Ra with `initial=` (89 cases with such a reference; 12 more, at n = 2 and Ra 2.5e5 to 3e5, have none, the ramp
not converging). Met:

| | Before the check | With it |
|---|---|---|
| more than 3 times the stated error | 12 of 89 (3.1 to 93 times) | none (largest 0.53 times) |
| Ra 2.8e5, 1e-10 K | 5.5e-2 (stated 8.6e-4), 4 iterations | 1.3e-5, 30 iterations |
| Ra 2.7e5, 1e-10, 3e-10, 1e-9, 1e-8 K | 1.4e-2, 2.7e-2, 4.7e-3, 9.0e-4 | 2.0e-8, 1.1e-8, 8.5e-9, 7.5e-9 |
| refused (velocity or temperature not converged) | none | 2: side heating, n = 2, 1e-10 K, Ra 1.5e5 and 2e5 (2.7e-3 and 6.0e-3 off before) |
| refused (resolution limit) | 8 (n = 3, 1e-10 K, wall flux) | the same 8 |

The check costs iterations: these cases took 6 to 30 where they took 3 to 14.

## Limits

- **Fluid entering without a prescribed temperature.** Fluid that enters through a boundary with no prescribed
  temperature brings the temperature that the natural condition (no conductive flux) gives, not T_ref nor a value
  you chose. It is warned ("inflow without temperature:", with its share), not refused, since natural inflow at an
  open end is ordinary. Prescribe the entering temperature where it is known. In an air chimney 10 × 10 × 40 mm
  (2 × 2 × 8 cells, air with rho 1.2 kg/m³, mu 1.8e-5 Pa s, k 0.026 W/(m K), cp 1005 J/(kg K), beta 1/300 1/K, one
  wall heated by 26 W/m², the opposite one at 300 K, both ends open) the largest speed is
  0.060 m/s with the inlet left without a temperature and 0.036 m/s with 300 K prescribed there.
- **Resolution at an absolute temperature level.** Differences below 1e-3 of eps T0 / dT are refused, and those
  that the rounding warning names are resolved only to about eps T0 / dT (see [Rounding](#rounding)). Solve with
  temperatures measured from a nearby level where the inputs allow it.
- **Used-up iterations.** A Newton that has used up `newton_iterations` while its residual still falls is not
  converged: the step is rejected, and without a converging path the solve raises `BuoyantFlow3DConvergenceError`.
  Raise `newton_iterations` rather than accept such a state.
- **Hydrostatic load.** The momentum rows' convergence scale contains every term of those rows, the pressure and the
  load included. With a uniform temperature and a load that the pressure balances (the weight rho g given as
  `body_force_density`), that scale is far above the flow's own terms, and a slow flow can be accepted too early.
  This known limit is warned ("hydrostatic load:"). Lid-driven mercury cube, 0.2 m, n = 3, lid 4e-5 m/s, rho g as a
  body force: ratio 1.3e9; the warning states 1.3e-1. Before the converged-state check Newton stopped after 1
  iteration instead of 4, the velocity 6.3 % off; the check takes it on to 5 iterations and 1.5e-6 off the unloaded
  case, the rounding of rows that the load fills. The registered aim for a load-balanced scale is 1e-6 of the
  unloaded case: 1.5e-6 is above it, and that aim stays not decidable until the scale itself leaves the load out.
  The test holds 1e-5 as a post hoc regression bound, not as evidence. The scale itself is unchanged, so the
  warning stays.
  Ordinary cases (the cavities, the air cube, the chimney, the manufactured case) have ratios of 1.0 to 4.3. Leave
  the hydrostatic part out of `body_force_density`: `gravitational_acceleration` acts through beta (T − T_ref) only.
- **Two wall temperatures on one edge.** Two walls with different prescribed temperatures that meet on an edge are
  refused; the message names the ways out (the same temperature, heating one by flux or convection, or retagging so
  that they do not share an edge).
- **Convection pairs.** A convection entry is (h, T_ambient). Swapped values (an ambient temperature as h, an h as
  the temperature) are accepted silently when both are valid numbers: check the order.
- **A small balance does not prove the mesh.** With equal and opposite wall fluxes (the 20 mm air cube, x0 heated and
  x1 cooled by k · 10 K / L, one temperature dof held at 300 K on y0, Ra 1e5, SUPG) both balances close on any mesh
  (`plain_energy_balance` 2.2e-12, 2e-14, 7.9e-13 and 3.1e-13 at n = 2 to 5, no warning), while the difference of the
  area-weighted mean temperatures of the two walls is 4.044, 3.669, 3.384 and 3.242 K: 25 % larger at n = 2 than at
  n = 5, which itself still changes by 4 % from n = 4. Judge the mesh by refining it.
- **Wall heat.** `heat.heat_flux` is −k grad T at each tetrahedron's centroid. On coarse meshes wall heat read from it
  differs from the reaction-based heat rates (`heat.reaction_heat_rate`, `heat.outward_convective_heat_rate`,
  `heat.outward_prescribed_heat_rate`) that the balances use. The integral of -k dT/dn over a wall converges with the
  mesh; use the reaction heat rates (reaction_heat_rate, the per-boundary rates) for a balance.
- **Steady and laminar.** At high Ra the flow can be unsteady or have several steady solutions; Newton then fails or
  converges to one of them, depending on the start and the continuation path. No turbulence model (a Rayleigh
  estimate above 1e8 is warned).
- **Boussinesq.** Constant properties, taken at T_ref; the density varies only in the buoyancy. Large temperature
  differences are warned (beta dT > 0.1), not modelled.
- **Heated from below.** The motionless conduction state solves the equations at any Rayleigh number, and Newton
  started from rest can converge to it above onset; the result is then warned ("at rest above onset:") and the
  message gives the kick recipe.
- **Elements.** Taylor–Hood P2/P1 only; P1/P1 is not offered.
- **Size.** The limits are the largest side-heated cubes at Ra 1e4 that G10 measured within 13 GiB and 60 minutes:
  68,981 unknowns (n = 12) for `"direct"` and 154,457 (n = 16) for `"gmres"`. At n = 20 the `"gmres"` solve did not
  converge (its linear solves reached the 1,000-iteration cap) after 113 minutes; the preconditioner's iterations
  grow with n (see [Validation](#validation)), so meshes finer than n = 16 are not offered.
- **Thermal layer.** The thermal-layer warning compares only the wall cells' thickness with L Ra^(-1/4). A mesh
  whose wall cells pass it can still give a wall heat several per cent off: the side-heated cube at Ra 1e5 was 3.0 %
  low at n = 8 and 2.4 % low with 8 cells across and 16 along the walls, both without the warning (G13, registered,
  not met).
- **SUPG.** tau is lagged, so with SUPG Newton is not quadratic near convergence; it still converges to the tolerance.
