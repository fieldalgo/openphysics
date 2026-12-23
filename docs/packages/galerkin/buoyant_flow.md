# Buoyant flow in 2D: steady laminar natural convection (Boussinesq)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/buoyant_flow.md)

[Documentation home](../../README.md)

`galerkin.buoyant_flow.solve_buoyant_flow` solves steady natural convection: a fluid that moves because its
temperature changes its weight, together with heat conduction in solid regions. The flow and the temperature are
solved together (two-way coupling), unlike [`galerkin.conjugate_heat`](conjugate_heat.md), where the flow is given.

Per metre of depth, on one conforming triangle mesh in metres:

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0    (fluid regions)
    rho_c u . grad T - div(k grad T) = Q                                                       (every region)

with u = 0 in the solids and on the fluid–solid interface (no slip) and T continuous across it. rho, mu and the
isobaric expansion coefficient beta (`isobaric_expansion_coefficient`) are constant per fluid region; k and rho_c per region. mu and k may
instead follow a temperature law ([below](#temperature-dependent-viscosity-and-conductivity)). This is the Boussinesq
model: the density changes only in the buoyancy term, and p is the dynamic pressure (the hydrostatic rho g . x at
T_ref is not included).

```python
from galerkin.buoyant_flow import solve_buoyant_flow

result = solve_buoyant_flow(
    mesh, fluid_regions="air",                        # mesh: a galerkin.mesh.Mesh with named regions
    mass_density=1.2, dynamic_viscosity=1.8e-5, isobaric_expansion_coefficient=1 / 300,
    thermal_conductivity={"air": 0.026, "wall": 1.0}, volumetric_heat_capacity={"air": 1200.0, "wall": 2e6},
    reference_temperature=300.0, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "right": (0, 0), "bottom": (0, 0), "top": (0, 0)},
    prescribed_temperature={"left": 310.0, "right": 290.0})
result.velocity            # (n_f + e_f, 2) m/s at the fluid sub-mesh's P2 dofs
result.temperature         # (N + E,) K at the mesh's P2 dofs
result.heat                # the galerkin.conjugate_heat result for the converged velocity (heat rates per tag)
result.relative_energy_balance, result.continuation, result.warnings
```

## Discretization and solve

- **Spaces.** Velocity P2 and pressure P1 (Taylor–Hood) on the fluid regions' sub-mesh
  ([`region_submesh`](conjugate_heat.md), interface tag `"interface"`); temperature P2 on the whole mesh. The heat
  terms, SUPG stabilization (`stabilization="supg"`, the default, or `"none"`) and boundary conditions are
  `galerkin.conjugate_heat`'s with `element_order=2`; the flow terms are `galerkin.navier_stokes`'s.
- **Newton.** One system in (u, p, T), solved by Newton's method with the full Jacobian: the convection, the
  buoyancy's dependence on T and the heat advection's dependence on u. Only the SUPG parameter tau is evaluated at
  the current iterate and not differentiated, so with `stabilization="none"` the Jacobian is exact (quadratic
  convergence, check B8a). Converged at a normalized residual of 1e-10: each group of rows (a fluid part's
  momentum rows, its continuity rows, the free temperature rows) has max|r| over the largest row scale, the
  sum |A||x| + |b| of the row's terms. The heat and momentum scales are at least 100 eps / 1e-10 times the
  same terms at the absolute temperature level (|A_T||T|, and the buoyancy with |T| + |T_ref|). Temperatures in
  kelvin are stored at that level, so without the floor a difference of 1e-4 K between walls at 300 K compared
  rounding (eps 300 K) with |T − 300 K| and never converged. A difference ΔT at a level T0 is resolved to about
  eps T0 / ΔT: against the same case at 0 K, 1e-4 K at 300 K agrees to 5e-10 and 1e-6 K to 3e-8. The floor
  accepts only a stalled iteration, never ends a falling one (`galerkin._rounding_floor.rounding_stop`): Newton
  converges when its residual in the rows' own scale reaches 1e-10, and stops at rounding when the floored one is
  at 1e-10, every group still above 1e-10 in its own scale is within 1 eps of its terms' absolute size, and the
  own residual has stalled: the lowest of its last 3 values is above half the lowest before them (see below). When
  `newton_iterations` are used up the last state needs the same stall; a state still falling is not a rounding
  stop, and the solve (or that continuation step) is unconverged. `stopped_at_rounding` says which stop it was. The floored norm alone admits 100 eps, far above the rounding of the rows (a
  stalled residual is 0.1 to 0.25 eps of its terms): below about 3e-10 K at 300 K a slow early Newton phase,
  falling by less than half per iteration at 14 to 95 eps, counted as stalled and stopped. Before, the floored norm could end Newton while it was still falling fast, and
  with strong convection the error was up to about 1000 times larger. The velocity against the same case at 0 K,
  20 mm air square, 8 × 8, gravity scaled to Ra 1e5 (and 1e6, with continuation):

  | ΔT at 300 K | 1e-4 K | 1e-5 K | 1e-6 K | 1e-7 K | 1e-8 K | 1e-9 K | 1e-10 K |
  |---|---|---|---|---|---|---|---|
  | Ra 1e5, the floor ending a falling iteration | 2.0e-9 | 2.1e-6 | 2.1e-6 | 2.2e-6 | 1.1e-3 | 5.2e-2 | 0.63 |
  | Ra 1e5, the floor accepting a stalled one only | 2.8e-10 | 2.9e-9 | 2.3e-8 | 2.1e-7 | 2.0e-6 | 2.4e-5 | 0.24 |
  | Ra 1e5, a stalled one at the rows' rounding only | 2.8e-10 | 2.9e-9 | 2.3e-8 | 2.1e-7 | 2.0e-6 | 2.4e-5 | 2.7e-4 |
  | Ra 1e5, the same, stalled over 3 iterations (now) | 2.6e-10 | 2.7e-9 | 1.9e-8 | 2.1e-7 | 1.6e-6 | 2.5e-5 | 3.0e-4 |
  | Ra 1e6, ending a falling iteration | | | | 1.0e-4 | 5.4e-3 | 6.1e-2 | |
  | Ra 1e6, a stalled one only | | | | 5.2e-7 | 6.0e-6 | 5.9e-5 | |
  | Ra 1e6, stalled over 3 iterations (now) | | | | 5.0e-7 | 4.6e-6 | 5.7e-5 | |

  The error is now within about eps T0 / ΔT (6.7e-7 at 1e-7 K, 6.7e-4 at 1e-10 K), with or without convection;
  the 0.24 at 1e-10 K was not rounding but that early stop. With and without SUPG at Ra 3e4 to 2e5 and 1e-8 to
  3e-11 K it is 0.3 to 0.6 times eps T0 / ΔT (it was up to 1.4 at 3e-11 K), and 2.7 times at 1e-11 K. Below
  that (3e-12 K, about 50 roundings of 300 K) Newton could stop at 0.5 to 1 eps of its terms before the rows'
  rounding; the warning then says so and states at least about 10 x eps T0 / ΔT for a stop at x eps (0.21 for an
  error of 0.15 at 3e-12 K). With the stall over 3 iterations (below) Newton runs on to the rows' rounding there:
  the air square at Ra 1e5 is 0.33, 0.27 and 0.30 times eps T0 / ΔT off at 3e-11, 1e-11 and 3e-12 K (7.3e-4,
  1.8e-3 and 6.6e-3).

  The rows' rounding was first taken as 4 eps, and a stop as soon as `newton_iterations` were used up. A check
  with `newton_iterations` cut to 1 to 8 and `continuation_steps=1` found accepted states still falling, many
  times off (the velocity against the same case at 0 K, here with textbook water, unused engine oil and the air
  above, the 20 mm square, 8 × 8, heated through the left wall by a temperature (side) or by the flux k ΔT / L
  (flux), the right wall at T0):

  | case | iterations | before | now |
  |---|---|---|---|
  | oil, flux, Ra 1e5, 1e-10 K | 4 | 0.88, warned as 4.6e-2 | refused (7 converge, 2.0e-3) |
  | water, flux, Ra 1e3, 1e-10 K | 2 | 2.1e-2 | refused (3 converge, 2.9e-4) |
  | water, side, Ra 1e3, 1e-6 K | 3 | 7.2e-6, no warning | refused (5 converge, 6.2e-9) |
  | air, flux, Ra 1e5, 1e-8 K | 8 | 5.1e-4 | refused |
  | oil, flux, Ra 1e5, 1e-10 K | 30 | 0.23 (stopped at 3.9 eps after 5) | 2.0e-3 (after 7); 4.3e-4 (after 9) with the stall over 3 iterations |

  Over those three fluids, side and flux heating, Ra 1e3 and 1e5, 1e-6, 1e-8 and 1e-10 K and 1 to 8 iterations,
  33 of 288 states were accepted more than 5 max(eps T0 / ΔT, 1e-9) off; none was then (94 accepted, 194 refused),
  nor is with the stall over 3 iterations (54 accepted, 234 refused: a rounding stop takes about 2 more).
  The warning's numbers, eps T0 / ΔT and 10 x eps T0 / ΔT, come from the side-heated air square; for the warned
  states off by more than that limit they were 1.1 to 39 times below the error, and for the warned states accepted
  now they are up to 1.3 times below it. They are
  no bounds: the warning says "at least about".

  The stall was first read from one iteration: the own residual above half the one before. With SUPG the lagged
  tau makes Newton linear near rounding, falling by 0.5 to 0.8 per iteration and unevenly (it can rise for an
  iteration and fall again), so one iteration that did not halve it is no stall. An independent check found water
  heated through a wall flux stopped while still falling, far off the 0 K case, and the warning stating much less.
  A stall now needs 3 iterations whose lowest own residual is above half the lowest before them
  (`galerkin._rounding_floor.STALL_WINDOW`), one more than the 2 that measurement needed, for an uneven fall
  (`galerkin.transient_buoyant_flow`, whose time steps take a few solves, keeps the test of one iteration). A
  rounding stop takes about 2 more iterations; a Newton that reaches 1e-10 in its own scale stops as before (the
  engine's tests: 104 of 115 solves bit-identical with the same iterations, the 11 others all rounding stops at
  300 K; an isothermal air square with a wall and a convection at 293.15 K now takes 3 iterations, not 1). At the
  rounding level the check against the start (10 iterations without a 1e3-fold fall ramp gravity) no longer
  applies: the floored residual can start near 1e-10 there (water heated by a flux at 300 K), and it ramped
  gravity instead of letting the stall decide. The velocity against the same case at 0 K and what
  the warning states (water, the 20 mm square, 16 × 16, heated through the left wall by the flux k ΔT / L, right
  wall at T0; the check's own runs differ in detail, up to 5.1e-2 off against 1.8e-3 stated at Ra 2.5e5, 1e-10 K):

  | case | before: off, stated (ratio) | now: off, stated (ratio) |
  |---|---|---|
  | Ra 2e5, 1e-10 K | 3.4e-2, 1.7e-3 (20), after 8 iterations | 4.9e-4, 1.7e-3 (0.29), after 11 |
  | Ra 2e5, 2e-10 K | 1.6e-3, 8.4e-4 (1.9) | 2.2e-4, 8.4e-4 (0.26) |
  | Ra 1.5e5, 2e-10 K | 5.0e-3, 8.0e-4 (6.3) | 1.9e-4, 8.0e-4 (0.24) |
  | Ra 1.5e5, 1e-10 K | 6.5e-3, 1.6e-3 (4.0) | 4.9e-4, 1.6e-3 (0.31) |
  | Ra 2.25e5, 1e-10 K | 1.7e-3, 1.7e-3 (0.98) | 5.3e-4, 1.7e-3 (0.31) |
  | Ra 2.5e5, 1e-10 K | 1.6e-3, 1.8e-3 (0.90) | 4.9e-4, 1.8e-3 (0.27) |
  | Ra 2.5e5, 2e-10 K | 1.5e-3, 8.8e-4 (1.7) | 2.5e-4, 8.8e-4 (0.29) |

  The check that the velocity and the temperature have converged (see "Convergence of the velocity and the
  temperature" below) does not catch these: it estimates the error from what the state leaves of the equations, and
  at the rounding level that estimate is itself rounding. With it and the one-iteration stall, Ra 2e5 and 1.5e5 at
  1e-10 K were still 3.4e-2 and 6.5e-3 off (20 and 4.0 times the stated number); with the stall over 3 iterations
  4.9e-4 and 4.9e-4.

  The gate, registered before the change: over water and air, flux and side heating, Ra 1e5 to 3e5, 1e-8 to
  1e-10 K and 3 × 3, 8 × 8 and 16 × 16 (425 states; 7 more do not converge at 0 K), the velocity at 300 K is at
  most 3 times the stated error off, or the solve is refused. Before, 22 states were more than 3 times off (up to
  20); with the converged-state check 19 (up to 20: water with a flux on 16 × 16 at Ra 2e5 and 1.5e5, 1e-10 K, and
  17 on 3 × 3); with the stall over 3 iterations as well 17, all on 3 × 3: side-heated air at Ra 1.5e5 to 2.5e5
  (16 states, 3.1 to 20 times; before, 17 states up to 15 times) and air with a flux at Ra 3e5, 2e-10 K (3.1
  times): registered, not met. Everywhere else the error is at most 2.9 times the stated one on 3 × 3, 0.65 times
  on 8 × 8 and 0.46 times on 16 × 16. The coarse air cases are not cured by iterating: with a window of 8 or 15
  iterations, or restarted from the result, they stay 4 to 9 times above (side-heated air, Ra 2.5e5, 3e-9 K:
  1.98e-4, 1.68e-4 and 1.28e-4 against a stated 2.2e-5). On coarse meshes the stated number is a lower estimate.
  Not used yet: the velocity's largest change over the last 3 iterations, measured on four of these states, is 0.34
  to 2.7 times their error, and could be stated where it exceeds eps T0 / ΔT.

  When the floor exceeds 1e6 times the heat
  rows' own scale (from about 1e-7 K at 300 K) and the inputs hold a temperature difference, the result warns
  ("rounding limits the resolution"); an isothermal room stays quiet. The heat
  rows are measured from the mean prescribed temperature, else (convection only) the mean ambient temperature;
  a convection-only case is then the same at 300 K as at 0 K to 1e-15. A Newton that stalls with every residual
  at the rounding level of its terms says so in its error.
- **Convergence of the velocity and the temperature.** Where the pressure's terms are far larger than the others, as
  when a flow is pushed through a long thin channel, the normalized residual is met before convection is balanced.
  Newton therefore also estimates, with its last factorization, the error the state leaves, and goes on until it is
  below 1e-8 of each fluid part's largest speed and of the temperature's range. A larger estimate ends the iteration
  only where it no longer halves and is no larger than what roundings of the rows' terms do to the solution, or where the speed
  or the range is itself only that rounding. When the solves run out, or three in a row gain nothing, the best state
  is returned if its estimate is at most 1e-4; otherwise the error says that the velocity or the temperature is not
  converged. The smaller fractions of a gravity ramp are not judged. See
  [the checks](#convergence-of-the-velocity-and-the-temperature).
- **Start.** Newton starts from the prescribed velocities at rest, zero pressure, and every free temperature at
  the mean of the prescribed temperatures in its connected component. A component with none starts at the mean
  ambient temperature of its convection conditions. A start at 0 K would put a false layer of the full temperature
  level next to every wall; the conduction solution is a poorer start for the flow than a uniform field. The
  comparison, on the 24 × 24 cavity with ΔT 20 at two temperature levels (nondimensional heat rate of the hot wall):

  | Ra | walls | start | stages | Newton steps | Q hot (W/m, nondim) | s |
  |---|---|---|---|---|---|---|
  | 130000 | 290/310 | zero | 9 | 42 | 97.81458548 | 8.1 |
  | 130000 | 290/310 | conduction | 9 | 42 | 97.81458548 | 8.4 |
  | 130000 | 290/310 | mean | 1 | 12 | 97.81458548 | 2.4 |
  | 130000 | -10/10 | zero | 1 | 12 | 97.81458548 | 2.6 |
  | 130000 | -10/10 | conduction | 9 | 42 | 97.81458548 | 8.0 |
  | 130000 | -10/10 | mean | 1 | 12 | 97.81458548 | 2.7 |
  | 1e+06 | 290/310 | zero | 9 | 45 | 176.22840405 | 8.6 |
  | 1e+06 | 290/310 | conduction | 9 | 46 | 176.22840405 | 10.2 |
  | 1e+06 | 290/310 | mean | 9 | 45 | 176.22840405 | 11.8 |
  | 1e+06 | -10/10 | zero | 9 | 45 | 176.22840405 | 9.4 |
  | 1e+06 | -10/10 | conduction | 9 | 46 | 176.22840405 | 13.3 |
  | 1e+06 | -10/10 | mean | 9 | 45 | 176.22840405 | 10.8 |
  | 1e+07 | 290/310 | zero | 2 | 20 | raised (reached 0 g) | 3.8 |
  | 1e+07 | 290/310 | conduction | 2 | 20 | raised (reached 0 g) | 4.1 |
  | 1e+07 | 290/310 | mean | 9 | 53 | 321.27296977 | 10.4 |
  | 1e+07 | -10/10 | zero | 9 | 53 | 321.27296977 | 11.1 |
  | 1e+07 | -10/10 | conduction | 2 | 20 | raised (reached 0 g) | 4.1 |
  | 1e+07 | -10/10 | mean | 9 | 53 | 321.27296977 | 11.3 |
- **Continuation.** If Newton does not converge at full gravity, gravity is ramped: g/2^(n−1), …, g/2, g, each step
  started from the last (`continuation_steps=n`, default 8; `newton_iterations` per step, default 30; a step that has not
  reduced its residual 1000-fold after 10 iterations stops early). `initial=` starts from an earlier result, for
  example at a lower Rayleigh number. `result.continuation` lists every step tried (fraction of g, iterations,
  residual, converged) and `result.continuation_requested` the limit asked for.
- **Failure.** When no path converges at full gravity, `BuoyantFlowConvergenceError` is raised: its message and its
  `fraction`, `residual` and `path` say how far gravity got. No result is returned. Its `last` holds the last
  attempt's last iterate on the fluid sub-mesh (`velocity`, `velocity_edges`, `pressure`, `temperature`), for a
  diagnosis of the failure; it is not a solution, and every result is unchanged by it.
- **Separate fluid parts.** The fluid sub-mesh may fall into several parts that share no edge (two air gaps with a
  glass pane between them). Each part gets its own flow block in the one Newton system; the temperature stays one
  field on the whole mesh. `result.fluid_parts` lists the parts in the order of their first fluid triangle: each
  has its `regions`, its `nodes` (indices into `fluid_mesh`) and `enclosed`. `velocity` and `pressure` stay arrays
  on the whole `fluid_mesh`. Every part's momentum and continuity rows are judged against their own scale, so a
  slow part does not hide behind a fast one. When continuation fails, the error also names the part with the
  largest residual. Rayleigh estimates, Peclet numbers and warnings stay per fluid region. Parts that share only a
  vertex are refused, and the error names the point: join them by an edge or put a solid between them.
- **Pressure.** In a part whose velocity is prescribed on its whole boundary (`enclosed`), the pressure is fixed
  only up to a constant. One of the part's own pressure nodes is held during the solve, and the result is shifted
  to zero mean over that part (the same solution as a mean-value constraint, with a much sparser factorization).
  So the pressure's zero is set separately in each enclosed part: pressures in two enclosed gaps cannot be compared
  with each other, only differences within a gap mean anything. An enclosed part's prescribed velocity must carry
  zero net flux, as in galerkin.navier_stokes; otherwise the solve is refused, naming the part and the flux. In a part with an open boundary (a traction or an
  edge with no condition), the boundary fixes the pressure, and it is not shifted. One solve can mix both kinds.
- **Results.** `heat` is `galerkin.conjugate_heat.solve_conjugate_heat` called with the converged velocity, so its
  heat rates and identities are as documented there; `temperature` is its temperature, which agrees with the
  coupled solution to the Newton tolerance (`temperature_agreement`). `relative_energy_balance` is |heat in −
  net enthalpy out| over the largest term. The enthalpy flow through the boundary is measured from the mixed mean
  temperature T_in of the fluid entering (int rho_c T u · n over int rho_c u · n on the exterior edges where fluid
  enters; the fluid's mean temperature where none enters), so the number is the same at any temperature level.
  The largest term is taken among the heat rates, the net enthalpy flow, the gross reaction and convective heats
  (half the sums of |per dof|) and the gross enthalpy flow (half the sum of |int rho_c (T − T_in) u · n| per
  exterior edge), so a through-flow whose net enthalpy flow is small is not measured against that alone. The
  scale is at least eps / 1e-10 times the enthalpy terms at the absolute level, so their rounding reads at most
  about 1e-10, as the heat rows' floor (an isothermal through-flow at 300 K reads 2.0e-15); it sets the scale only
  for a through-flow heated by less than about 7e-4 K at 300 K. The warning's scale is also at least 100 eps of
  the heat rows' terms at the absolute level, so an isothermal fluid at rest (whose balance reads 1.0, rounding over
  rounding) is not warned. Taylor–Hood's discretely divergence-free velocity is not pointwise
  divergence-free, so it is not zero on an open domain, nor in a closed one without the side-heated cavity's
  point symmetry (1.6e-4 with a non-uniform wall temperature; see the P4 note). Above 1e-2 the result warns
  ("energy balance").

  The gross enthalpy flow was first measured at the absolute level, int rho_c T u · n per tag, which in kelvin
  grows with the zero of temperature and filled the scale. An independent check found an open box of air (20 mm,
  3 × 3, Ra 1e5 on a flux of k × 1 K / L into the left wall; air enters through the bottom at a mean 0.02 m/s and
  is held there and on the right wall at the level, the top is open) with 7.1 % of the wall heat missing: the
  balance was 7.1e-2 at 0 K and 1.3e-5 at 300 K, and neither warned. It is now 7.1e-2 at both (registered: the
  same to 1e-6) and warned. With the inlet 10 K hotter or colder than the walls (Ra 1e3, the right wall cooled by
  convection to the level) the missing heat is 2.6 and 1.4 times the wall's; at 300 K the balance read 4.5e-4 and
  2.7e-4, and it is now 5.6e-2 and 4.3e-2 at 0 K and 300 K (with the hot inlet a backflow through the top carries
  1.2 W/m in and out, the largest term). Closed cavities have no enthalpy flow through their walls, and their
  balance is unchanged bit for bit. The property-law path computes the same balance: the open box with a
  Sutherland viscosity at 300 K read 1.3e-5 and the cold inlet 2.7e-4, and now 7.05e-2 and 4.3e-2, warned.

  `rayleigh_number` is the estimate g beta dT L^3 / (nu alpha) per fluid region (dT its temperature range, L its extent along g).
- **Warnings** (strings in `result.warnings`): non-Boussinesq when beta · max|T − T_ref| over the fluid exceeds 0.1;
  turbulence likely when a Rayleigh estimate exceeds 1e8; at rest above onset when a fluid region heated from below
  (its temperature rises along g) has a Rayleigh estimate above 1708 (the onset of an unbounded layer between rigid plates) and a flow at
  rest (max|u| L / alpha < 1); energy balance when `relative_energy_balance` exceeds 1e-2 (the boundary heat rates
  are then off by about that share: refine the mesh).

A fluid triangle with three vertices on prescribed-velocity edges (a corner) is refused, as in galerkin.stokes:
split it. `body_force_density` adds a force besides the buoyancy (constant or a callback).

## Temperature-dependent viscosity and conductivity

`dynamic_viscosity` (fluid regions) and `thermal_conductivity` (any region) may be a temperature law in place of a
constant, alone or in a `{region: value}` table that mixes laws and constants. `prandtl_number` (a scalar or
`{fluid region: Pr}`) gives the fluid's conductivity as k(T) = mu(T) c_p / Pr with c_p = rho_c / rho;
`thermal_conductivity` then maps the solid regions only (it is not needed without solids), and giving both for a
fluid region is refused. The density stays constant except in the buoyancy (Boussinesq), so this suits liquids and
oils, whose viscosity can change several-fold while beta ΔT stays small. For a gas at a large ΔT the density effect
is of the same size as the property effect, and this model does not include it (see the limits).

```python
from galerkin.property_laws import SutherlandLaw, TemperatureLaw

air = SutherlandLaw(reference_value=1.716e-5, reference_temperature=273.15, sutherland_temperature=110.4,
                    temperature_range=(200.0, 1000.0))          # mu of air, Pa s
result = solve_buoyant_flow(
    mesh, fluid_regions="air", mass_density=1.18, dynamic_viscosity=air, prandtl_number=0.71,
    thermal_conductivity={"wall": 1.0}, volumetric_heat_capacity={"air": 1.18 * 1007.0, "wall": 2e6},
    isobaric_expansion_coefficient=1 / 300, reference_temperature=300.0, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "right": (0, 0), "bottom": (0, 0), "top": (0, 0)},
    prescribed_temperature={"left": 330.0, "right": 270.0})
result.dynamic_viscosity, result.thermal_conductivity   # {region: (min, max)} at the quadrature points
```

- **Laws** (`galerkin.property_laws`). `SutherlandLaw(reference_value, reference_temperature, sutherland_temperature,
  temperature_range)` is value(T) = v_0 (T/T_0)^(3/2) (T_0 + S)/(T + S) with its exact derivative
  v (3/(2T) − 1/(T + S)). `TemperatureLaw(evaluate, temperature_range, derivative=None)` is a deterministic vector
  callback with an inclusive Kelvin range, the form of `galerkin.thermal.ThermalConductivityModel` for any property
  (central differences of `evaluate` when no derivative is given). `TemperatureLaw.from_model` wraps a
  `ThermalConductivityModel`, which stays a separate type and is also accepted directly; `TemperatureLaw.from_table`
  wraps a temperature table such as physmat's `TemperatureTable`: linear between its points, with the slope of the
  segment that holds T (at a tabulated temperature the segment above it, at the top end the last one).
  `values(temperature=...)` and `slopes(temperature=...)` refuse a temperature that is not finite, at or below 0 K
  or outside the range, and a value that is not finite and positive or of the wrong shape. Nothing is extrapolated.
  A law from a table keeps the table's unit and property key (`unit`, `property_key`): a table in another unit
  (a density table in kg/m^3 given as `dynamic_viscosity`) or of another property is refused before the solve, naming
  both. A law from plain callbacks or points, and `SutherlandLaw`, has no unit: nothing checks that its values are in
  Pa s or W/(m K).
- **Air constants.** 1.716e-5 Pa s, 273.15 K and 110.4 K (commonly quoted for air, often attributed to White,
  *Viscous Fluid Flow*; not seen) agree with physmat's dry-air viscosity table (NBS Circular 564, stated uncertainty
  2 %) to 6.6e-4 at all 65 printed points from 200 to 1000 K; give them only in that range. galerkin holds no
  material data: the constants and tables are the caller's.
- **Where the law is evaluated.** At every quadrature point (the 6 × 6 Gauss–Duffy rule) from the P2 temperature,
  not on a triangle's mean nodal temperature as the P1 heat solves evaluate a `ThermalConductivityModel`: a cell mean
  is constant on the triangle and limits the P2 temperature to lower order (injection (k) below: the order of u and
  T falls to about 2).
- **Newton.** The Jacobian adds the viscous term's dependence on T, ∫ 2 mu'(T) δT eps(u) : eps(v), and the
  conduction's, ∫ k'(T) δT grad T · grad w. Without SUPG it is exact and Newton stays quadratic (V2). With SUPG the
  strong form holds −k lap T − k' |grad T|², and tau and the second derivative of k are not differentiated, so Newton
  is not quadratic near convergence. A trial step whose temperature at a dof or quadrature point of a triangle that
  uses a law leaves the law's range, or reaches 0 K, is halved, at most 30 times; then `BuoyantFlowConvergenceError`
  names the law and the temperature. When the attempt ends otherwise (the stall rule) after such a halving, the error
  names the law (property and region) and the trial temperature that left its range too. A law that refuses an iterate (a value that is not finite and positive, a
  derivative of the wrong shape) raises `BuoyantFlowConvergenceError` with the law's refusal as its `__cause__`. A
  prescribed temperature outside the range of a law used on its triangles is refused before the solve, naming the
  tag and the law.
- **Results.** `dynamic_viscosity` {fluid region: (min, max)} and `thermal_conductivity` {region: (min, max)} over the
  quadrature points at the solution (a constant gives (value, value)). `heat` holds the heat rows with k (and the
  SUPG strong form) frozen at the converged temperature, solved once more for T, so its heat rates and identities
  are as in `galerkin.conjugate_heat` and `temperature_agreement` is again the Newton tolerance. The Rayleigh
  estimate and the turbulence and at-rest warnings take each law at the region's area-mean temperature. Where the
  viscosity changes strongly that estimate is far below the Rayleigh number of the hot wall's own properties, so the
  turbulence limit (1e8) is judged on the mean-temperature fluid: for a viscosity falling exponentially by a factor
  3.0e3 between the walls, the hot wall's Rayleigh number is 55 times the estimate (54.8 measured; sqrt(3.0e3)). With a law,
  the non-Boussinesq warning (beta · max|T − T_ref| > 0.1) adds that the density is still constant (Boussinesq)
  except in the buoyancy, so the large-ΔT density effect is not modelled.
- **Cost.** Each Newton iteration assembles the viscous and conduction matrices at the current temperature and two
  more blocks: on the side-heated cavity with constant laws (the same iterations) 1.29 times the constant-property
  time at 16 × 16 and 1.09 times at 32 × 32 (single thread; the estimate was 1.2 times).
- **Tables.** A table law is piecewise linear, so its derivative jumps at each breakpoint and Newton is only
  piecewise quadratic (V4b).

## Validation

`tests/galerkin/test_buoyant_flow.py` and `tests/galerkin/test_crosscheck_skfem_buoyant_flow.py` hold the checks,
registered before implementation (2026-12-22, with an amendment the same day). Cases are nondimensional unless
stated: L = 1, k = rho_c = rho = 1, mu = Pr = 0.71, beta = 1e-3 and |g| = Ra Pr / beta, T_ref = 1/2, on
`rectangle_mesh` with the fluid's corner triangles split at the centroid. Measured on Linux, 2026-12-22.

Cavity references (the originals were not seen; values quoted from the secondary source "Spectral element
simulations of buoyancy-driven flow", arXiv physics/0305049): Hortmann, Perić and Scheuerer (1990), Int. J. Numer.
Methods Fluids 11, 189–207, mean Nu 2.245, 4.522, 8.825 at Ra 1e4, 1e5, 1e6; de Vahl Davis (1983), Int. J. Numer.
Methods Fluids 3, 249–264, 1.118 at Ra 1e3. At Ra 1e6, Le Quéré (1991), Comput. Fluids 20(1), 29–41, 8.8252 (quoted
from secondary sources; reported, not judged).

| Check | Case | Threshold | Measured |
|---|---|---|---|
| B1 | manufactured (u, p, T) on the unit square, fluid only and with a solid layer y < 0.25 (k 5, rho_c 0), h = 1/8, 1/16, 1/32, none and SUPG | L2 order of the last pair: u, T ≥ 2.8; p ≥ 1.8; H1 of u and T ≥ 1.8 | u 2.99 (layer 3.02), T 3.00, p 2.02 (2.05), H1 1.99, both stabilizations |
| B2 | developed vertical slot (height 20 w), v = (g beta dT w² / (12 nu)) xi (1 − xi)(1 − 2 xi), and with a solid layer w/2 on the hot side; w/4, w/8, w/16 | mid-height error / max\|v\| ≤ 1e-3 at the finest, order ≥ 2.8 | ≤ 1.3e-9 at every size (2.4e-15 at w/16). The Galerkin solution of this 1D problem is exact at the nodes, so the order is rounding and says nothing. Post hoc, the L2 error over the fluid: 1.56e-2, 1.95e-3, 2.44e-4 (order 3.00) |
| B3 | side-heated cavity Ra 1e3, 1e4, 1e5 at h = 1/32, 1/64, 1/128 | finest: \|Nu/ref − 1\| ≤ 1e-2 (Ra 1e3), ≤ 2e-3 (Hortmann); differences shrink by ≥ 2 | 1.117790 (1.9e-4), 2.244816 (8.2e-5), 4.521635 (8.1e-5); ratios 15.6, 15.5, 15.7 |
| B3 | Ra 1e6 at h = 1/16, 1/32, 1/64 (1/128 exceeds 10 minutes; see below) | ≤ 2e-3 against Hortmann; ratio ≥ 2 | 8.700199, 8.821746, 8.824920 (9.1e-6; Le Quéré 3.2e-5); ratio 38 |
| B4 | scikit-fem 12.0.2, same discretization (no stabilization), written and stored before this engine computed the cases: the cavity at Ra 1e4 and the same with the solid layer, 16 × 16 | max\|difference\| / range ≤ 1e-9 for u, p (mean-free), T | ≤ 9.1e-11 (see the note below) |
| B5 | heat-rate identities; energy balance; the two walls | identities ≤ 1e-10; balance ≤ 1e-3 on B3's finest; hot and cold Nu agree within the balance | identities ≤ 1e-13; balance ≤ 4.3e-14 (a closed cavity); hot = cold to that |
| B6 | (a) rho, mu × k; (b) k, rho_c × s; (c) beta × c with g / c; (d) T_ref ± 0.3 dT; the cavity at Ra 1e4 (closed) | u, T (and p, scaled by k in a) equal to 1e-9; in (d) only p changes (a closed or fixed-flux domain only; see the limits) | (a)–(c) ≤ 2.3e-14; (d) u, T ≤ 1.9e-15, p changes by 1.2 of its range |
| B7 | beta = 0 with a body force, solid layer: against galerkin.navier_stokes on the fluid sub-mesh, then galerkin.conjugate_heat | u, p, T within 1e-10 relative | u 1.6e-9, p 2.6e-9, T 1.0e-10: registered, not met (see below) |
| B8a | Newton at Ra 1e5, h = 1/32, none | order of the last three residuals ≥ 1.8 | quadratic (residuals … 5.3e-6, 4.0e-9, 1.1e-15) |
| B8b | the cavity at Ra 1e9, h = 1/64 (reported) | — | BuoyantFlowConvergenceError: no step converged, the first already stalls at g/128 (residual 0.23), 114 s |
| B8c | Ra 1e6 with continuation_steps=1 and newton_iterations=4 | the error names the fraction reached and the residual; no result | as required; the defaults converge (8 steps from g/128) |
| B9 | a cavity heated from above (exact u = 0), Ra 1e4 and 1e6, h = 1/32, 1/64, 1/128 | L2 order of the spurious velocity ≥ 2.5 | 4.00 and 4.00; max\|u\| below in the limits |
| Injections | (a) buoyancy sign; (b) d(buoyancy)/dT left out of the Jacobian; (c) rho in place of rho_c; (d) T_ref ignored; (e) a free-slip interface | each caught | (a) B2 (1.98) and B1 (u L2 4.4); B3 cannot see it: Nu moves 1e-4, inside its tolerance; (b) B8a: Newton stalls (BuoyantFlowConvergenceError at 1/64 of g); (c) B6a (u 1.0); (d) B6d (the pressure no longer changes); (e) B1 (u L2 3.8e-2 against 9.8e-4) |
| Warnings | non-Boussinesq at beta dT = 0.5; Ra estimate 2e8 (a stable stratification) | fire there, not on B3 | both |

Notes:

- **B4, post hoc correction of the reference.** The first stored scikit-fem record wrote the convection with
  scikit-fem's `dot(grad(u), u)`, which contracts the first index and gives (grad u)ᵀ u. The comparison disagreed by
  6e-2 of the velocity span; each code's residual evaluated at the other's solution put the whole difference in the
  momentum rows, and the convection term alone matched the transposed form to 5e-15. The reference was corrected to
  `mul(grad(u), u)` after that comparison and nothing else changed; the record says so (`failed_or_discarded`).
- **B7, registered, not met.** galerkin.navier_stokes stops at a normalized residual just under 1e-10, which leaves
  its own solution 1.6e-9 from converged: restarted from its own result it moves by that much. Post hoc, against
  navier_stokes restarted once from its result, the agreement is u 9.8e-11, p 8.5e-11, T 9.4e-12. The threshold of
  1e-10 was tighter than the comparison's own solver.
- **Departures.** The Ra 1e6 ladder is 1/16, 1/32, 1/64: 1/64 took 277 s and 1/128 would exceed the registered 10
  minutes. B2's order is not informative (nodal exactness); the post hoc L2 row is reported, not judged.

### Convergence of the velocity and the temperature

Registered before the code (2026-12-23), after a first look at other meshes of the same kinds. The cases are 40 random
meshes each of a widening channel, a narrowing channel, chambers joined by slits, an obstacle and a body force
(channels down to 1e-5 of their width), steady and transient. The reference is the same discrete system after six more Newton solves, where those had
settled to 1e-9. `tests/galerkin/test_buoyant_flow_velocity_converged.py` holds a smaller set.

| Check | Threshold | Before | Now |
|---|---|---|---|
| V1: steady, velocity and temperature | within 1e-7 | 21 of 200 further off, the worst 3.1e-3 | the worst 9.4e-9 |
| V1: transient (4 steps) | within 1e-7 | 38 of 200 further off, the worst 1.2e-5 | the worst 3.4e-8 |
| V1: flows solved before | none refused | | none |
| V2: more solves per Newton run | at most 2 | | 5 of 200 steady runs took more (3, 3, 3, 4 and 21), and 3 of 507 transient steps (3, 3 and 4): registered, not met (see below) |
| V3: runs with as many solves as before | the same bits | | the same bits |
| V5: time, a cavity of 8 × 8 cells (median of 5, twice) | at most 10 % more | transient (30 steps) 3.70 and 3.65 s; steady 0.30 and 0.29 s | 3.75 and 3.75 s; 0.29 and 0.30 s |

- **V2, registered, not met.** Four of the five steady runs stopped 3e-3 to 3e-6 off before and needed the third or fourth solve to reach
  1e-8. In the fifth, a slit of 1.6e-5, the factorization is so inaccurate that the residual rises above 1e-10
  again after most solves, and only a state that meets it is judged. The bound was set from the first look, where two
  solves were enough. It is kept, and the iteration limit bounds the cost.

### Separate fluid parts

`tests/galerkin/test_buoyant_flow_parts.py` and `tests/galerkin/test_crosscheck_skfem_buoyant_flow_parts.py`
hold the checks for separate fluid parts. They were registered before the code (2026-12-22, with an amendment the
same day). The case is double glazing: `rectangle_mesh(24/11, 1, 24, 8)` in three bands by triangle centroid, gap 1
(x < 1), the pane (k 5, rho_c 0) and gap 2 (x > 13/11), each gap's corners split. The hot wall is at x = 0 (T 1)
and the cold wall at x = 24/11 (T 0); top and bottom are insulated; Ra is per gap width. Measured on Linux,
2026-12-22.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| P1 | one connected fluid: the cavity at Ra 1e4 (16 × 16, none and SUPG), with a solid layer, and at Ra 1e6 (32 × 32) | arrays and continuation record bit-identical to before the change | equal (SHA-256 of u, p, T, four cases); the test recomputes through the per-part builder: equal |
| P2 | glazing with every pane dof held at T 0.5, against each gap solved alone; Ra 1e4 and 1e5, none and SUPG | max\|difference\| / range ≤ 1e-10 for u, p, T | ≤ 5.3e-12 |
| P3 | scikit-fem 12.0.2, same discretization (no stabilization), written and stored before this engine computed the case: the glazing at Ra 1e4 | ≤ 1e-9 | u 1.2e-10, p 6.3e-11, T 1.8e-11 |
| P4 | heat through the three layers, Ra 1e4 | balance ≤ 1e-10; hot = cold within it; the pane's heat (its region's balance) within 1e-10 of the hot wall's | balance 9.2e-14, hot = cold to that; pane −9.6e-5: registered, not met (see below) |
| P5 | gap 2's top edge open (zero traction), against each gap alone | ≤ 1e-10; gap 1's mean pressure ≤ 1e-12 of its range | ≤ 1.7e-11; 4.7e-17; gap 2 not shifted |
| P6 | triangles in reverse order, region names reordered | ≤ 1e-10; the same parts | ≤ 3.2e-15; same |
| A2 | P2 with gap 2's beta 1e-7 (Ra 1e5 and 1e1) | each gap ≤ 1e-10 of its own range | ≤ 3.2e-11 |
| A1, A4 | two parts touching at one point; Newton cut short at Ra 1e5 | refused with the point; the error names the part | as required |
| P8 | amendment 2, added after the results: the raw pressure, before the zero-mean shift, at each enclosed part's held node; the glazing and P5 | exactly 0.0 | 0.0 in every enclosed part |
| Injections | (a) only the first part's pressure node held; (b) the second part not shifted to zero mean; (c) the parts' dof maps swapped; (d) one zero mean over both parts; (e) one residual scale for all parts (reported only) | (a)–(d) each caught by P2–P6 | (a) not caught by P2–P6: registered, not met (see below), caught by P8 (the held node at 7.8e2 instead of 0); (b) P3 p 0.32; (c) P3 u 2.8e-2; (d) P3 p 0.38; (e) not caught (gap 2 3.2e-11 either way) |

Notes:

- **P4, registered, not met.** The pane's heat differs from the hot wall's by 9.6e-5 of it. The difference is gap
  1's advective rows, int u · grad T = −int T div u over the gap (8.5e-5 W/m). The Taylor–Hood velocity is
  divergence-free against P1 functions only (4e-16 here), and the gap's P2 temperature is not P1. Gap 2's rows are
  the opposite by the case's point symmetry, so the whole balance still closes. The term vanishes in a single gap
  with two uniform wall temperatures only by symmetry: T minus its mean is odd about the centre and div u_h even.
  With a non-uniform wall temperature (0.3 + 0.4 y² on one wall) a single gap has 1.8e-4 W/m and a relative
  energy balance of 1.6e-4. P3's scikit-fem solution of the
  same discretization agrees with this one to 1.2e-10, so it has the same difference. Post hoc, the pane's heat
  equals the hot wall's less gap 1's advective rows to 1e-10. The amendment's section integral of −k dT/dx across
  the pane (x = 1 + 1/22) differs from the hot wall's heat by 4.8e-3: the error of the P2 gradient on a line. It is
  reported; no threshold was registered.
- **Injection (a), registered, not met.** With the second part's pressure node not held, its constant pressure is
  free and the Jacobian singular. SuperLU still factors it (a rounding-level pivot), and the zero-mean shift then
  removes the constant, so no field changes: P3's misfit stays at the honest run's. P8 (amendment 2, added after this
  result) sees it: the second part's first pressure node is then a free unknown, at 7.8e2 before the shift instead
  of exactly 0.

### Temperature-dependent properties

`tests/galerkin/test_buoyant_flow_variable_properties.py` and
`tests/galerkin/test_crosscheck_skfem_buoyant_flow_variable_properties.py` hold the checks of mu(T) and k(T). They
were registered before the code (2026-12-23). The benchmark cases use the data of Le Quéré et al. (2005, Part 1,
ESAIM: M2AN 39(3), 609–616) in the Boussinesq form: P_0 = 101325 Pa, T_0 = 600 K, R = 287 J/(kg K), c_p = 1004.5
J/(kg K), Pr = 0.71, g = 9.81 m/s² downward, ε = (T_h − T_c)/(T_h + T_c); Sutherland's law with T* = 273 K,
S = 110.5 K, mu* = 1.68e-5 Pa s and k = mu c_p / Pr; rho = rho_0 = P_0/(R T_0), beta = 1/T_0, T_ref = T_0,
rho_c = rho_0 c_p; L from Ra = Pr g rho_0² (T_h − T_c) L³/(T_0 mu(T_0)²); Nu = Q_hot/(k(T_0) ΔT) from the wall
reaction. Meshes are `rectangle_mesh` n × n with the corners split. Measured on Linux, single thread, 2026-12-23.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| V1 | the laws alone: (a) `SutherlandLaw` against its closed form, 200–1000 K, and its slope against central differences; (b) the air constants against the C564 viscosity table at its 65 points 200–1000 K; (c) refusals | (a) 1e-14 and 1e-7; (b) 2e-3; (c) outside the range and at or below 0 K refused | (a) 0 and 6.2e-11; (b) 6.6e-4 at 780 K; (c) as required |
| V2 | ε 0.6, Sutherland, Ra 1e4, none: (a) J d against central differences in 20 random directions, 8 × 8; (b) the order of the last three Newton residuals, 8 × 8 and 16 × 16 | (a) 1e-6; (b) ≥ 1.8; with SUPG reported | (a) 1.8e-10 per row group (the form chosen post hoc, see the notes); (b) 2.06 and 2.05; SUPG 1.38 and 1.17; the C564 table law 1.93 (reported) |
| V3 | manufactured: T = 1.5 + 0.4 sin(πx) cos(πy/2), u = curl ψ, p = cos(πx) sin(πy); Sutherland mu (0.7, 1, 0.4) and k (0.5, 1, 0.9); fluid only and with a solid layer y < 1/4 (k the same law); h = 1/8, 1/16, 1/32, none and SUPG | L2 order of the last pair: u, T ≥ 2.8; p ≥ 1.8; H1 ≥ 1.8 (default: 1/8, 1/16 with u, T ≥ 2.6, p ≥ 1.6) | u 3.01 (layer 3.02), T 3.00, p 2.03 (2.09), H1 1.99–2.00, both stabilizations; default pair u 3.04, T 2.99, p 2.24 |
| V4 | regression: scalar inputs on the four cases of P1; constant laws (derivative 0) on the cavity (none, SUPG) and the layer at 1 to 2 K | scalars: SHA-256 of the arrays and the continuation record equal to before; laws: 1e-12 | equal (6d38a9ac…, 1ea21285…, b9841ac5…, 36ade90c…); laws ≤ 1.8e-14 of the range, Q_hot ≤ 1.1e-14 |
| V4b | Ra 1e5, ε 0.2 at 300 K (240–360 K), 32 × 32, none: mu from physmat's C564 air table (`TemperatureLaw.from_table`, eleven breakpoints inside the range), k from Pr 0.71, against the air Sutherland law | converged (1e-10) within 30 iterations per step, with no more continuation than the Sutherland run; mean Nu within 2e-3 | the same 9 steps (4 iterations each, last residuals 2.0e-5, 3.0e-8, 9.8e-14); Nu 4.50404 against 4.50494 (−2.0e-4) |
| V10 | every run above | identities ≤ 1e-10; hot and cold Nu within the balance | ≤ 1.2e-15; balance 1.77e-4 (16 × 16, ε 0.6), hot = cold to it |
| V11 | ε 0.6, Ra 1e4, 16 × 16: (a) mu* × c with L × c^(2/3), c = 0.1, 10; (b) P_0 × c with L × c^(−2/3); (c) every temperature × c with R and c_p / c, c = 2, 1/2 | Nu and the fields in alpha_0/L, T/T_0 and L equal to 1e-9 | (a) 6.7e-15, 1.5e-14; (b) 3.3e-15, 3.5e-15; (c) 0 |
| V12 | scikit-fem 12.0.2, the same discretization (mu, k at the points of the same rule, full Newton), written and stored before this engine computed the case: ε 0.6, Ra 1e4, 16 × 16 | max\|difference\| / range ≤ 1e-9 for u, p (mean-free), T | u 4.5e-15, p 4.4e-14, T 1.1e-11 |
| V13 | a prescribed temperature outside a law's range or at 0 K; `prandtl_number` ≤ 0 or with a fluid conductivity; a law refusing an iterate; a step outside the range after 30 halvings | ValueError before the solve naming the tag and the law; ValueError naming `prandtl_number`; `BuoyantFlowConvergenceError` with the refusal as cause; the same naming the law and the temperature | as required; the warnings take the laws at the region's mean temperature |
| V15 | cost | default additions ≤ 60 s, each ≤ 30 s | 41 tests in 25 s (largest 1.6 s); slow, 9 tests in 401 s: the V3 ladder 15 s, V4 at Ra 1e6 33 s, V4b 69 s, V14 282 s |
| Injections | (a) exponent 3/2 → 1/2; (b) S in °C, or 273.15 added to T; (c) k held at k(T_ref); (d) dmu/dT out of the Jacobian; (e) dk/dT out; (j) the Laplacian form mu grad u : grad v; (k) mu and k on the cell mean temperature; (q) the table law's derivative taken as 0 | each caught by its check | (a) V1b (0.73) and V3 (order 0); (b) V1b and V11c; (c) V3 (u order 0.20); (d) V2b (order 1.04) and V2a per row group (5.1e-2; the form chosen post hoc), not by V2a over all rows at once (see below); (e) V2a (1.8e-2) and V2b (1.01); (j) V3 (u order 0.20); (k) V3 (u 2.15, T 1.98); (q) V2b on the table law (1.03 against 1.93), not by V4b's convergence |

Notes:

- **V2a and injection (d), registered, not met.** As first written the check took |J d − difference| over the
  largest |J d| of all rows at once. In these SI units the heat rows are about 1e6 times the momentum rows, so with
  dmu/dT left out the misfit stayed at 9.3e-9, below 1e-6. Post hoc the misfit is taken per group of rows (momentum,
  continuity, heat): the honest Jacobian gives 1.8e-10 either way, the injection 5.1e-2 per group, so (d) is now
  caught by V2a in this form, post hoc. The per-group form is the test that runs; the all-rows value is reported. V2b
  catches the injection as registered (order 1.04).
- **Post hoc choices.** V1a's difference step is 1e-5 T: the first, 1e-3 T, had a truncation error of its own
  (1.4e-7) above the threshold. The manufactured temperature has T_max/T_min = 1.9/1.5 ≈ 1.27, not the 1.7 written
  next to it when the case was registered; the formula was used as written.
- **V4b, the table points.** The wall nodes sit on table points (240 and 360 K). Newton at full gravity stalls
  after 10 iterations (residual 2.3e-2; the Sutherland run 2.3e-3) and both continue in the same 8 gravity steps,
  quadratic at the end. With the walls at 359.5 and 240.5 K (reported) the table law converges at full gravity in
  13 iterations. Injection (q) also converges, at full gravity in 14 iterations at a linear rate, so V4b's
  convergence alone does not see it.
- **V14, reported.** The side-heated square at 1/32, the constant-property engine (mu, k at T_0, beta = 1/T_0)
  against the Sutherland laws (mean Nu hot and cold, the largest u and v in alpha_0/L with their places in L, the
  largest local Nu on the hot wall):

  | Ra | ε | properties | Nu hot | Nu cold | max u | max v | max local Nu |
  |---|---|---|---|---|---|---|---|
  | 1e5 | any | constant | 4.52136 | 4.52136 | 43.902 at (0.703, 0.109) | 68.515 at (0.938, 0.500) | 7.788 |
  | 1e5 | 0.083 | Sutherland | 4.51906 | 4.51910 | 44.604 at (0.703, 0.109) | 69.185 at (0.938, 0.500) | 7.820 |
  | 1e5 | 0.2 | Sutherland | 4.50801 | 4.50811 | 45.613 at (0.703, 0.109) | 70.048 at (0.938, 0.484) | 7.847 |
  | 1e5 | 0.33 | Sutherland | 4.48446 | 4.48467 | 46.992 at (0.719, 0.094) | 70.890 at (0.937, 0.469) | 7.851 |
  | 1e5 | 0.6 | Sutherland | 4.39128 | 4.39195 | 50.312 at (0.734, 0.094) | 72.115 at (0.937, 0.438) | 7.756 |
  | 1e6 | any | constant | 8.82175 | 8.82175 | 128.950 at (0.812, 0.062) | 218.244 at (0.969, 0.562) | 18.396 |
  | 1e6 | 0.083 | Sutherland | 8.81663 | 8.81804 | 131.587 at (0.812, 0.062) | 220.706 at (0.969, 0.547) | 18.555 |
  | 1e6 | 0.2 | Sutherland | 8.79417 | 8.79761 | 135.399 at (0.813, 0.062) | 223.976 at (0.969, 0.547) | 18.683 |
  | 1e6 | 0.33 | Sutherland | 8.74695 | 8.75284 | 139.703 at (0.812, 0.062) | 227.361 at (0.969, 0.516) | 18.714 |
  | 1e6 | 0.6 | Sutherland | 8.55686 | 8.56940 | 154.063 at (0.828, 0.047) | 232.948 at (0.969, 0.484) | 18.425 |

  Speeds are magnitudes; the constant-property field is point-symmetric, so its extremum also lies at the mirrored
  place. At ε 0.6 and Ra 1e6 the Boussinesq form with Sutherland laws gives 8.557, against 8.6866 for the
  variable-density benchmark (T2): for a gas at that ΔT the density effect is missing, not the property effect.
  What it means for a user: at ε 0.6 the Sutherland laws here give a mean Nu 1.49 % below the benchmark
  (8.557 against 8.6866), which is about the share of Nu that comes from the variable density; this level does not
  model it yet. Without the laws the error is of the same order with the other sign: the constant-property engine
  gives 8.822 at 1/32, 1.56 % above T2, and with constant properties the variable density alone moves Nu from the
  Boussinesq 8.8252 to T1's 8.85978 (+0.39 %; 8.82175 at 1/32 here, +0.43 %). So for a gas at ε 0.6 expect an error
  of about 1.5 % in Nu from either model; the laws remove the property error, not the density error.

## Limits

- **Open boundaries.**
  - A fluid edge with neither `prescribed_velocity` nor `traction` is open: it carries a zero traction, it is
    not a wall. Name every wall with (0, 0). A square cavity at Ra 1e4 whose top wall is forgotten has a largest
    speed of 35.7 alpha/L, against 19.6 with the wall.
  - Fluid that enters through an open edge with no prescribed temperature brings the temperature that the
    edge's natural condition (no conductive flux) gives, not T_ref nor any value you chose. Give the edge a
    temperature where fluid comes in.
  - With an open boundary that is not perpendicular to g, T_ref drives the flow. The buoyancy rho beta (T − T_ref)
    g then has a part the pressure cannot balance along that boundary. The same cavity with its right side open
    has a largest speed of 46.1 alpha/L at T_ref = 1/2 and 68.5 at 0.8. "T_ref changes only the pressure" holds
    for closed or fixed-flux domains only.
- **Steady and laminar.** At high Ra the flow can be unsteady (for the air square cavity, past about 1e8) or have
  several steady solutions. Newton then fails (`BuoyantFlowConvergenceError`, as at Ra 1e9) or converges to one of
  them, depending on the start and the continuation path. A converged result does not show that the flow is steady
  or that it is the solution observed.
- **Boussinesq.** The density varies only in the buoyancy; mu and k may follow temperature laws, rho, beta and rho_c
  are constant. Large temperature differences are warned (beta dT > 0.1): for a gas the density change is then of the
  size of the property change and is not modelled (V14: at ε 0.6, Ra 1e6 the Sutherland laws give a mean Nu of 8.557,
  the variable-density benchmark 8.6866). No turbulence model (a Rayleigh estimate above 1e8 is warned).
- **Temperature laws.** A law answers only within its range, with no extrapolation, and refuses 0 K and below. The
  air constants are checked against the C564 table at 200–1000 K only. A table law's derivative jumps at its
  breakpoints, so Newton is not quadratic there. With SUPG the Jacobian lags tau and the second derivative of k.
- **Heated from below: the rest state.** For a fluid heated from below, the motionless conduction state solves
  the equations at any Rayleigh number. Above onset it is unstable, but Newton started from rest converges to it. The warning's
  bound, 1708, is the onset of an unbounded layer between rigid plates; a closed cavity's onset is higher (about 2585
  for the square heated from below with insulated sides, where the rest state at Ra 2000 is stable): the square cavity heated from below at Ra 1e4 returns Nu 1.000 instead of about 2.158.
  The result then carries the "at rest above onset" warning. Recipe: solve once with a `body_force_density` of the
  size of the buoyancy rho beta dT |g|, shaped as one roll (for the unit square,
  `(0, A cos(pi x) sin(pi y))`, A about Ra Pr in the nondimensional units), and pass that result as `initial=` to
  the solve without the force. In the cavity that gives Nu 2.1579. A force a tenth of that size falls back to rest.
- **Spurious flow at rest.** Where the buoyancy is balanced by a pressure the P1 pressure cannot hold (a fluid
  heated from above, T linear in y), Taylor–Hood gives a spurious flow. In the closed square cavity, Pr 0.71, its
  largest speed in units of alpha/L is 5.7e-4, 7.1e-5, 8.9e-6 at h = 1/32, 1/64, 1/128 for Ra 1e4 and 100 times
  that for Ra 1e6 (5.7e-2, 7.1e-3, 8.9e-4); it falls at order 4 in L2. Compare it with the flow you expect.
- **Cost.** Direct sparse factorizations of the coupled system: the side-heated cavity at Ra 1e6 takes about 5
  minutes on 1/64 (about 8,200 triangles, 52,900 unknowns), and 1/128 would take far longer.
- **Separate parts.** Fluid parts that share a vertex but no edge are refused. Each enclosed part's pressure has
  its own zero (its mean); nothing relates the pressure levels of two enclosed parts.
- **SUPG.** tau is lagged (not differentiated), so with SUPG Newton is not quadratic near convergence; it still
  converges to the tolerance.
