# 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas

**English** | [한국어](../../locales/ko/pages/packages/galerkin/compressible_flow.md)

`galerkin.compressible_flow` is galerkin's first density-based solver for high-speed gas flow. It solves the 2D
Euler equations of a calorically perfect ideal gas on triangle meshes, with shocks, contact discontinuities and
expansions, in SI units, per metre of depth. With a `transport_model` it solves the laminar Navier–Stokes equations:
viscous stresses, heat conduction and no-slip walls (stage 2, [below](#viscous-flow-stage-2)).

```python
from galerkin.compressible_flow import (IdealGas, AIR, SupersonicInflow, SupersonicOutflow, SubsonicInflow,
    SubsonicVelocityInflow, SubsonicMassFluxInflow, SubsonicOutflow, SlipWall, NoSlipWall, Periodic, ConstantTransport, SutherlandTransport,
    solve_compressible_flow_2d, CompressibleFlowPositivityError, CompressibleFlowCollapseError)
```

As a document: [compressible flow documents (`flow.compressible2d`)](../simcase/compressible_flow2d.md), which map
their boundary maps one to one to these conditions and name a misused condition.

**Why it lives in galerkin.** A cell-centred finite-volume scheme is the discontinuous Galerkin method of degree 0:
the solution is the L2 projection onto piecewise constants, and the elements are coupled by a numerical flux on
their edges. The second-order reconstruction is a reconstruction, not a higher-degree space. The solver uses
galerkin's `Mesh`, `rectangle_mesh`, `edge_table`, `triangle_geometry`, `read_msh` and result conventions, and needs
nothing beyond NumPy and SciPy.

## Formulation

- **Equations.** Conserved `U = (rho, rho u, rho v, rho E)` with `E = p/((gamma - 1) rho) + |u|^2/2` and `p = rho R T`.
  `gamma` and `R` come from an `IdealGas` (`AIR`: 1.4 and 287.05 J/(kg K), the default).
- **Space.** One value per triangle (cell averages).
- **Flux.** HLLC (Toro, Spruce and Speares 1994) with the Einfeldt/Davis wave speeds from Roe averages,
  `riemann_solver="hllc"` (default) or `"hlle"`.
- **Carbuncle remedy.** A hybrid flux, on by default (`carbuncle_remedy=True`). An edge's pressure ratio is max/min
  of its two cell averages (a boundary edge: the cell and its ghost). A cell whose edges include one with a ratio
  above 1.5 is flagged, and every edge of a flagged cell uses HLLE; the other edges use HLLC.
- **Second order.** Least-squares gradients of `(rho, u, v, p)` over the vertex neighbours of each cell (every cell
  that shares a vertex with it, across periodic pairs too). A cell whose 2 × 2 normal matrix has a condition number
  above 1e12 keeps a zero gradient (`first_order_cells`). The gradients are limited by:
  - `limiter="venkatakrishnan"` (default): Venkatakrishnan's limiter on scaled variables
    (`rho/rho_ref`, `u/c_ref`, `v/c_ref`, `p/p_ref`, the references the largest initial and boundary values) with
    `eps^2 = (5 d/L)^3`, `d` the cell's inscribed diameter and `L` the square root of the mesh area. A change of
    units therefore changes nothing (gate U1);
  - `limiter="barth_jespersen"`, or `"none"`;

  **Weak shocks: use Barth–Jespersen.** With K = 5, Venkatakrishnan's limiter barely acts on weak shocks. A shock
  of p2/p1 = 1.1 moving through the 1 × 0.05 strip, measured over the density jump: Venkatakrishnan leaves an
  undershoot of 0.11, 0.14 and 0.15 below the jump and 0.044–0.050 above it at h = 1/100, 1/200 and 1/400, and
  refining does not reduce it. Barth–Jespersen gives at most 0.005 below and 0.014 above. A different K would need its
  own validation.
  - `reconstruction="constant"` gives the first-order scheme.

  If a limited edge state of a cell has `rho <= 0` or `p <= 0`, that cell's gradients are set to zero for that
  stage (counted in `first_order_cell_stages`). The cell average is never changed.
- **Time.** SSP Runge–Kutta of order 3 (Shu–Osher), `dt = courant_number · min r_in / (|u| + c)` (default 0.5)
  recomputed every step, the last step of each output interval shortened to land on it.
- **Positivity.** A cell average with `rho <= 0` or `p <= 0` after any stage raises `CompressibleFlowPositivityError`
  with the time, step, stage, cell centroid and quantity. Nothing is clipped; lower `courant_number` or refine. When
  the gas inside a `SupersonicInflow` is no longer supersonic toward the domain (a shock or a back pressure has
  reached the inlet, which then fixes a state the flow cannot take), the message says so instead.
- **A flow that has broken up** is no answer and raises `CompressibleFlowCollapseError` with the time, the time it began, the worst cell and
  the `SubsonicOutflow` through which gas has entered, the usual cause. If a shock has reached a `SupersonicInflow`, it names that inflow instead. Each state to return is judged, in runs without viscosity, by
  what the initial state and the inflows allow. An inviscid flow cannot lower the entropy of its gas, so no more than 0.1 % of the mass may have `p/rho^gamma` below
  0.2 of the lowest given. And no more than 0.1 % may have a total enthalpy above 3 times the largest given, nor 1 % above twice it; that is asked only where the
  given pressures (initial, inflow, outflow, and `p + rho u^2` of the initial state and of a supersonic inflow) are within a factor 4 of each
  other, since strong waves and a fast stream into a lighter gas do raise it. The pressure itself is not a criterion: stagnation,
  reflected shocks and blasts exceed the supply rightly. Not judged: viscous runs, and runs with a `SubsonicVelocityInflow` or
  `SubsonicMassFluxInflow`, whose entropy follows the pressure inside. Smaller errors pass: this finds a flow that has broken up, not one that is inaccurate.
  A run whose state broke up at some step and no longer does at the end is judged at the end: if gas flows in on
  the whole through a `SubsonicOutflow` over the last tenth of the run, it is refused the same way, since such an
  outflow fixes only the pressure and the gas that enters is not determined (a Mach 2 duct held at 20 times its
  inflow pressure, where the gas behind the shock moves inward: the answers changed with the time step, and one
  step was refused). The inflow is the mean of the steps' mass flows weighted by their lengths, and it counts where
  it exceeds 1e-3 of ρc times the outflow's length (ρc of the cells next to it at the end; the same 1e-3 of the
  sound speed that counts an entering edge), so a trace entering one outflow while others carry the flow out is not
  one. Otherwise it returns with a `RuntimeWarning` that names the time and the rule (`W-FLOW-BROKE-UP` in a
  document): solve again with smaller steps and compare. Viscous runs and runs with a `SubsonicVelocityInflow` or
  `SubsonicMassFluxInflow` are not judged, so they have neither this refusal nor this warning.
- **Steady flows** are reached by time marching to an end time you choose. `density_residual` (the area-weighted RMS
  of `d rho/dt` at the start of every step) shows how far the density is from steady; it says little about a
  viscous layer still developing at nearly constant density (Couette at 5 % of its viscous time: 2e-6, while the
  wall shear was 3.6 % of its final value), so watch the wall values or the velocity there too.

### Viscous flow (stage 2)

- **Equations.** With `transport_model` the momentum and energy fluxes gain the viscous stress
  `tau = mu (grad u + grad u^T - 2/3 (div u) I)` (Stokes' hypothesis, no bulk viscosity), the work `tau u` and the
  heat flux `-k grad T`.
- **Transport properties, given by you; there are no default values.** `ConstantTransport(dynamic_viscosity,
  thermal_conductivity)`, or `SutherlandTransport(reference_dynamic_viscosity, reference_temperature,
  sutherland_temperature, prandtl_number)`: `mu = mu_ref (T/T_ref)^(3/2) (T_ref + S)/(T + S)` and
  `k = mu c_p / Pr`. Take the coefficients from a source; the tests use White's values for air (*Viscous Fluid
  Flow*, 3rd ed., table 1-2: 1.716e-5 Pa s, 273 K, 111 K) and say so.
- **Edge gradients.** The average of the two cells' unlimited least-squares gradients of `(u, v, T)`, with its
  component along the centroid-to-centroid direction replaced by the difference quotient (the edge-normal
  correction). `mu` and `k` on an edge come from the mean of the two cells' temperatures.
- **No-slip walls.** `NoSlipWall(prescribed_velocity=None, prescribed_temperature=None)`: a wall at rest or moving
  along itself, isothermal or (None) adiabatic. The inviscid ghost mirrors the velocity about the wall's
  (`2 u_w - u`); the wall edge always uses HLLC and passes only the wall pressure (its mass and energy fluxes are
  zero and its momentum flux keeps only its normal part), so the inviscid flux adds no friction of its own (before
  this, HLLE there, or the carbuncle remedy's HLLE next to a shock, made a tangential traction several times the
  viscous shear). A wall velocity with a part normal to the wall is refused. With `riemann_solver="hlle"` and a
  transport model a `RuntimeWarning` says that HLLE's own dissipation can swamp a resolved layer (in a 5-cell layer
  at M 1.5 the wall shear is 51 % off HLLC's). The viscous flux takes the cell's gradient with its normal part replaced by the one-sided
  difference to the wall value (zero for the temperature of an adiabatic wall). It is first order in the wall
  distance; for profiles with zero curvature at the wall, such as Blasius', it is better (N0).
- **Corners and the limiter.** Where two walls with different conditions meet, each edge uses its own wall, and the
  corner cell's gradient takes no wall data (no ghost enters the least-squares stencil). The velocity jump at a
  moving-wall corner is left to the cells. The limiter acts on the inviscid reconstruction only; the viscous
  gradients are unlimited, and an adiabatic wall's heat flux is zero whatever the limiter does.
- **Other boundaries** carry no viscous flux (in/outflow, slip walls, periodic pairs carry theirs as interior
  edges).
- **Time step.** `dt = courant_number · min r_in^2 / (r_in (|u| + c) + 2 nu_eff)`, `nu_eff = max(4/3, gamma/Pr) mu/rho`.
  Explicit stepping is sensible up to a few 1e5 steps. **An implicit or dual-time method would be needed** (not in
  this release) for free streams below M 0.1 (the acoustic step becomes tiny against the flow), for wall-resolved
  meshes at Re_L ≥ 1e6 (Δy⁺ ≈ 1 makes the viscous limit `r^2/(2 nu)` govern), and for any case beyond about 2e5
  steps.

### Boundary conditions

Every boundary edge must carry exactly one condition, by its tag; an untagged edge is refused (there is no silent
default wall). All of them are ghost states.

| Condition | Ghost state |
|---|---|
| `SupersonicInflow(mass_density, prescribed_velocity, pressure)` | the given state |
| `SupersonicOutflow()` | the boundary cell's average (extrapolation) |
| `SubsonicInflow(total_pressure, total_temperature, flow_direction)` | the outgoing Riemann invariant `u_n + 2c/(gamma - 1)` from inside; the speed along `flow_direction` from it, `T0` and isentropy; `p` and `rho` from `p0`, `T0` |
| `SubsonicVelocityInflow(prescribed_velocity, prescribed_temperature)` | `u` and `v` given, `T` given; `p` from the outgoing invariant with the inside entropy, `p_i (c*/c_i)^(2 gamma/(gamma - 1))` with `c* = c_i + (gamma - 1)/2 (u_n,i - u_n,b)`; `rho` from `p` and `T` |
| `SubsonicMassFluxInflow(mass_flux, flow_direction, prescribed_temperature)` | `T` and the direction given; `p` and the speed together from the outgoing invariant with the inside entropy and `rho u_in = mass_flux` (`rho = p/(R T)`, `u_in` the inward normal speed) |
| `SubsonicOutflow(pressure)` | `p` given; entropy and the outgoing invariant from inside (a supersonic edge takes the inside state) |
| `SlipWall()` | the mirror state (normal velocity reversed) |
| `NoSlipWall(prescribed_velocity=None, prescribed_temperature=None)` | velocity mirrored about the wall's (viscous solves only) |
| `Periodic(tags=(first, second), translation)` | the matched cells across: edges of the two tags paired by `translation`, to 1e-9 of the edge length |

The subsonic and slip conditions take the reconstructed edge state from inside. `SupersonicOutflow` takes the cell
average on purpose. Where the flow leaving is supersonic the flux does not depend on the ghost; where the condition
is used with a subsonic state (the ends of a shock tube, gas at rest) a reconstructed copy is linearly unstable
(the linearized scheme had an eigenvalue with real part about +100 per unit time at h = 1/200 and grew rounding to
4e-3 by the end of Sod at h = 1/400), and the cell average is not.

**Use `SupersonicOutflow` only where gas leaves.** Where gas enters through it, the boundary triangle's average is
not the state across the edge (on split squares it sits h/3 along the wall), so a shock that crosses such a side
feeds an error into the domain (X1 below). Give the state with `SupersonicInflow` there. The result counts such
edge-stages in `extrapolated_inflow_edge_stages` (a boundary cell moving inward by more than 1e-3 of its sound
speed); it is 0 in a correct use.

**When the gas pushes back at a `SubsonicInflow`** (it moves outward through the edge, so no inflow speed fits the
totals), the inflow speed is clipped at 0 and the edge-stage is counted in `clipped_inflow_edge_stages`.

**When a shock reaches a `SupersonicInflow`** (a duct that cannot swallow its inflow, or a back pressure that drives
a shock upstream), the fixed state no longer acts as the flow upstream: the edge's Riemann problem puts the shock
outside the domain and the gas next to the inflow turns subsonic. Every edge-stage whose prescribed state enters at a
normal Mach number of at least 1 while the reconstructed state inside does not is counted in
`shocked_inflow_edge_stages`, the run warns at the end, and `shocked_inflow_edges_at_end_by_tag` gives per tag the
edges that fail in the final state (from the cell next to each edge) and the edges the prescribed state enters
supersonically. Edges the prescribed state does not cross supersonically (a far field along the stream) are never
counted, so a shock that reaches such a side is not seen.

**A `SubsonicOutflow` reached by supersonic gas** applies its pressure only if it exceeds the normal-shock pressure
of the state inside, `p (1 + 2 gamma/(gamma + 1) (M_n^2 - 1))`. Its ghost is then the state behind a shock of
strength `pb/p` facing into the domain (the Rankine–Hugoniot relations), so the edge's Riemann problem is that
shock, and it moves upstream at its own speed: in a Mach 2 channel at 1.1 times the normal-shock pressure the shock
is within 0.006 of its exact place after t = 3, and a nozzle started supersonic at pb/p0 = 0.752 finds its subsonic
exit (M 0.64). **Close above the normal-shock pressure, the carbuncle remedy's HLLE can hold the shock at the exit, and how close
depends on the mesh:** in the 1 × 0.1 channel of 40 × 4 split squares the shock stays in the exit cell up to about
1.03 times that pressure (1.02 times: at x = 0.975 after t = 3 and after t = 6, exact 0.942 and 0.885), and moves
without the remedy (0.899 at t = 6); on 20 × 1 and 20 × 2 cells it stays at 1.05 times (0.975 and 0.959 at t = 3,
exact 0.857), and at Mach 1.2 on 40 × 2 cells too (0.973 at t = 6, exact 0.84); on 80 × 4 cells it is exact
(0.857). **The run warns then.** At the end, at each `SubsonicOutflow` edge where the pressure pb acts (the boundary cell
is subsonic toward it, or pb is above that cell's normal-shock pressure), each cell within four layers that is still
supersonic toward the edge (normal Mach M_k ≥ 1) gives the shock pb drives into it, pb/p_k = 1 + 2γ/(γ + 1)(M_s² − 1),
and the distance that shock must have moved upstream by the end, (M_s − M_k) c_k t_end. If the largest distance is
more than two cells (2 √(2 A) of the boundary cell), a `RuntimeWarning` with the tag says that the shock may be
held by the mesh; a finer mesh at the outlet lets it move. Gas over-expanded by a held shock has a lower p_k and a
higher M_k; the largest distance over the cells decides. The distance comes from the gas next to the exit, not from
the incoming stream, so it can warn earlier than the incoming stream would say: on the 1 m × 0.05 m document below
the run warns at 2 ms already (the held structure has formed: shock at 0.978 m, exact 0.967 m; from the incoming
stream the shock should have moved only 0.033 m, less than two cells), against the prediction written before the
run, which said it would not. **Blind spot:** where the gas next to the exit gives two cells or less, a held shock is
not warned; it cannot be told from one that moves. The rule counts time from the start of the run, so a run
restarted from a held state is not warned if it is shorter than the time the driven shock needs for two cells,
2 √(2 A) / ((M_s − M_k) c_k) (in the review's case about eight cell widths over the sound speed).

This rule replaced two earlier forms that were silent on held shocks: the shock pressure of the gas within two
layers (the held shock over-expands that gas: Mach 2.56 at 0.68 of the inflow pressure next to it, so its own shock
pressure was above pb), then the same with a margin of 0.95 (silent on 1 m × 0.05 m at h = 50 mm, 64 triangles:
0.974 m, exact 0.868 m at 8 ms and 0.504 m at 30 ms; the second layer was still inside the held shock). Written
before the runs below, with predictions; all of them came out as predicted (a held shock stays within two cells of
the exit while the exact one is further; a moving one is within three cells of the exact one, 25 runs):

- **Warned, held** (39 runs): channels of 40 × 1, 40 × 2 and 40 × 3 squares and a perturbed Gmsh channel 1 × 0.1 at
  h = 0.025, Mach 1.2, 2, 3 at 1.02 and 1.05 times (where held); the sweep on 40 × 2 squares, Mach 1.1, 1.2, 1.5,
  2, 3 at 1.005, 1.01, 1.02, 1.05 (held in every case but Mach 3 at 1.05), each run until the exact shock has moved
  0.2 (eight cells) or to t = 20.
- **Not warned, moving:** every case at 1.1 times, Mach 3 at 1.05 on 2 and 3 cells across, and the Gmsh channel at
  Mach 1.2 and 2 at 1.05; the moving shock at 1.1 on 80 × 4.
- **Not warned, quiet:** supersonic exits at 0.96–0.99 times (only the "no effect" warning); shock tubes with a
  `SubsonicOutflow` at the ambient pressure (gas at rest, left half at 5, 30 and 200 times the pressure; only the
  "no effect" and backflow warnings); a 10° wedge with a `SubsonicOutflow` below its shock pressure; the nozzle
  started supersonic at pb/p0 = 0.752.

A shock that has moved away, and a supersonic exit below its normal-shock pressure, are not warned. At a lower pressure the exit stays supersonic and the pressure has no effect: those edge-stages are counted in
`ignored_outflow_pressure_edge_stages` and a `RuntimeWarning` names the tag. Use `SupersonicOutflow` for a
supersonic exit. Start a nozzle from a state that the back pressure decides, and check the warning: a nozzle
started supersonic at a back pressure that should hold a shock inside used to keep its supersonic exit.

**Gas entering through a `SubsonicOutflow`** (its inside state moving inward by more than 1e-3 of the sound speed)
is counted in `outflow_backflow_edge_stages`, and a `RuntimeWarning` names the tag: the temperature and speed of
that gas are not determined. Move the outflow further away or make it an inflow; or give a pressure at which the gas
leaves. Where a supersonic flow reaches the outflow, a pressure at or below its normal-shock pressure has no effect
there (4.5 times the inflow pressure for a Mach 2 duct); a higher one drives a shock upstream, and the gas behind
that shock still leaves only below the pressure that brings it to rest (8.73 times for the duct). If gas still flows
in on the whole over the last tenth of the run (the measure above), the warning adds that the answer is not
determined, and `outflow_net_inflow_by_tag` gives the inflow per tag: a Mach 2 duct at 12 times its inflow pressure
is not found broken, but its largest pressure at t = 0.5 is 13.5 on 40 cells where 12 is right; on 80 cells the gas
next to its outflow then enters at Mach 3.7 (largest pressure 63.9), and that run is now refused (below). The
warning alone does not tell a correct run from a wrong one (O3): the duct at 8 times its inflow pressure gives the
exact shock and is warned, because some gas enters while the shock settles; it lacks that sentence, which the ducts
at 9, 10 and 12 carry.

**Gas entering a `SubsonicOutflow` faster than sound** is refused. If gas still flows in on the whole over the last
tenth of the run, and the gas in a cell next to that outflow enters at Mach 1 or faster (the inward normal speed
over the cell's sound speed) for at least half of that tenth, the run raises `CompressibleFlowCollapseError`. The
half is counted in time, each step weighted by its length. The error names that outflow, its fastest entry and the
share of time. Entering so, all four characteristics of the gas come from outside, while the outflow gives one
value, its pressure: the boundary does not determine the answer. A run in which the gas entered that fast only for
a while is returned, and its backflow warning names the fastest entry and its time. In ducts of Mach 2.2 and 2.5
held above their outflow limits (60 × 4 and 120 × 8 cells, 60 runs), this refused 18 of the 23 answers that were
more than 5 % from the exact shock, and none of the 30 within 1 % (25 of which let gas in at up to Mach 0.56).
**The refusal stops the end of such runs, not their cause.** The computation leaves the exact answer while the gas
still enters below the sound speed: a Mach 2.2 duct at 12 times its inflow pressure is within 0.5 % of the exact
shock at t = 1.34 on 60 × 4 cells, but on 120 × 8 it is 3.7 % off at t = 0.71 and breaks up at 0.88. The five wrong
answers that were not refused carried the warning that the answer is not determined. A run that is quiet on one
mesh is not shown correct on a finer one or at a later end. **A `SupersonicInflow` given a subsonic state** raises a
`RuntimeWarning` with the tag: every variable is fixed there, which is too much for a subsonic inlet (use
`SubsonicInflow`). A supersonic free stream along the boundary (a far-field side) is not warned.

**A `SubsonicInflow` whose `flow_direction` does not point into the domain** at any of its edges is refused before
the first step, with its tag.

**`SubsonicVelocityInflow`** gives the velocity and the temperature, and takes the pressure from inside. Use it where
you know the inflow speed (low-speed flow, or a comparison with an incompressible run that prescribes it). It
carries no viscous or heat flux, like the other inflow and outflow conditions. Before the first step it refuses,
with its tag:

- a velocity that does not point into the domain at any of its edges (along the boundary or zero included; for a
  wall use `SlipWall` or `NoSlipWall`);
- a normal inflow speed at or above the sound speed of the given temperature (use `SupersonicInflow`, which needs
  the pressure too). A supersonic speed along the boundary with a subsonic normal part is allowed.

Gas next to it moving outward, toward the inlet (by more than 1e-3 of its sound speed), is counted in
`velocity_inflow_backflow_edge_stages`, and a `RuntimeWarning` names the tag: the inlet then pushes like a piston.
This is gas leaving through the inlet, or a start-up overshoot: air at 600 m/s inside with an inlet at 50 m/s
moves away from the inlet, but the strong expansion briefly gives edge states moving outward at up to 24 m/s
(130 edge-stages in the first 2 ms on 20 × 2 cells).
Where the gas inside moves away from the inlet so fast that the ghost pressure would be 0 or less
(`u_n,i - u_n,b <= -2 c_i/(gamma - 1)`, a vacuum), the solve raises `CompressibleFlowPositivityError` with the tag,
the boundary cell and the stage; nothing is clipped.

**A velocity inlet fixes the inlet Mach number.** With the velocity and the temperature given, the inlet Mach number
is `|u_n,b| / sqrt(gamma R T_b)`, whatever the pressure. Anything else that fixes the Mach number in the domain, such
as a choked throat (Mach 1 there, so the mass flux per throat area is set by the totals), has to agree with it
through the area ratio; when they disagree there is no steady state, and the run does not settle.

**`SubsonicMassFluxInflow`** gives the mass flux into the domain (kg/(m^2 s), `rho` times the inward normal speed),
the flow direction and the temperature. The pressure and the speed come from inside together: on the inside state's
outgoing invariant with its entropy, the one state whose `rho u_in` equals the flux (Newton's method on a function
that is increasing and convex there; it always has that root). A `flow_direction` that does not point into the
domain at any edge, a zero direction and a mass flux ≤ 0 are refused before the first step. Where that state would
enter at or above the sound speed of the given temperature, no subsonic inflow carries the flux: the solve raises a
`ValueError` with the tag, the boundary cell and the stage (use `SupersonicInflow`, or a smaller flux). Gas leaving
through it is counted in `velocity_inflow_backflow_edge_stages` and warned, as for the velocity inlet.

**These conditions reflect.** They are not non-reflecting. A sound wave reaching `SubsonicOutflow` comes back with
its pressure amplitude reversed (reflection coefficient −1, the fixed pressure), and one reaching `SubsonicInflow`
comes back with `−(1 − M)/(1 + M)` (−0.54 at M = 0.3, the fixed `p0` and `T0`); B1 below measures both. Put the
boundaries far enough away, or run long enough, for the reflected waves to leave.

**`SubsonicVelocityInflow` reflects with +1** at every subsonic Mach number (a hard inlet: the pressure doubles
there), and its fixed temperature sends in an entropy wave, `rho'/rho = 2 (gamma - 1)/gamma p'/p` (0.571 at
gamma 1.4). With a `SubsonicOutflow` (−1) at the other end, the box is a quarter-wave resonator: the product of the
two coefficients is 1 in size, so sound is damped only by the scheme, and the longest period is twice the acoustic
round trip. VI2 below measures +1. **`SubsonicMassFluxInflow` reflects with `(1 − gamma M)/(1 + gamma M)`** at a
fixed temperature (0.754 at M 0.1, 0.408 at M 0.3; VI2b measures them), so a box with it loses sound at its ends.

### Axisymmetric flow

`coordinate_system="axisymmetric"` (the argument [`galerkin.stokes`](stokes.md) and `galerkin.navier_stokes` share)
solves the Euler equations in (r, z) = (x, y) of the mesh, r ≥ 0, without swirl. The scheme is the planar one; only
the geometric weights change, per radian:

- the cell volume is r̄ A (r̄ the centroid's r) and the face area r_mid ds (r at the edge midpoint), both exact on
  straight-sided triangles;
- the radial momentum equation gains the hoop-pressure source p A, which cancels the r-weighted pressure flux of a
  uniform state exactly (∮ p n_r r ds = p A), so a uniform state at rest or in axial motion stays uniform to rounding
  on any mesh, cells touching the axis included;
- edges on r = 0 carry no flux (their face area is zero) and take no condition; a tag that holds axis edges is
  refused, and so is a triangle with all three vertices on the axis;
- the time step is the planar one.

The result is `CompressibleFlowAxisymmetricResult`, whose totals are **over the full revolution**: `boundary_impulse`
(N s), and per step `boundary_mass_flow` (kg/s), `boundary_force` (N) and `boundary_pressure_integral` (N), in place of
the `_per_depth` records. Their r components are zero (the radial momentum flux cancels over a turn).
`density_residual` is volume-weighted. A `transport_model` is refused: the viscous terms are planar.

Checked (axisymmetric registration): **R1 met**, a uniform state at rest, at Mach 0.5 and at Mach 2 changes by at
most 1.7e-14 over 442 steps on an unstructured mesh touching the axis; with the source removed the change is of order
1e3, and with its sign flipped the run stops at a non-positive state. **R7 met**: every planar output is bitwise
equal to the code before. The totals equal ρ w π R², (ρ w² + p) π R² and p π R² of a uniform pipe to 1e-12. The
nozzle, cone, blast and axis cases, each alone on one thread:

| Id | Case | Measured | Verdict |
|---|---|---|---|
| R2 | Conical nozzle (inlet radius 0.15 m, throat 0.10 m with a 0.10 m arc, exit 0.15 m), p0 5 bar, T0 300 K, a supersonic exit, started at 0.9 p0 at rest, marched to 6.80 ms; h 10 and 5 mm | mass flow +22.4 % and +16.3 % of the choked value; exit Mach number 0.54 and 0.49 against 2.33 | **registered, not met**: the run ends during the start-up (below) |
| R2b | After the start-up (20.4 ms): a nozzle with a throat of 0.09 m and an exit of 0.13 m (not run before), h 10 and 5 mm | mass flow +0.05 % and −0.38 %; exit Mach number −0.96 % and −0.46 % (2.245 from the area–Mach relation); settled | within 2 %: met; the two meshes' exit Mach numbers differ by 0.51 % against 0.5 %: **registered, not met** |
| R3 | Taylor–Maccoll cones at Mach 2 and 3, 15° and 20°, R_base/20 and /40 | at /40: shock angle −0.13° to +0.11°, cone pressure −0.45 % to −0.98 % | met but for one clause: at Mach 3, 15° the shock-angle error grows from 0.097° to 0.114° with refinement (**registered, not met**) |
| R3 | The 10° cones | coarse mesh only; the fine mesh (about 8 h each) **not evaluated** for cost | — |
| R4 | A sphere at 10 bar in 1 bar, centred on the axis, h 5 mm, against a 1D spherical solution | density L1 2.27 % (along the axis), 0.85 % (45°), 0.87 % (radius); shock radius within 2 h; spread between the directions 2.40 % | per direction met; **the spread registered, not met (2 % limit)** |
| R6 | Mach 3, 10° cone at Courant 0.8 | no positivity stop, no first-order cell next to the axis | met |

Two lessons for users. **Starting a nozzle:** a nozzle started from gas at rest at nearly its total pressure
empties slowly through a supersonic exit; R2's run ended with the exit still subsonic and a mass flow 16–22 % above the
choked value. Start from a low pressure (the shipped example starts from 1 bar for 5 bar in), or march well past the
start-up and check that the exit Mach number and the mass flow have stopped changing. **The axis direction:** the
density along the axis is the one direction of R4 that differs (2.27 % against 0.85 %), the axis analogue of wall
heating; the cells next to the axis are 2.26 % off on average.

**A blunt face: two steady states.** In front of a flat face that meets a supersonic stream, the solve can hold two
steady states, mostly on coarse meshes.
- **The case:** a cylinder of radius 0.1 m whose flat face meets Mach 3 air, axisymmetric.
- **The states:**
  - At h 30 mm the run settles by a fifth of its time into a bubble in front of the face. Gas flows back up the axis,
    and the stagnation pressure is 16 % below Rayleigh's pitot value. Nothing changes after that, so W-NOT-STEADY
    cannot see it.
  - At h 24 mm the stagnation pressure is within 0.2 %.
  - Started from the 24 mm answer, the 30 mm mesh stays within 1.4 %.
  - Started from the 30 mm answer, the 24 mm mesh returns to within 0.6 %.
  - Started at Mach 1.5 instead of 3, the 30 mm mesh lands in the same bubble.
- **The mesh:** the shock then stands about two cells off the face, and the error is not monotone in the mesh (20 mm
  is wrong again).
- **Not the cause:** the limiter, the Riemann solver, the carbuncle remedy, first-order reconstruction, or a
  pressure-gradient form of the axis source.

`flow.compressible2d` warns `W-STAGNATION-LOW` from this engine's `front_stagnation_by_tag`, which compares the
stagnation point with the exact value (the rule judged as A6 and A7 below).
- **Which faces:** the runs of `slip_wall` edges that the supersonic stream meets head on (normal within 10° of the
  inflow).
- **Which cells:** the slowest cell next to such a face, and every cell touching its corner with the axis
  (axisymmetric) or with a symmetry wall (planar).
- **Tilted noses:** a wall that starts at the axis (or a symmetry wall) and meets the stream blunter than the
  attached-shock limit at the inflow Mach number plus 2° is judged at that corner. The limit is Taylor–Maccoll's cone
  when axisymmetric (46.1° at Mach 2.5, 52.8° at Mach 4) and the wedge's when planar (29.8°, 38.8°). Blunter than the
  limit, the shock stands off and is normal on the axis. Attached cones and wedges are not judged.
- **The comparison:** each cell's pressure against Rayleigh's pitot pressure of the inflow Mach number.
- **When it warns:** a wall cell more than ±3 % off, a corner cell more than ±5 % off, or a tilted nose's cell more
  than ±8 % off. The last one reads about 4.5 % low on fine meshes. The corner cells scatter by
  1–4 % on right runs, so **up to about 4 % may go unsaid.** The words give the cell furthest off, with its sign.
- **The wrong states are of both signs:** a bubble reads low; a jet along the axis reads high (+14 % at the axis
  corner in a review case).
- **What the words say first:** "do not use this pressure or the wall's load". A finer mesh does not always give a
  better value: on a 0.09 m face at M 3, the bubble stayed at h 10.8 and 5.4 mm (−18 %, −17 %). A run at another size
  may not reach a steady state.
- **Walls that cannot be checked:** a wall in that scope whose shock is not resolved gets the words "could not be
  checked on this mesh", with the reason, the wall's width in elements and an element size to try. Three results of
  the solve count as not resolved: no shock on the line upstream, a first shock weaker than half the normal shock,
  gas upstream that is not the inflow's. The same words also reach bodies whose stream passes an oblique shock first
  (a cone–flare, a spike): the pressure there was not checked, and the words say why.
- **What is not judged (no warning):**
  - a face that another wall shadows upstream within its lateral span (decided by geometry);
  - flows with more than one supersonic inflow state;
  - a stagnation point with a body on the line upstream;
  - attached cones and wedges, pointed noses, and runs without a supersonic inflow, which have no stagnation record;
  - a planar body that does not touch a symmetry wall and points a corner upstream, such as a free-standing wedge or
    polygon. It has no stagnation record either. In a review, ten such runs were 1–12 % low, each with W-NOT-STEADY.
- **Earlier forms:** the total-pressure check and the layer check (A1–A4 below) were replaced: they missed coarse faces
  5–10 % off.

**A short nozzle with a shock in its diverging part** (axisymmetric; the example nozzle, area ratio 2.25, p0 5 bar) is
refused in a band of back pressures:
- **Where:** at 2.6–3.5 bar the gas enters through the outlet near the axis behind the shock, feeds itself and the
  run stops with E-SOLVE-STOPPED, naming that outlet.
- **What works:** the planar nozzle runs at 3.0–4.5 bar, and the axisymmetric one at about 3.6 bar and above.
- **What does not:** a smaller Courant number or a finer mesh does not help. A 0.9 m pipe after the exit helped at
  3.6 bar only.

**The cells near a vertex** of a body (a cone's tip, a wedge's edge, a face's corner) read low.
- **How far:** counted along the wall, cells more than 5 % off reach about 5 cells from the vertex, up to −35 % on the
  cone example (h 50 mm) and −47 % on a 10° wedge at Mach 3 (h 16 mm).
- **Past that:** a few stragglers remain, at 6.7 and 8.6 cells on the cone, and the cone's wall cells read 1–4 % low.
- **How to read the body:** take its pressure past about 5 cells from the vertex.

**A supersonic inflow reached from inside.** A side given as `supersonic_inflow` along the stream is not crossed by its
prescribed state, so a shock that reaches it was never counted.
- **The fix:** `disturbed_inflow_by_tag` records the edges whose next cell's pressure differs from the prescribed one
  by a ratio above 1.2 at the end, and the most upstream of them. `flow.compressible2d` warns `W-INFLOW-SHOCKED` with
  that point.
- **Where 1.2 comes from:** chosen before judging. A side the shock does not reach showed 1.08, and the weakest side it
  reached showed 1.36.
- **Where it misleads:** the cone pressure upstream of the point is right (within 0.02 % of the same run with that
  side an outflow, in every judged case). A detached shock is the exception: there, the cone is wrong upstream of the
  point as well (74 % in a tuning case).

Judged (fix 4 registration; new cases, each run alone; a pitot error is the face cell nearest the stagnation point
against Rayleigh's pitot formula; "wrong" is above 5 %, "correct" within 1 %):

| Id | Criterion | Measured | Verdict |
|---|---|---|---|
| A1 | every wrong blunt run warned, over the first runs that give 6 wrong ones (M 2.4–4.5, face radius 0.08–0.12 m, h 21–42 mm) | 6 wrong in 9 runs. Warned: −22 %, −14 %, −27 %. **Not warned:** −9.3 % (M 4.5, 33 mm), −7.3 % (M 3.8, 0.08 m, 28 mm), −5.6 % (M 3.6, 21 mm). A 10th run, queued early and not counted: −7.5 %, not warned | **registered, not met** |
| A2 | no warning on at least 10 correct runs, 5 of them planar | 3 correct runs, all quiet: the nozzle example (mass flow −0.86 %), a planar nozzle at a 3.5 bar back pressure (−0.89 %), a blunt face at M 4 and 13 mm (−0.36 %). The rest were not within 1 %: the cone example −6.8 % next to its tip; blunt faces −1.2 to −2.1 %; two planar steps whose inflow the step chokes (W-INFLOW-SHOCKED). Two planar wedges, measured again after a fault in the measuring script was fixed (the solve unchanged): +2.3 % and −13.4 % at their worst wall cell | **registered, not met** (too few correct runs) |
| A3 | each warned run, rerun at the advised size: within 5 % or warned again | M 3.5 at 9.2 mm −8.0 % and M 2.8 at 12 mm −10.5 %, each warned only with W-NOT-STEADY; the 0.09 m face at 10.8 mm −18 %, warned again (5.4 mm advised; at 5.4 mm −16.7 %, warned again, 2.7 mm advised); planar M 4 at 7 mm −2.3 % | **registered, not met**: two reruns are more than 5 % off and carry only W-NOT-STEADY |
| A4 | a second branch: a shock layer thinner than 4 of the face's elements is warned; 20 new faces (12 axisymmetric, 8 planar) | 14 wrong runs: 8 warned by W-STAGNATION-LOW (3 of them by the layer branch), 4 by other codes only (W-NOT-STEADY, W-EXTRAPOLATED-INFLOW), **2 by nothing** (M 3.7, 0.12 m, 22 mm: −7.1 %, layer 4.2 elements; planar M 3.6, 0.08 m, 28 mm: −7.5 %, 5.0 elements). The one correct run (+0.6 %) was warned by the layer branch. The 4 layer-warned runs rerun at the stand-off over 5: −0.6 %, +4.1 %, −3.8 % (warned again), −13 % (warned again, bubble) | **registered, not met** (2 silent wrong runs); the reruns met |
| A5 | the stagnation point against the pitot pressure (±3 %, the slowest head-on cell and the axis cell); 20 new blunt faces and 8 out-of-scope bodies | 12 wrong runs, 12 warned. 1 correct run (quiet), 3 were asked. Of the 8 out-of-scope bodies, a face behind a front disc was warned (−70 %; its upstream line passed beside the disc); cones, wedges, a spike, a cone–flare and a subsonic stream stayed quiet | wrong runs met; **registered, not met** (a false warning; too few correct runs) |
| A6 | A5 with shadowed faces left out (geometry), the corner cells added (±5 %), 8 new blunt faces and 4 shadowed bodies | 2 wrong runs (−22 %, −18 %), 2 warned; no run came out within 1 % (5 planar runs at 1.1–2.3 %, all quiet). Every shadowed face left out, every other face judged; the 3 warnings named cells of judged faces (a disc −8.5 %, a ring −12.4 %, a block +6.9 %) | met |
| A7 | tilted noses blunter than the attached-shock limit (±8 %), walls that cannot be checked get the words; 12 tilted noses in 4 shapes (11–32° from square, both coordinate systems), 6 coarse head-on faces at 2–4 cells per radius, 4 attached cones and wedges 3° below the limit, the review's 5 silent runs | every run more than 5 % off warned: 11 of 11 wrong tilted noses (6 by value, 5 "could not be checked"; the twelfth, −1.1 %, quiet), 5 of 5 wrong coarse faces (the sixth, −3.0 %, quiet), 5 of 5 of the review's; the one run within 1 % (a reference, +0.65 %) and the 4 attached bodies quiet. Two reference runs at 12 cells per radius were themselves unsettled or unchecked, so the pitot value was the truth there | met |
| C1 | a short nozzle with a shock in its diverging part runs (the example nozzle, a subsonic outflow at 2.7–3.6 bar, h 22 and 28 mm) | 6 of 8 stop with E-SOLVE-STOPPED (the flow breaks up after gas entered through the outlet); 3.4 bar at 22 mm and 3.6 bar at 28 mm run (mass flow −0.85 %, −0.86 %) | **registered, not met**: not fixed (a reservoir state for the entering gas changed 19 stored planar solves and stopped 6 that had run) |
| C3 | a straight pipe of 0.9 m (6 exit radii) after the exit gives an answer at 2.8, 3.2 and 3.6 bar (h 28 mm) | 3.6 bar steady, mass flow −0.93 %; 2.8 and 3.2 bar stop (at 52 and 36 ms) | **registered, not met**: the words do not advise it |
| B1 | every wrong cone with a reached side warned (M 2–3, 12–30°) | 6 of 6 wrong (−34 to +39 % against the same run with an outflow side), 6 of 6 warned | met |
| B2 | no warning on at least 10 correct runs whose side the shock does not reach | 7 such runs (six cones with the side moved out, the cone example), all quiet | **registered, not met** (7 runs, not 10) |
| B3 | in every warned run, the cone upstream of the named point within 1 % | 0.00–0.02 % in all 8 warned runs | met; recorded: none of the 8 had the whole cone within 1 % (−1.1 % and −2.4 % in the two whose side was reached last) |

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a galerkin `Mesh` in m, counter-clockwise triangles, every boundary edge tagged |
| `gas` | `IdealGas(heat_capacity_ratio > 1, specific_gas_constant > 0)`, by keyword; default `AIR` |
| `initial_mass_density`, `initial_pressure` | kg/m^3, Pa: a number, a (T,) array (per cell) or a callable of the centroids (T, 2) |
| `initial_velocity` | m/s: two numbers, a (T, 2) array or a callable; callables are point values at the centroids |
| `boundary_conditions` | {tag: condition}, every boundary tag |
| `end_time`, `output_times` | s; the result holds `0`, the output times and `end_time` |
| `courant_number` | in (0, 1], default 0.5 |
| `transport_model` | None (Euler) or a `ConstantTransport` / `SutherlandTransport` (Navier–Stokes) |
| `riemann_solver`, `carbuncle_remedy` | `"hllc"` or `"hlle"`; True or False |
| `reconstruction`, `limiter` | `"linear"` or `"constant"`; `"venkatakrishnan"`, `"barth_jespersen"` or `"none"` |
| `max_steps` | a ValueError when reached before `end_time` |

Refused with a named error before any step: an untagged boundary edge or one without a condition, an unknown
condition, non-finite `output_times`, a single number for `initial_velocity`, a `max_steps` that is not a positive
integer, a non-positive initial density or pressure, `gamma <= 1`, a periodic pair whose edges do not match, text,
booleans for numbers, and live (JAX/PyTorch) values. The conditions and the gas take their quantities by
keyword only.

## Results

`solve_compressible_flow_2d` returns a `CompressibleFlow2DResult`:

| Field | Unit | Meaning |
|---|---|---|
| `time` | s | (K,) the instants kept |
| `cell_centroids` | m | (T, 2) |
| `density`, `pressure`, `temperature` | kg/m^3, Pa, K | (K, T) per triangle |
| `velocity` | m/s | (K, T, 2) |
| `mach_number` | 1 | (K, T) |
| `density_residual` | kg/(m^3 s) | (steps,) area-weighted RMS of `d rho/dt` at the start of each step |
| `boundary_impulse_per_depth`, `boundary_tags` | N s/m, — | (B, 2) the momentum passed out through each tag over the run (on a slip wall, the time integral of the pressure force on it) |
| `step_time`, `boundary_mass_flow_per_depth`, `boundary_force_per_depth` | s, kg/(s m), N/m | per step: its end time, and per tag the SSP-RK3-weighted mass and momentum flux out (S, B) and (S, B, 2); Σ dt · force is `boundary_impulse_per_depth`, Σ dt · mass flow the mass that left |
| `misuse_last_time_by_tag` | s | {count: {tag: t}}: the end time of the last step in which each misuse count grew there |
| `step_count`, `first_order_cell_stages`, `first_order_cells` | — | as above |
| `wall_edge_midpoints` | m | (W, 2) the NoSlipWall edges |
| `wall_traction` | Pa | (K, W, 2) force per area of the gas on the wall, pressure and viscous |
| `wall_shear_stress` | Pa | (K, W) `mu du_t/dn` into the gas, `t = (-n_y, n_x)` of the outward normal `n` (on a lower wall, t = +x) |
| `inward_heat_flux` | W/m^2 | (K, W) heat flux from the wall into the gas |
| `extrapolated_inflow_edge_stages`, `clipped_inflow_edge_stages`, `ignored_outflow_pressure_edge_stages`, `outflow_backflow_edge_stages`, `shocked_inflow_edge_stages`, `velocity_inflow_backflow_edge_stages` | — | boundary misuse counts (Boundary conditions); 0 in a correct use |
| `shocked_inflow_edges_at_end_by_tag` | — | {tag: (edges failing in the final state, supersonically entering edges)} of each `SupersonicInflow` |
| `misuse_edge_stages_by_tag` | — | the same four counts per boundary tag, {count name: {tag: edge-stages}}; tags with none are left out |
| `misuse_edge_stages_by_tag_at_times` | — | (K,) the same, cumulative from the start, at each instant of `time` (the change over the last interval shows whether a misuse is still going on) |

Arrays are read-only.

## Validation

The cases, references and gates were registered before the code (with one amendment before the gates were run).
References are exact: the Riemann problem of an ideal gas (Toro, *Riemann Solvers and Numerical Methods for Fluid
Dynamics*, ch. 4, written in the tests), the θ–β–M relation, the Prandtl–Meyer function, the isentropic area–Mach
relation, Shu's isentropic vortex, and the linear reflection coefficients of the boundary conditions. One
independent tool, Clawpack 5.15.0 (BSD-3-Clause), gives stored values for a 2D Riemann problem. No GPL or LGPL flow
solver was run or read.

**Setup.** Linux container, one BLAS thread, Python 3.12. Tests: `tests/galerkin/test_compressible_flow_*.py`;
most gates are slow tests.

| Id | Case | Gate | Measured |
|---|---|---|---|
| R1 | Sod (Toro test 1) on the 1 × 0.05 strip of structured triangles, slip walls, h = 1/100, 1/200, 1/400 | L1 rel(ρ) at 1/400 ≤ 1.0e-2; order 1/200 → 1/400 ≥ 0.6; same-type triangles of a column agree to 1e-10 with periodic sides | 9.1e-3, 4.9e-3, 2.7e-3; order 0.87; spread 1.2e-14 (largest \|v\| 8.5e-3): met. With slip walls (reported): spread 0.26, largest \|v\| 0.054 |
| R2 | Strong shock (Toro test 3) | completes; L1 rel(ρ) at 1/400 ≤ 5.0e-2; order ≥ 0.5 | 0.123, 0.069, 0.044; order 0.65; 363,507 first-order cell-stages at 1/400: met |
| R3 | Near vacuum (Toro test 2) | completes; min ρ, min p > 0; L1 rel(ρ) at 1/400 ≤ 5.0e-2 | 2.1e-2, 1.1e-2, 5.8e-3; min ρ 0.013, min p 0.0026: met |
| R4 | R1–R3 on perturbed unstructured triangles (Gmsh, h = 1/200) along x, y and the diagonal | R1 ≤ 2.0e-2; R2, R3 complete | R1 5.3e-3, 5.1e-3, 6.0e-3; R2 5.5e-2, 5.6e-2, 5.9e-2 and R3 1.0e-2, 1.0e-2, 1.2e-2 complete: met |
| U1 | R1 at 1/100 in the unit problem and scaled to SI (ρ × 1.2, p × 1e5, lengths × 1e-3) | ≤ 1e-10 relative in ρ, u, v, p | 7.8e-15: met |
| W1 | M = 2 onto a 10° wedge (Gmsh), steady by t = 1.2; exact β = 39.31°, p2/p1 = 1.7066 | at h = 1/160 plateau within 1.0 %, shock angle within 0.5°; plateau error falls on refinement | plateau −8.4e-5, 1.1e-5, 5.9e-6 (h = 1/40, 1/80, 1/160); angle 39.45°, 39.08°, 39.25°: met. The 1/160 run took 1,723 s with one other run on the machine (budget 1,800 s) |
| P1 | M = 2 around a 10° corner (Gmsh), steady by t = 1.0; exact M = 2.3849, fan rays 30.00° and 14.79° | at h = 1/160 plateau Mach within 1.0 %; both fan rays within 1° | Mach error 5.4e-4, 6.3e-5, 4.6e-5; rays 30.60° and 14.07° at 1/160 (32.55°, 11.76° at 1/40): met. The 1/160 run took 1,775 s alone (1,825 s with one other run; budget 1,800 s) |
| V1 | Shu's vortex through the periodic 10 × 10 box for one period, n = 32, 64, 128, structured and perturbed | order on the last pair ≥ 1.8 without a limiter, ≥ 1.5 with Venkatakrishnan | none: 2.25 (structured), 2.24 (perturbed); Venkatakrishnan: 2.24, 2.23 (L1 2.5e-4 at n = 128): met. Five periods without a limiter (reported): 5.4e-3, bounded |
| F1 | Free stream on perturbed meshes: M = 0.5 at 30° through SubsonicInflow, SubsonicOutflow and slip walls (Gmsh); M = 2 at 30° through supersonic conditions (Gmsh); M = 0.5 and 2 through periodic pairs; 200 steps | every primitive ≤ 1e-12 (velocities over c∞) | ≤ 1.0e-15 in all four: met |
| C1 | Periodic box (perturbed), random smooth state, 244 steps | mass, momenta, energy ≤ 1e-13 | 9.1e-15, 1.3e-15, 6.2e-16, 8.3e-15: met |
| C2 | Closed box of slip walls, 233 steps | mass and energy ≤ 1e-13; momentum change minus the wall impulse ≤ 1e-12 | 8.5e-15, 8.4e-15; 2.6e-16 (the change itself 0.24 and 0.12): met |
| B1 | Uniform M = 0.3 channel between SubsonicInflow and SubsonicOutflow, 2,000 steps; a pressure pulse of 1e-4 sent to each end | uniform to 1e-11; reflected/incident within 0.05 of −1 (outlet) and −0.538 (inlet) | 2.1e-14; −0.986 and −0.538: met |
| K1 | Quirk's odd–even test: Mach-6 shock down a channel of 200 × 20 split squares, centreline nodes moved by ±1e-6 h | with the remedy, max \|v\| / shock speed ≤ 1e-3 | **0.244 with the remedy (0.078 with pure HLLC): registered, not met** |
| K1′ | Second registration after K1: the same test on a 400 × 20 channel to 0.85 of its length, meshes S (one diagonal), A (alternating diagonals), X (crossed), P (perturbed); paired difference D of v with and without the ±1e-6 h perturbation, over the shock speed | pure HLLC grows on some mesh (D ≥ 1e-3, growth ≥ 10×); there the remedy and HLLE stay ≤ 1e-5 | pure HLLC: A 7.6e-2 (233×), X 3.3e-2 (10×); the remedy 1.5e-7 and 4.5e-8, HLLE 1.1e-7 and 4.3e-8: met; the default `carbuncle_remedy=True` stays |
| Q1 | Slender nozzle (half-angle ≤ 3°), SubsonicInflow to SupersonicOutflow, h = 0.05 | exit-plane mean Mach within 2 % of the area–Mach relation | 1.4647 against 1.4674 (−0.18 %): met |
| X1 | Lax–Liu configuration 3 against stored Clawpack 5.15.0 values (HLLE, 1200 × 1200), our n = 50, 100, 200 split squares | L1 rel(ρ) difference at n = 200 ≤ 3.0e-2; decreasing over the ladder | **6.9e-2, 6.4e-2, 6.3e-2 (decreasing): registered, not met** |
| S1 | Refusals and positivity | refused before stepping; a non-positive state raises `CompressibleFlowPositivityError` with its place | every case: met |
| D1 | Repeated runs | bit-identical | met |
| T1 | Cost, one thread | R1 at 1/400 ≤ 120 s; each test file's default (non-slow) selection ≤ 120 s | R1 at 1/400: 84 s and 86 s alone (121 s with two other runs, 165 s with five); each file's default selection ≤ 30 s (re-measured 2026-12-23: six of the twelve files have non-slow tests, the longest `injections` at 29.7 s, 58.5 s in all): met |
| O1 | A Mach 2 duct (ρ 1.4, p 1, sound speed 1) held at 6 and 8 times its inflow pressure by a `SubsonicOutflow` (below the outflow limit 8.734), 40 × 4 and 80 × 8, to t = 0.6 | the shock (where p crosses (1 + p_b)/2 on the middle row) within 0.025 of the Rankine–Hugoniot position on the fine mesh and no further off than on the coarse; the state behind within 1 % on the fine mesh; net outflow at the end; gas entering only before t = 0.05; not found broken | shock 0.05 and 0.10 cells off (6), 0.08 and 0.15 cells (8); the state behind within 0.55 % and 0.09 % (6), 0.2 % and 0.07 % (8); net outflow +0.195 and +0.182 (exact 0.193), +0.052 and +0.053 (exact 0.054); gas entered in 3 steps before 0.0061 s (8, coarse): met |
| O2 | The duct at 20 (above the limit: the gas behind the shock moves inward at 1.26 times the inflow's sound speed) | refused | found broken at t = 0.263 s by the entropy rule, 22.7 kg/(s m) entering at the end: refused, met |
| O3 | The backflow warning on the ducts of O1 at 8 and 8.5, and on a backward-facing step whose vortex reaches the outflow (the outflow 1.0 step lengths behind it) | quiet on the ducts below the limit and given on the step: a share of entering gas that separates them | the duct at 8 warned: 238 edge-stages, all while the shock settles (40 × 4), an entering share of 0.0183 of the outflow (80 × 8); at 8.5 a share of 0.187 (gas entering until 0.079 s); the step 0.0038, its answer 10.8 % apart between a short and a long duct. **Registered, not met**: no share separates them; the warning is kept for any entering gas, and its words say that the answer depends on that gas |
| (a)–(f) | Injected defects | (a)–(e) detected | (a) HLLC star speed sign: refused (R1 does not finish); (b) limiter ignored: R2 L1 5.2e-2 > 5e-2; (c) SubsonicInflow normal flipped: F1 8.5e-2; (d) RK3 weight: V1 diverges; (e) γ for γ − 1: refused at the first step: all detected. (f) remedy off: K1 0.078 > 1e-3, reported (the remedy's own value also exceeds the bound) |

**K1, not met.** On structured split-square triangles the moving Mach-6 shock drives a transverse velocity of its
own near the walls (the front runs ahead along the top wall, where the diagonals meet it), so the registered measure
does not isolate the odd–even instability it was meant to catch. First-order HLLE gives 0.075–0.09 at nx = 100 too.
*Post hoc*: the same runs without the ±1e-6 h perturbation differ from the perturbed ones by at most 2.8e-7 of the
shock speed with the remedy and 9.2e-8 without, so the perturbation does not grow; the tests assert that (≤ 1e-5)
as a regression guard. The hybrid flux makes the wall effect larger (0.244 against 0.078), not smaller.

**K1′, the remedy's default.** A second registration after K1, run before any change of the default. The paired
difference D of v (with and without the ±1e-6 h perturbation) at the end, over the shock speed, its growth from the
first output, and the single-run max |v| / shock speed:

| Mesh | Pure HLLC | Remedy (default) | HLLE |
|---|---|---|---|
| S, one diagonal (K1's) | 4.9e-8 (0.5×); 0.100 | 4.2e-8 (1.0×); 0.371 | 2.1e-8 (0.5×); 0.077 |
| A, alternating diagonals | **7.6e-2 (233×)**; 0.223 | 1.5e-7 (1.1×); 0.048 | 1.1e-7 (1.2×); 0.040 |
| X, crossed | **3.3e-2 (10×)**; 0.152 | 4.5e-8 (1.1×); 0.044 | 4.3e-8 (1.0×); 0.045 |
| P, perturbed 0.2 h | 7.1e-8 (0.9×); 0.055 | 4.4e-8 (1.5×); 0.096 | 4.2e-8 (1.4×); 0.062 |

The odd–even mode grows under pure HLLC on the alternating and crossed meshes and not on K1's mesh, and the remedy
stops it, so the remedy stays on by default. On K1's mesh the remedy makes the wall effect larger (0.371 against
0.100); K1's verdict, at the default setting, is unchanged.

**X1, not met.** The cause was found *post hoc*. Clawpack's own solution is converged to 0.55 % (its 400 × 400 run
against the stored 1200 × 1200 one), and our HLLE flux gives the same difference as HLLC (6.1e-2 at n = 200). The
difference sits where gas enters through the extrapolated left and bottom sides: across y = 0.5 at x = 0.1 the exact
solution is a single shock at y ≈ 0.38 (Clawpack has it), while ours has a smeared plateau over y = 0.28–0.64. On
split squares the boundary triangle's average sits h/3 along the wall from the triangle that would be across the
edge, so an extrapolated ghost is not exact for a flow uniform along the inward normal (on a Cartesian grid it is),
and where the inflow is supersonic the flux is that ghost's. A 1D problem in y with extrapolated sides goes 2D (a
spread of 2.1 across x) at first order too; with periodic sides it stays 1D to 1e-14. On the domain [−0.5, 1.5]²,
whose sides are too far for that disturbance to reach the unit square by t = 0.3, the difference inside
[0, 1]² is 1.6e-2 (n = 50) and 8.0e-3 (n = 100). Neither a tangentially reconstructed nor a fully reconstructed
ghost helped (the latter is unstable). Prescribe the state (`SupersonicInflow`) where gas enters.

**Fixed during implementation, before the gates were run** (found by F1 and by R1's transverse check):

- `SubsonicInflow` used the incoming Riemann invariant `u_n − 2c/(γ − 1)` instead of the outgoing one. The linearized
  scheme of a uniform M = 0.5 channel then had real eigenvalues up to +2,273 per second at h = 0.05 (also +49 at
  first order); with the outgoing invariant all are negative.
- `SupersonicOutflow`'s ghost is the cell average (see Boundary conditions).
- The limiter takes its bounds per vertex and then over the cell's three vertices: the same set of neighbours, four
  times less work.

**Changes from the registration (no gate changed):**

- Names, for the units registry: `initial_mass_density` (the registry refuses `density`), `SupersonicInflow`'s
  `mass_density` and `prescribed_velocity` (`velocity` is retired as a parameter name), `SubsonicOutflow(pressure)`,
  `Periodic(tags=(first, second), translation=...)`; conditions and `IdealGas` take their quantities by keyword, and
  `IdealGas` has no defaults (`AIR` is air). physmat adds `heat_capacity_ratio`, `specific_gas_constant`,
  `total_pressure`, `total_temperature`, `end_time`, `courant_number` and `translation`, the api place and initial_
  role of `pressure` and the initial_ role of `mass_density`. The renamed module gives bit-identical results.
- `boundary_impulse_per_depth` and `boundary_tags` were added to the result for C2.
- SciPy's sparse matrices (already a galerkin dependency) sum the fluxes; the registration said NumPy only.
- Fixed before the evaluated runs, where the registration left them open: the W1 and P1 domains, end times and
  measuring windows, the fan-ray measure (the exact centred fan stretched to fit the Mach number on arcs of radius 0.4,
  0.5 and 0.6), the Q1 nozzle and mesh, the X1 reference grid (1200 × 1200, 890 s; 1600 × 1600 was over the 30-minute
  budget) and our X1 ladder (n = 50, 100, 200; 400 was over the budget), and the B1 probe method.

### Viscous validation (stage 2)

Registered before the viscous code, with three amendments (the second before the cylinder runs, the third, N4′ and
N5′ on a longer plate, after the N4 and N5 results and before their own runs). References: exact
solutions (wall fluxes of quadratic profiles, the decaying shear wave, compressible Couette flow with viscous heating,
integrated in the tests), the compressible flat-plate similarity solution in the Howarth–Dorodnitsyn variables with
the actual μ(T) (solved in the tests), and the repository's incompressible engine (`galerkin.navier_stokes`,
Taylor–Hood) for the cylinder. **No external flow solver was compared:** PyFR could not be run on this machine, and
the incompressible engine, from the same repository, is not a fully independent reference. Sutherland's law uses
White's coefficients for air (*Viscous Fluid Flow*, 3rd ed., table 1-2).

**Setup.** As above; tests: `tests/galerkin/test_compressible_flow_viscous.py`.

| Id | Case | Gate | Measured |
|---|---|---|---|
| N0 | Quadratic u(y), T(y) at the centroids; wall shear and heat flux at the wall edges; aspect ratios 1, 10, 100, right-angle and perturbed splits; ny = 8, 16, 32 | AR 1 and 10: within 2 % at ny = 16, order ≥ 0.9; AR 100 reported (10 %) | right-angle: shear 1.04e-2, heat 1.39e-2; perturbed: 1.18e-2, 1.57e-2; order 1.0 at every aspect ratio: met |
| N1 | Decaying shear wave, periodic box, M ≈ 0.1, ε = 1e-3, n = 16, 32, 64 | decay rate within 1 % at n = 64; L2(u) order ≥ 1.8, structured and perturbed | rate error 4.0e-4 (structured) and −3.7e-4 (perturbed); orders 2.27, 2.02 and 2.08, 1.89: met |
| N2 | Couette flow with viscous heating (M 0.5 on the wall sound speed), both plates isothermal, ny = 8, 16, 32; started from the exact solution and marched to t = 5, about 3 % of the viscous time H²/ν (so it checks that the discrete steady state stays near the exact one, not the approach to it) | u, T within 1e-3 at ny = 32; order ≥ 1.8; wall heat flux within 1 % | T 8.6e-3, 1.8e-3, 4.4e-4 of the rise (orders 2.22, 2.06); heat 2.1e-4; u 3e-5 at every level (the exact u is linear, so its order is not decidable): met |
| N3 | The same with an adiabatic lower plate | adiabatic wall temperature within 0.5 %; heat flux at the isothermal plate within 1 % | wall temperature 9.4e-7 of the rise; heat 1.1e-4; the adiabatic wall's flux exactly 0: met |
| N4 | Flat plate, M 0.2, Re_L 1e4, adiabatic, constant μ, k; plate from x = 0 to the outlet at x = L; dy_wall 8e-3, 4e-3, 2e-3 L (aspect ratio 10) | c_f √Re_x within 3 % over 0.4 ≤ x/L ≤ 0.8 at the finest level, errors falling (0.2–0.4 reported) | **4.9 %, 2.8 %, 3.1 % (0.2–0.8: 8.8 %, 4.3 %, 3.1 %): registered, not met** |
| N5 | Flat plates, M 2 and 5, Re_L 1e5, Sutherland, Pr 0.72, adiabatic and isothermal (T_w = T∞); dy_wall 4e-3, 2e-3, 1e-3 L | over 0.2–0.8 at the finest level, errors falling: c_f √Re_x within 3 %; adiabatic wall temperature within 1 %; isothermal Stanton √Re_x within 5 % | **c_f 7.9 % (M 2 adiabatic), 8.2 % (M 2 isothermal), 11.5 % (M 5 adiabatic), 8.7 % (M 5 isothermal); Stanton 7.0 % and 7.4 %: registered, not met.** Wall temperature: M 2 4.0 %, 3.1 %, 0.84 %: met; M 5 4.5 %, 1.3 %, 1.06 %: **registered, not met** |
| N4′ | Flat plate continued to x = 1.6 L (amendment 3), M 0.2, Re_L 2e4, adiabatic; dy_wall 8e-3, 4e-3, 2e-3 L | as N4 | 18.8 %, 2.4 %, 0.22 % (0.2–0.8: 46 %, 4.2 %, 1.1 %); 1,784 s at the finest, with short test runs beside it: met |
| N5′ | The same plate, M 3, Re_L 1e5, Sutherland: adiabatic, and isothermal at T_w/T∞ = 2; dy_wall 4e-3, 2e-3, 1e-3 L | as N5 | **not evaluated: the finest runs took 2,303 s (its first 14 minutes beside one short test process) and 2,207 s alone (budget 1,800 s).** Reported: adiabatic c_f 7.3 %, 2.5 %, 5.1 %, wall temperature 7.1 %, 3.0 %, 0.94 %; isothermal c_f 7.4 %, 1.7 %, 3.5 %, Stanton 39 %, 4.8 %, 3.2 %; wall pressure 3–9 % above p∞ |
| N6 | Cylinder, Re 20, M 0.1, against `galerkin.navier_stokes` on the same mesh (wall cell 0.1 D, 2,249 triangles), t = 40 D/U | C_D within 2 %, recirculation length within 3 % | **C_D 1.969 against 2.307 (−14.6 %), L_r 0.775 D against 0.901 D (−14.0 %): registered, not met** |
| N7 | Closed box of adiabatic walls, random smooth state, ≥ 200 steps | mass, energy ≤ 1e-13; momentum change minus the wall impulse ≤ 1e-12 | 6.6e-15, 5.4e-15; 1.8e-16: met |
| N8 | Uniform state with transport, periodic | ≤ 1e-12 after 200 steps | 1.1e-16 after 216 steps: met |
| N9 | `transport_model=None` | stage-1 results bit-identical | bit-identical: met |
| N10 | Refusals: μ, k, Pr, T_ref, S ≤ 0; a wall temperature ≤ 0; text and booleans; NoSlipWall without a transport model | refused before stepping | every case: met |
| N11 | Injected defects: (a) edge-normal correction dropped; (b) viscous work missing; (c) k with Pr inverted; (d) wall velocity not mirrored | each detected by N0–N3 | Couette T error at ny = 8 (baseline 8.2e-3): (a) 4.5e-2, (b) 0.113, (c) 0.204, (d) 3.3e-2 (seen through T, not u): all detected. After the review's wall-flux change (below), (d) leaves the T error at 8.36e-3 against 8.23e-3: **(d) registered, not met**. After the edge-normal fix (below): baseline 8.62e-3; (a) 4.5e-2, (b) 0.112, (c) 0.203, (d) 8.75e-3 |
| N12 | Cylinder, Re 40, on N6's mesh: C_D at M 0.2 and 0.1, extrapolated in M² to M → 0, against `galerkin.navier_stokes` (amendment 2) | within 2 % | **1.5259 and 1.5196, so 1.5175 at M → 0, against 1.7013 (−10.8 %): registered, not met.** L_r 1.947 D against 1.983 D (−1.8 %, reported) |

**Measured before the review fixes.** N4 to N12 (and the post hoc plate runs below) were measured before the review's wall-flux and edge-normal fixes; N0, N2, N3 and N11 were measured again after them (N1's n = 64 values were not). The plate regression guard (N5's coarsest mesh, M 2 adiabatic, dy_wall 4e-3, 0.2–0.8 L; not a gate) moved from c_f 8.8 % and wall temperature 4.0 % to 16.5 % and 2.2 %. A re-run of the plates after the fixes is to be registered.

**The edge-normal fix on the plates (*post hoc*, not gates).** The same runs before (centroid-line correction) and
after the fix, adiabatic plates, two flow-through times, one thread, two runs at once. Errors are the largest
over the window; wall temperature on the wall cells. Rows that got worse are in bold.

| Plate | c_f 0.2–0.8 L | c_f 0.4–0.8 L | wall T 0.2–0.8 L | wall T 0.4–0.8 L |
|---|---|---|---|---|
| M 0.2, Re_L 1e4, constant μ, to 1.6 L, dy_wall 4e-3 (2,430 triangles) | 4.4 % → 2.1 % | **0.54 % → 2.1 %** | 0.035 % → 0.018 % | 0.012 % → 0.010 % |
| M 2, Re_L 1e5, Sutherland, to 1.6 L, dy_wall 2e-3 (6,120 triangles) | 3.8 % → 2.1 % | 1.7 % → 1.3 % | 3.1 % → 1.2 % | 1.5 % → 0.76 % |
| M 2, Re_L 1e5, Sutherland, to L, dy_wall 4e-3 (the regression guard) | **8.8 % → 16.5 %** | not measured | 4.0 % → 2.2 % | not measured |

**N4 and N5, not met.** The cause was found *post hoc*: the registered plate runs to the outlet. With the plate
continued to x = 1.6 L (Re_L and the windows unchanged) the errors fall with the mesh and, at the finest level, are:

- N4: 0.27 % (5.7 %, 0.54 %, 0.27 %);
- M 2 adiabatic: c_f 2.5 % and wall temperature 0.67 %;
- M 2 isothermal: c_f 1.4 % and Stanton 0.60 %;
- M 5 isothermal: c_f 1.6 % and Stanton 0.73 %.

M 5 adiabatic keeps 6.7 % over 0.4–0.8, for a physical reason. Its wall pressure is above p∞ by 27 %, 18 %, 15 %
and 12 % at x = 0.2, 0.4, 0.6 and 0.8 L. The viscous interaction parameter is χ̄ = M³/√Re_x = 0.88 to 0.44, and
the weak-interaction estimate 1 + 0.31 χ̄ gives 1.19 at x = 0.4. So the zero-pressure-gradient similarity solution
does not apply there: on a plate, compare with it only where χ̄ is small (within 2.5 % at χ̄ ≤ 0.06 here; 6.7 % at
χ̄ = 0.44–0.88).

**Keep the outlet behind the wall you measure.** With the outlet 0.2 L behind the last measured point (the plate
running to the outlet), c_f was 3 % (M 0.2) to 8 % (M 2) off. With 0.8 L it was 0.3–2.5 %. Put the outlet at least
0.8 of the measured length behind the last point you measure.

**N6 and N12, not met: mostly the inlet.** The compressible `SubsonicInflow` holds the free stream's total pressure
and temperature, and with the cylinder's blockage its inlet speed falls to 0.88–0.95 U, while the incompressible run
prescribes U. Given the compressible run's inlet profile, the incompressible engine gives the following:

- N12: C_D 1.4389 (M 0.2) and 1.4522 (M 0.1). The compressible values are then +6.0 % and +4.6 % above it
  (+4.2 % at M → 0), and L_r is +12 % above it.
- N6: C_D +3.6 % and L_r +6.4 %.

The residual difference falls from M 0.2 to M 0.1. On this mesh it does not show the growth with 1/M that the
amendment predicted for the flux's low-Mach dissipation. On the finer study mesh (wall cell 0.05 D, 3,284 triangles)
it falls further:

- C_D 1.5107 (M 0.2) and 1.5044 (M 0.1) against 1.7256, so −12.9 % at M → 0;
- against the matched inlet, +3.3 % and +2.0 %, so **+1.5 % at M → 0**;
- L_r within 0.7 % of the matched-inlet value.

The M 0.1 run there took 120,732 steps and 3,174 s, over the 30-minute budget: a study run, not a verdict. C_D still moved by 1.8–5.9 % over the last 10 D/U (sound
waves between the reflecting boundaries); the verdict uses t = 40, as registered. The runs took 616 s and 902 s alone, and 380 s for M 0.2 (2–3 minutes of it
shared with one short script).
**For drag at low Mach numbers, prescribe the same inflow in both models**, or compare at the same mass flow; an
inlet that fixes the totals is not the same flow as one that fixes the velocity.

**Cost of the plates.** The finest runs took 1,203–1,819 s with four runs on four cores. Alone they take 667–775 s,
with the same steps and values. The measured step counts are 0.994–1.015 of those predicted from the time-step
limit, except M 5 adiabatic at the finest level: 1.25, because the hot wall raises the sound speed near it.

The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.

**Study runs, not in the test suite.** The test suite keeps the cheaper levels: W1 and P1 at h = 1/40 and 1/80, V1 at
n = 32 → 64, K1 on a channel of nx = 100, Q1 at h = 0.1, X1 at n = 50 and 100, R2 and R3 at
h = 1/100 → 1/200, B1 at h = 1/400. The finest levels in the table above (W1, P1 at 1/160; V1 at 128; K1 at nx = 200; Q1 at h = 0.05; X1 at n = 200; R2 and R3 at 1/400) and the five-period V1 run are study runs with the stage-1
code; their numbers are those above.

### Velocity inlet validation

Registered 2026-12-23 with amendment 1, before any code. Tests: `tests/galerkin/test_compressible_flow_velocity_inlet.py`.

| Id | Case | Gate | Measured |
|---|---|---|---|
| VI1 | Free stream, M 0.5 at 30°, along a perturbed Gmsh channel, `SubsonicVelocityInflow`, `SubsonicOutflow`, slip walls, 200 steps | every primitive ≤ 1e-12 (velocities over c∞) | ≤ 1.0e-15: met |
| VI2 | B1's channel (h = 1/400) at M 0.3 and 0.1 with the new inlet and `SubsonicOutflow`, 2,000 uniform steps; a pressure pulse of 1e-4 sent to the inlet, B1's probe | uniform to 1e-11; reflected/incident within 0.05 of +1 at both M | uniform 1.9e-14 and 4.1e-14; R 0.9996 and 0.998: met. Reported: the entropy wave's ρ'/ρ over p'/p 0.559 at M 0.3 (predicted 0.571); at M 0.1 it does not reach the probe within the run |
| VI3 | The channel (h = 1/50) at M 0.3 from a uniform state at T∞, inlet T_b = 1.1 T∞, to 1.5 flow-throughs | behind the contact T within 1e-3 of T_b, u within 1e-3 of U; backflow count 0 | T 1.2e-14, u 2.9e-14; 0: met |
| VI4 | Re 40 cylinder, mesh A (wall cell 0.1 D, 2,249 triangles), M 0.2 and 0.1, t = 40 D/U, both forms; the verdict with the velocity form (amendments 1 and 2) | X(0) = (4 X(0.1) − X(0.2))/3: C_D within 2 % of 1.7013; L_r within 3 % of 1.983 D | **C_D 1.8036 and 1.9256, so 1.9663 (+15.6 %): registered, not met.** L_r 2.089 and 2.047 D (+5.3 % and +3.2 % at each M), so 2.034 D at M → 0 (+2.5 %): met; the extrapolation of values at one instant of an oscillation of ±10 % does not measure the scheme (below) Reported below: the fluctuation, the mass-flux form, the time mean |
| VI1b | VI1 through `SubsonicMassFluxInflow` (flux ρ∞ U along the channel) | as VI1 | ≤ 1.0e-15: met |
| VI2b | VI2's channel with `SubsonicMassFluxInflow` at M 0.1 and 0.3 | uniform as VI2; reflected/incident within 0.05 of (1 − γM)/(1 + γM) | uniform 4.1e-14 and 2.0e-14; R 0.7530 against 0.7544 and 0.4083 against 0.4085: met |
| VI5 | Refusals: velocity outward, along the boundary or zero; supersonic normal speed; T_b ≤ 0; text, booleans, wrong lengths, a missing argument; the vacuum case | refused before stepping; the vacuum case raised at its stage | every case: met (the vacuum case: `CompressibleFlowPositivityError` at stage 1 of step 0) |
| VI6 | VI2 at M 0.3 scaled to SI (ρ × 1.2, p × 1e5, lengths × 1e-3, R 287.05) | ≤ 1e-10 relative in ρ, u, v, p | 9.5e-14: met |
| VI7 | Existing cases without the new condition: Sod (HLLC and HLLE), Toro 3, a subsonic periodic channel, Quirk, two Couette runs, two plates; and the default test selection of the compressible flow files | bit-identical to outputs stored before the change; the new counter 0 | identical (SHA-256 of every result array); the default selection passes: met |
| VI8 | Injected defects: (a) J+ sign flipped; (b) the temperature ignored; (c) the tangential velocity dropped; (d) the given T used for c*; (e) the direction check removed | each detected by its named gate | (a) VI2 R −0.84; (b) VI3 T error 0.091; (d) the ghost check fails; (e) the outward velocity runs: detected. **(c) registered, not met: VI1 does not see it** (deviation 1.0e-15), because its stream runs along its channel, normal to the inlet, with no tangential part. Post hoc: a free stream at 30° across the inlet with periodic sides sees it (0.26; 2.5e-16 without the defect) |
| VI5b | Refusals of the mass-flux form: direction outward, along the boundary or zero; flux ≤ 0; T ≤ 0; text, booleans, wrong lengths, a missing argument; a flux no subsonic inflow carries | refused before stepping; the last at its stage | every case: met |
| Ghost | Amendment 1: for 50 random inside states moving unlike the given velocity, the ghost pressure against p_i (c*/c_i)^7 computed from J+ | within 1e-12 relative | 1.8e-15: met |
| Ghost (mass flux) | For random inside states: the ghost's ρ u_in against the flux, its (p, u_n) on the inside invariant with the inside entropy, ρ = p/(R T), the velocity along the direction (not registered; a check of the construction) | within 1e-12 relative | 6.7e-15: met (a check, not a gate) |
| VI9 | Cost | VI1–VI3, VI5–VI7 ≤ 120 s per test file's default selection; each VI4 run ≤ 30 minutes alone | the default selection 13.6 s (VI2 with VI6, 285 s, VI2b, 207 s, and VI8, 43 s, are on the slow list), one thread: met; VI4 not run yet |

**VI4, not met: the resonator.** The judged mesh is mesh A (amendment 2: on mesh B neither Mach number fits 30 minutes,
0.0253 and 0.0268 s per step alone, 2,290 and 3,320 s predicted to t = 40). The four mesh A runs took 591, 890, 636
and 920 s (the first three beside test runs, load about 2; the fourth alone). What they show:

| Form | M | C_D at t = 40 | fluctuation over 30–40 D/U | fitted period (D/U) | L_r (D) | mean inlet-cell speed |
|---|---|---|---|---|---|---|
| velocity | 0.2 | 1.8036 | 17.1 % (1.628 to 1.936) | 5.08 | 2.089 | 0.9994 U |
| velocity | 0.1 | 1.9256 | 21.2 % (1.635 to 2.043) | 2.45 | 2.047 | 1.0006 U |
| mass flux | 0.2 | 1.8112 | 1.4 % | 5.15 | 2.119 | 0.9938 U |
| mass flux | 0.1 | 1.8032 | 1.6 % | 2.45 | 2.104 | 0.9985 U |

- With the velocity inlet (+1) and the pressure outlet (−1) the box rings, as amendment 1 predicted, and C_D at
  t = 40 is one instant of an oscillation of about ±10 %. The dominant period is a third of the longest
  quarter-wave period (15 and 7.2 D/U): the third harmonic of the resonator, not its fundamental. The draft's trigger
  for a relaxed outlet (a period within 10 % of 15 or 7.2 D/U) therefore does not fire as written, although the
  fluctuation is acoustic.
- The mass-flux form (R = (1 − γM)/(1 + γM)) damps it to 1.4–1.6 %: C_D 1.8005 at M → 0 (+5.8 %), L_r 2.096 D
  (+5.7 %). Not a verdict (amendment 1 keeps it with the velocity form); reported.
- *Post hoc*, the velocity form's mean C_D over 30–40 D/U is 1.8369 and 1.8092, so 1.8000 at M → 0 (+5.8 %), the
  same as the mass-flux form. So the remaining difference, about +6 %, is not the inlet: it is close to the
  matched-inlet difference of N12 on this mesh (+4.2 %), as the draft predicted (about +4 %).
- The low-Mach warning came at M 0.1 (both forms), not at M 0.2. No inlet backflow was counted.
- **Mesh B** (wall cell 0.05 D, 3,284 triangles; study runs, not judged; velocity form; 2,171 and 2,923 s, beside
  test runs part of the time), next to mesh A:

  | | mesh A | mesh B |
  |---|---|---|
  | C_D at t = 40, M 0.2 / 0.1 | 1.8036 / 1.9256 | 1.7783 / 1.9117 |
  | extrapolated to M → 0 | 1.9662 (+15.6 %) | 1.9562 (+15.0 %) |
  | fluctuation over 30–40 D/U, M 0.2 / 0.1 | 17 % / 21 % | 18 % / 23 % |
  | mean over 30–40 D/U, M 0.2 / 0.1 (*post hoc*) | 1.8369 / 1.8092 | 1.8146 / 1.7865 |
  | mean extrapolated to M → 0 | 1.8000 (+5.8 %) | 1.7771 (+4.5 %) |
  | L_r at t = 40, M 0.2 / 0.1 (D) | 2.089 / 2.047 | 2.043 / 1.990 |
  | the matched-inlet difference of N12 | +4.2 % | +1.5 % |

  The values at one instant hardly depend on the mesh; the means fall with it, by about as much as the matched-inlet
  difference does. So the error at an instant is the resonance, and the error of the mean is mostly the mesh.

**What rings (VI4p, amendment 3; study runs, not judged).** Mesh A's cell sizes, velocity form, M 0.2, t = 80 D/U:
the registered box, a box 18 D high instead of 12 D, and a box 27 D long instead of 18 D. The period (a sine fitted over
40–80 D/U) is 5.08, 5.03 and 7.48 D/U. The axial third harmonic predicted 5.00, 5.00 and 7.50; a transverse mode
between the walls would have given 4.90, 7.35 and 4.90. So it is the axial inlet–outlet resonator, as predicted. The
oscillation decays slowly: the fluctuation over the last 20 D/U is 7.6 % at t = 80 (17 % over 30–40 D/U).

| Id | Case | Gate | Measured |
|---|---|---|---|
| VI4m | VI4's case (mesh A, velocity form, M 0.2 and 0.1), to t = 80 D/U; the mean of C_D and L_r over the last 20 D/U, outputs every 0.2 D/U, extrapolated in M² (amendment 3; not a replacement for VI4) | C_D within 2 % of 1.7013; L_r within 3 % of 1.983 D | **C_D 1.8318 and 1.8029, so 1.7933 (+5.4 %); L_r 2.147 and 2.105 D, so 2.091 D (+5.5 %): registered, not met.** Predicted: C_D about +5.8 %, not met; L_r +2–3 %, met (wrong). 1,080 and 1,423 s; the first run had test runs beside it for 8 minutes |

With the period axial and the fluctuation above 1 % at the third harmonic at both Mach numbers, the trigger of
amendment 4 holds: a relaxed pressure outlet is the next registration (before any code).

## Limitations

- 2D, one calorically perfect ideal gas; laminar only (no turbulence model), no bulk viscosity.
- Explicit time stepping with a global time step; steady states by time marching only; the implicit range above.
- The wall shear and heat flux are first order in the wall distance (N0), and need a resolved layer: with three
  cells across a thermal layer the wall heat flux was 60 % off. Nothing warns about an unresolved layer, a cell
  Reynolds number of 1e7 or more, or a Knudsen number near 1 (outside the continuum); check the resolution
  yourself.
- On stretched cells the wall fluxes stay first order (N0, aspect ratios to 100, a single evaluation). The edge
  gradient is corrected along the edge normal: corrected along the line between the centroids instead, as before
  the review, a 0.1 % temperature ripple in air at rest grew to 604 K on cells of aspect ratio 20 and a Couette
  flow on cells of aspect ratio 1000 was 118 % off. Now the ripple decays (0.30 K to 4.2e-4 K) and the
  Couette flow is within 0.23 % (two tests). How fast a ripple decays on thin cells against its exact rate is
  not measured.
- No positivity-preserving limiter: a state that loses positivity is refused, not repaired.
- The default limiter leaves oscillations of 0.1–0.15 of the jump at weak shocks (p2/p1 ≈ 1.1); use
  `limiter="barth_jespersen"` there (above).
- No low-Mach correction: the scheme's pressure error grows as the Mach number falls. A run whose final state has
  more than half of its cells moving at Mach 1e-8 to 0.2 ends with a `RuntimeWarning` (gas at rest does not
  count).
- The subsonic boundary conditions reflect sound (above).
- `SupersonicOutflow` is not exact where gas enters (above, X1).
- With the carbuncle remedy on, a `SubsonicOutflow` pressure a few percent above the normal-shock pressure of a
  supersonic exit can leave the shock at the exit on a coarse mesh (about 1.03 times on 40 × 4 cells of the test
  channel, 1.05 times on 20 × 2); the run warns (above).
- A `SubsonicOutflow` pressure at or below the normal-shock pressure of a supersonic exit has no effect (counted and
  warned, above).
- On structured split-square triangles a moving strong shock drives a transverse velocity near walls (K1).
