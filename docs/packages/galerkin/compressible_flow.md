# 2D compressible flow: the Euler equations of an ideal gas

**English** | [한국어](../../locales/ko/pages/packages/galerkin/compressible_flow.md)

`galerkin.compressible_flow` is galerkin's first density-based solver for high-speed gas flow. It solves the 2D
Euler equations of a calorically perfect ideal gas on triangle meshes, with shocks, contact discontinuities and
expansions, in SI units, per metre of depth. Viscosity, heat conduction and no-slip walls are not part of it yet.

```python
from galerkin.compressible_flow import (IdealGas, AIR, SupersonicInflow, SupersonicOutflow, SubsonicInflow,
    SubsonicOutflow, SlipWall, Periodic, solve_compressible_flow_2d, CompressibleFlowPositivityError)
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
- **Steady flows** are reached by time marching to an end time you choose. `density_residual` (the area-weighted RMS
  of `d rho/dt` at the start of every step) shows how far the run is from steady.

### Boundary conditions

Every boundary edge must carry exactly one condition, by its tag; an untagged edge is refused (there is no silent
default wall). All of them are ghost states.

| Condition | Ghost state |
|---|---|
| `SupersonicInflow(mass_density, prescribed_velocity, pressure)` | the given state |
| `SupersonicOutflow()` | the boundary cell's average (extrapolation) |
| `SubsonicInflow(total_pressure, total_temperature, flow_direction)` | the outgoing Riemann invariant `u_n + 2c/(gamma - 1)` from inside; the speed along `flow_direction` from it, `T0` and isentropy; `p` and `rho` from `p0`, `T0` |
| `SubsonicOutflow(pressure)` | `p` given; entropy and the outgoing invariant from inside (a supersonic edge takes the inside state) |
| `SlipWall()` | the mirror state (normal velocity reversed) |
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
not warned; it cannot be told from one that moves.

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
is counted in `outflow_backflow_edge_stages`, and a `RuntimeWarning` names the tag. **A `SupersonicInflow` given a subsonic state** raises a
`RuntimeWarning` with the tag: every variable is fixed there, which is too much for a subsonic inlet (use
`SubsonicInflow`). A supersonic free stream along the boundary (a far-field side) is not warned.

**A `SubsonicInflow` whose `flow_direction` does not point into the domain** at any of its edges is refused before
the first step, with its tag.

**These conditions reflect.** They are not non-reflecting. A sound wave reaching `SubsonicOutflow` comes back with
its pressure amplitude reversed (reflection coefficient −1, the fixed pressure), and one reaching `SubsonicInflow`
comes back with `−(1 − M)/(1 + M)` (−0.54 at M = 0.3, the fixed `p0` and `T0`); B1 below measures both. Put the
boundaries far enough away, or run long enough, for the reflected waves to leave.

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
| `step_count`, `first_order_cell_stages`, `first_order_cells` | — | as above |
| `extrapolated_inflow_edge_stages`, `clipped_inflow_edge_stages`, `ignored_outflow_pressure_edge_stages`, `outflow_backflow_edge_stages` | — | boundary misuse counts (Boundary conditions); 0 in a correct use |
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

The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.

**Study runs, not in the test suite.** The test suite keeps the cheaper levels: W1 and P1 at h = 1/40 and 1/80, V1 at
n = 32 → 64 (one n = 128 case), K1 on a channel of nx = 100, Q1 at h = 0.1, X1 at n = 50 and 100, B1 at
h = 1/400. The finest levels in the table above (W1, P1 at 1/160; V1 at 128 on the perturbed mesh and with the
limiter; K1 at nx = 200; Q1 at h = 0.05; X1 at n = 200) and the five-period V1 run are study runs with the stage-1
code; their numbers are those above.

## Limitations

- Inviscid only (no viscosity, heat conduction or no-slip walls), 2D, one calorically perfect ideal gas.
- Explicit time stepping with a global time step; steady states by time marching only.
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
