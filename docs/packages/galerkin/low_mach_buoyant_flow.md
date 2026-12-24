# Low-Mach buoyant flow in 2D: natural convection of a gas with variable density

**English** | [한국어](../../locales/ko/pages/packages/galerkin/low_mach_buoyant_flow.md)

[Documentation home](../../README.md)

`galerkin.low_mach_buoyant_flow.solve_low_mach_buoyant_flow` solves steady natural convection of an ideal gas
whose density changes with temperature by much more than the Boussinesq model allows: air between walls 50 K or
more apart, a sealed enclosure at a few hundred kelvin of difference. The density follows the ideal gas,
rho = P/(R T), with a thermodynamic pressure P that is uniform over each enclosed fluid part and fixed by the
part's mass. Solid regions conduct heat as in [`galerkin.buoyant_flow`](buoyant_flow.md), whose Boussinesq engine
warns (non-Boussinesq) when beta · max|T − T_ref| exceeds 0.1 and points here for a gas. The document form is
[`thermal.low_mach_buoyant2d`](../simcase/low_mach_buoyant_flow.md).

Per metre of depth, on one conforming triangle mesh in metres, in each enclosed fluid part k:

    rho = P_k / (R T)                                                                   (equation of state)
    div(rho u) = 0                                                                      (mass)
    rho (u . grad) u - div tau + grad p = (rho - rho_ref) g + f,
        tau = mu(T) (grad u + grad u^T - (2/3)(div u) I),   rho_ref = P_k / (R T_ref)   (momentum)
    rho c_p u . grad T - div(k(T) grad T) = Q        (fluid);    -div(k grad T) = Q    (solids)
    integral over part k of rho dA = m_k,   m_k = P_fill |Omega_k| / (R T_fill)         (the part's mass)

with u = 0 on the whole boundary of every fluid part (its walls, moving lids and the fluid–solid interface) and T
continuous across the interface. p is the hydrodynamic pressure, with zero mean over each part; the full pressure is
P_k + p + rho_ref g · x (its gradient is rho g). This is the low-Mach form of Le Quéré et al. (2005): the hydrodynamic pressure is left out
of the equation of state (its relative size is Ma² and rho g H / P_k, both warned), and so are viscous dissipation,
bulk viscosity (Stokes' hypothesis) and dP_k/dt (the flow is steady). rho_ref only shifts p in an enclosed part.

```python
import numpy as np
from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.property_laws import SutherlandLaw

grid = rectangle_mesh(0.022, 0.02, 22, 20)                # 20 mm of air and a 2 mm wall on its right
row, column = np.divmod(np.arange(22 * 20), 22)
a = row * 23 + column                                     # the corners of each cell: a, b below, d, c above
b, c, d = a + 1, a + 24, a + 23
out = (row < 10) == (column < 10)                         # diagonals that leave all four corners of the air
triangles = np.vstack([np.where(out, [a, b, c], [a, b, d]).T, np.where(out, [a, c, d], [b, c, d]).T])
wall = grid.nodes[triangles].mean(axis=1)[:, 0] > 0.02
mesh = Mesh(grid.nodes, triangles, grid.boundary, grid.boundary_edges, wall.astype(int), ("air", "wall"))

air_mu = SutherlandLaw(reference_value=1.716e-5, reference_temperature=273.15, sutherland_temperature=110.4,
                       temperature_range=(200.0, 1000.0))       # user input: galerkin holds no material data
result = solve_low_mach_buoyant_flow(
    mesh, fluid_regions="air",
    dynamic_viscosity=air_mu, prandtl_number=0.71,    # k(T) = mu(T) c_p / Pr
    thermal_conductivity={"wall": 1.0},               # the solid regions (prandtl_number gives the fluid's k)
    specific_heat_capacity=1004.5, specific_gas_constant=287.0,
    fill_absolute_pressure=101325.0, fill_temperature=293.15,   # sealed at this state: it fixes the mass
    reference_temperature=293.15, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "bottom": (0, 0), "top": (0, 0)},     # the wall stops the air by itself
    prescribed_temperature={"left": 373.15, "right": 293.15},
    stabilization="none")
result.thermodynamic_pressure     # P_k per fluid part (Pa)
result.heat_rate_per_depth        # {tag: inward heat rate (W/m)}
```

## Inputs

| Argument | Meaning |
|---|---|
| `fluid_regions` | the fluid region name(s). Each edge-connected part of the fluid must be enclosed: `prescribed_velocity` on its whole boundary (walls (0, 0), lids tangential); the fluid–solid interface is no-slip |
| `dynamic_viscosity` | mu (Pa s): a constant, a `galerkin.property_laws.SutherlandLaw` or `TemperatureLaw` (or a `galerkin.thermal.ThermalConductivityModel`), alone or `{fluid region: ...}` |
| `thermal_conductivity`, `prandtl_number` | k (W/(m K)) in the same forms, alone or `{region: ...}`; or `prandtl_number` Pr > 0 for the fluid's k(T) = mu(T) c_p / Pr, `thermal_conductivity` then naming the solid regions only |
| `specific_heat_capacity`, `specific_gas_constant` | c_p and R (J/(kg K)), constants (alone or per fluid region), c_p > R. gamma = c_p/(c_p − R) enters only the Mach number |
| `fill_absolute_pressure`, `fill_temperature` | the state (Pa, K) at which each part was sealed: its mass m_k = P_fill \|Omega_k\| / (R T_fill). A scalar applies to every part that is not vented, a `{fluid region: value}` mapping to the parts holding those regions |
| `thermodynamic_pressure` | P_k (Pa) given for a vented part (`{fluid region: value}`, or a scalar for every part): its mass row is dropped and its mass is a result |
| `reference_temperature` | T_ref (K) of rho_ref = P_k/(R T_ref) |
| `gravitational_acceleration` | g (m/s², a 2-vector) |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`, `stabilization` | as `galerkin.conjugate_heat` with `element_order=2`; temperatures in K above 0; `"supg"` (default) or `"none"` |
| `body_force_density` | an extra force (N/m³) on the fluid, as `galerkin.buoyant_flow` |
| `initial`, `continuation_steps`, `newton_iterations` | an earlier result on the same mesh to start from; the largest number of gravity steps (default 8) and of Newton iterations per step (default 30) |

The air constants above (1.716e-5 Pa s, 273.15 K, 110.4 K, often attributed to White, *Viscous Fluid Flow*) agree
with physmat's NBS Circular 564 viscosity table to 6.6e-4 at its 65 points from 200 to 1000 K, which is the range to
use them in ([buoyant flow, temperature laws](buoyant_flow.md#temperature-dependent-viscosity-and-conductivity)).
Constant Prandtl number is the recommended conductivity of air: physmat holds no accepted conductivity of air.

## Discretization and solve

- Taylor–Hood P2/P1 velocity and pressure on each fluid part's sub-mesh, P2 temperature on the whole mesh, as
  `galerkin.buoyant_flow`. A fluid triangle with all three vertices on prescribed-velocity edges is refused (split
  it).
- The continuity is weak: −∫ rho u · grad q dA = 0 for every P1 q (no boundary term: the part is enclosed). The
  energy advection is the non-conservative rho c_p u · grad T.
- mu(T), k(T) and rho = P_k/(R T) are evaluated at every quadrature point from the P2 temperature (the 6 × 6
  Gauss–Duffy rule of the engine), and so is the mass integral ∫ P_k/(R T_h) dA.
- Newton's method with the full Jacobian in (u, p, T, P_k): the derivatives of rho in T (−rho/T) and in P_k
  (rho/P_k) in the inertia, the buoyancy, the continuity, the energy advection and the mass rows, mu'(T) in the
  viscous term (with its −(2/3) mu div u part), k'(T) in the conduction. The P_k unknowns are ordered last; each
  has a column and a mass row that are dense over its part. They are kept as a bordered system and factored with the
  rest, as in [buoyant flow](buoyant_flow.md#discretization-and-solve): nested dissection with diagonal pivots for the larger systems,
  else COLAMD; `factor_fill` reports nnz(L + U)/nnz(J) of the last factorization. With
  `stabilization="none"` the Jacobian is exact; with SUPG (rho c_p in its strong residual) tau is lagged.
- Convergence is the normalized residual of `galerkin.buoyant_flow` (per part and row group, with its rounding floor)
  and the mass row relative to m_k, at 1e-10. A trial step whose temperature leaves a law's range or reaches 0 K at a
  fluid or law triangle's dof or point, or whose P_k reaches 0, is halved, at most 30 times; after that the solve
  raises its convergence error naming the law (or the ideal gas) and the value. When Newton does not reach the
  tolerance, gravity is ramped as in `galerkin.buoyant_flow` (g/2^(n−1), …, g); at g → 0 the problem is conduction
  with k(T) and a uniform P_k. With g = 0 and nothing else driving a part (no body force, every prescribed velocity
  zero) its u and p are held at exactly 0 after each step, so the conduction state converges (before, the round-off
  left in u, about 1e-35 m/s, kept Newton from ever reaching the tolerance; `galerkin.buoyant_flow` shares the fix).
  The start is the prescribed velocities, zero p, the mean prescribed temperature per
  connected component, and P_k = P_fill.

## Results

`LowMachBuoyantFlowResult` keeps the fields of `BuoyantFlowResult` (`velocity`, `pressure`, `temperature`,
`fluid_parts`, `relative_energy_balance`, `newton_residuals`, `continuation`, `rayleigh_number`, `peclet_number`,
`warnings`, `stopped_at_rounding`, `dynamic_viscosity` and `thermal_conductivity` ranges) and adds:

- `thermodynamic_pressure`: P_k (Pa) per fluid part; `mass`: ∫ rho dA (kg per metre of depth) per part at the
  solution; `fill_mass`: the prescribed m_k (None for a vented part);
- `density`: P_k/(R T) at the fluid's P2 dofs (the velocity's);
- `mach_number`: the largest |u|/sqrt(gamma R T) per part; `hydrostatic_ratio`: rho_mean |g| H / P_k per part (H the
  part's extent along g);
- `heat`: the coupled system's heat rows with k and rho c_p frozen at the converged state, solved once more for T
  (a `galerkin.conjugate_heat` `ConjugateHeatResult`), and `heat_rate_per_depth`: their consistent reactions summed
  per prescribed-temperature tag (W/m, positive inward; a dof on two tags counts for the first). Nu = Q /
  (k(T_0) ΔT) of the benchmark is `heat_rate_per_depth["left"] / (k(T_0) ΔT)` for a hot wall tagged "left". The heat rates are not those of a
  `galerkin.conjugate_heat` call: that solver takes a constant rho_c per region, and rho c_p is not constant here.
- `factor_fill`.

The enthalpy terms of `heat` split ∫ rho c_p u · grad T into the exterior, the interior jumps and
−∫ T div(rho c_p u) exactly at the quadrature points: rho c_p T = c_p P_k/R is constant over a part. The last is the
Taylor–Hood defect: the discrete continuity holds against P1 functions only, so `relative_energy_balance` is not
zero (its size and mesh order are in the validation). Its scale is at least eps · sum(|A| |T|) over the heat rows / 1e-3, as in [buoyant_flow](buoyant_flow.md), so a cavity at one temperature is not measured against rounding.

## Refusals and warnings

- `ValueError` before the solve: a prescribed temperature at or below 0 K (naming the tag), or outside the range of a
  law on a triangle that uses it (naming the tag and the law); a fluid part with an edge that has no prescribed
  velocity ("open boundaries are not supported by the low-Mach solver yet", naming the part); a prescribed velocity
  with a normal component on any fluid edge, an inlet or an outlet, in either form (naming the tag: the weak
  continuity has no boundary term, so a through-flow would be forced to zero mass flux; a lid moving along itself
  is accepted);
  `specific_gas_constant` ≤ 0; `specific_heat_capacity` ≤ `specific_gas_constant`; `prandtl_number` ≤ 0; both
  `prandtl_number` and a fluid conductivity; a part named in `thermodynamic_pressure` that also has fill data; a
  non-positive pressure; a part with neither fill data nor a given pressure; a table law in another unit or of
  another property than its slot.
- `TypeError`: `mass_density` or `isobaric_expansion_coefficient` (the ideal gas fixes both), and any other name not
  in the signature (`traction` included).
- `BuoyantFlowConvergenceError` (from `galerkin.buoyant_flow`): no path reaches 1e-10 at full gravity; a law refuses
  an iterate (the law's `ValueError` as `__cause__`); a step stays outside the admissible states after 30 halvings
  (naming the law and the value).
- Warnings: "low-Mach assumption" when the largest Mach number of a part exceeds 0.1; "hydrostatic compressibility"
  when rho g H / P_k exceeds 1e-2; "beyond the validated range" when (T_max − T_min)/(T_max + T_min) over a part
  exceeds 0.6 (solved, not refused); "turbulence likely" and "at rest above onset" as in `galerkin.buoyant_flow`, with
  nu and alpha at each part's mean temperature and density and beta = 1/T_mean; "heat balance"
  (W-LOW-MACH-HEAT-BALANCE) when `relative_energy_balance` exceeds 1e-3, a mesh too coarse for the flow (a layer at
  rest, exact u = 0, on 4 and 8 rows: spurious speeds 0.086 and 0.026 m/s, P/P_fill 0.7911 and 0.8944 against 0.9093
  on 16 rows); "gas density" (W-LOW-MACH-GAS-DENSITY) when P/(R T) at a part's fill state, or its given pressure at
  `reference_temperature`, lies outside 0.01–100 kg/m³ (a pressure in kPa or bar, a wrong gas constant, a liquid).
  "temperature outside its data" when the temperature leaves the range of the prescribed and ambient temperatures by
  more than 1 % of it though no heat source allows it, as in `galerkin.buoyant_flow`: a layer is not resolved, and the
  heat balance can still close. There is no non-Boussinesq warning.

## Validation

`tests/galerkin/test_low_mach_buoyant_flow.py` and `tests/galerkin/test_crosscheck_skfem_low_mach_buoyant_flow.py`
hold the checks; `tests/galerkin/low_mach_buoyant_study.py` is the study set (V7), run only with
`OPENPHYSICS_BUOYANT_LOW_MACH_GATES=1`. The checks and their thresholds were registered before the code
(2026-12-23). The benchmark is the differentially heated square of Le Quéré et al. (2005, Part 1, ESAIM: M2AN 39(3),
609–616): the left wall at T_h = T_0 (1 + ε), the right at T_c = T_0 (1 − ε), the top and bottom insulated, no slip
everywhere; P_0 = 101325 Pa, T_0 = 600 K, R = 287 J/(kg K), c_p = 1004.5 J/(kg K) (γ 1.4), Pr = 0.71, g = 9.81 m/s²
downward, ε = 0.6, the cavity sealed at (P_0, T_0); T1 has mu = mu* = 1.68e-5 Pa s, T2 and T3 Sutherland's law with
T* = 273 K, S = 110.5 K and mu*; k = mu c_p / Pr. L from Ra = Pr g rho_0² (T_h − T_c) L³/(T_0 mu_0²) with mu_0 = mu*
(T1) or mu(T_0) (T2, T3). Nu = Q/(k(T_0) ΔT) from the consistent wall reactions, on each wall. The references
(Part 1, Table 1, stated to about 1e-5): T1 Nu 8.85978, P/P_0 0.856338; T2 8.6866, 0.924487; T3 16.2410, 0.92263.
Meshes are uniform `rectangle_mesh` n × n with the corner triangles split. "Relative" is |value/reference − 1|.
Measured on Linux, single thread, 2026-12-23.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| V2 | (a) J d against central differences in 20 random directions, per row group (momentum, continuity, heat, mass) with the P_k column, T2 at Ra 1e4, 8 × 8, none; (b) the order of the last three Newton residuals: 8 × 8 and 16 × 16 at Ra 1e4, and T2 at Ra 1e5 on 32 × 32 (slow) | (a) 1e-6; (b) ≥ 1.8; with SUPG reported | (a) 6.2e-11, 1.2e-10, 1.7e-10, 1.0e-9; (b) on the triple before the last residual (post hoc, see the notes) 1.70 and 1.51, registered, not met (the last triple 1.97 and 2.25); 32 × 32: 1.47, registered, not met; SUPG 0.87 and 1.15; the C564 table law 2.01 (reported) |
| V3 | manufactured on the unit square: T = 1.5 + 0.4 sin(πx) cos(πy/2), rho u = curl ψ with rho = P/(R T), P = 2, R 0.4, c_p 1.4, p = cos(πx) sin(πy); Sutherland mu (0.7, 1, 0.4) and k (0.5, 1, 0.9); the mass from ∫ P/(R T) dA; fluid only and with a solid layer y < 1/4; h = 1/8, 1/16, 1/32, none and SUPG | L2 order of the last pair: u, T ≥ 2.8; p ≥ 1.8; H1 ≥ 1.8; P_k ≥ 2.8 (default: 1/8, 1/16 with u, T ≥ 2.6, p ≥ 1.6) | u 3.00, T 3.00, p 2.01, H1 1.99–2.00, P_k 4.08 (layer 4.48; SUPG 4.09, 4.52); default pair u 3.02, T 2.99, p 2.04 |
| V4b | Ra 1e5, ε 0.2 at 300 K, 32 × 32, none: mu from physmat's C564 air table (`TemperatureLaw.from_table`), k from Pr 0.71, against the air Sutherland law | converged (1e-10) within 30 iterations per step with no more continuation than the Sutherland run; mean Nu within 2e-3 | both at full gravity in 11 iterations (last residuals 1.2e-5, 1.4e-8, 9.8e-15); Nu 4.51513 against 4.51603 (−1.98e-4) |
| V5 | small ε, Ra 1e4, 16 × 16, none: Sutherland at ε 0.02, 0.01, 0.005 against `galerkin.buoyant_flow` with rho_0, mu(T_0), k(T_0), beta = 1/T_0, T_ref = T_0 on the same mesh | (a) the field difference (u in alpha_0/L, T in ΔT): order in ε 0.9–1.1; (b) the departures of the mean Nu and of P_k/P_fill − 1: order 1.8–2.2 | (a) 0.999, 0.990; (b) P_k 2.000, 2.000; Nu −0.78, −0.15, registered, not met (see the notes); constant properties against constant laws (reported): order 0.987 |
| V6 | T1 and T2, Ra 1e6, 1/16, 1/32, 1/64 (slow) | on 1/64: Nu (hot and cold) within 5e-4 of the reference; P_k/P_0 within 5e-5; the successive differences of Nu shrink (ratio ≥ 2) | the table below. T1: Nu met (−1.23e-4, −7.9e-5), P/P_0 +7.9e-5, registered, not met; T2: Nu −1.03e-3 and −7.4e-4, P/P_0 +6.6e-4, registered, not met; ratios 13.7, 18.6 (T1) and 4.15, 4.18 (T2), met |
| V6, graded (post hoc) | T1 and T2, Ra 1e6, 32 × 32 graded towards every wall, x = (L/2)(1 + tanh(2 (2ξ − 1))/tanh 2), the same in y (slow) | V6's thresholds, applied post hoc | T1 Nu −4.00e-5, −1.88e-5, P/P_0 +3.28e-6; T2 Nu −9.75e-5, −1.32e-5, P/P_0 +3.74e-5: within them, at about 35 s and 0.45 GB each (γ 2 chosen after γ 1.5 gave T2 −3.25e-4, −1.78e-4, +1.76e-4) |
| V7 | T3, Ra 1e7, 1/32, 1/64, 1/128 (study set) | on 1/128: Nu within 1e-3, P_k/P_0 within 5e-5; ratio ≥ 2 | not decided: 1/32 and 1/64 run, 1/128 not run (see the notes) |
| V8 | T2's data at Ra 1e3, 1e4, 1e5, 1/16, 1/32, 1/64 (slow) | hot and cold Nu agree within the run's balance; ratio ≥ 2. Reported: Nu, P/P_0, extrema, extrapolated values | met: ratios 13.8 and 13.0 (1e3), 10.5 and 9.6 (1e4), 8.8 and 6.7 (1e5); see the notes |
| V9 | (a) the mass on the V3, V5, V6 and V12 runs; (b) the band fluxes ∫ rho u · grad q_c for the P1 function 1 below y = c (c = L/4, L/2, 3L/4), on V3, V5 and V6 | (a) 1e-12 relative; (b) within 1e-10 of ∫ rho \|u · grad q_c\| | (a) ≤ 8.0e-13; (b) ≤ 1.5e-15 where printed (V3, V6), within 1e-10 on V5 |
| V10 | every run | the heat-rate identities ≤ 1e-10; the relative energy balance ≤ 1e-3 on V6's 1/64; hot and cold within the balance | identities ≤ 1.6e-11; balance 4.47e-5 (T1) and 2.88e-4 (T2) on 1/64, 9.9e-4 and 4.8e-3 on 1/32, 1.0e-2 and 2.4e-2 on 1/16; hot = cold within it |
| V11 | T2, Ra 1e4, 16 × 16: (a) mu* × c with L × c^(2/3), c = 0.1, 10; (b) P_0 and P_fill × c with L × c^(−2/3); (c) every temperature × c with R and c_p / c, c = 2, 1/2 | Nu, P_k/P_fill and the fields in alpha_0/L, T/T_0 and L equal to 1e-9 | (a) 2.9e-15, 3.9e-15; (b) 1.1e-14, 1.9e-15; (c) 0, 0 |
| V12 | scikit-fem 12.0.2, the same discretization (Taylor–Hood, P2 T, mu, k and rho at the points of the same rule, the bordered P_k with its mass row, no stabilization, full Newton), written and stored before this engine computed the cases: T2 at Ra 1e4, 16 × 16; V3's layer case, 8 × 8 | u, p (mean-free), T: max\|difference\| / range ≤ 1e-9; P_k ≤ 1e-11 relative | T2: u 1.5e-15, p 2.1e-15, T 4.4e-15, P_k 1.2e-15; layer: 6.8e-16, 3.8e-15, 2.2e-15, 2.2e-16 |
| V13 | the refusals and warnings of [the list above](#refusals-and-warnings): a lid at up to 50 m/s over a 1 cm cavity (mu 1 Pa s), a 100 m air column (rho g H / P 1.17e-2), ε 0.7, a stable stratification at a Rayleigh estimate of 2e8 | each raises or warns as listed; none warns on V6 | as required; nothing warns on V6's 1/64 or at ε 0.6; post hoc, the heat-balance warning (added after V13) fires on V6's 1/16 and T2's 1/32, whose balances exceed 1e-3 |
| V14 | reported: ε 0.083, 0.2, 0.33, 0.6 at Ra 1e5 and 1e6, 1/32 (slow) | none | the table in the notes, with the Boussinesq columns of [buoyant flow](buoyant_flow.md#temperature-dependent-properties) |
| V15 | cost | default additions ≤ 60 s, each ≤ 30 s; longer tests slow; study ≤ 6 h, 15 GB summed | 45 tests in 37 s alone (largest 5.4 s, V5); slow 19 tests in about 1800 s, the graded V6 72 s with them (V6 T2 453 s, T1 362 s, V8 at Ra 1e5 278 s, the V6 injections 203 s, V14 229 s, V16 95 s) |
| V16 | T1 at Ra 1e6, 1/32, vented: (a) P_k prescribed as the mass-constrained run's; (b) P_k = 0.856338 P_0 (slow) | (a) u, p, T within 1e-10 of range of the mass-constrained run, the returned mass within 1e-12 of m_k; (b) the same within 2e-5 | (a) 3.1e-15, mass 8.9e-16; (b) fields 9.5e-4, mass 1.29e-3, registered, not met (see the notes) |
| Injections | (a) exponent 3/2 → 1/2; (b) S in °C; (c) k held at k(T_ref); (d) dmu/dT out of the Jacobian; (e) dk/dT out; (f) drho/dT out of the continuity, inertia and energy rows of the Jacobian; (g) P_k held at P_fill; (h) div u = 0 for div(rho u) = 0; (i) the −(2/3) mu div u term out; (l) rho_ref = rho_0; (m) Nu by k(T_wall); (n) rho_0 in the energy advection; (o) the Boussinesq buoyancy; (p) one P_k for two enclosed parts; (q) the table law's derivative 0 | each caught by its check; (l) expected not caught | (a) V3 (orders 0), V6 T2 (Nu +2.2e-2); (b) V11c (1.0e-1; at c = 1/2 the law is refused) and V6 (+4.7e-2); (c) V3 (T order 0), V6 (+4.0e-2); (d) V2a (5.2e-2), V2b (0.90); (e) V2a (2.5e-2), V2b (1.04); (f) V2a (1.1), V2b (0.95); (g) V9a (8.5e-2), V6 T1 (P/P_0 +1.7e-1); (h) V3 (u 0.01), V9b (6.9e-6); (i) V3 (p 0.74); (l) not caught: u, T, P_k ≤ 3.6e-15, p 0.13; (m) V6 (hot −2.6e-1, cold +9.5e-1); (n) V3 (T 0.78), V6 (+1.3e-2); (o) V3 (u 0.75), V6 T1 (−1.6e-2); (p) V9a on the two-gap glazing (2.3e-1, 3.8e-1); (q) V2b on the table law (1.04 against 2.01), not by V4b's convergence |

V6 on each mesh (Nu, P/P_0 and their relative difference from the reference; the Richardson values use each
case's observed ratio and are reported only):

| Case | Mesh | Nu hot | Nu cold | P/P_0 | Balance |
|---|---|---|---|---|---|
| T1 | 1/16 | 8.631923 (−2.57e-2) | 8.721349 (−1.56e-2) | 0.8638752 (+8.8e-3) | 1.03e-2 |
| T1 | 1/32 | 8.843283 (−1.86e-3) | 8.852066 (−8.71e-4) | 0.8574457 (+1.29e-3) | 9.93e-4 |
| T1 | 1/64 | 8.858689 (−1.23e-4) | 8.859085 (−7.85e-5) | 0.8564055 (+7.88e-5) | 4.47e-5 |
| T1 | Richardson | 8.859900 | 8.859483 | 0.8562047 | |
| T2 | 1/16 | 8.285847 (−4.61e-2) | 8.486750 (−2.30e-2) | 0.9437663 (+2.09e-2) | 2.40e-2 |
| T2 | 1/32 | 8.601534 (−9.79e-3) | 8.642837 (−5.04e-3) | 0.9299064 (+5.86e-3) | 4.79e-3 |
| T2 | 1/64 | 8.677667 (−1.03e-3) | 8.680168 (−7.40e-4) | 0.9250989 (+6.62e-4) | 2.88e-4 |
| T2 | Richardson | 8.701863 | 8.691903 | 0.9225457 | |

Reported on 1/64 against the Vierendeels column of Part 2 (Paillère et al. 2005, Tables 1 and 2): T1 Nu(y = 0.5)
7.8163 (−3.9e-4) hot and 8.7837 (−1.4e-3) cold, Numax 19.6308 (+1.8e-3) and 16.3446 (−1.1e-3), Numin 1.0723 (−1.1e-3)
and 0.8532 (−2.3e-3); T2 Nu(y = 0.5) 7.4497 (−1.3e-3) and 8.7057 (+7.9e-3), Numax 20.2718 (+6.8e-5) and 15.5130
(−4.1e-4), Numin 1.0644 (−2.1e-3) and 0.7604 (+3.8e-3). The local Nu is each wall dof's reaction over its share of
the wall (1/6, 2/3, 1/6 of each edge). The largest speeds on the mid-lines, in alpha_0/L (no reference was found):
T1 u 89.767 at y = 0.852 L on x = L/2 and v 253.336 at x = 0.047 L on y = L/2; T2 84.570 at 0.852 L and 227.078 at
0.055 L. The cavity's mass is held to ≤ 8.0e-13 on every mesh. The factor fill on 1/64 is 6.9 (T1); a 1/64 run with
its continuation takes 1.5–2 minutes and 0.8 GB (19.6, 4–6 minutes and 2.1–2.4 GB with the COLAMD order).

Notes:

- **V6, registered, not met.** On 1/64 T1's P/P_0 is 7.9e-5 from the reference (5e-5) while its Nu is within
  1.3e-4; T2's Nu is 1.03e-3 (hot) and 7.4e-4 (cold) from the reference and its P/P_0 6.6e-4. The successive
  differences shrink by 13.7 to 18.6 for T1 but only by about 4 for T2, so T2 on these uniform meshes is not in its
  asymptotic range: its two walls' Richardson values (8.7019 and 8.6919) disagree by 1e-3, and the cold wall's
  smallest local Nu is 0.238 on 1/16 against 0.7575. The cold layer at 240 K is the thinnest (nu about 5 times
  smaller than at 600 K). P is not the far smaller error the threshold assumed: it follows the mean of 1/T, and its
  error is of the size of the energy balance on each mesh (T2: 2.1e-2, 5.9e-3, 6.6e-4 against balances 2.4e-2,
  4.8e-3, 2.9e-4). The discretization is the one registered (V12 matches an independent assembly to 4e-15, V3
  converges at the element orders), so what is missing is resolution: a finer or graded mesh, which the uniform 1/64
  ladder does not reach.
- **V5, registered, not met.** The departure of the mean Nu from the Boussinesq engine does not fall as ε²: 1.25e-5,
  2.14e-5, 2.38e-5 at ε 0.02, 0.01, 0.005 (orders −0.78, −0.15). The fields (order 0.99) and P_k (2.000) do. Post hoc:
  the −(2/3) mu div u div v term acts on the discrete Taylor–Hood velocity, whose divergence is zero against P1
  functions only, so on one mesh the ε → 0 limit is not the Boussinesq engine's discrete system. With that term left
  out (a diagnosis, not the model) the departures are 1.24e-5, 3.48e-6, 1.05e-6. The registered "the same mesh cancels
  the discretization error" does not hold for this term; the offset 2.4e-5 is of the discretization's size.
  Measured post hoc at the smallest ε, 0.005, on two meshes: the departure falls from 2.38e-5 on 1/16 to 1.45e-6 on
  1/32, an observed order of 4.0 in h, and it does not fall with ε (order 0 in ε): a discretization floor, not a
  model departure. Without the term it is 1.05e-6 and 6.9e-7. On 1/32 the ε ladder gives 8.58e-6, 5.6e-7, 1.45e-6,
  not monotone: there the floor is still of the size of the ε² departure at the smallest ε, with the opposite sign.
  To close V5 the floor must lie well below the ε² departure: a finer mesh than 1/32 at these ε, or larger ε.
- **V2b on 32 × 32, registered, not met.** The last three residuals 4.2e-6, 3.2e-10, 2.7e-16 give 1.47: the last is
  at the rounding of the rows, which a quadratic step from 3.2e-10 would undershoot. The triple before gives 1.70.
  The Jacobian is exact to V2a's 1e-9. Post hoc, the default 8 × 8 and 16 × 16 checks take the triple before the
  last residual, because the last (2.2e-16, 2.6e-16) is at rounding and moves with the BLAS kernel: 4.5e-3, 2.8e-5,
  5.2e-9 give 1.70 and 3.1e-3, 1.9e-5, 8.5e-9 give 1.51, below 1.8, so V2b is not met there either. Newton reaches
  its quadratic phase only in the last steps; the last triple gives 1.97 and 2.25.
- **V16 (b), registered, not met.** With P_k = 0.856338 P_0 the fields move 9.5e-4 of their range and the mass
  1.29e-3 from the mass-constrained 1/32 run. The threshold assumed that run's P within V6's 5e-5 band of the
  reference; it is 1.29e-3 away (0.8574457), so the prescribed reference pressure is a different state by that much.
  (a) shows the two formulations are the same discrete system: 3.1e-15 and a mass of 8.9e-16.
- **V7, not decidable.** 1/32 and 1/64 ran; 1/128, the mesh the thresholds judge, was not run. The 1/64 run
  peaked at 3.95 GB for about 54,000 unknowns, and the growth from 1/32 (0.60 GB) projects 1/128 well above the 8 GB a
  single study process may use here, so no verdict is given. Measured (relative to the reference): 1/32 Nu hot
  15.61499 (−3.85e-2), cold 15.99291 (−1.53e-2), P/P_0 0.9407646 (+1.97e-2), 119 s; 1/64 Nu 16.12347 (−7.24e-3) and
  16.18859 (−3.23e-3), P/P_0 0.9271295 (+4.88e-3), balance 4.0e-3, 1216 s, factor fill 29.0; the mass held to
  6.2e-14. Against Part 2's Vierendeels column on 1/64 (reported): Nu(y = 0.5) 13.100 (−6.7e-3) and 15.745 (+1.5e-2),
  Numax 45.783 (−1.3e-2) and 34.214 (−1.7e-3), Numin 1.441 (−8.8e-3) and 1.131 (+3.8e-2); the largest u on x = L/2
  167.006 alpha_0/L at y = 0.828 L, the largest v on y = L/2 720.716 at x = 0.031 L. The path, chosen after the
  solver's continuation alone stalled on 1/64 between g/4 and g/2 (a trial temperature leaving the law's range): 12
  gravity steps up to g/4, then g × √2 per solve from the last (post hoc). The memory is mostly the assembly at the
  36 quadrature points, not the factor (an estimate, not measured separately); a 1/128 run needs a machine with more
  memory or an assembly in blocks of triangles.
- **Post hoc choices.** The V3 fill pressure P_fill = T_fill P ∫(1/T) dA/\|Omega_f\| is integrated by a 64 × 64
  Gauss–Legendre rule (converged to rounding), not by sympy in closed form. Injection (b) at c = 1/2 makes the scaled
  Sutherland law negative, and its refusal counts as caught. Injection (q) is judged by V2b on the table law at 8 × 8
  (the form of the Boussinesq level); V4b's convergence does not see it (13 iterations). Injections (j) and (k) are
  checks of the Boussinesq level and were not repeated here.
- **V8, reported.** On 1/64 (extrapolated in brackets): Ra 1e3 Nu 1.107740 (1.107741), P/P_0 0.9380468
  (0.9380465); Ra 1e4 2.217923 (2.217963), 0.9146341 (0.9146286); Ra 1e5 4.479470 (4.480221), 0.9220278 (0.9219452).
  The largest speeds on 1/64, in alpha_0/L: u 3.905, 17.034, 45.961 and v 4.339, 20.638, 73.524.
- **V14, reported.** The low-Mach column of the Boussinesq page's V14 table (1/32, Sutherland; mean Nu hot and cold,
  P/P_0, the largest u and v in alpha_0/L with their places in L, the largest local Nu on either wall):

  | Ra | ε | Nu hot | Nu cold | P/P_0 | max u | max v | max local Nu |
  |---|---|---|---|---|---|---|---|
  | 1e5 | 0.083 | 4.52083 | 4.52089 | 0.998583 | 43.960 at (0.312, 0.875) | 68.758 at (0.062, 0.469) | 7.843 |
  | 1e5 | 0.2 | 4.51807 | 4.51824 | 0.991740 | 44.395 at (0.328, 0.875) | 69.556 at (0.078, 0.484) | 8.008 |
  | 1e5 | 0.33 | 4.51151 | 4.51184 | 0.977317 | 44.760 at (0.344, 0.859) | 70.798 at (0.078, 0.453) | 8.202 |
  | 1e5 | 0.6 | 4.47365 | 4.47509 | 0.922644 | 45.911 at (0.391, 0.844) | 73.425 at (0.078, 0.391) | 8.638 |
  | 1e6 | 0.083 | 8.81782 | 8.82016 | 0.998657 | 128.936 at (0.812, 0.062) | 218.330 at (0.031, 0.422) | 17.841 |
  | 1e6 | 0.2 | 8.80162 | 8.80760 | 0.992181 | 129.371 at (0.844, 0.047) | 221.414 at (0.047, 0.484) | 18.313 |
  | 1e6 | 0.33 | 8.76703 | 8.77843 | 0.978632 | 131.448 at (0.844, 0.047) | 226.295 at (0.047, 0.453) | 18.858 |
  | 1e6 | 0.6 | 8.60153 | 8.64284 | 0.929906 | 140.015 at (0.875, 0.031) | 236.323 at (0.047, 0.375) | 19.988 |

  Speeds are magnitudes; the variable density breaks the point symmetry of the Boussinesq field, so the places
  differ from that table's. At ε 0.083 (ΔT 50 K at 300 K) and Ra 1e6 the low-Mach mean Nu (8.8178) is 1.3e-4
  above the Boussinesq engine with Sutherland laws (8.81663) and 4.5e-4 below the constant-property engine
  (8.82175); at ε 0.2 the low-Mach Nu is 8.8016 against 8.7942 and 8.8218, and at ε 0.6 8.6015 against 8.5569 and
  8.8218 (1/32; T2's 1/64 value is 8.6777).

## Limits

- **Enclosed parts only.** Every edge of a fluid part needs a prescribed velocity, with no normal component; open
  boundaries (inflow, outflow, a free top) and prescribed through-flows are refused. Each part has one P_k from its fill state, or given (vented). The hydrodynamic p has zero
  mean per part, and nothing relates p between parts.
- **Ideal gas, low Mach.** rho = P_k/(R T) with constant c_p and R; the model holds while Ma ≪ 1 and rho g H ≪ P_k
  (both warned) and the gas is ideal. c_p(T), real gases and the transient low-Mach terms (dP_k/dt) are not
  modelled.
- **Temperature range.** Absolute temperatures: anything at or below 0 K is refused. A law answers only within its
  range (no extrapolation); the air Sutherland constants above are checked against the C564 table at 200–1000 K.
  Validated up to ε = 0.6 (V6), with the accuracy stated there: on uniform 1/64 meshes at Ra 1e6, Nu within 1.3e-4
  (constant properties) and 1.03e-3 (Sutherland), P/P_0 within 7.9e-5 and 6.6e-4; on a 32 × 32 mesh graded towards
  the walls (post hoc) within 9.8e-5 and 3.7e-5. A part above ε 0.6 is solved and warned.
- **Grade the mesh towards the walls.** The thin wall layers, the cold one at 240 K above all, set the error: the
  graded 32 × 32 mesh of V6 is 10 times more accurate in Nu and 18 times in P/P_0 than the uniform 1/64 for T2, at a
  twelfth of the time and a fifth of the memory. The heat-balance warning flags a mesh that does not resolve the flow.
- **Steady and laminar,** as `galerkin.buoyant_flow`: a converged result does not show that the flow is steady. The
  turbulence warning is kept.
- **Taylor–Hood.** The discrete continuity holds against P1 functions only. The energy balance is not zero (V10:
  2.9e-4 on 1/64 for T2), and the −(2/3) mu div u term acts on that divergence (V5).
- **Cost.** The bordered P_k column and mass row are dense over their part and factored with the rest. A 1/64 cavity
  (about 54,000 unknowns) takes 1.5–2 minutes with its continuation and 0.8 GB; the study set's 1/128 is in V7.
- **Table laws** are piecewise linear: Newton is not quadratic at their breakpoints (V4b converges as the
  Sutherland law there).
