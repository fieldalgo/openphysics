# 2D turbulent forced-convection heat transfer

**English** | [한국어](../../locales/ko/pages/packages/galerkin/turbulent_heat.md)

`galerkin.turbulent_heat` solves steady heat transport in 2D, per metre of depth, in SI units, on a given turbulent
flow, with solid regions conjugate:

```text
rho_c u . grad T - div((k + c_p mu_t / Pr_t) grad T) = Q
```

> **Experimental**, like the [RANS flow](rans.md) it uses. Every call issues a `TurbulentHeatExperimentalWarning`.
> On the validation flat plate's finest mesh, whose wall cells have an aspect ratio of order 1e4 (about 3e4) and a
> first vertex at y⁺ ≈ 0.4, the friction and the heat transfer come out 3–7 % high; the registered comparisons T1–T3
> are not met (see [Validation](#validation)).

The velocity u and the eddy viscosity μ_t come from a RANS result (`galerkin.rans`), on the whole mesh or on its fluid
part. The equation is that of [`galerkin.conjugate_heat`](conjugate_heat.md), with the turbulent conductivity
c_p μ_t / Pr_t added on the fluid. The coupling is forced convection only: the flow does not depend on the
temperature, and there is no buoyancy. Any flow result with P2 `velocity` and `eddy_viscosity` can be used, so the same
coupling serves other RANS models.

```python
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.turbulent_heat import solve_turbulent_heat_2d
```

## Inputs

`solve_turbulent_heat_2d(mesh, *, flow, thermal_conductivity, volumetric_heat_capacity, specific_heat_capacity,
dynamic_viscosity, prescribed_temperature, turbulent_prandtl_number=0.85, heat_source_density=None,
inward_heat_flux=None, convection=None, element_order=2, stabilization="supg")`

| Input | Meaning |
|---|---|
| `flow` | A RANS result with P2 `velocity` (m/s) and `eddy_viscosity` (Pa s) on `mesh` or on a sub-mesh of it (`region_submesh(mesh, ["fluid"])`). Outside it the velocity and μ_t are zero, and the fluid–solid interface must be a no-slip wall. With `wall_distance` and `wall_shear_stress` (as `galerkin.rans` gives) the wall y⁺ is checked. |
| `thermal_conductivity` k, `volumetric_heat_capacity` ρc_p | Scalars or `{region: value}`, as in `conjugate_heat`. The fluid's ρc_p over c_p is its density; with a Spalart–Allmaras flow (`spalart_allmaras_working_variable`), a density that is not the flow's is refused: the flow's ρ is recovered from μ_t = ρ ν̃ f_v1(ρν̃/μ) to rounding. |
| `specific_heat_capacity` c_p, `dynamic_viscosity` μ | The fluid's, for c_p μ_t / Pr_t, the Prandtl number μ c_p / k and the wall y⁺. With a flow that has `wall_shear_stress`, a μ that is not the flow's is refused: the flow's wall shear against μ times its velocity gradient tells (k and μ both ten times too large keep Pr but change the Stanton number). |
| `turbulent_prandtl_number` Pr_t | A constant > 0, default 0.85; outside 0.5–2 the solve warns. |
| `element_order` | 2 by default (`conjugate_heat`'s default is 1): on the validation plate M2 the wall heat flux of P1 departs from a smooth fit by up to 31 % away from the ends and P2's by 1 % (on M3 both alternate, P1 by 5 % and P2 by 10 %; see the plate). |
| `prescribed_temperature` | As `conjugate_heat`, with one difference: where two tags give a shared corner dof different temperatures and exactly one of them is a wall (zero velocity at all its dofs), the wall's value holds the dof, as at the corner of a heated channel's inlet and wall; `wall_corner_dofs` lists such dofs. Two walls that disagree are refused. A tag through which the flow only enters (an inlet) must have a prescribed temperature, otherwise the solve is refused with its tag; a tag through which part of the flow enters without a prescribed temperature (an outlet cutting a recirculation) issues `InflowWithoutInletValueWarning` with its share of the inflow, since the entering temperature is then undetermined. |
| others | As `conjugate_heat`: dof temperatures, a heat source, inward heat fluxes, convection (a load on edges of two tags or of a prescribed temperature is refused), P1 or P2, SUPG or none. |

Warnings:
- `TurbulentHeatExperimentalWarning`: on every call.
- `TurbulentHeatPrandtlWarning`: when the fluid's Prandtl number lies outside 0.7–1, the validated range. A constant
  Pr_t is wrong for liquid metals (Pr ≪ 1) and not validated for liquids such as water or oils (Pr ≫ 1).
- `TurbulentHeatResolutionWarning`: when the first wall vertex of the flow lies above y⁺ = 1. The wall is resolved,
  not modelled: there is no thermal wall function. The message names the wall tag and place of the largest y⁺
  (often an inlet corner, while the wall downstream may be resolved), and above y⁺ = 20 (`WALL_Y_PLUS_UNUSABLE`) it
  says the wall heat flux is not usable.

## Example

A small channel, for the calls only (its wall is far too coarse: the solve says so):

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.turbulent_heat import solve_turbulent_heat_2d

nu, rho, cp, pr = 1e-4, 1.0, 1.0, 0.71
mesh = rectangle_mesh(4.0, 1.0, 16, 8)                       # walls "bottom" and "top", inlet "left"
flow = solve_rans_spalart_allmaras_2d(
    mesh, mass_density=rho, dynamic_viscosity=rho * nu, wall_tags=("bottom", "top"),
    prescribed_velocity={"left": lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)},
    prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 30 * nu * 4 * y * (1 - y)},
    initial_velocity=(1.0, 0.0))
heat = solve_turbulent_heat_2d(
    mesh, flow=flow, thermal_conductivity=rho * cp * nu / pr, volumetric_heat_capacity=rho * cp,
    specific_heat_capacity=cp, dynamic_viscosity=rho * nu, turbulent_prandtl_number=0.85,
    prescribed_temperature={"left": 300.0, "bottom": 310.0, "top": 310.0})
print(heat.largest_wall_y_plus)            # 43.9 here: this coarse mesh warns that the wall is not resolved
```

## Results

A `TurbulentHeatResult` has every field of `ConjugateHeatResult` (temperatures, heat-rate identities, enthalpy flows)
and also:
- `turbulent_prandtl_number`;
- `turbulent_conductivity`: c_p μ_t / Pr_t at each triangle's P2 points, in W/(m K);
- `fluid_prandtl_number`;
- `largest_wall_y_plus`;
- `wall_heat_flux` `{tag: (D,)}` W/m²: the heat flux into the domain at the temperature dofs of every tag of
  `prescribed_temperature`, recovered consistently from the reactions (the tag's boundary mass matrix solved against
  them), at `wall_heat_flux_points` `{tag: (D, 2)}` m;
- `wall_corner_dofs` `(C,)`: the temperature dofs that took a wall's value at a corner (see Inputs);
- `wall_heat_flux_near_an_end` `{tag: (D,)}`: True within `END_CELLS` = 3 edges of either end of the tag, where it
  meets another boundary (an inlet, an outlet, an insulated wall or another wall; at a heated channel's inlet corner
  P1's recovered flux changes sign). The recovered flux oscillates there (see [the plate](#flat-plate-testsgalerkintest_turbulent_heat_platepy-slow)): do not read it
  where it is marked.
- `flow_density_checked`: False when the flow's density could not be recovered (μ_t ≡ 0, or a flow without the
  Spalart–Allmaras working variable), so ρc_p / c_p was not compared with it.

`heat_flux` is the flux −(k + c_p μ_t / Pr_t) ∇T at each centroid.

## Discretization

The conductivity is a field: k plus the P2 interpolant of c_p μ_t / Pr_t, cut at zero (its value and its gradient)
where the interpolant of nodal values ≥ 0 undershoots. That happens where μ_t rises steeply, at the edge of a boundary
layer; until 2026-12-23 the total conductivity went negative there and the temperature left its bounds (between
boundary temperatures 0 and 1 and a step of μ_t/μ = 30 it reached 1.59). The SUPG residual contains the gradient term ∇k·∇T. Without that term the P2 order of a manufactured solution falls from 3 to about 2.2. With μ_t ≡ 0 the solve
is that of `conjugate_heat`, bit for bit.

The SUPG parameter is that of `conjugate_heat`, unchanged: in flat wall cells along the flow P2 SUPG overshoots a
temperature step (the [conjugate heat Limits](conjugate_heat.md#limits)); in a heated channel 316.36 K over 310 K walls,
with P1 within 300–310 K; the resolution warning reports it. On the validation plate the temperature undershoots just
upstream of the leading edge, where the wall temperature steps from the free stream's 0 to 1: P2 by 10.6 and 11.2 %
of the range on M1 and M2, P1 by 4.3 and 5.8 % (post hoc, 2026-12-24), within 1.1e-3 of the edge; the Stanton stations
are at x ≥ 0.5.

## Validation

Checks were registered before the module was written. The registration and the reference calculations are those
of 2026-12-23.

### Code checks (`tests/galerkin/test_turbulent_heat_code.py`, `test_turbulent_heat_channel.py`)

| Check | Criterion | Result | Verdict |
|---|---|---|---|
| H1 laminar limit | μ_t ≡ 0 equals `conjugate_heat` within 1e-12 | bit-identical (P1, P2, with solid slabs) | met |
| H2 heat balance | both heat-rate identities within 1e-9 of the input | met; the velocity-divergence term is reported (−0.47 % of the input on the plate) | met |
| H3 conjugate wall | slab drop against q t / k_s within 1e-6 | 1.1e-7 | met |
| H4 units | L, T, M, temperature unit × 2^±10 bit-identical; × 10^±3 within 1e-8 | met | met |
| H5 manufactured solution, varying μ_t | L2 order ≥ 1.8 (P1), ≥ 2.8 (P2) | 2.01, 3.00 | met |
| H6 developed channel, given profiles | Nu within 1e-3 of the 1D quadrature | 38.5781 against 38.5790 | met |
| H7 fault injection | c_p dropped, Pr_t inverted, ∇k·∇T dropped: each caught | caught | met |

### Flat plate (`tests/galerkin/test_turbulent_heat_plate.py`, slow)

The case:
- the RANS plate (ν = 2e-7, M1 → M2 → M3 sequenced);
- a constant wall temperature from the leading edge;
- Pr = 0.71 and Pr_t = 0.85, on M3, at x = 0.5, 0.97, 1.5 and 1.9.

The references:
- Lienhard (A Heat Transfer Textbook v6.00, Eq. 6.111 with White's c_f), with a stated 95 % interval of ±11 %;
- an independent boundary-layer marching solution of the same model (SA, constant Pr_t; computed outside galerkin
  on five grids, second order). It gives c_f(0.97) = 2.7182e-3 and s = 2 St/c_f = 1.211–1.215.

| Check | Criterion | Result (P2) | Verdict |
|---|---|---|---|
| T1 Stanton number | within ±11 % of Lienhard | +8.5, +10.9, +11.8, +10.9 % | registered, not met |
| T2 analogy factor s | within ±3 % of the marching solution | +5.0, +4.3, +5.5, +3.0 % | registered, not met |
| T3 grid convergence of St(0.97) | differences fall; last ≤ 2 % | −5.9 %, then +6.7 % | registered, not met |
| T4 thermal sublayer | T⁺ = Pr y⁺ within 2 % for y⁺ ≤ 2 | 0.9994–1.0006 | met |

- **Pr_t = 0.9:** P2 gives St 2.4 to 2.9 % lower and s 1.210–1.245.
- **The end of the heated wall:** P1 gives the same verdicts. The recovered wall heat flux oscillates at the end of
  the heated wall, where the wall meets the insulated outflow: with P1 it is 35 % low at x = 1.9, one cell from the
  end and 0.03 to 2.5 of a power-law fit within three cells of it on M3; with P2 the values within three cells are
  0.81 to 1.12 of the fit on M3 and 0.93 to 1.17 on M2 (post hoc, 2026-12-23). **Do not read the wall heat flux within the last three cells of a heated wall that ends at
  a boundary without a prescribed temperature**, with either order; `wall_heat_flux_near_an_end` marks those values.
- **The cause (post hoc, a reading of the results, not a verdict):**
  - On M2, and on M3 with its first wall spacing 5.4 times larger, the plate agrees with the marching solution. c_f
    is 2.7204e-3 and 2.7261e-3, St(0.97) is 1.6496e-3 and 1.6465e-3 (marching 1.6480e-3), and s is 1.213 and 1.208.
  - Only the registered M3 deviates. At x = 0.97 its first wall vertex lies at y⁺ ≈ 0.37 (M2: 0.8; M3 with the
    spacing × 5.4: 2.0). Its wall cells there have an aspect ratio of about 3e4, but M2's are about 3e4 as well, so the
    aspect ratio alone does not separate the meshes that agree from the one that does not.
  - So the misses follow that mesh, not the heat model's equations: s, which divides out the friction, also returns
    to the marching value on the other meshes. Whether the flow or the heat solve on that mesh carries the
    difference, and its link to the RANS grid-convergence miss (T4 of the RANS page), have not yet been tested.
  - The next action is a registered study of whether the wall cells' aspect ratio and first spacing raise c_f on M3,
    one discriminating run per candidate cause, before any change to the flow solver.

- **The recovered flux on M3 (post hoc, 2026-12-23):** on M3 the consistent wall heat flux alternates along the
  whole plate with a period of two cells, by about ±10 % with P2 and ±5 % with P1 against a power-law fit (on M2,
  P2 is within 1 % away from the ends). The Stanton numbers above are read from it at the stations, so on M3 they
  carry that alternation. The momentum balance at the wall of M3 shows the same kind of disagreement (its wall
  reaction is 5–7 % above the velocity gradient's shear). Neither is yet explained.

**The readout of St (post hoc, 2026-12-23).** The same solutions read three ways: (a) the recovered flux at the
station, as registered; (b) the flux integrated over the 2 or the 4 plate edges nearest the station; (c) the plate
mean against the plate mean of Lienhard. With P2 on M3:

| check | (a) point | (b) 2 edges | (b) 4 edges | (c) plate mean |
|---|---|---|---|---|
| T1 St vs Lienhard (±11 %) | +8.5 to +11.8 % | +1.5 to +4.2 % | +1.8 to +5.6 % | +1.8 % |
| T2 s vs marching (±3 %) | +3.0 to +5.5 % | −1.8 to −3.3 % | −1.5 to −2.5 % | — |
| T3 St(0.97), M1→M2, M2→M3 (fall, last ≤ 2 %) | −6.3, +6.7 % | −3.9, +1.2 % | +2.6, −1.0 % | +1.6, +0.2 % |

With P2 the outcomes of T1 and T3 depend on the readout: the point readout misses them, every averaged one
meets them; T2 is within its band only with the 4-edge average. The registered verdicts above use the point readout and
stay. With P1, T3 misses in every readout.

Wall resolution (W1): the registered M3 is the base, and its first spacing is stretched.

| First spacing × | Largest first-vertex y⁺ | St(0.97), P2 | against the base |
|---|---|---|---|
| 1 | 1.17 | 1.7677e-3 | — |
| 2.7 | 3.0 | 1.6955e-3 | −4.1 % |
| 5.4 | 5.7 | 1.6465e-3 | −6.9 % |
| 10.8 | 11.3 | 1.6533e-3 | −6.5 % |
| 21.6 | 20.9 | 1.5831e-3 | −10.4 % |

No stretched case is within 2 % of the base, so the warning threshold stays at the registered y⁺ = 1. The cases
stretched × 5.4 and × 10.8 (y⁺ 6 to 11) are the ones that agree with the marching solution (c_f within 0.4 %,
s 1.208–1.212); × 2.7 lies between (c_f +1.4 %, s 1.231). At × 21.6
(y⁺ 21) the wall is no longer resolved: c_f is 6.5 % above the marching value and s is 1.094.

### Plates not run before (2026-12-24)

The near-wall treatment (the resolved wall, P2, the SUPG parameter of conjugate heat, Pr_t constant, St read as the
wall flux integrated over the 4 plate edges nearest a station) was registered before these runs and judged on two
plates the earlier checks had not used. The references were an independent boundary-layer marching solution of the
same model (its grid changes ≤ 0.12 %) and Lienhard. The first spacing was scaled so that the first vertex lies at
y⁺ ≈ 0.8 on level 2 and 0.37 on level 3.

- ν = 1e-6 (Re_L = 2e6), level 3, every criterion met:
  - St against Lienhard −0.4, +0.4, +2.4 % at x = 0.97, 1.5, 1.9, and −3.9 % at x = 0.5, recorded only;
  - s = 2 St / c_f against the marching solution within −0.70 to +0.45 % at Pr 0.71 and 7 with Pr_t 0.85 and
    0.9, each nearer its own Pr_t;
  - St(0.97) changes by +2.1 %, then −0.8 %, over three levels;
  - T⁺ = Pr y⁺ within 0.2 %; heat balance 1e-12.
  - c_f lies 0.5 to 0.9 % above the marching solution. P1, not the chosen treatment, puts s 5.8 to 8.5 % off.
- ν = 5e-8 (Re_L = 4e7): not judged. On the finest mesh the RANS flow did not converge (residual 7.4e-3 after
  400 steps), and levels 1 and 2 were recorded only (level 2: St +4 to +9 % against Lienhard, where the
  marching solution is +5 to +7 %; s within −1.4 to +2.1 %).

### Channel

C2, the fully developed channel against Gnielinski within ±20 %, is a study run that has not yet been run. A 1D SA
calculation of the same channel gives Nu_Dh 16 % above Gnielinski. C1 and C3 have no reference: no openly readable
DNS table at those Reynolds numbers was found.

## Limits

- **Experimental:** the turbulent flow it uses is not validated (see [RANS](rans.md)), and every call warns.
- **Wall resolution:** the first wall vertex of the flow must lie at y⁺ ≤ 1; above that `TurbulentHeatResolutionWarning`
  says so with the largest y⁺ (`largest_wall_y_plus`). Until 2026-12-25 that warning was never issued; in a channel at
  Re_Dh 30,000 the Nusselt number was right to 1 % at y⁺ 2 and 15 but 8 % high at y⁺ 29 and 65 % high at y⁺ 36
  (Pr 0.71; at Pr 7, +132 and +435 %; measured in review). At Pr 7 the registered check was met with the first vertex at y⁺ 0.37. A second review (post hoc, half channel heated by a uniform flux, Re 30,000) found no wrong value without the warning; at y⁺ 1.9 to 13, Pr 0.71 and 7 stayed within 0.3 % and Pr 50 rose up to 10 %, while at y⁺ 22 Nu was 15 % high at Pr 7 and 2.7 times at Pr 50, and at y⁺ 41 8 times at Pr 7. On the flat plate (the table above) St was 4.1 to 6.9 % low at y⁺ 3.0 to 11.3, and the message quotes both. So the message says "may lose accuracy" up to y⁺ 20 and "not usable" above it; the boundary 20 is set from these numbers, not registered.
- **Reynolds numbers checked:** a turbulent plate up to Re_L = 5e6 (the registered plate) and 2e6 (a plate not run
  before, every criterion met). At Re_L = 4e7 the RANS flow on the finest mesh (wall cells about 2.4e5 times longer
  than high at the plate's end) did not converge in its 400 steps, whatever its first wall spacing (cells 6.6e4 to
  2.4e5 times longer than high, while the coarser mesh converged with 8.1e5); the cause was the control of the pseudo
  time step. Since the stall rule of 2027-01-01 (see [RANS](rans.md)) that flow converges on the finest mesh, in 24
  steps at the 2.4e5 cells, and is the same flow as a solve with the time step held large. Its heat transfer has not
  been judged, and its wall friction is not usable: it alternates from one wall edge to the next by about ±33 % of
  its local value (see [RANS](rans.md)). Beyond 5e6 nothing is validated.
- **Temperatures:** only differences enter the equation, so a run in °C gives the kelvin result less 273.15 (to
  5e-13); a negative value is taken as such.
- **Mesh:** on wall cells with an aspect ratio of order 1e4 and a first vertex well below y⁺ = 1 the friction and the
  heat transfer can come out 3–7 % high; the cause is not yet established.
- **Wall heat flux:** do not read it within the last three cells of a heated wall that ends at a boundary without a
  prescribed temperature (P1 or P2); the result marks those values.
- **Fluids:** a constant turbulent Prandtl number only, validated at Pr = 0.71. Outside 0.7–1 the solver warns. Liquid
  metals (Pr ≪ 1) are out of scope. The model itself departs from Gnielinski's correlation with the Prandtl number:
  in the fully developed channel of H6 (Re_Dh 27,698, Pr_t 0.85) its exact 1D Nusselt number is 16.0 % above it at
  Pr 0.71, 1.3 % below at Pr 7 and 18.9 % below at Pr 100 (post hoc). At high Pr the thermal sublayer is thinner than
  the viscous one, so a mesh resolved for the flow may not resolve it.
- **Wall:** resolved, not modelled. There is no thermal wall function, and the first wall node should lie at y⁺ ≤ 1.
- **Physics:** forced convection only (no buoyancy), steady and planar.
