# Natural convection in 3D documents (`thermal.buoyant3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/buoyant_flow3d.md)

[Documentation home](../../README.md)

`thermal.buoyant3d` solves steady laminar natural convection in 3D. A fluid in material regions is moved by its
own buoyancy (Boussinesq), and solid regions conduct; the flow and the temperature are solved together, as one
system. It is the 3D form of [`thermal.buoyant2d`](buoyant_flow.md): the same keys, meanings, defaults, refusals,
codes and summary, on the geometry, mesh and boundary route of [`thermal.conjugate3d`](conjugate_heat.md). The
engine is [`galerkin.buoyant_flow3d.solve_buoyant_flow_3d`](../galerkin/buoyant_flow3d.md): Taylor–Hood flow on the fluid regions, a P2
temperature on every region, Newton's method with gravity continuation. Fluid regions that share no face (two
air gaps with a glass pane between them) are separate parts, each with its own pressure level. Heat rates are
totals in W.

The limits are the engine's: laminar, steady, Boussinesq (constant properties at the reference temperature), 3D.
A document that asks for more is refused by name (see [Keys](#keys)).

Two examples:

- [`examples/simcase/buoyant_cube3d.json`](../../../examples/simcase/buoyant_cube3d.json): a 20 mm air cube,
  its `left` face (x = 0) at 299.15 K and its `right` face at 287.15 K, the other four insulated, gravity along
  −y. Air's density, viscosity and specific heat come from physmat's dry air table at the reference temperature
  293.15 K. The Rayleigh number on the side is 1.006e4 and the Nusselt number is 1.962. 6 mm elements, 4,553
  unknowns, about 2 s, and about 8 s more for the [mesh check](#the-mesh-check), which moves its wall heat by
  4.7 % and so warns (`W-MESH-CHANGE`): 6 mm is coarse for this cube, whose 8 mm mesh was 6 % low and 5 mm
  0.4 % low. `plain_energy_balance` is 4.1e-4. With gravity along −z
  (across the extrude route's layers) the same mesh gives 1.01e-2 and the plain-balance warning; 5 mm brings it
  to 1.6e-3 but takes three times as long.
- [`examples/simcase/buoyant_double_glazing3d.json`](../../../examples/simcase/buoyant_double_glazing3d.json):
  the layers of the 2D double glazing across z, two 20 mm air gaps on either side of a 4 mm pane (physmat's
  fused silica), 40 mm tall along y with gravity along −y and 20 mm deep along x, the indoor face `z0` at
  293.15 K and the outdoor face `z1` at 273.15 K. Two enclosed fluid parts; 0.0202 W crosses the unit, a Nusselt
  number of 2.16. 10 mm elements, 4,639 unknowns, a few seconds. The run carries `W-THERMAL-LAYER`: at a Rayleigh
  estimate of 1.53e5 the wall layer is about 2.0 mm thick and the wall cells are up to 10 mm, so the heat rate is
  low. At 6 mm (15,315 unknowns, about 18 s) the warning goes and 0.02136 W crosses the unit (Nu 2.29), 5.8 %
  more. The mesh check moves the heat by 11 % at 10 mm and warns too (`W-MESH-CHANGE`); the run takes about 3 s
  and the check 8 s more. The example keeps 10 mm so that its test stays short, with the warnings that say so.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/buoyant_cube3d.json"))
s = result.summary()
s["inward_heat_rate"]                    # {"left": {"value": 0.01210, "unit": "W"}, "right": ...}
s["nusselt_number"]                      # 1.962: Q L / (k A ΔT) between the two walls
s["solver"]                              # {"name": "direct", "unknowns": 4553, "direct_limit": 68981, ...}
s["continuation"]                        # the gravity steps Newton took, with their stalled linear solves
```

## Keys

The geometry is a version 1 block with one `3d` component, meshed at the required `mesh.element_size` on the
route of the 3D heat kinds: a lone slab `layers` feature takes the extrude route, whose faces are `left`,
`right`, `bottom`, `top` (the footprint's sides) and `z0`, `z1`; any other component takes meshloom (the tags
`x0` to `z1`, `boundary_tags`, `selections` and provenance names) or the builder shapes. A boundary name that is
not a face tag of the mesh is added as a `selection:` tag. Fluid tetrahedra whose four vertices all carry a
prescribed velocity are split at their centroid (the summary counts them). The fluid–solid border is a no-slip
wall the kind adds by itself, named `interface`; a document cannot use that name, as a boundary, a selection or a
tag.

`materials.<m>`: as in [`thermal.buoyant2d`](buoyant_flow.md#keys). A material that gives `dynamic_viscosity` is
a fluid; every other material is a solid. A material with `isobaric_expansion_coefficient` but no
`dynamic_viscosity` is refused (`E-PROPERTY-MISSING`). A solid that gives `mass_density` or a heat capacity is
noted (`I-UNUSED-PROPERTY`).

- A solid needs `thermal_conductivity`, a local value or a physmat material by name (`"physmat:fused_silica"`);
  a constant library value is taken at physmat's own temperature, with `I-LIBRARY-TEMPERATURE` when that is
  more than 1 K from the reference temperature.
- A fluid needs `mass_density`, `dynamic_viscosity`, `thermal_conductivity`, `isobaric_expansion_coefficient`
  and either `volumetric_heat_capacity` or `specific_heat_capacity` (not both). `mass_density`,
  `dynamic_viscosity` and `specific_heat_capacity` may name a physmat temperature table, evaluated at the
  reference temperature and never extrapolated (`E-OUTSIDE-VALID` outside it).
- The expansion coefficient is always a number; without it the run is refused and the message gives the number
  for an ideal gas at the document's reference temperature. `linear_expansion_coefficient` and
  `volumetric_expansion_coefficient` on a fluid are refused, naming `isobaric_expansion_coefficient`.

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `thermal.buoyant3d` |
| `reference_temperature` | required, no default: T_ref of the buoyancy rho beta (T − T_ref) g and of the fluid properties |
| `gravitational_acceleration` | required, no default: `[x, y, z]` in m/s², such as `["0 m/s^2", "0 m/s^2", "-9.80665 m/s^2"]` |
| `flow.prescribed_velocity` | `{boundary: [x, y, z]}`; a wall is `[0, 0, 0] m/s`. Every border of the fluid other than the fluid–solid interface needs a wall here or an open boundary in `flow.traction`; a fluid bounded by solids only takes an empty map `{}`; a border with neither is refused by name (`E-KEY-MISSING`), never open by default |
| `flow.traction` | `{boundary: [x, y, z]}`, an open boundary (a zero traction is open) |
| `flow.body_force_density` | `[x, y, z]` in N/m³, a force besides the buoyancy |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | as a steady 3D heat document |
| `stabilization` | `"supg"` (default) or `"none"` |
| `load_step_count` | the largest number of gravity steps (default 8: Newton at full gravity first, then g/2^(n−1) … g) |
| `iteration_limit` | Newton iterations per gravity step (default 30) |

`results.mesh_check`: `false` leaves the [mesh check](#the-mesh-check) out; absent or `true`, it is made.

There is no solver key: the solver is chosen by size (see [The solver](#the-solver)).

Refused by name (`E-CONTRACT`): `element_order` (the temperature is P2), `flow.model`, `radiation`,
`enclosure_radiation`, `natural_convection`, `turbulence`, `initial_temperature`, material keys on the entry,
`results.plots`, and a study other than `single`. A `2d` component is refused at its `dimension` (it is
`thermal.buoyant2d`'s).

<a id="adjacent-walls"></a>Adjacent faces at different temperatures (`left` at 299.15 K and `bottom` at 287.15 K)
are refused (`E-CONTRACT`, "conflicting corner temperatures"): the edge they share would hold two temperatures.

Two names on the same mesh faces are refused (`E-CONTRACT`), naming both. In 3D a mesh face carries one name, so
this holds for any two names, a flow name and a heat name too: a wall selection and a temperature on one of its
sides need the temperature's faces as their own selection, and a flux and a convection on the same faces are
given under one name.

## The solver

The coupled system is solved with sparse LU (`"direct"`) up to the direct limit of 68,981 unknowns, and above
it with flexible GMRES (`"gmres"`, with the engine's block preconditioner) up to the engine's iterative limit of
154,457. The summary's `solver` gives the name, the reason, the unknowns and the limit; above the direct limit
`I-ITERATIVE-SOLVE` says so, at `mesh.element_size`, with the unknowns and the limit.

Both limits are the engine's own (`MAX_DIRECT_UNKNOWNS` and `MAX_ITERATIVE_UNKNOWNS`), read from it, and come from
its G10 rows ([size](../galerkin/buoyant_flow3d.md#validation)): the largest side-heated cube at Ra 1e4 that each
solver solved within 13 GiB and 60 minutes, n = 12 for `"direct"` (6.06 GiB, 20.0 min) and n = 16 for `"gmres"`
(2.71 GiB, 10.6 min). The registered rule for the kind's direct limit is the size above which `"gmres"` is faster
than `"direct"` within the memory. The G10 rows do not give that size: at the one size measured with both,
68,981 unknowns, `"gmres"` was already faster (4.2 min and 1.26 GiB). So the kind keeps the engine's direct limit,
and the size at which `"gmres"` becomes the faster one is not measured.

Refused before the solve, `E-MESH-COUNT` at `mesh.element_size`: above the iterative limit ("use a larger
mesh.element_size"), and above the direct limit without PyAMG, which `"gmres"` needs ("install galerkin[amg]",
or a larger element size).

The kind never switches solver by itself. When a `"gmres"` solve stops with stalled linear solves on a system
the direct solve would fit (at most the engine's direct limit, which happens only when the kind's limit is below
it), `E-CONTINUATION-STOPPED` says so: "the direct solve would fit this size (N unknowns, at most about 6.1 GiB:
the engine measured 6.06 GiB at 68,981): solve with a larger mesh.element_size, or below the direct size limit".
The memory is G10's row for `"direct"` at the limit; a smaller system takes less. When a `"gmres"` solve is
refused because the error estimate's iterative solve did not converge, the engine's advice to use
`solver="direct"` is followed by the sentence that a document has no solver key: `"direct"` is chosen at or below
the direct limit, so a larger `mesh.element_size` reaches it.

## The mesh check

One coupled solve does not show that its mesh is fine enough. On coarse meshes of a side-heated cube and a shallow
box the wall heat was 6 to 32 % low with the energy balances and the thermal-layer warning quiet, and solving the
temperature alone again on a finer mesh moved it by at most 0.1 %: the error is in the velocity. So every run, unless
`results.mesh_check` is `false`, solves the flow again: Stokes with the buoyancy of the solved temperature held as a
body force, on the document's mesh and on that mesh split into eight (every tetrahedron cut at its edge midpoints),
then the temperature with each velocity. Taking the same pipeline on both meshes removes what Stokes leaves out
(inertia); the two differ by the mesh only. The change of the gross wall heat (half the sum of the magnitudes of the
heat through every held boundary, the convection, the fluxes and the source) or of the temperature range above 2.3 %
is `W-MESH-CHANGE` at `mesh.element_size`, advising half the element size. The document's own result does not change;
the summary's `mesh_check` gives the changes, the finer flow's unknowns and the seconds.

The method, the threshold and the size were chosen on 16 meshes of a side-heated cube, a shallow box and a heated
plate before the cases that judged them:

| | Runs within 1 % of their reference | Runs more than 5 % off |
|---|---|---|
| changes, split into eight | 0.83 % to 0.99 % (3 meshes) | 5.37 % to 55.22 % (9 meshes) |
| changes, meshed again at 2/3 of the size | 0.01 % to 0.86 % | 0.00 % to 36.08 % (a 40 mm cube meshed again at 26.7 mm is the same one-cell mesh) |

The threshold is the geometric mean of 0.99 % and 5.37 %. Meshes between 1 and 5 % off read 2.5 % to 3.6 %, so some
warn and some do not. The check is made while the finer flow has at most 108,676 unknowns (48.8 s and 1.15 GB with
one thread; 99,128 took 61.4 s and 2.01 GB); on the 16 meshes it took 0.3 to 4.2 times as long as the document's own
solve; above it, or with `results.mesh_check: false`, `I-MESH-CHECK-OFF` says that the mesh error was not
measured and how to measure it (solve again at half the element size and compare). No iterative Stokes solve is made. Where the temperature is uniform to its rounding (range at most 1e3 eps |T|) there is nothing to compare, and the summary says so; a range of 1 mK at 300 K is judged.

## Diagnostics and errors

| Code | When |
|---|---|
| `I-CONTINUATION` | Newton did not converge at full gravity at once, so gravity was ramped; the message lists the steps (fraction of g, iterations, residual and, when there were any, the stalled linear solves) |
| `I-ITERATIVE-SOLVE` | the coupled system is above the direct limit, so it is solved with `"gmres"`; at `mesh.element_size`, with the unknowns and the limit |
| `W-NON-BOUSSINESQ` | beta · max\|T − T_ref\| over the fluid exceeds 0.1 (the engine's warning); at `reference_temperature` |
| `W-TURBULENCE-LIKELY` | a fluid region's Rayleigh estimate exceeds 1e8 (the engine's warning); at `gravitational_acceleration` |
| `W-REST-ABOVE-ONSET` | a fluid region heated from below is at rest although its Rayleigh estimate is above onset: a closed box's where the region is an axis-aligned box with gravity along an axis and walls all round, at its width over its height A (A = 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4: 201,250, 17,181, 5,637, 3,393, 2,674, 2,077, 1,847, 1,761; measured with this engine by bisection on the sign of the smallest real eigenvalue at the conduction state, corrected by the cube's mesh factor; read log–log between them, the end values outside; on six other square shapes the reading was 1.0 to 6.6 % above their own measured onsets; a box of unequal widths lies between the table at its narrower width, U, and at its wider, L (on six such boxes their own onsets all lay between): above U it is warned, and between L and U the engine measures the onset on the solved mesh at the rest state (one eigenvalue solve, the smallest gravity fraction s at which the Jacobian at rest is singular) and warns above it; the onset is not measured above 68,981 unknowns or with more than one fluid region, and the rest is then warned; on a mesh with fewer than 4 cells along g (the height over the volume-weighted mean edge length, so that a mesh refined in one place is counted by its coarse bulk) it is also measured on the mesh split into eight and the two are extrapolated with order 3.5, from 1.8 cells along g (below that neither onset is read and the rest is warned) (the cube's own onset is 1.14 times the fine one at 3 cells and 1.55 at 2, and the extrapolation gives it within 0.4 %); where the split mesh is too large to solve, the mesh's own onset bounds it: a coarse mesh raises its onset by at most the cube's factor at the cells across the region's smallest extent (1.55 at 2 cells, 1.14 at 3, 1.05 at 4), so a rest below that onset over the factor is noted as `I-REST-BETWEEN-ONSETS`, a rest above the mesh's own onset is warned, and one in between is warned as not measured; where a face of the fluid across g is not held at a temperature (a flux, a convection, or a solid between it and a held face), the band's lower bound is 0.68 of the held one (the lowest ratio measured, not a bound), and 0.40 where neither is (the layer's 1296 and 720 against 1708), and the onset measured on the mesh, with its own boundary rows, decides above it), else the unbounded layer's 1708: Newton found the usually unstable rest state. The engine raises it when the flow is at rest (max\|u\| L / alpha below 1), or when its conductance (the wall heat over the area-mean temperature difference of its two faces across g; it is then at rest or nearly so) is at most 1 % above that of conduction and a rest state exists there (one-sided: where a rest state exists, less than conduction is a coarse mesh's spurious flow; the conductance, not the heat, because with a heat flux held the wall heat is that of conduction whatever the flow does) (the conduction field's buoyancy curl-free: the volume mean of \|grad T × g\| below 1e-6 of that of \|grad T · g\|); in a side-heated or corner-cooled box no rest state exists and it is not raised. A document has no initial state, so no document key reaches the convective state; the message names the Python route: `galerkin.buoyant_flow3d.solve_buoyant_flow_3d` with a body force of one roll, then `initial=`. Where the flow moves, the message does not call the result the rest state |
| `W-ROUNDING-RESOLUTION` | the temperature differences are below the rounding of temperatures at their absolute level: the velocity can be wrong by at least about eps T0 / dT, with or without convection; when Newton stopped above the rounding of its terms, the message says where it stopped and states STOP_ERROR × eps T0 / dT instead; at `prescribed_temperature` |
| `W-HYDROSTATIC-LOAD` | the engine's "hydrostatic load:": a load that the pressure balances (a uniform body force such as rho g in `flow.body_force_density`) fills the momentum rows' scale, more than 1e4 times the flow's own terms, so Newton's tolerance allows a velocity error of up to about 1e-10 times that ratio; at `flow`. The 2D kind has no such code |
| `W-OPEN-BOUNDARY` | the engine's warning that fluid faces with neither a velocity nor a traction are open, with their count; at `flow`. A document does not reach it, because such a border is refused by name before the solve; the code keeps the engine's words if it ever comes |
| `W-THERMAL-LAYER` | the engine's "thermal layer under-resolved:": a fluid region with a Rayleigh estimate above 1e3 has a wall cell (3V/A of a fluid tetrahedron with a face on a held or convective wall) thicker than 2.6674 times its layer L Ra^(-1/4), the factor calibrated by the engine's G13; the message gives the layer and the largest wall cell; at `mesh.element_size`. A mesh that passes it can still give a wall heat a few per cent off (the engine's [limits](../galerkin/buoyant_flow3d.md#limits)). Not raised where the conduction field falls along g and is curl-free (heated from above, insulated sides): a stable layer |
| `W-CONVECTION-CORNER` | where a convective boundary meets a held temperature the elements are too coarse for its heat_transfer_coefficient; the message gives the extra heat as a share of the convective heat rate and an element size, as in the other heat kinds. In 3D the estimate measured about half of the actual excess (a 20 mm air box held at 303.15 K beside a face cooled at h = 500 W/(m² K): 0.032 W estimated for 0.075 W at 6 mm), so the message calls it a lower bound: solve again at that size and compare. At the convection's `heat_transfer_coefficient` |
| `W-TEMPERATURE-OUTSIDE-DATA` | the engine's "temperature outside its data:": the solved temperature falls below the lowest or rises above the highest prescribed or ambient temperature where no source or inward flux allows it, so a layer is not resolved (the 2D engine's rule, galerkin.conjugate_heat's words); at `mesh.element_size` |
| `W-PRESCRIBED-FLOW` | the solved flow through a boundary with a prescribed velocity differs from the prescribed one by more than 1 %: a corner point keeps another name's velocity and the boundary has too few elements to make up for it (one or two cells across a fluid layer); in m³/s, at `flow.prescribed_velocity.<name>`. The summary's `prescribed_flow` gives both rates |
| `W-CELLS-ACROSS` | the engine's "cells across:", the flow solvers' rule (galerkin.stokes3d): a passage blocked by the mesh, or fewer than 1.5 cells across the gap between facing no-slip walls, the fluid-solid interface among them; once per fluid part. A plate heated between two 9 mm air gaps runs 15 % hot with one cell across each. At `mesh.element_size` |
| `W-MESH-CHANGE` | the [mesh check](#the-mesh-check): the flow solved again with the temperature held changed the gross wall heat or the temperature range by more than 2.3 % between the document's mesh and that mesh split into eight; the mesh is not shown to be right. At `mesh.element_size`, advising half the element size |
| `I-REST-BETWEEN-ONSETS` | a closed box of unequal widths heated from below is at rest with a Rayleigh estimate between the onsets of the square boxes of its two widths and below the onset measured on its own mesh (see `W-REST-ABOVE-ONSET`): the rest state is stable on this mesh; a finer mesh lowers the onset (5 % on the cube from 4 to 12 cells along the height), so a rest this close to it may move there. At the fluid's `flow` |
| `I-MESH-CHECK-OFF` | the mesh check was not made: `results.mesh_check` is `false`, the finer flow is above 108,676 unknowns, or its own solve was refused; the message says how to measure the mesh error. At `results.mesh_check` |
| `W-OPEN-REFERENCE` | the 2D kind's rule: a fluid part's open boundaries (`flow.traction`) span a height along g and the fluid entering is at a temperature other than `reference_temperature` (the inflow-weighted mean over the entering boundaries with a prescribed temperature, else the open boundaries' prescribed temperature, else all the entering fluid). A traction holds the outside fluid at `reference_temperature`, so the hydrostatic column rho beta (T_ref − T_in) \|g\| dh is missing; it warns when that exceeds 1e-2 of rho beta (T_max − T_min) \|g\| dh. An open channel 40 mm high with the air entering at 293.15 K passed 48 % less flow with `reference_temperature` at 298.15 K, with no other warning. Unlike 2D, a traction difference the document puts between the openings is not counted. At `reference_temperature`, advising the entering temperature |
| `W-BACKFLOW-TEMPERATURE` | fluid enters through a boundary without a prescribed temperature: it brings what the natural condition gives, not `reference_temperature`. It is the engine's "inflow without temperature:", from the converged state, with the inflow's shares; at `flow`. Raised after the solve, it is counted by `--strict` (exit 3) |
| `W-ENERGY-BALANCE` | the engine's "plain energy balance:": `plain_energy_balance` exceeds 1e-2, so the wall heat rates are off by about that share (refine the mesh); or the relative energy balance exceeds 1e-2 (a mesh far too coarse, as in 2D). At `mesh.element_size`. Not judged where the temperature is uniform to its rounding (range at most 1e3 eps \|T\|): its heat rates are round-off |
| `W-BUOYANT-ENGINE` | any other warning of the engine, one with no code of its own: the message is the engine's own words, at the physics entry |
| `I-LIBRARY-TEMPERATURE` | a constant physmat value holds more than 1 K from the reference temperature |
| `E-MESH-COUNT` | the coupled system is above the iterative limit, or above the direct limit without PyAMG (see [The solver](#the-solver)) |
| `E-CONTRACT` at `prescribed_temperature` | the engine's "rounding refuses this solve": the temperature differences are resolved only to eps T0 / dT above 1e-3, where no stated accuracy holds (at 593 K a difference below about 1.3e-10 K); the message is the engine's reason. Solve with temperatures measured from a nearby level, or larger differences |
| `E-CONTINUATION-STOPPED` | no path reached full gravity. The message gives the largest fraction of g reached, the last residual and, with `"gmres"`, the count of stalled linear solves; the error carries `fraction`, `residual`, `steps` (fraction, iterations, residual, converged, stalled linear solves) and `stalls`. Used-up iterations on a residual still falling count as not converged. A state whose residual is met is still refused when the engine finds "the velocity or the temperature is not converged", or, with `"gmres"`, when "the error estimate's iterative solve did not converge"; the message carries the engine's reason. At `mesh.element_size`: Newton converged, but with `"gmres"` an iterative solve of the checks after it (the temperature agreement, the conduction heat) did not, so the checks are unknown; a larger `mesh.element_size` reaches `"direct"`. No result is written |

Each warning the engine is known to give maps to its own code. A warning with no code of its own is never dropped
and never stops the run: it becomes `W-BUOYANT-ENGINE`. A stop at rounding below the warning level is recorded in
the engine's result (`stopped_at_rounding`) but not in the summary.

## Results

The arrays are those of [`thermal.conjugate3d`](conjugate_heat.md) (node coordinates, tetrahedra, regions, the P2
temperature with its edges, heat flux, cell Peclet number, the flow sub-mesh and its velocity and pressure), plus
`flow_node_part`, the fluid part of each flow node.

The summary holds:

- the heat entering through each boundary (`inward_heat_rate`, W), `temperature_agreement`,
  `relative_energy_balance` and `plain_energy_balance`. `relative_energy_balance` is the engine's published
  balance: heat in minus enthalpy out minus the term −∫ rho c_p T div u, over the gross heat.
  `plain_energy_balance` is the same without that term; Taylor–Hood's discrete divergence makes it nonzero (on
  the cube at 10 mm with gravity along −z the published balance is 2.4e-12 and the plain one 3.3e-2). The kind's
  own `W-ENERGY-BALANCE` check reads the published one; the engine's warning of the plain one is the same code;
- the heat carried by the fluid across each of its borders (`outward_enthalpy_flow`), `volumetric_flow_rate`,
  and `energy_balance` (source, conductive heat in, enthalpy out);
- `rayleigh_number` per fluid region, the engine's estimate g beta dT L³ / (nu alpha), with dT the region's
  temperature range and L its extent along g;
- `nusselt_number`, only when exactly two prescribed-temperature boundaries are parallel planes and together
  carry all the heat: the hot one takes in at least 99.9 % of the heat entering (every positive inward rate,
  source and enthalpy carried in) and the cold one gives off at least 99.9 % of the heat leaving. It is then
  Q L / (k_fluid A ΔT), with Q the hot plane's intake (the reaction heat rates of its held dofs, not a gradient), L the distance between the planes, A the hot plane's area,
  ΔT between the two temperatures and k_fluid the fluid's conductivity (one number for every fluid region). With
  solid layers between the planes (the double glazing) it compares the unit with conduction through air of its
  whole thickness. Otherwise it is absent, and `nusselt_number_note` says why;
- `fluid_parts` (regions, flow nodes, enclosed), `continuation` (every gravity step tried, with its stalled
  linear solves), `newton_residuals`, `material_values`, `maximum_speed`, `temperature_by_region`,
  `maximum_cell_peclet_number`;
- `solver` (name, reason, unknowns, direct limit) and, with `"gmres"`, `gmres` (mean and maximum iterations per
  linear solve, the linear solves and the stalled ones);
- `pressure_note`: each enclosed part's pressure has zero mean over that part, so the pressure levels of two
  enclosed parts cannot be compared; a part with an open boundary is not shifted; the hydrostatic rho g · x at
  T_ref is not included.

## Validation

`tests/simcase/test_buoyant_flow3d_documents.py` holds the registered criteria K1–K11 (registered before the
code, with two amendments). Measured on Linux, 2026-12-25, one thread, on the final engine (its size limits and
the calibrated thermal-layer warning).

| Criterion | Case | Gate | Measured |
|---|---|---|---|
| K1 engine identity | the cube and the double-glazing examples against a direct `solve_buoyant_flow_3d` call on the run's mesh, inputs taken by the test from physmat | velocity, pressure, temperature and heat rates bit for bit (SHA-256) | equal, with the continuation record |
| K1 energy row | the cube at 10 mm with gravity along −z | the kind's `W-ENERGY-BALANCE` check reads the published balance | published 2.4e-12, plain 3.3e-2: one `W-ENERGY-BALANCE`, the engine's plain-balance warning, and none from the kind's check |
| K2 solver switch | the cube at 2.1 mm and 2 mm (counted, not solved), the nearest counts its element size gives on either side of the direct limit 68,981; `"gmres"` by a lowered limit at n = 2 (default) and n = 6 (slow set); without PyAMG; above the iterative limit | the solver and `I-ITERATIVE-SOLVE` as stated; `"gmres"` within 1e-7 of `"direct"`; `E-MESH-COUNT` with the install hint | 49,307 unknowns: direct; 99,695: gmres with the code; n = 2: velocity 1.5e-12, pressure 7.3e-13, temperature 5.5e-14 (33 FGMRES iterations per solve); n = 6 (18,283 unknowns): 4.1e-15, 2.9e-15, 1.9e-16 (72 per solve); refusals as required |
| K3 codes | each engine warning forced: an open face, an open top without a temperature, beta max\|T − T_ref\| 0.3, 3e-10 K at 593 K, the cube at 10 mm (wall cells up to 6.25 mm against a 2.0 mm layer: the thermal-layer warning with its calibrated factor), the turbulence, hydrostatic-load and plain-balance thresholds lowered, heated from below at n = 3; an unknown text | each its code at its path, none `W-BUOYANT-ENGINE`; the unknown one `W-BUOYANT-ENGINE` | as required |
| K4 Kelvin | the cube at T + 300 K in every temperature (the tables written as constants) | velocity, T − T_ref and heat rates within 1e-9; codes identical | n = 2: 8.5e-16, 9.5e-15, 3.3e-15; the example's 6 mm (slow set): 1.2e-15, 9.5e-15, 5.8e-15 |
| K5 Nusselt rule | the side-heated cube; a third heated face (1 W/m² into `top`); convection only | Nu equal to the engine-derived Q L / (k A ΔT) within 1e-12; absent with its note | equal to the last digit (1.96179564614002), from the reaction heat rates; absent with the notes |
| K6 refusals | every refused key, missing fluid properties, beta as a table, both c_p forms, a 2D component, an `interface` boundary, plots, a non-single study, a border without a flow condition, adjacent faces at different temperatures | the stated code and path | as required |
| K7 continuation | ten times the cube's gravity along −z at n = 2; a stalled linear solve forced with `"gmres"`; the engine's two refusals of a state whose residual is met, in its own words | `I-CONTINUATION` with the 5-field steps; `E-CONTINUATION-STOPPED` carries the stall count | ramp 1 → 0.25, 0.5, 1 g; a stall recorded in its step and in the refusal, with the direct-fit sentence; both refusals `E-CONTINUATION-STOPPED` at `load_step_count` with the engine's reason, the `"gmres"` one with the no-solver-key sentence |
| K8 injections | the prefix map with one entry removed (each in turn); the energy code reading the plain balance; the Nusselt rule without its 99.9 % test | K3, K1's energy row and K5 each fail | each caught |
| K9 2D unchanged | `thermal.buoyant2d`'s examples and S-tests | results bit-identical; its tests unchanged | velocity, pressure, temperature and reaction heat rates of both 2D examples bit-identical (SHA-256) to the engine's commit before this kind; its tests unchanged (the uncoded-warning change of amendment 1 was already on main) |
| K10 docs and examples | the two 3D examples as JSON equal to their dicts; the EN and KO pages | the example-table and link tests pass | as required |
| K11 rounding | the cube at n = 2, at 593.15 K with wall differences of 1e-6 K and 1e-10 K, against the engine at 0 K with the same differences (a document refuses 0 K) | 1e-6 K: within 1e-7, no warning; 1e-10 K: `W-ROUNDING-RESOLUTION` at `prescribed_temperature`, its stated resolution at least the measured velocity error | 1e-6 K: 1.1e-15, no warning (as at 0 K). 1e-10 K: registered, not met: the engine refuses the solve (eps T0 / dT = 1.3e-3, above its limit 1e-3), so the kind refuses it with `E-CONTRACT` at `prescribed_temperature`; post hoc, 3e-10 K (4.4e-4) gives the code, stated 4.4e-4 against 2.8e-11 measured |

Notes:

- The continuation keys are `load_step_count` and `iteration_limit`, the registry's names for the engine's
  `continuation_steps` and `newton_iterations`.
- Both examples converge at full gravity at once, so they carry no `I-CONTINUATION`. The cube example carries
  `W-MESH-CHANGE`; the double glazing carries `W-THERMAL-LAYER`, `W-MESH-CHANGE` (see the examples above) and
  `I-LIBRARY-TEMPERATURE`.
- The cube at 10 mm (n = 2), at its Rayleigh estimate of 1e4, carries `W-THERMAL-LAYER`; K4 compares the codes
  of both runs, which agree.
- The meshes of K2 (light), K3, K4 (light), K5, K7 and K11 are the cube at 10 mm (n = 2), chosen after the
  registration to keep the default tests short; K4 on the example's own 6 mm mesh and K2 at n = 6 are in the
  slow set.

### Telling the wrong answers (second registration, 2026-12-31)

Before these fixes, 23 meshes of earlier test cases were more than 5 % off with no warning (a held face beside a convective one, an
inlet across one cell, coarse meshes of a side-heated box, a heated plate with one cell across its gaps), gravity
0 refused and a moving flow called at rest. The fixes above were registered with their criteria before the code,
and judged on 17 new cases (other boxes, water at Ra 2.3e5, an air cube at Ra 1e5, an off-centre plate, a duct, an
open channel), none of them among those 23. Wrong: more than 5 % off the reference; right: less than 1 %; a warning is
every `W-` code but `W-ROUNDING-RESOLUTION`. References: Tric et al. at Ra 1e5 for the 40 mm cube, exact conduction
where nothing drives the flow, a 2D conduction solve for the corner box with gravity 0, Richardson from the two
finest meshes where the observed order lay within 1.5 to 2.5 (the duct: 1.59). For the side-heated box, the water
box and the plate the order lay outside and the finer mesh added was refused (no convergence at 2.0 mm) or moved
the other way, and for the corner box at gravity the fine meshes were refused (no convergence at 2.5 mm, above the
size limit at 2.2 mm): there a mesh counts as wrong when it lies more than 5 % from the finest solved one, and none
counts as right. Measured on code 82631f86ae, 2026-12-31, one thread.

| Criterion | Gate | Measured |
|---|---|---|
| R-A1 corner | every wrong mesh of the corner box (with and without gravity) warns `W-CONVECTION-CORNER` or `W-TEMPERATURE-OUTSIDE-DATA` | 8 of 8 wrong meshes carry `W-CONVECTION-CORNER`, 6 also `W-TEMPERATURE-OUTSIDE-DATA` (the corner box at gravity 0 is still 11.9 % high at 2.5 mm) |
| R-A2 no corner code elsewhere | no right mesh of the boxes without such a corner carries either code | none of their 32 meshes carries either |
| R-A3 the corner's advice | a re-solve at the advised size is within 5 % or warns again | the advised sizes, 2.1, 1.6 and 1.2 mm, are above the kind's size limit (274,680 to 901,722 unknowns against 154,457) and are refused: registered, not met. No mesh stayed silent and wrong; halving the size moved the gravity-0 corner box from 69 % to 30 % high, and 3 mm and 2.5 mm to 11.9 % |
| R-B1 inlet flow | more than 5 % off: `W-PRESCRIBED-FLOW`; within 1 %: none (1, 2 and 3 cells across the 6 mm fluid layer) | 6 mm (one cell): −50 %, warned; 3, 2, 1.5 and 1.2 mm: exact, silent |
| R-B2 its advice | the re-solve the warnings advise is within 1 % | 2 mm (3 cells): exact |
| R-CD1 coarse meshes | every wrong mesh warns | 15 of 15, 11 of them registered meshes and 4 re-solves (none above the check's size stayed without another warning) |
| R-CD2 right meshes silent | at least 10 right meshes, none warned | 12 right meshes; 10 silent; the cube heated from below at Ra 2000 carries `W-REST-ABOVE-ONSET` on both its meshes: registered, not met (the warning's onset is the unbounded layer's 1708; a closed cube's lies near 3400) |
| R-CD3 their advice | a re-solve at the advised size is within 5 % or warns again | 12 of 12 (the side-heated box at 20 mm: −32.6 % → −8.8 % at 10 mm, warned again, → −1.1 % at 5 mm) |
| R-UL upper laminar | at least 4 meshes at Ra 1e5 or more, judged as above | 13 (air cube Ra 1e5: 13.3 mm −5.2 % warned, 5 mm −0.07 % silent; water Ra 2.3e5) |
| R-E1 gravity 0, beta 0 | solved; the velocity exactly 0; heat within 1e-8 of exact conduction; no warning | 6 runs: u = 0, at most 5.1e-14, no warning |
| R-E2 forced flow at gravity 0 | not conduction: max \|u\| ≥ 0.025 m/s; the inlet's flow as R-B1 | 0.104 to 0.107 m/s; the flow exact |
| R-F1 no false rest | no `W-REST-ABOVE-ONSET` where no rest state exists | none on the side-heated boxes, the corner box and the Ra 1e5 cube |
| R-F2 a real rest | the cube heated from below at Ra 6000, left at rest, warns; at Ra 2000 silent | Ra 6000: max\|u\| L / alpha 0.33 and 0.043, warned; Ra 2000 warned too: registered, not met |
| R-G1 stalled check | a stalled solve after Newton is a `DocumentError`, never a raw exception | the forced stall: `E-CONTINUATION-STOPPED` at `mesh.element_size` |
| R-P injections | each fix taken out fails a test | 9 of 9 |
| W-OPEN-REFERENCE | ported if an open channel away from `reference_temperature` is more than 5 % off with no warning | 48 % less flow at 298.15 K with no warning: ported |

The rest warning's onset, registered after R-CD2 and R-F2 above and before its code: a closed box's, from a table
of its aspect ratio measured with the engine (see `W-REST-ABOVE-ONSET`). Judged on boxes heated from below, 20 mm
tall, at 0.85 and 1.15 of their onset, on 5 mm and 3.3 mm meshes:

| Criterion | Gate | Measured |
|---|---|---|
| J1 square boxes A = 1, 2 and 2.5 (2.5 against its own onset, 1,872) | at 0.85 no warning; at 1.15 `W-REST-ABOVE-ONSET` where the run ends at rest | 11 of 12 as required (max\|u\| L / alpha 0.016 to 0.22); A = 2.5 at 1.15 on 3.3 mm was refused (no convergence): not decidable |
| J2 the cube at Ra 2000 and 6000 (the cases of R-F2) | Ra 2000 silent, 6000 warned | as required, on both meshes |
| J3 the cube with one side open at Ra 2500 | still warned (1708) | registered, not met: the open cube does not stay at rest (max\|u\| L / alpha 6.8, air entering through the open face), so the warning's condition is not reached; an engine test shows the 1708 for an open box (post hoc) |
| J4 injection | the rule taken out fails a test; the engine's item-7 test unchanged | as required |

A third registration, after a second outside run found two more warnings on right answers, judged on 37cb137880
(the solved arrays of five documents bit-identical to before it):

| Criterion | Gate | Measured |
|---|---|---|
| K1 tall and square boxes at rest (20 × 20 × 20 mm Ra 3000; 10 × 20 × 10 mm Ra 8300; 8 × 24 × 8 mm Ra 1.4e4; 10 meshes) | no `W-REST-ABOVE-ONSET` | none on all 10 (the coarsest meshes of the two tall boxes still carry `W-CELLS-ACROSS`, one with `W-MESH-CHANGE`) |
| K2 rests above onset (40 × 40 × 10 mm Ra 2500; the cube at Ra 6000) | warned | 4 of 4 |
| K3 six shapes not in the table (A = 0.33, 0.6, 0.9, 1.25, 3.5, 5) at 0.85 and 1.15 of their own onsets, at H/5 | silent below; warned above where at rest | 9 of 9 decided as required; A = 5 at H/5 above the size limit (both) and A = 3.5 at 1.15 not converged: not decidable. Post hoc at H/4: A = 3.5 at 1.15 warned, A = 5 at 0.85 silent, A = 5 at 1.15 not converged |
| L1 uniform temperature (a box, a duct, a duct with held walls, all at 293.15 K) | no `W-ENERGY-BALANCE`, no `W-MESH-CHANGE` | none |
| L2 the cube side-heated by 1 mK at 16 mm | `W-MESH-CHANGE` | registered, not met: at 1 mK the cube conducts (Ra 0.8) and the check, which is made, measures 3.9e-7; a test holds that 1 mK is judged, not floored |
| M1 20 and 40 mm cubes heated from above, 6.7 mm | no `W-THERMAL-LAYER` | none |
| M2 the same with a side heated (a flux: held sides beside a held top are refused) | as before the change | as before (none) |
| N the new cases of the second registration, 35 meshes | codes and heat rates as before | identical |

Three fine meshes were refused with `E-CONTINUATION-STOPPED` (the side-heated box and the plate at 2.0 mm, the
corner box at 2.5 mm, all with `"gmres"` or near it): no wrong answer, but no answer there either.

### Boxes of unequal widths (fourth registration, 2027-01-01)

A fourth registration came after an outside reading found that a box of unequal widths took the onset of its
narrower width. That onset is the higher one, so a wrong rest state below it was silent. It was judged on
03a77ec3c7. The solved arrays of nine documents are bit-identical to before it, and the codes of K1 and K2 are
unchanged. Afterwards the eigenvalue solve was given a fixed start vector, because ARPACK's own depends on
the calls before it. No judged run had taken the path where the onset is not measured.

| Criterion | Gate | Measured |
|---|---|---|
| P0, P2 six boxes of unequal widths (40 × 20 × 10, 20 × 20 × 10, 60 × 20 × 20, 30 × 20 × 15, 40 × 20 × 20 and 80 × 20 × 40 mm), their own onsets by bisection on the sign of the critical eigenvalue | each at least the onset of the square box of its wider width, over 1.07 | 4,516; 5,282; 2,557; 3,778; 2,725; 1,923: all between the two square boxes. The 40 × 20 × 10 box starts to move at 4,516, where the rule before read 17,181 |
| P1 the rule's onset on the bisection's own mesh | within 0.5 % | −0.002 % and +0.03 % |
| Q1 runs at 0.85, 1.15 and 2.0 of their own onsets at 4 mm: every wrong rest warned (wall heat more than 5 % from the moving state's, the rest decided by a push with one roll the length of the box and a release in one step) | warned | 4 of 4 |
| Q2 the same runs: no right rest warned | no `W-REST-ABOVE-ONSET` | registered, not met: 6 of 11 were warned. The reference failed, not the rule: released in one step, Newton went back to rest even at twice the onset, where the measured onset is half the Rayleigh number. Post hoc, releasing the force in steps (1, 0.5, 0.25, 0.1, 0.03, 0.01, 0) from rolls about as wide as the box is tall, all six move, 13 to 74 % off in their wall heat. So every warned run is wrong, and every right run (all at 0.85) is silent or carries `I-REST-BETWEEN-ONSETS` |
| Q the 80 × 20 × 40 mm box at 4 mm | decided | not decidable: all three refused with `E-CONTINUATION-STOPPED`. Post hoc at 5 mm: 0.85 silent and right; 1.15 warned and wrong (1.3 % by the registered reference, 9.4 % by the stepwise one); 2.0 warned and wrong (right by the registered reference, 61.5 % off by the stepwise one) |


### Rest states on coarse meshes (fifth registration, 2027-01-01)

On a mesh with 2 elements per height, the spurious flow took the wall heat 1.6–1.9 % below conduction. The two-sided
1 % test then did not call the state at rest, and no code was raised. The test is now one-sided where a rest
state exists. The onset measured on the mesh also needs at least 4 cells along g: the cube's own onset is 1.14 times
the fine one at 3 cells and 1.55 at 2. It was judged on 82884efdd0; the solved arrays are bit-identical to before.

| Criterion | Gate | Measured |
|---|---|---|
| S1 the five boxes of the fourth registration at 1.15 and 2.0 of their own onsets, at H/2 and H/3 | all warned | 20 of 20 |
| S2 the same at 0.85 (counted, no gate) | — | 10 of 10 warned (fewer than 4 cells along g, where the mesh's own onset is not measured): a right rest state is warned on these meshes |
| S3 the fourth registration's 15 runs at 4 mm | codes as before | 15 of 15 |
| Outside runs at H/2 (40 × 20 × 40 mm Ra 3115; 30 × 15 × 12 Ra 3600 and 3900; 36 × 18 × 15 Ra 3586 and 4053), seen before | — | 5 of 5 warned |

### Coarse meshes without false warnings (sixth registration, 2027-01-01)

The fifth registration's cell gate warned every rest in the band on a coarse mesh, the right ones too: 10 of 10 at
0.85 of the onset. It is replaced. Below 4 cells along g, the onset is also measured on the mesh split into eight,
and the two are extrapolated with order 3.5 (from the cube's factors). It was judged on dd34299837 on five new
boxes at 10 and 8 mm (H/2 and H/2.5): 60 × 20 × 60, 30 × 20 × 30, 50 × 20 × 10, 40 × 20 × 15 and 60 × 20 × 30 mm.

| Criterion | Gate | Measured |
|---|---|---|
| C1 at 1.2 and 1.6 of the true onset | every rest warned | 19 of 19 decided; 60 × 20 × 60 at 1.2 on 8 mm refused with `E-CONTINUATION-STOPPED` (not decidable) |
| C2 at 0.85 | no `W-REST-ABOVE-ONSET` | none in 10 (the three boxes of unequal widths carry `I-REST-BETWEEN-ONSETS`) |
| C3 nine outside runs at H/2, seen before | W or I | 9 of 9 W (extrapolated onsets 3,016 and 3,091 on the two boxes of unequal widths) |

A first pass of these runs was discarded. A fault injection had been run on the same source tree while they ran,
and one run loaded the injected code (50 × 20 × 10 at 1.2 on 10 mm: I, where the clean code gives W). All runs were
repeated on the unchanged tree.

### Faces across g not held (seventh registration, 2027-01-01)

The onset table was measured with both faces across g held. A flux below lowers the onset (the 20 mm cube: 2,748
against 3,414 on the same mesh), and rests between the two had no code. The band's lower bound is now 0.70 of the
held one where one face of the fluid across g is not held at a temperature, and 0.40 where neither is. A flux, a
convection, and a solid between the fluid and a held face all count as not held. The rest test reads the area-mean
temperature difference of the two faces across g. It was judged on d173cd995d against each shape's own onset,
measured with its own heating. Their onsets relative to the held box lay between 0.685 and 0.988.

| Criterion | Gate | Measured |
|---|---|---|
| H1 at 1.2 of the own onset: 30 × 20 × 30 mm with a flux, a convection at h = 100 and at h = 5 below; a 20 mm cube over a plate of 2 and 20 times its resistance | warned | 5 of 5 |
| H2 the same at 0.85 | no `W-REST-ABOVE-ONSET` | none (three `I-REST-BETWEEN-ONSETS`, two silent) |
| H3 eight flux documents seen before, between their own and the held onset | warned | 6 of 6 decided; the two 80 × 20 × 80 mm documents are above the size limit at 4 mm (post hoc at 6.7 mm: warned) |
| H4 earlier sets held at both faces | codes and arrays as before | 149 of 149 |

With a flux below the 30 × 20 × 30 box, its own onset is 0.685 of the held one, below the factor 0.70: a rest
within 2 % above its onset is not warned.

### Coarse meshes whose split is too large (eighth registration, 2027-01-01)

On about 3 cells per height, the mesh split into eight can be above the direct limit, and a right rest at 0.85 of
the onset was then warned. The mesh's own onset now bounds the true one: a coarse mesh raises it at most by the
cube's factor at the cells across the region's smallest extent. Judged on 21d7a8c2bb on five new boxes, 13 mm tall
at 4.3 mm, against onsets measured with their own heating:

| Box (mm) | Heating |
|---|---|
| 26 × 13 × 26 | flux below |
| 40 × 13 × 20 | flux below |
| 39 × 13 × 13 | both faces held |
| 30 × 13 × 20 | both faces held |
| 26 × 13 × 26 | convection on both faces |

| Criterion | Gate | Measured |
|---|---|---|
| K1 at 1.02 and 1.2 of the own onset | warned | 9 of 9 decided; 30 × 13 × 20 at 1.2 refused with `E-CONTINUATION-STOPPED` |
| K2 at 0.7 and 0.85 | no `W-REST-ABOVE-ONSET` | none in 10 (five `I-REST-BETWEEN-ONSETS`, five silent below the band) |
| K3 the coarse mesh's own onset over the true one | at most the cube's factor | 1.031–1.047 against 1.085–1.114 |
| K4 earlier sets | as before, except where a change applies | 164 of 165; the 20 mm cube over a plate 20 times its resistance at 0.85 is now inside the band (factor 0.68) and noted |

The lower bound for one face across g not held is now 0.68 of the held one (measured down to 0.685).

### Cells counted by volume (ninth registration, 2027-01-01)

After the eighth registration, an outside reading found that the plain mean edge is fooled by a mesh refined in one place. A cube
with 6 layers in the first tenth of each axis and 1 cell beyond reads as 4 cells, though its own onset is 2.9 times
the true one. So the 4-cell gate took that onset as it was, and a wrong rest was only noted. Both the gate and the
coarse-mesh factor now count cells by the volume-weighted mean edge, where that mesh reads under 1 cell. Judged on
e83d85988f:

| Criterion | Gate | Measured |
|---|---|---|
| M1 at 1.02 and 1.2 of the own onset: the five 13 mm boxes at 4.3 mm and three meshes refined at a corner | every rest warned | 9 of 9 decided on the boxes (4 of them on the bounded path; 5 rests at 1.02); the refined meshes: 5 of 5 rests warned, one run moved (Pe 3.4); these are square boxes held at both faces and are warned from the table, so they are no evidence for the new count: the case that reaches it is the engine test's 2 x 2 x 1 box with a flux below |
| M2 at 0.7 and 0.85 | no `W-REST-ABOVE-ONSET` | none in 10 |
| M3 the coarse mesh's own onset over the true one | at most the cube's factor at the volume-weighted cells | 1.031–1.047 against 1.117–1.148; the refined meshes count under 2 cells and take no factor |
| M4 earlier sets | as before | 184 of 184, codes and arrays |

The refined cases and their solved test are at the engine: a box at the corner of a document is a region of its own.
A document does get a fluid mesh finer in one place where a finer solid lies beside the fluid. A 26 x 13 x 26 mm air
box at 4.3 mm over a 2 mm metal plate meshed at 1 mm (`mesh.controls` on the plate only) gives one air region of 7,703
tetrahedra with edges from 0.32 to 7.99 mm: 8.1 cells along g by the plain mean edge, 3.2 by volume. The plain count
passed the 4-cell gate there; a document test counts this mesh without a solve.

### A lower limit on the extrapolation (tenth registration, 2027-01-01)

The ninth registration's refined meshes were square boxes held at both faces, so the table decided them. Two refined
meshes inside the band were added after it. One, a 2 x 2 x 1 box with a flux below and 4 layers in its first 15 %
(1.06 cells along g, counted by volume), was at rest at 1.02 of its own onset and was only noted
(`I-REST-BETWEEN-ONSETS`). Its own onset, 2,465, and that of the mesh split into eight, 2,172, extrapolate to 2,143;
the true one is 1,703. That was registered, not met. The extrapolation is now used only from 1.8 cells along g
(uniform meshes of nominally 2 cells read 1.99 to 2.06); below that no onset is read and the rest is warned as not
measured. Judged on 0504d42349:

| Criterion | Gate | Measured |
|---|---|---|
| N1 the failing mesh, and a held 0.5 x 2.5 x 1 box with 7 layers in its first tenth (1.45 cells), at 1.02 | warned | both warned as not measured; with the plain edge back, the first is noted by the extrapolation and the second on the fine path |
| N2 a mesh not seen before: the flux box with 3 layers in its first 20 % and 2 x 2 x 2 cells beyond (1.37 cells), at 1.02 and 1.2 | a rest warned; a run not at rest is listed and not counted | 1.02: warned (Pe 1.4); 1.2: refused (no convergence at full gravity), not counted |
| the same meshes at 1.2 | | the failing mesh moves (Pe 10), not counted; the 7-layer box is warned (Pe 3.4) |
| N3 the 99 runs of earlier registrations | codes and arrays as before | 98 of 98 solved runs identical; the one refused before is refused again |
| N4 tests | the solved test on the ninth registration's 5-layer mesh warns and fails with the plain edge; a default test fails without the limit | met |

The limit's own answer on meshes that reach the extrapolation was then registered on its own: the same flux box on
four graded meshes of 1.80 to 2.01 cells, two of them not seen before, at 0.85 and 1.02 of its onset (0504d42349):

| Criterion | Gate | Measured |
|---|---|---|
| P1 at 1.02 | warned, on the extrapolated path | 4 of 4; the extrapolated onset is 1.009 to 1.012 of the true 1,703 (the decision is on the gravity fraction s; the printed 1,732 to 1,818 are s times the run's Rayleigh estimate, which the coarse mesh's spurious flow raises 0.6 to 5.5 %) |
| P2 at 0.85 | no `W-REST-ABOVE-ONSET` | none in 4; each is noted (`I-REST-BETWEEN-ONSETS`) |
| P3 not at rest | listed, not counted | none |

## Limits

- The engine's: steady and laminar, Boussinesq with constant properties at the reference temperature,
  Taylor–Hood's divergence term in the energy balance, the spurious flow of a fluid at rest on a coarse mesh (at
  n = 2 the cube heated from below carries 1.3 % more heat than conduction, so the rest warning needs n = 3).
- The size limits are the engine's (68,981 unknowns for `"direct"`, 154,457 for `"gmres"`); the size above
  which `"gmres"` is faster is not measured (see [The solver](#the-solver)).
- Temperature differences resolved only to eps T0 / dT above 1e-3 are refused (the engine's limit): at the
  cube's 593 K a difference of 1e-10 K is refused, 3e-10 K is solved and warned.
- `W-THERMAL-LAYER` compares only the wall cells' thickness with the layer; on the engine's test set two meshes
  whose wall heat was 2.4 % and 3.0 % low stayed silent (the engine's G13).
- A prescribed temperature on an inlet that meets a wall: the edge they share takes the inlet's temperature when
  the wall is insulated; a wall held at another temperature is refused ("conflicting corner temperatures"),
  because the shared edge would hold two. The kind has no rule that gives such an edge a temperature of its own.
- A mesh face carries one name (see [Keys](#keys)).
- On the extrude route, regions are named by their material: two gaps of one material are one region with two
  fluid parts, and `rayleigh_number` has one entry for both.
- Fluid properties are taken at the reference temperature only.
- A chimney open at its top and bottom with no entering temperature given was refused (no convergence) on meshes finer
  than 8 mm.
- Where nothing drives a fluid part (gravity or beta 0 there, no body force, no traction, every prescribed velocity
  zero) its velocity and pressure are set to exactly 0 after each Newton step, and the run is conduction (the
  2D engine's rule, with beta added).
- Temperature differences of a few mK are judged by the mesh check, not floored. A 60 mm water cube side-heated
  by 1 mK and by 10 mK, on a 20 mm mesh (3 cells across; Ra 3.0e3 and 3.0e4), gives `W-MESH-CHANGE` at 3.4 % and
  7.5 %; the 10 mK one also gives `W-THERMAL-LAYER`.
- `W-THERMAL-LAYER` is left out only for a layer heated from above whose conduction field is curl-free. The 20 mm air
  cube held 30 K warmer at its top keeps the warning at 6.7 mm when one side is also cooled by convection
  (h = 10 W/(m² K)) or heated by 20 W/m², although the mesh check measures only 1.7 % and 0.26 % there (below its
  2.3 %).
- The onset read from a coarse mesh is extrapolated only from 1.8 volume-weighted cells along g. Between 1.8 and 2
  cells the extrapolation is not calibrated (the cube's calibration starts at 2); on four graded meshes of 1.8 to
  2 cells it read about 1 % high, so a rest within about 1 % above its onset can still be noted. A regular box mesh with 2 cells
  along g reads 1.59 to 1.97 (1.67 to 1.97 after the fluid's corners are split), so most such meshes are now warned as
  not measured where they were extrapolated before.
- The count assumes cells of about equal size in all directions. With cells much taller along g than across, the
  short edges across shorten the mean, and a rest slightly above the onset can be noted instead of warned. A 2 x 2 x 1
  box with a flux below on 20 x 20 x 2 bricks (cells five times as tall as wide) counts 3.0 cells, and its rest at
  1.03 of the onset is noted with the bound 1,797, 1.055 of the onset.
  The extrude route divides a slab into sub-layers no thicker than `element_size`, so it makes such cells only where
  its footprint is meshed finer than that.
- On a mesh refined in one place with a coarse bulk, a rest can carry a spurious flow that lifts its conductance by
  more than 1 %. It is then not called at rest, and no onset word is given; only `W-CELLS-ACROSS` and
  `W-THERMAL-LAYER` speak (a 2 x 2 x 1 box with a flux below, 5 layers in the first tenth, at 1.1 and more of its
  onset).
- Headless: Python and the CLI only.
