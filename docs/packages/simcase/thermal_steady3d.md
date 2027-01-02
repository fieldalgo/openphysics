# Steady heat on a 3D component (`thermal.steady3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_steady3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](thermal_steady3d_tutorial.md).

`thermal.steady3d` solves steady heat conduction, −∇·(k∇T) = Q, on one `3d` component of
a version 1 geometry block ([geometry document](geometry_document.md)), in format 0.3
documents. It is a thin kind: it takes the keys of
[`thermal.steady2d` on regions](thermal_regions2d.md) that apply in 3D, meshes the component
on one of the stage 5 routes and solves with `galerkin.solve_steady_heat_3d`. Studio's
[3D view](studio_3d.md#run) runs it.

```json
{
  "openphysics": "0.3",
  "name": "three-layer slab",
  "geometry": {"version": 1, "components": {"pkg": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
      {"name": "a", "thickness": 1, "material": "lower"},
      {"name": "b", "thickness": 0.5, "material": "core"},
      {"name": "c", "thickness": 1, "material": "upper"}]}]}}},
  "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                "core": {"thermal_conductivity": "0.01 W/(m K)"},
                "upper": {"thermal_conductivity": "1 W/(m K)"}},
  "physics": {"heat": {"type": "thermal.steady3d",
                       "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
  "mesh": {"element_size": "0.4 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("slab3d.json"))
result.temperature, result.reaction_heat_rate     # per node, K and W
result.save("out/")                               # summary.json, fields.npz, model.json, log.txt
```

## Mesh routes

The route follows the contract's [mesher route](geometry_document.md#stage-5-compile-conditions-amended-2026-11-27):

| Component | Route | Exterior tags |
|---|---|---|
| one `layers` feature of slab layers | `meshine.extrude`: the domain rectangle meshed by meshine at the element size, extruded through the layer levels in sub-layers at most that thick | `z0`, `z1`, and the footprint's sides `left`, `right`, `bottom`, `top` |
| anything else of the [boxes, slab layers and extrudes](geometry_engine3d.md) the meshloom route takes | `simcase.build_mesh3d` through meshloom (**experimental**) | `x0`–`z1` on the domain faces, `void` elsewhere, or `boundary_tags` |
| a cylinder or spheres in one of [meshloom's builder shapes](geometry_engine3d.md#cylinders-and-spheres-in-builder-shapes-slice-3) | "builder": `simcase.build_mesh3d` through the builder (**experimental**) | `x0`–`z1` on the domain faces, `void` elsewhere; parts `<id>.side`, `<id>.bottom`, `<id>.top`, `<id>.surface` |

The layers are clipped to the domain's `zmin` and `zmax`. Where the domain is higher or lower than the
layers, a background with a material fills the rest as the region `background`; a void one leaves it
empty, and `z0` and `z1` are then the lowest and the highest face of the layers. The mesh has one size: the smaller of the layers'
and, where it is meshed, the background's. A `heat_source_density` on the feature's id is in its
layers only; for that reason no layer may be named `background` beside a background that is meshed. A layer that
the domain cuts or leaves out is reported (`I-LAYER-CLIPPED`, info).

The layers are stacked along z, so `top` and `bottom` are sides, at the domain's `ymax` and `ymin`; the upper and
lower faces of the stack are `z1` and `z0`. A document that names a side where such a face may be meant gets
`W-TOP-IS-A-SIDE`. It does not find every one: supports on `bottom` with the load on `z1` can also be a cantilever
held at a side. And it can warn of a right document: a quarter model heated at `z1` whose `z0`, `right` and `top` are cooled
names `top` for the side it means. Write the reason into the component, `"accept": {"W-TOP-IS-A-SIDE": "a quarter model: top is
the cooled outer side"}`.

The result's `route` (and the summary's `mesh_route`) says which route ran. A lone `layers`
feature with footprint layers is refused: this route extrudes the whole domain rectangle. Write each region of the
footprint as an `extrude` feature instead. On the extrude route the faces carry their
tags only, so `selections` and `boundary_tags` are refused there. A box rewritten as one `layers`
feature therefore changes the names of its sides: `x0`, `x1`, `y0`, `y1` become `left`, `right`,
`bottom`, `top`.

## On an existing mesh

The mesh and the solve can run apart, for example the mesh in another process (Studio's
[3D heat run](studio_3d.md#run) does this):

- `simcase.build_thermal3d_mesh(document, component=None)` makes the mesh the kind solves on, by
  the route table above: the `meshine.extrude` `galerkin.Mesh3D` for a lone slab `layers`
  component, otherwise `build_mesh3d`'s `Mesh3DResult`. The document needs no physics block;
  on the extrude route the size is `mesh.element_size` converted as the document reader
  converts it.
- `simcase.thermal3d_mesh_route(document, component=None)` names the route `build_thermal3d_mesh`
  takes for the component, without meshing: `"extrude"`, `"builder"` (cylinders or spheres in a
  builder shape) or `"meshloom"` (also general cylinders and spheres). `simcase.estimate_mesh3d` and the
  run answer the same route.
- `simcase.thermal3d_takes_selections(document, component=None)` says whether the run takes named
  selections and boundary tags on that component: `False` when it holds a cylinder or a sphere (in a
  builder shape or not), where the run refuses them. A component that is not `3d` is refused (`GeometryError`).
- `simcase.heat_rates_by_name(points, faces_by_key, nodes_by_key, reaction)` gives the heat rate in W of each
  fixed-temperature name from the nodal reaction heat rate, the rule the run's summary uses (names that share
  nodes are read through the consistent boundary heat flux).
- `simcase.mesh3d_from_mesher(arrays)` is the galerkin 3D mesh of a mesher's arrays (`nodes` in metres, `tetrahedra`,
  `regions`, `region_names`, `boundary_faces`), as `meshloom.generate3d` returns them.
- `simcase.solve_fixed_temperature_heat3d(mesh, fixed, conductivity, heat_source_density=0.0)` solves steady heat on
  that mesh with one conductivity (W/(m K)), a uniform heat source density (W/m³) and a fixed temperature (K) per
  boundary name of `fixed`, and returns `(solution, rates, solver_version)`: galerkin's solution, the heat rate into the
  solid per name (`heat_rates_by_name`) and galerkin's version. Two names that share a node must give it the same
  temperature (`ValueError`).
- `simcase.solve_steady_heat3d(mesh, prescribed_temperature, thermal_conductivity, heat_source_density=None,
  inward_heat_flux=None, convection=None)` solves steady heat on that mesh with a conductivity per region (W/(m K)),
  an optional heat source density per region (W/m³), a fixed temperature (K) per node and an optional inward heat
  flux (W/m²) and convection (h in W/(m² K), ambient in K) per boundary name, faces without data insulated, and
  returns `(solution, solver_version)`. Studio's CAD heat route meshes with `mesh3d_from_mesher` and solves every
  body of a model with this (CAD document version 6). A solve refused at the heat balance raises `ValueError` with a
  `balance_error` attribute, the normalized balance that failed ([galerkin's rule](../galerkin/thermal3d.md)).
- `simcase.solve_transient_heat3d(mesh, time, initial_temperature, prescribed_temperature, thermal_conductivity,
  volumetric_heat_capacity, heat_source_density=None, inward_heat_flux=None, convection=None,
  interval_iteration=None)` solves transient heat
  on that mesh by backward Euler on the times `time` (s), from an initial temperature per node (K; a fixed node starts
  at its fixed value, so a fixed face at another temperature than the rest is a step at the first time), with a
  conductivity (W/(m K)) and a volumetric heat capacity (J/(m³ K)) per region and the source, flux and convection of
  `solve_steady_heat3d` (the source may also be one value per tetrahedron). It checks the history as
  `thermal.transient3d` does: every temperature finite and above 0 K, and each interval's energy imbalance over the
  heat rate that raises every free node by 1 K (the interval's level error, K) at most 1e-6 of the largest absolute
  temperature. It returns `(solution, solver_version, level_error)`: galerkin's transient solution, its version and
  the level error of each interval. A failed balance raises `ValueError` with `balance_error` (the worst level error
  over the largest temperature) and `interval` (the first interval over the bound). Studio's CAD transient and Joule
  routes solve with this (CAD document version 10). With `interval_iteration` (galerkin's callback, without
  `heat_source_density`) each interval's source is chosen by the callback's attempts against the solve's own
  factorizations, one per step size, as the coupled loops use it; the checks then run once, on the accepted
  intervals.
- `simcase.element_values(mesh, by_region, temperature)` gives a property per tetrahedron from `{region name: number,
  None or TemperatureTable}`: a table evaluated at each tetrahedron's mean nodal temperature, a number as given,
  None as NaN. A tetrahedron outside its region's table raises `TableRangeError` with the region name. Studio's
  coupled CAD runs evaluate their temperature tables with it.
- `simcase.record_factorizations(on_factor=None)` is a context manager that notes every sparse direct factorization
  the solves inside it make (galerkin's [`factorizations.record_factorizations`](../galerkin/elasticity3d.md)): it
  yields the list of notes `{"rows", "nnz"}`, `nnz` SuperLU's own count of stored entries, and calls
  `on_factor(rows, nnz)` for each. Outside it nothing is noted and the solves are unchanged. Studio's CAD runs
  measure `measured.factors` with it.
- `simcase.solve_electric3d(mesh, prescribed_electric_potential, electrical_conductivity, element_conductivity=None)`
  solves steady electric
  conduction on the regions of that mesh that have an electrical conductivity (S/m, constant per region; a region
  without one is an insulator), with a fixed potential (V) per boundary name and every other face, including every
  face between a conducting and an insulating region, insulating. It solves on the sub-mesh of the conducting
  tetrahedra (galerkin's `electric3d.solve_steady_electric_3d`, which checks its residual and power balance at 1e-10)
  and returns `(solution, solver_version)`, the solution on the whole mesh: `electric_potential` (NaN off the
  conductors), `current_density` and `joule_power_density` per tetrahedron (0 in insulators), `conducting`,
  `inward_current` per name, `inward_electric_power` and `joule_power`. No conducting region, or a fixed-potential
  face off the conductors, raises `ValueError`. Studio's CAD electric and Joule routes solve with this.
  `element_conductivity` ((T,) S/m in tetrahedron order) gives each conducting tetrahedron its own conductivity, as a
  temperature table evaluated at its mean temperature does; `electrical_conductivity` then only says which regions
  conduct.
- `simcase.solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None,
  temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)` solves static small-strain
  elasticity on that mesh: prescribed displacements (m) per `(node, component)`, Young's modulus (Pa) and Poisson's
  ratio as numbers or per region, and a traction (Pa) per boundary name, constant or `field(points, normals)`. With a
  nodal temperature (K) it adds each tetrahedron's thermal strain `α (T̄_e − T_ref) I`, T̄_e the mean of its four nodal
  temperatures. Before the solve it checks that the prescribed components of every connected part of the mesh hold
  the six rigid motions, and raises `ValueError` with `bodies` (the part's region names) and `free` (the motions left
  free, translations and rotations about axes through a named point) when they do not. It solves with galerkin's
  `elasticity3d.solve_elasticity_3d` or `thermoelasticity3d.solve_thermoelasticity_3d`, then checks the force
  balance and the work, `Σ (f_applied + f_reaction) · u = Σ V_e σ_e : ε_e`, to 1e-9 of their scales: the reactions
  and loads, and the works, each with the thermal strain's own internal forces and work added (so that a free
  thermal expansion has a scale). A solution whose exact work is zero without a thermal strain, such as a body moved
  rigidly by its supports, has no scale: corrected to the exact rigid motion it passes (below), and a rigid motion the
  correction does not make exact is still refused for its rounding. A solution that fails either check is
  solved once more with galerkin's `correction=True` and checked again at the same bound, every field taken from
  the corrected one; a solution that passes is not solved again. A failure of the corrected one raises
  `ValueError` with `balance_error`. `LinearElastic3D` does the same per solve, its corrected operator built at
  the first solve that needs it. Returns `(solution, solver_version)`: galerkin's `Elasticity3DResult`. Studio's CAD structural
  routes solve with this (CAD document version 11). `preconditioner` (default `"diagonal"`) is
  [galerkin's](../galerkin/elasticity3d.md#amg-only-where-the-diagonal-does-not-converge-diagonal_then_amg).
  `simcase.one_solve_preconditioner(free)` gives the one Studio's CAD structures use for a problem solved
  once: `"diagonal_then_amg"` from `AMG_FROM_FREE` (262,116) free unknowns on where PyAMG loads, else `"diagonal"`.
- `simcase.too_stiff_bodies(mesh, stress, young, poisson, displacement, plane=None, scale=0.0)` lists the connected bodies
  of a linear mesh whose own stress says that its cells are too stiff, the stiffest first, as
  galerkin's `LinearCellStiffness`: below a ratio of 0.9, or 0.95 from Poisson's ratio 0.45 on, the limits of
  `W-P1-LOCKING`. A body whose stress is below 1e-3 of `scale` (Pa, `E α ΔT` of a heated one) expands freely and is left out.
  Studio's CAD structures record the first ([`stiff_cells`](cad_document_v16.md#20-a-first-order-structure-that-is-too-stiff)).
- `simcase.LinearElastic3D(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None)` is one
  such elastic problem solved at several temperatures: `solve(temperature, stress_free_temperature,
  linear_expansion_coefficient, thermal_strain=None)` returns what `solve_linear_elastic3d` returns for the same
  arguments, byte for byte, with the same checks. The supports are checked and galerkin's
  `ThermoelasticOperator3D` is built at the first solve and reused, so only the temperature or the thermal strain
  may change between solves. It takes `preconditioner` too, and the comparison is with the same one. Studio's coupled thermo-elastic runs use it when Young's modulus has no table.
- `simcase.factor_counts_estimate(num_nodes, tets, held_nodes)` estimates the factorization of the free elastic system
  of a four-node or ten-node mesh (`tets` (T, 4) or (T, 10), `held_nodes` the nodes held in all three components):
  `{"entries", "multiplications", "matrix_entries"}`, from the one-unknown-per-node matrix on the same pattern
  factored with galerkin's ordering. `entries` is `simcase.factor_entries_estimate_p2`'s estimate of the factor's
  entries (9 times the one-unknown factor's), `multiplications` 27 times the sum over the columns of its L of their
  entries squared, and `matrix_entries` 9 times the one-unknown matrix's entries. They estimate the elastic system's
  counts and are not its own. Studio's first-order CAD structures compare the multiplications per matrix entry with
  a bound ([CAD document version 16 section 25](cad_document_v16.md#25-a-first-order-structure-factored-where-its-iteration-stalls)).
- `simcase.interpolate_nodal3d(source, values, target, *, outside_distance_limit)`,
  `simcase.project_density3d(source, density, target, *, outside_distance_limit)` and
  `simcase.plan_transfer3d(source, target, *, outside_distance_limit, moves="both")` move a field between two meshes of the
  same bodies. They are galerkin's public field transfer ([`galerkin.coupling.transfer3d`](../galerkin/coupling.md))
  under simcase's names: `interpolate_p1` (returns `Interpolated`, a uniform field exactly), `transfer_conservative`
  (returns `Conserved`, rescaled per body) and `plan_transfer` (locates once what it moves, `moves` `"interpolate"`, `"conserve"` or `"both"`; its
  `interpolate(values)` and `conserve(density)` give the same values bit for bit, and a one-kind plan refuses
  exactly as that function would). `outside_distance_limit` is a
  number or a length per body index; a point beyond it raises galerkin's `TransferRefused`, which simcase
  exports as is. Studio's CAD runs on several meshes move every field through one plan per pair of meshes (CAD
  document version 15 section 9).
- `simcase.carry_field3d(source, values, target, *, location, unit, name=None)` hands a field of one solve to the
  next when both solve on one mesh of four-node tetrahedra: `values` at the nodes (`location` `"node"`) or one per
  tetrahedron (`"element"`) of `source`, with the SI unit string the field carries; `name` labels the values in an
  error message. It is galerkin's same-mesh transfer
  ([`galerkin.coupling.Field` and `transfer`](../galerkin/coupling.md)) under simcase's name: the values must be
  finite and of that shape, the two meshes are compared exactly (nodes, tetrahedra, regions and region names),
  and the values come back unchanged, as a read-only array. A mesh that is not of tetrahedra, values that are not
  finite or of another shape, and two meshes that differ raise `ValueError`; JAX and PyTorch values raise
  `TypeError`. Nothing is interpolated. In Studio's CAD studies, where two consecutive solves of a one-way run
  share a mesh of first-order elements, the Joule heat goes to the heat solve and the temperature to the elastic
  solve through it, as a
  [multiphysics document](multiphysics_document.md#the-same-chain-on-a-3d-component) does with a `same_mesh`
  coupling.
- `simcase.solve_thermal3d(doc, mesh, verbose=True)` solves a `thermal.steady3d` document on
  that mesh and returns the result `simcase.run` returns, bit for bit (nodes, tetrahedra,
  temperature, reaction heat rate and every summary value), with no mesh time. `run` itself
  is now the mesh step and then this same solve. A mesh of the other route is refused by name
  (`E-CONTRACT`), and on every route so is a mesh of another body than the component's ([what is compared](#what-is-compared-with-the-document)).
- `simcase.mesh3d_to_arrays(mesh, document, component=None)` and
  `simcase.mesh3d_from_arrays(arrays, document, component=None)` write a `Mesh3DResult` or a
  `galerkin.Mesh3D` as a flat `{name: ndarray}` of numeric and string arrays (format
  `openphysics-mesh3d-arrays-v1` in the `meta` array; names carry an index, never a tag), which
  `numpy.savez` writes and `numpy.load(..., allow_pickle=False)` reads, and read it back bit for
  bit. The arrays carry the SHA-256 of the document's canonical `geometry` and `mesh` blocks (the
  blocks that make the mesh: a change of physics keeps it) and the component's name;
  `mesh3d_from_arrays` refuses arrays of another format, of other geometry or mesh blocks, or of
  another component (`ValueError`). On the meshloom route the exact complex is rebuilt from the
  document's geometry; the hand-off and meshloom's raw output are not kept.

  **The arrays format is experimental and internal to Studio's process hand-off** (its mesh child
  writes it, its server reads it back). It is not a file format users save, and it may change in
  any release.

`tests/simcase/test_thermal_steady3d_on_mesh.py` checks the solve against `simcase.run` and the
array round trip, both bitwise, on all three routes, and the three refusals.

### What is compared with the document

`solve_thermal3d` and the functions of the other 3D kinds that take a mesh (their solves, checks and support
functions) compare the mesh with the document before anything is solved.
What is compared depends on the route.

On the extrude route (a component holding only one `layers` feature), where every region is a slab over the whole
`domain` rectangle, four things are compared with the component's layers:

- the box of the mesh's nodes with the component's box: the `domain` rectangle in x and y, and in z the height of
  the layers that have a material (and of the background where it fills height);
- the names of the mesh's regions: each has to be one the layers make, and each region the layers make has to
  be in the mesh. The background where it fills height is the region `background`, also where it has the
  material of the layer beside it;
- the height of each region: every tetrahedron of a region lies within one slab the layers give that region.
  Touching layers of one region are one slab, so a mesh needs no level between them;
- the volume of each region: the area of the rectangle times the thickness of its slabs.

Lengths count as equal within 1e-9 of the longest edge of the box, and volumes within 1e-9 of their own. The
lengths compared are the ones the reader keeps on its grid of 1 pm. Where it rounds a length (`W-PM-ROUNDING`), a
mesh made at the number as written is off by up to half a picometre for that length: over the length limit where
the longest edge is under about half a millimetre, and over the volume limit wherever the rounded thickness or
side is itself under about half a millimetre, in a component of any size. The document's own mesh is off by rounding alone: nothing in the box and at most 5e-15 of a volume on
the 97 meshes measured (2026-12-30), a layer of 1 nm at a height of 10 mm among them. A mesh whose coordinates
keep fewer digits than the limit, such as one written as text with six significant digits, is refused where a
level needs more.

A mesh that does not fit is refused with `E-CONTRACT` at `geometry.components.<name>`. For the box, a region's
height and a region's volume the words give the mesh's value and the component's in SI, their difference and the
limit; a region the layers do not make, and one the mesh does not have, is named. A mesh made in metres for a
document in millimetres, for example:

```text
geometry.components.c: the mesh does not fit this component: its nodes span x 0 to 10 m, y 0 to 5 m, z 0 to 20 m,
and the component's layers span x 0 to 0.01 m, y 0 to 0.005 m, z 0 to 0.02 m; they differ by up to 20 m, and the
limit is 2e-11 m. Solve on the mesh build_thermal3d_mesh makes for this document, or on another mesh of this box
and these regions.
```

A mesh without named regions, and one with a node that is not a number, are refused at the same place. So is any
mesh for a component in which nothing fills height (no layer has a material, and the background is void or has
no height left): it has no body.

This is not a test that the mesh is the one `build_thermal3d_mesh` makes for the document. Not compared, and so
not caught:

- the element size and the nodes inside the box. A mesh of the same box and slabs is taken whether it was made
  at another `element_size` or by hand, so one document can be solved on several meshes (a convergence study);
  nodes moved inside a slab are not noticed.
- tetrahedra that overlap or are listed twice. A region's volume is the sum of its tetrahedra's, so a gap made up
  by repeated tetrahedra is not noticed.
- the names of the faces. What a kind does when a face it needs has no name is that kind's.
- a node level at the ends of one layer among touching layers of a region. `thermal.conjugate3d` lets a boundary
  name the side of one layer and finds its faces by that layer's heights: a mesh whose faces cross one of those
  heights is refused there (`E-CONTRACT`).

On the other routes the body is compared as follows. The refusal is `E-CONTRACT` at the same place, and the
element size and the nodes inside a region are not compared there either.

- **The meshloom routes** (general curved shapes among them). A `Mesh3DResult` keeps the exact geometry it was made
  from, and that is compared with the exact geometry of the document's component: the region names, each region's
  volume, where the faces between the regions and on the border lie, and what each name that both have (a tag, a
  provenance name, a selection) covers. There is no tolerance. The same body written differently passes: features in
  another order, or one box written as two of the same region. The mesh inside the `Mesh3DResult` is taken to be the mesh of
  that geometry: a node moved by hand is not noticed.
- **The builder route** (one cylinder through a slab, one sphere, nested spheres) keeps no exact geometry. The box
  of the nodes and the region names are compared, the nodes of each curved face have to lie on the document's
  cylinder or sphere, and the region inside it has to lie within it. Lengths count as equal within 1e-9 of the longest
  edge of the box, or of the largest diameter where there is no box.
- **A sector of a wheel** (`solve_cyclic_modes3d`, `solve_cyclic_elasticity3d`). The region names and the layers'
  heights are compared, the two cut faces have to lie on the cut planes, the nodes of the sides on the footprint's
  curves, every corner of the footprint has to be a node, and each region has its area in each layer. Lengths count as equal within
  2e-6 of the outer radius, as the cut planes themselves may be off by 1e-6.
- **A mesh file.** The document takes only that file's mesh.

`tests/simcase/test_mesh_fits_document3d_routes.py` checks these routes, and
`tests/simcase/test_mesh_fits_document3d.py` checks the comparison: the document's own mesh in every shape of
the extrude route (at two element sizes and read back from arrays), the own mesh of every shipped example on it
through every public function of the example's type that takes a mesh, the meshes refused (twice as long, twice as
wide, another length unit, another layer thickness, layers the other way round, other region names, another
body's box with the right names, a part of the box) and the ones taken.

## Keys

| Key | Meaning |
|---|---|
| `physics.<name>.prescribed_temperature` | `{boundary name: temperature}`. On the meshloom route a name is resolved by the [selector rules](geometry_document.md#selector-rules-frozen): a tag, a named boundary selection, a provenance name (`domain.z0`, `via.x1`, `stack.c.top`) or a feature id. On the extrude route it is one of the tags above. On the builder route it is a tag, an exterior part (`via.bottom`, `sa.surface`, `domain.z0`) or a feature id (all its parts). Required: at least one, unless a `convection` or `natural_convection` has a positive `heat_transfer_coefficient` or a `radiation` has a positive `emissivity`. |
| `physics.<name>.convection` | `{boundary name: {"heat_transfer_coefficient": "<W/(m² K)>", "ambient_temperature": "<K>"}}`, the names as for `prescribed_temperature` (as `joule.steady3d` and `mechanics.thermoelastic3d` take it): heat leaves at h (T − T∞) per area. Absent: no convection |
| `physics.<name>.radiation` | `{boundary name: {"emissivity": <number in [0, 1]>, "ambient_temperature": "<K>"}}`, the names as for `convection`: heat leaves at ε σ (T⁴ − T∞⁴) per area (gray surface to large surroundings at T∞). The emissivity is a bare JSON number. Absent or `{}`: no radiation |
| `physics.<name>.natural_convection` | `{boundary name: {"heat_transfer_coefficient": "<W/(m² K)>", "ambient_temperature": "<K>", "reference_temperature_difference": "<K>", "exponent": <number in [0, 1]>}}`, the names as for `convection`: heat leaves at h (T − T∞) per area with h = h_ref (\|T − T∞\| / ΔT_ref)^n. `reference_temperature_difference` (ΔT_ref) defaults to `"1 K"`, `exponent` (n) to 0.25 (laminar). Absent or `{}`: no natural convection. [Details](thermal_steady_boundary2d.md#radiation-and-natural-convection) |
| `physics.<name>.heat_source_density` | one value, or `{key: value}`. A key is a region string of the [selector rules](geometry_document.md#selector-rules-frozen): a named region selection (meshloom route), a region name, or a feature id (the regions it owns; a `layers` id: all its layers). Every key names whole regions. To heat one layer, give it a `region` (`{"name": "top", "material": "Si", "region": "Si_top"}`). Absent: no source |
| `physics.<name>.enclosure_radiation` | `{boundary name: {"emissivity": <number in [0, 1]>, "ambient_temperature": "<K>"}}`, the names as for `radiation`: the listed faces exchange radiation with each other and the surroundings ([radiation exchange between surfaces](thermal_enclosure_radiation.md)); at most 3000 listed faces. Absent or `{}`: none |
| `physics.<name>.accept` | `{code: reason}`: acknowledges the `W-SOURCE-RESOLUTION`, `W-CONDUCTIVITY-RESOLUTION` and [`W-CONTACT-WITHOUT-AREA`](#bodies-that-meet-along-an-edge-or-at-a-point) warnings of the run, so that `run --strict` passes them |
| `physics.<name>.preconditioner` | `"diagonal"` (default) or `"amg"`: what preconditions the iteration of a large model. [Below](#large-models-and-the-amg-preconditioner) |
| `physics.<name>.check_resolution` | `true` (default) or `false`: whether the [mesh check](#mesh-check) is made; `false` leaves one `I-HEAT-RESOLUTION-SKIPPED` line |
| `materials.<m>.thermal_conductivity` | the conductivity of every region whose material is `m`: one value, three [along the material axes](#conductivity-along-the-material-axes), or a [temperature table](thermal_conductivity_table.md) (k(T), solved by Newton) |
| `physics.<name>.material_axes` | `{region: {"axis_1": [x, y, z], "axis_2": [x, y, z]}}` of regions with three conductivities; absent: the global axes |
| `mesh.element_size` | required; `mesh.element_count_limit` on every route (default 600,000 tetrahedra; on the extrude route checked against the exact count after the footprint mesh and before extruding); on the meshloom route also `mesh.controls`, as [build_mesh3d](geometry_engine3d.md#use) takes them. A component that holds only a `layers` feature (the extrude route) takes no `mesh.controls` entry: each is refused by name (`E-CONTRACT` at `mesh.controls[i]`: "a 3d component that holds only a layers feature takes no mesh.controls entry; set mesh.element_size or the layers feature's element_size, or add a feature"; a distance grading in its own words with the same remedy) by `estimate_mesh3d`, `build_thermal3d_mesh` and the run |

Every exterior face that neither `prescribed_temperature`, `convection`, `radiation` nor `natural_convection` names is insulated; each default tag
left unnamed is reported once as `I-DEFAULT-BOUNDARY`. A node fixed by two names must get one
temperature.

Refused by name:
- a fixed temperature on an interior face (`E-CONTRACT`): `Fixed temperature needs an outer
  face; <name> is inside.` — galerkin fixes exterior nodes only;
- a name that selects no face (`E-SELECTION-UNKNOWN`);
- a separate body with no fixed temperature, checked on the mesh before any solve (`E-CONTRACT` at
  `physics.<n>.prescribed_temperature`, the words of
  [the thermal-stress kind](mechanics_thermoelastic3d.md), naming the body by its regions):
  `physics.<n>.prescribed_temperature: b is a separate body with no fixed temperature and no convection, so
  its temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it by a
  face to a body that has one.` Before 2026-12-07 the solve refused it with galerkin's sentence, which named
  the body by a component number (`components [1] have neither`);
- a source key that is unknown, that is both a region and a different feature's id, that selects only part of a region (`'<key>' selects part of region '<r>' (feature '<key>' shares it with '<other>'); a heat source key names whole regions`), that selects no meshed cell, or that selects a region another key already selects (`E-SELECTION-UNKNOWN`, at the key). Region keys and boundary keys are reported the same way: an engine refusal of the name keeps its words, with `E-SELECTION-UNKNOWN` at the key. Off the meshloom route a named selection as a key is refused naming the route;
- no `prescribed_temperature` and no `convection` with a positive coefficient (`E-KEY-MISSING` at
  `physics.<n>.prescribed_temperature`);
- a `convection` name that is also a `prescribed_temperature` name (`E-CONTRACT`: `<name> has a fixed
  temperature; a convection cannot act on a fully prescribed-temperature face`), or that names faces a
  fixed name holds, checked on the mesh (`E-CONTRACT`: `<name> names faces that <fixed> holds at a fixed
  temperature; …`);
- with `radiation` or `natural_convection` given: no `prescribed_temperature` and no face key that holds
  the temperature (`E-KEY-MISSING` at `physics.<n>.prescribed_temperature`: `a steady heat document needs a
  prescribed temperature on at least one outer face, a convection or natural_convection with a positive
  heat_transfer_coefficient or a radiation with a positive emissivity; pure Neumann is unsupported`); a
  `radiation` or `natural_convection` name that is also a `prescribed_temperature` name (`E-CONTRACT`, the
  convection sentence with `radiation` or `natural convection`); an unknown name, as for `convection`; the
  value refusals of the [2D page](thermal_steady_boundary2d.md#radiation-and-natural-convection); and a
  Newton solve that does not converge (`E-DOMAIN` at `physics.<n>`: `the thermal.steady3d solve does not
  converge with these values (<galerkin's sentence>; <k> Newton iterations); check the radiation and natural
  convection values and the temperatures.`);
- `inward_heat_flux` and the other keys of the 2D kind (`E-KEY-UNKNOWN`), and
  `thermal_conductivity` on the physics entry (it comes from `materials`);
- a material without `thermal_conductivity` (`E-PROPERTY-MISSING`);
- a `2d` or axisymmetric component, or more than one component;
- `mesh.subdivision_count`, `minimum_angle` and `grading`;
- any study other than `{"type": "single"}`, and `results.plots`;
- a solve that cannot use the document's values, at `physics.<n>`: `E-DOMAIN` when galerkin's
  sentence says the heat balance was not met (`the thermal.steady3d solve does not balance within its
  tolerance with these values (heat solve failed the normalized heat balance tolerance); check the
  material and boundary values for numbers far apart in size.`), and `E-CONTRACT` for any other refusal of the solve (`physics.<n>: the thermal.steady3d solve cannot use these
  inputs (<galerkin's sentence>).`).

`"results": {"mesh_check": true}` solves the document again with every tetrahedron split in eight and says how much the temperature changed,
and whether a finer mesh would settle the largest heat flux ([3D documents](mesh_check.md#3d-documents)).

### Large models and the AMG preconditioner

Above 10,000 free temperatures the heat system is solved by iteration. `"preconditioner": "amg"` preconditions it with galerkin's
[algebraic multigrid](../galerkin/thermal3d.md#optional-amg-preconditioner). It needs the optional PyAMG (`galerkin[amg]`); without it
the document is refused before meshing. What is accepted, and the factorization that follows an iteration that is not, stay as
they are, and a document without the key gives the same bits.

A 10 mm cube between two temperatures, the whole run with its files, one thread of a 4-core Linux x86-64 machine:

| Nodes | Iterations, `"diagonal"` / `"amg"` | Time | Peak memory |
|---|---|---|---|
| 73,955 | 743 / 51 | 4.0 to 5.0 s / 3.8 to 5.7 s (nine runs each) | 0.27 / 0.32 GiB |
| 1,297,998 | 1,985 / 79 | 178 and 180 s / 123 s twice | 2.7 / 3.3 GiB |

So it makes no difference at 70,000 nodes. A chip stack of 565,794 nodes with thin layers was solved in 71 s instead of 110 (one run each).

The summary of a document that gives the key says in `solver` what the solve did: `requested`, the `preconditioner` its iteration used
(null when it was factorized without one), `iterations` and `factorized`. A line is printed too.

A document with `radiation`, `natural_convection`, `enclosure_radiation` or a conductivity table is solved by Newton steps that are
factorized, and does not take the key. Neither does `thermal.transient3d`. [`joule.steady3d`](joule_steady3d.md#large-models-by-iteration) takes it for both of its solves.

### Conductivity along the material axes

A laminate, a winding or a fibre composite conducts differently along its three perpendicular axes 1, 2, 3. `thermal.steady3d`,
[`thermal.transient3d`](thermal_transient3d.md) and [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md) take three
values:

```json
"materials": {"laminate": {"thermal_conductivity": ["18 W/(m K)", "18 W/(m K)", "0.35 W/(m K)"]}},
"physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
  "material_axes": {"rib": {"axis_1": [0, 1, 0], "axis_2": [0, 0, 1]}}}}
```

- `material_axes` turns the values per region, by the [rules of orthotropic materials](mechanics_thermoelastic3d.md#orthotropic-materials):
  two perpendicular global directions of any length, and axis 3 their cross product. A region without an entry has its axes
  along x, y, z, noted once as `I-DEFAULT-AXES`. In `mechanics.thermoelastic3d` one entry turns the stiffness, the expansion
  and the conductivity of its region together.
- The heat flux is −K ∇T with the turned tensor K, so it is not along the temperature gradient in general.
  An insulated face is therefore a plane of symmetry only where one axis is normal to it: with tilted axes, model the whole
  body, not a half or a quarter. The summary lists
  the axes used (`material_axes`), and its smallest and largest conductivity are principal values.
- Regions with one value may stand beside them. Refused by name with three values: a temperature table in any region,
  `radiation`, `natural_convection` and `enclosure_radiation`. Two values, axes for a region with one value and, at
  `materials.<m>.thermal_conductivity` with `E-VALUE-FORM`, every other kind of physics are refused too.

## Results

`summary.json` has `result_format` `thermal.steady3d-result-v2` and `field_layout`
`thermal3d-p1-node-tet-regions-v1`, with the shared envelope of format 0.3 results
(diagnostics, defaults, resolved inputs, extent, timing), `mesh_route`, the regions (material,
tetrahedra, volume), the materials, the prescribed temperatures, `reaction_heat_rate_by_boundary`
(W per `prescribed_temperature` name; names that share an edge split it:
[how](#heat-rate-per-fixed-temperature-name); v1 counted it under the first name),
`generated_heat_rate`, `outward_reaction_heat_rate`, `heat_rate_imbalance`,
`relative_conservation_residual`, the temperature and conductivity extremes, and the mesh
counts and tags. Rates are totals in W, under the plain names (there is no depth).
An accepted run's `relative_conservation_residual` can exceed 1e-10 on a large mesh: the heat balance also allows the rounding floor of its own sum ([steady 3D heat](../galerkin/thermal3d.md)); the exact solution of a 3D rod of 8000 cells has 7.18e-10 and would be accepted up to 2.85e-8.

`fields.npz` holds:

| Array | Shape | Unit | Location |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | nodes |
| `tetrahedra` | (T, 4) | — | tetrahedron connectivity |
| `tetrahedron_regions` | (T,) | — | index into `region_names` |
| `temperature` | (N,) | K | nodes |
| `heat_flux` | (T, 3) | W/m² | tetrahedron centroids |
| `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate` | (N,) | W | nodes |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | prescribed nodes |

A document with `convection` writes `thermal.steady3d-result-v3`: v2 plus `convection` (the inputs),
`outward_convective_heat_rate` (W, out of the body) in `summary.json` and the (N,) array of the same
name in `fields.npz`; its `heat_rate_imbalance` and `relative_conservation_residual` count the
convective rate. A document without `convection` writes v2, byte for byte as before.

A document with a nonempty `radiation` or `natural_convection` writes `thermal.steady3d-result-v4`: v3's keys
(`convection` and `outward_convective_heat_rate` when `convection` is given), plus the inputs of the new keys
(`radiation`, `natural_convection`, with the defaults filled in) and `outward_radiative_heat_rate` and
`outward_natural_convective_heat_rate` (W, out of the body) in `summary.json` and as (N,) arrays in
`fields.npz`; the balance counts them. The temperature and rates are galerkin's
`solve_steady_heat_3d(radiation=..., natural_convection=...)`, one Newton solve for both terms; simcase hands
it h0 = h_ref / ΔT_ref^n. An empty object is the same as an absent key.

`simcase export` does not take this layout yet; read `fields.npz`.

## Heat rate per fixed-temperature name

`reaction_heat_rate_by_boundary` in `summary.json`, `result.heat_rates_by_boundary()` and Studio's
*Heat rate through* rows are the same numbers, one per `prescribed_temperature` name, in the
document's key order (the order of the JSON object as written; Studio writes a fixed temperature's
key when it is added). A negative value is heat leaving the body. The values do not depend on that
order.

- **A name that shares no node with another name** gets the sum of the nodal `reaction_heat_rate`
  over the nodes it fixes: the heat through its own faces as the discrete solution carries it. For a
  linear temperature that is exact: a slab with k A ΔT / L = 180 W reads 180 W to 5e-16 (C1 below).
- **Names that share an edge or a corner** (they can only share nodes at one temperature; the run
  refuses two temperatures on one node) are read through the consistent boundary heat flux: the field
  q, linear on each boundary triangle of those names, whose boundary mass matrix gives the nodal
  reaction (M q = r on their faces together). Each name gets q integrated over its own faces. The
  nodal reactions alone do not say how the heat of the shared nodes divides between the two faces;
  q divides it by where on the faces the heat crosses.
- **The total is exact.** The sum over the names is the outward heat rate,
  `outward_reaction_heat_rate`, which balances the heat source to rounding. A face that two names
  both select counts under each.

### Before result format v2

Results before v2 (`thermal.steady3d-result-v1`, `joule.steady3d-result-v1`,
`mechanics.thermoelastic3d-result-v1`, and `thermal.transient3d-result-v1` for its
`outward_heat_rate_by_boundary`, of the other sign) and Studio runs saved before counted a node that two names fix
once, under the name read first: that name took all of the shared edge's heat and the other none,
and swapping the keys moved exactly that amount (S at n = 4 read 0.51042 and 0.48958 W). The total
over the names was the same as now. A v1 summary keeps those values; run the document again for the
current ones. Studio's run values name the rule (`heat_rate_rule`: `boundary-flux`); a run saved
before has none and shows *Heat rates: saved before heat rates split shared edges…* under its rows,
and Compare notes each heat-rate row of such a run against a newer one.

### How large

`studies/thermal3d_shared_edge_heat_rates.py` reruns every case (Linux, one core, 2026-12-03; about
a minute). The errors are relative to the reference of each name. "Total" is the sum over the names
against the heat source (or, for C1, against 180 W). "Now" is the value the run reports, the same in
either key order (both orders were run; equal to the last bit). "First name: read first / read
second" is the rule before v2 with the name's key first or second.

| Case | Mesh | Total | Now | First name: read first | Read second |
|---|---|---|---|---|---|
| S: unit cube, k = 1 W/(m K), Q = 1 W/m³, `x0` and `z0` at 300 K, the rest insulated; each face −0.5 W by symmetry | `galerkin.box_mesh` n = 4 | 4.0e-15 | 1.2e-14 | 2.1e-2 (0.51042 W) | 2.1e-2 (0.48958 W) |
| | n = 8 | 1.2e-14 | 4.2e-15 | 5.2e-3 | 5.2e-3 |
| | n = 16 | 6.8e-14 | 5.3e-14 | 1.3e-3 | 1.3e-3 |
| A: S on a 1 × 1 × 0.5 m box (thin in z); not symmetric: `x0` −0.1352077035 W, `z0` −0.3647922965 W (sine series, inner sum in closed form) | n = 4 (`x0`; `z0`) | 6.7e-16 | 4.9e-4; 1.8e-4 | 7.3e-2; 3.0e-2 | 8.1e-2; 2.7e-2 |
| | n = 8 | 2.9e-15 | 8.8e-4; 3.3e-4 | 1.8e-2; 7.5e-3 | 2.0e-2; 6.8e-3 |
| | n = 16 | 2.7e-14 | 2.4e-4; 8.9e-5 | 4.6e-3; 1.9e-3 | 5.1e-3; 1.7e-3 |
| | n = 32 | 1.9e-13 | 6.1e-5; 2.3e-5 | 1.1e-3; 4.7e-4 | 1.3e-3; 4.2e-4 |
| K: S as a `thermal.steady3d` document (meshloom route; the meshes are not symmetric) | h = 0.25 m, 506 tetrahedra (`x0`; `z0`) | 3.3e-16 | 3.2e-3; 3.2e-3 | 1.0e-2; 1.3e-2 | 1.3e-2; 1.0e-2 |
| | h = 0.125 m, 3,349 | 0 | 5.0e-4; 5.0e-4 | 4.4e-4; 5.2e-4 | 5.2e-4; 4.4e-4 |
| | h = 0.0625 m, 22,642 | 4.4e-16 | 3.0e-4; 3.0e-4 | 3.8e-4; 1.0e-4 | 1.0e-4; 3.8e-4 |
| KA: A as a document | h = 0.25 m, 279 (`x0`; `z0`) | 2.2e-16 | 4.6e-4; 1.7e-4 | 1.4e-2; 1.3e-2 | 3.4e-2; 5.3e-3 |
| | h = 0.125 m, 1,827 | 2.2e-16 | 2.7e-3; 1.0e-3 | 3.1e-3; 2.4e-3 | 6.3e-3; 1.1e-3 |
| | h = 0.0625 m, 12,088 | 2.2e-16 | 9.5e-4; 3.5e-4 | 1.9e-3; 2.2e-4 | 5.9e-4; 7.2e-4 |
| L: a re-entrant edge (the body's angle 270°): [0, 2]³ m less the void box [1, 2] × [0, 2] × [1, 2], `cut.x0` and `cut.z0` at 300 K, Q = 1 W/m³ (6 W); each face −3 W by symmetry | h = 0.5 m, 411 | 4.4e-16 | 4.8e-4 | 4.0e-1 | 4.0e-1 |
| | h = 0.25 m, 2,710 | 5.9e-16 | 4.1e-3 | 2.3e-1 to 2.5e-1 | 2.3e-1 to 2.5e-1 |
| | h = 0.125 m, 17,974 | 1.2e-15 | 1.6e-3 | 1.5e-1 | 1.5e-1 |
| | h = 0.0625 m, 126,313 | 3.0e-16 | 9.0e-4 | 9.7e-2 to 9.8e-2 | 9.7e-2 to 9.8e-2 |
| C1: no shared node: a slab 0.5 m thick, 2 m × 1.5 m, k = 3 W/(m K), 310 K on `x0`, 300 K on `x1`: k A ΔT / L = 180 W | h = 0.25 and 0.125 m, both orders | 4.7e-16 | ≤ 4.7e-16 (the nodal sum, unchanged) | the same | the same |
| C2: no source, `x0` and `z0` at 300 K: no heat | h = 0.25 m, both orders | 0 W | 0 W | 0 W | 0 W |
| C3: Q = 1 W/m³, `z0` alone: −1 W | h = 0.25 and 0.125 m | ≤ 2.2e-16 | ≤ 2.2e-16 | the same | — |

- The values no longer depend on the order, and the total is exact in every case.
- On the structured `box_mesh` cases the current value is exact where symmetry fixes it (S), and in
  A it is about 1/20 of the first-name error and falls as h² (observed order 1.88 and 1.98 from n = 8
  to 32).
- At the re-entrant edge of L, where the first-name error fell only as about h^0.65 and each face
  was still 9.7 % off at h = 0.0625 m, the current value is within 0.41 % at every size measured and
  0.09 % at h = 0.0625 m.
- On the unstructured meshloom meshes of K and KA the current error (2e-4 to 3e-3) is of the
  size of the discretization error, not smaller than the better of the two first-name values in
  every case, and not monotone in h at these sizes. What is left there is the error of the
  solution itself, not of the post-processing order.
- A different rule gives a different error. `tests/galerkin/test_thermal3d_p2_order.py` sums the
  reaction over *every* node of `z1`, its rim included, with all six faces prescribed to a harmonic
  field node by node (a field the kind cannot state: its faces' temperatures vary): at n = 16 that
  sum is 13.6 % off with P1 and 4.65 % with P2. It is not the rule of this kind.

These are the measured cases; the error at other edges, materials and meshes is not known from them.

### Reading one name's value

- The total is exact; one name's value is the discrete solution's heat through its faces, with that
  solution's error. Refining the mesh near the faces reduces it.
- The key order does not matter. To check a value, run the document again on a finer mesh.
- A value from a v1 summary, or a Studio run with the note above, may carry a shared edge's heat
  under one name; compare it with a current run, not with a v1 value of another order.

`tests/simcase/test_thermal3d_shared_edge_heat_rates.py` holds the rule: the sum is the outward
heat rate, the values equal in both orders, a name with no shared node equal to its nodal sum, S to
1e-12, A against the series at n = 8, 16 and 32 (at most 0.2 of the first-name error and order at
least 1.8), L within 1 % at h = 0.125 m, C1–C3, the order from the JSON to the saved v2 summary
and Studio's values, the extrude route, and `thermal.transient3d` (both orders equal, the sum
at every time, and the steady values at 20 s). `tests/simcase/studio_model3d_heat_rate_order.cjs`
holds Studio's rows and notes. The study also reports the shared reaction halved between the two
names, an order-free comparison that is not what the run reports.

## Validation

Measured on Linux (2026-11-27), `tests/simcase/test_thermal_steady3d.py`:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| P1 through the kind | the document above (E1) at h = 0.8 and 0.4 mm, against `refsol.thermal3d.layered_slab` | max nodal \|T_h − T\| ≤ 1e-10; top heat rate (reaction on `z1`) relative error ≤ 1e-9 | 1.4e-12 and 3.4e-12; 2.5e-11 and 4.8e-12 (7,680 and 49,152 tetrahedra; T is near 300 K) |
| Bit identity, extrude route | E1 against `meshine.extrude` + `solve_steady_heat_3d` called directly | the same SHA-256 of nodes, tetrahedra, temperature and reaction heat rate | the same |
| Bit identity, meshloom route | E1 with a copper box in the core layer against `build_mesh3d` + `solve_steady_heat_3d` | the same SHA-256 | the same |

Builder route (stage 5, slice 4b; `tests/simcase/test_thermal_steady3d_builders.py`). The physics is
gated on `build_mesh3d` + `solve_steady_heat_3d` called directly, and the kind must equal it:

| Check | Case | Threshold | Measured (Linux, 2026-11-27) |
|---|---|---|---|
| P2 (main) | E2: C4 in m, slab [−1,1]² × [0,1] with k = 1 W/(m K), via r = 0.3 with k = 100 W/(m K), T = 300 K on `z0` and 301 K on `z1`; Q = ΔT/L (k_v πr² + k_s(A − πr²)) = 31.99 W; h 0.2, 0.1, 0.05 | e_Q(0.05) ≤ 1e-2; slope against the ring chord s = 2πr/m (m from `I-SURFACE-SAMPLED`) ≥ 1.5 | e_Q 1.68e-2, 7.51e-3, 2.71e-3 (m = 16, 24, 40); slope 1.99 |
| P3 (main) | E3: C11 with a hole r = 0.5, k = 1 on (0.5, 0.75), k = 4 on (0.75, 1), T = 301 K inside and 300 K outside; Q = 16π/3 W; h 0.2, 0.1, 0.05 | e_Q(0.05) ≤ 5e-3; slope against h ≥ 1.6 | e_Q 3.25e-2, 1.05e-2, 2.07e-3; slope 1.99 |
| P3(a) | E3: Q_h against V24's C_h = uᵀKu on the same mesh (Σ k_T \|∇u_T\|² V_T, u = T − 300 K) | ≤ 1e-9 relative (PR at 0.2, 0.1; main at all three) | 3.8e-14, 5.0e-15 |
| The kind | E2 and E3 through `thermal.steady3d` against the direct path | Q_h and nodal T within 1e-12 relative | identical (0) |
| Refusal | a fixed temperature on `via.side` (E2) or `sb.surface` (E3) | `Fixed temperature needs an outer face; <name> is inside.` (`E-CONTRACT`) | as stated |

General cylinders and spheres (stage 5, slice 5; `tests/simcase/test_geometry_curved3d.py`) take the
meshloom route through `simcase.geometry_curved3d`
([general cylinders and spheres](geometry_engine3d.md#general-cylinders-and-spheres-slice-5)). The
result's `mesh_route` is `"meshloom"`, and boundaries are named by tag, part or feature id, as on the
builder route:

| Check | Case | Threshold | Measured (Linux, 2026-11-29) |
|---|---|---|---|
| P6 (main) | coax E6: cylinders a = 0.5 (void), b = 0.75, c = 1 over z ∈ [0, 1] m, k = 1 on (a, b) and 4 on (b, c), T = 301 K on `ca.side` and 300 K on `cc.side`, caps insulated; Q = 2πLΔT / (ln(b/a)/k1 + ln(c/b)/k2) = 13.1617 W; h 0.2, 0.1, 0.05 | e_Q(0.05) ≤ 1e-2; slope against the inner ring chord s = 2πa/m ≥ 1.5 | e_Q 6.55e-3, 2.80e-3, 8.12e-4 (m = 16, 32, 64); slope 1.51 |
| The kind | E6 at h 0.2 through `thermal.steady3d` against the direct path | the same nodes; nodal T within 1e-12 relative | identical |

### Independent reference: scikit-fem on the Studio 3D cards

`tests/simcase/test_crosscheck_skfem_thermal_steady3d.py` compares the two Studio 3D heat cards
with scikit-fem 12.0.2 (BSD-3-Clause, the live test-only tool of the
[reference comparisons](../../reference-comparisons.md)). The checks and thresholds were fixed
before measuring, on 2026-11-29.

Card 1 ("Via in a layer stack") is used in its default state: 300 K on `z0` only, 1e12 W/m³ in
`Si (top)`, every other face insulated. It has no analytical solution. The reference is
scikit-fem P2 on its own conforming tensor-product mesh of the symmetric quarter, at two nested
levels (L1 and L2). The quantities are rises above 300 K:

- q1: Tmax.
- q2: the mean over the top Si layer, which is the thermal compliance divided by the source.
- q3: the via top centre, (100, 100, 510) µm.
- q4: the oxide/top corner, (0, 0, 510) µm.

The relative gap of our solve to L2 is e(h). Card 2 ("Copper via through a slab") has an exact
solution, already gated in P2 and W18 above; here it gets X1 only.

| Check | Case | Threshold | Measured (Linux, 2026-11-29) |
|---|---|---|---|
| X1 | scikit-fem P1 on our own mesh, with k, Q and fixed nodes classified independently: card 1 at 40 µm, card 2 at 0.1 m | nodal T and each fixed-temperature heat rate ≤ 1e-9 relative | card 1: 1.5e-14, 0; card 2: 4.0e-15, 1.6e-12 (`z0`), 2.4e-12 (`z1`) |
| G0 | the reference's own convergence: L1 (18,515 P2 dofs) to L2 (139,725) | ≤ 2e-3 for q1–q4 | 1.8e-3, 1.9e-3, 1.5e-3, 1.8e-3 (L2: 896.68, 881.74, 651.03, 868.43 K) |
| G3 | card 1 outward heat rate through `z0` against the 4 W source, at 40, 20, 10 µm | ≤ 1e-9 relative | 3.4e-14, 2.0e-14, 1.5e-13 |
| G4 | card 1 q2 between the 1D Voigt (area-mean oxide k) and Reuss (harmonic-mean) bounds, ours at all three sizes and L2 | 595.92 K ≤ q2 ≤ 1117.42 K | holds |
| G1 | card 1 e(10 µm) | ≤ 1e-2 for q1–q4 | **not met**: 3.9e-2, 4.0e-2, 1.7e-2, 3.9e-2 |
| G2 | card 1 e(10 µm) / e(40 µm) | ≤ 0.5 for q1–q4 | **not met for q3**: 0.51, 0.50, 0.73, 0.50 |

G1 and G2 stay failed as registered, and the test now reports them without a threshold. The
gaps for q1, q2, q3 and q4 at each size are:

| h | Tetrahedra | e(q1) | e(q2) | e(q3) | e(q4) |
|---|---|---|---|---|---|
| 40 µm (the card's default before its via mesh control) | 6,774 | 7.7e-2 | 8.0e-2 | 2.4e-2 | 7.7e-2 |
| 20 µm | 18,927 | 8.8e-2 | 9.0e-2 | 5.5e-2 | 8.7e-2 |
| 10 µm | 129,462 | 3.9e-2 | 4.0e-2 | 1.7e-2 | 3.9e-2 |

The cause is the P1 resolution of the 10 µm oxide, which carries about 470 K of the rise. Our
meshes put about one tetrahedron layer through it at 40, 20 and 10 µm (`I-THIN-LAYER` names the
oxide and the via at all three). X1 rules out the
solver. Our Tmax rise approaches the reference from below as the mesh is refined: 827, 818, 862,
then 874 K at 7 µm, against 897 K. A P1 solve on scikit-fem's own grid does the same, 879 and
891 K. This was a diagnosis run, not a gated check.

**X2′, the oxide refined (not met).** X2′ was registered after that result and before measuring.
It runs the card with `mesh.controls` `element_size` h_ox on the region `SiO2` and the feature
`via`, background 40 µm, at three sizes (1.25 µm is over the estimate limit), against the same L2
reference. The gates were e(1.7 µm) ≤ 1e-2 and e(1.7 µm) ≤ 0.5 e(3.4 µm). Both failed for q1,
q2 and q4; q3 passed both. X1, G3 and G4 held on all three meshes. The test was removed afterwards
(2026-11-29). Measured on Linux, one core. The estimate column gives the
estimate when the meshes were built and the estimate of the current estimator, which counts the
graded layer beside the refined oxide (the 3.4 µm document's 134,278 below):

| h_ox | Tetrahedra (estimate then; now) | Run | e(q1) | e(q2) | e(q3) | e(q4) |
|---|---|---|---|---|---|---|
| 3.4 µm | 142,246 (67,621; 134,278) | 27 s | 1.9e-2 | 2.0e-2 | 1.3e-2 | 1.9e-2 |
| 2.4 µm | 312,493 (185,797; 320,062) | 70 s | 1.4e-2 | 1.5e-2 | 8.3e-3 | 1.4e-2 |
| 1.7 µm | 734,088 (516,431; 784,513, refused before meshing) | 223 s | 1.2e-2 | 1.3e-2 | 6.1e-3 | 1.2e-2 |

The oxide error is largely gone: the Tmax gains shrink from +4.9 K to +1.6 K and level off near
887–888 K, about 1 % below the reference. The rest is in the Si next to the via, which the
controls leave at 40 µm and where heat converges into the via and spreads out of it. The 1.7 µm
mesh has more tetrahedra than the estimate and than the 600,000 `element_count_limit`. It was
built when that limit was checked against the estimate only, and the estimate was then 516,431.
The built mesh is now checked too (`E-MESH-COUNT`), and the estimate counts the graded layer beside
the refined oxide, so at the default limit this document is now refused before meshing with
`E-MESH-ESTIMATE` (about 784,513; [3D boxes and slab layers](geometry_engine3d.md#use)). The
after-meshing refusal is shown by the 3.4 µm document at a limit of 138,000 (A1′ in
`tests/simcase/test_mesh3d_count_limit.py`: estimate 134,278, built 142,246).

### Source keys by region string

`tests/simcase/test_thermal3d_region_keys.py` checks the `heat_source_density` keys of this kind and
of [thermal.transient3d](thermal_transient3d.md). The checks were fixed before measuring
(2026-11-29); a key that names whole regions reaches galerkin as the same
`{region: Q}` dict as before, so documents keyed by region name are unchanged.

| Check | Case | Threshold | Measured (Linux, 2026-11-29) |
|---|---|---|---|
| R1 | card 1 with its top layer given `region` `Si_top` (material Si), keyed `Si_top`, against the shipped card (material `Si (top)`), 40 µm | the same nodes; nodal T within 1e-12 relative | holds |
| R2 | a box keyed by its feature id against the same box keyed by its region name | identical T | identical |
| R3 | a named selection `{"region": {"any": [...]}}` and the `layers` id against the region names they cover | identical T | identical |
| R4 (first registration) | a box merged into a layer's region, keyed by its feature id: the source on exactly the box | source total within 1e-12 of Q × V | **failed**: 5.03e-2; the mesh does not conform to a feature inside a merged region ([geometry limits](geometry_engine3d.md#limits)) |
| R4′ (after-result) | (1) that key is refused before any solve, on steady and transient; (2) the accepted keys of R1–R3, card 1's `layers` id and a selection `{"material": "Cu"}` heat exactly whole mesh regions | (1) code, path and words; (2) set equality; source total within 1e-12 of Q × the mesh volume and of Q × the exact volume | (1) as stated; (2) holds, at most 2.2e-16 and 2.8e-15 |
| R5 | an unknown key, an ambiguous key, two keys on one region, a fully covered feature, on steady and transient | code, path and exact words | as stated |
| R6 | R1's document through thermal.transient3d to 10 s against this kind | TH4's max \|T(10 s) − T_steady\| ≤ 1e-6 K | 3.3e-12 K |

**X3, a distance grading from the via (met).** The card with one control added in the test (the
shipped card is not changed), `{"select": {"feature": "via"}, "near": n, "far": "40 um",
"refinement_distance": "200 um"}` ([distance grading](geometry_engine3d.md#distance-grading)),
against the same L2 reference. The gates: D1, e(1.5 µm) ≤ 1e-2; D2, e strictly decreasing over
n = 2, 1.5, 1 µm for each of q1–q4, and e(1 µm) ≤ 0.6 e(2 µm); D3, G3, G4 and X1 on the graded
meshes. D1's 1e-2 and D2's 0.6 were chosen **after** a prototype measurement of the same three
settings, so they are regression guards on the implementation, not blind thresholds; the
convergence evidence is D2's strict decrease. Measured on Linux (2026-11-29), each check run once:

| n (near) | Tetrahedra (estimate) | Mesh + solve | e(q1) | e(q2) | e(q3) | e(q4) |
|---|---|---|---|---|---|---|
| 2 µm | 34,767 (33,786) | 7 s | 8.0e-3 | 8.5e-3 | 5.0e-3 | 8.2e-3 |
| 1.5 µm | 47,156 (46,776) | 10 s | 6.7e-3 | 7.1e-3 | 4.7e-3 | 6.8e-3 |
| 1 µm | 86,406 (83,119) | 19 s | 3.9e-3 | 4.3e-3 | 2.7e-3 | 4.1e-3 |

| Check | Threshold | Measured |
|---|---|---|
| D1 | e(1.5 µm) ≤ 1e-2 for q1–q4 (guard, chosen after the prototype) | at most 7.1e-3 (7.8e-3 against L3) |
| D2 | e strictly decreasing (the evidence); e(1 µm) / e(2 µm) ≤ 0.6 (guard, chosen after the prototype) | decreasing for q1–q4; 0.49, 0.50, 0.55, 0.50 |
| D3 | outward heat rate through `z0` against 4 W ≤ 1e-9; q2 between the Voigt and Reuss bounds; X1 on the 2 µm mesh ≤ 1e-9 | 2.4e-14, 1.5e-13, 1.3e-13; holds; 1.4e-14 (nodal T), 1.1e-14 (`z0`) |
| R0 (a study, not a test) | the reference one level finer, L3 (1,085,177 P2 dofs): (L3 − L2) / L3 ≤ 1e-3 | 6.5e-4, 6.7e-4, 5.3e-4, 6.5e-4 ([study](../../../studies/thermal_steady3d_card1_reference_l3.py), run once: several GiB and minutes) |

L2 is below L3, so every gap on this page, measured against L2, is smaller than against L3 by the
R0 amount. X1 on the graded mesh runs on pull requests. D1 and D2 are defined only with
`OPENPHYSICS_GEOMETRY3D_FULL=1`; main pushes and manual dispatch run them, with X3, in the CI job
`geometry3d-full-grading`, and the figures above are from local runs with that switch. There each mesh is also held to at least three times the ungraded card's
tetrahedra, with a test that drops the gradings and must fail on that.

### Convection (2026-12-07)

`tests/simcase/test_thermal3d_convection.py`, registered before the
results (C4 was registered with them; it is not met and is not asserted). A 10 × 10 × 1 mm plate, insulated sides, so
the answer is 1D in z; T0 = 300 K on `z0`, convection h = 5000 W/(m² K), T∞ = 350 K on `z1`.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| C1 | one layer k = 2 W/(m K), element size 0.25 mm: T = T0 + (T∞ − T0) h z / (k + h L) | nodes ≤ 1e-10 (T∞ − T0); convective rate against h A (T_s − T∞) and against the `z0` reaction, relative 1e-10 | 1.1e-15; about 1e-15 |
| C2 | 0.2 mm k = 2 under 0.8 mm k = 150, piecewise linear; element size 0.25 mm (0.1 mm first planned, changed after running, post hoc: 786,432 tetrahedra, over the 600,000 limit) | nodes ≤ 1e-10 (T∞ − T0) | passes |
| C3 | convection on both faces (h = 1000 at 300 K, 5000 at 350 K), no fixed temperature: series resistances | nodes ≤ 1e-10 of the ambient difference | passes |
| C4 | source q = 1e9 W/m³ with C1's faces, T = T0 + a z − q z² / (2k); element sizes 0.25, 0.125, 0.0625 mm on a 1 × 1 mm footprint (10 × 10 mm registered, changed after running, post hoc: about 2.6 million tetrahedra at 0.0625 mm) | balance ≤ 1e-10; nodal error: when the finest exceeds 1e-10 of the rise, orders ≥ 1.8 and the finest ≤ 1e-3 of the rise | balance ≤ 3.6e-15; nodal error / rise 2.49e-2, 7.04e-3, 1.92e-3; orders 1.82, 1.87. **registered, not met: 1.92e-3 > 1e-3 of the rise**; not asserted ([limits](#limits)) |
| C5 | C1 along x on the meshloom route (one box, `x0` fixed, convection on `x1`) | nodes ≤ 1e-10 (T∞ − T0) | passes |

### Radiation and natural convection (2026-12-07)

Registered before the results;
`tests/simcase/test_thermal_radiation_natural_convection.py` checks this kind and the three 2D routes
together. The physics of the terms is validated in galerkin; the checks here are of the document route. See
[the table on the 2D page](thermal_steady_boundary2d.md#validation-of-the-document-route).

### Conductivity along the material axes (2026-12-23)

`tests/simcase/test_anisotropic_conductivity_documents.py` and `test_crosscheck_skfem_anisotropic3d_documents.py`; the
criteria were fixed before the implementation. Errors are relative to the largest rise over the reference temperature.

| Case | Criterion | Measured |
|---|---|---|
| a document against galerkin called on its mesh: steady and transient on two mesh routes, thermal stress with both element orders, turned and not | identical bits | identical |
| a 1 mm cube of k = (4, 1, 0.25) W/(m K), 1e9 W/m³, six faces at 300 K, against its triple series; an eighth with 16 cells a side, L2 | ≤ 1 % | 0.94 % |
| the same cube with axes turned by 90° and the values reordered | ≤ 1e-11 | 0 |
| transient heat with k = D C and capacity C against a moisture document of diffusion D (one solver: this checks the reading) | ≤ 1e-11 | 1.5e-16 |
| scikit-fem on the same mesh: two turned regions, steady with convection, transient, and thermal stress with both element orders (no evidence of convergence) | ≤ 1e-9 | 3.9e-14 |
| the [homogenized](homogenization.md) conductivity of a two-layer cell, written as three values, against the drawn layers and the laminate formulas, along and across layers stacked along x and along z | ≤ 1e-9 | 1.8e-14 |
| swapped axes; ignored axes; a thermal stress whose heat step ignores the directions; a smallest conductivity read from tensor entries | each caught | caught |

A heat document may not start with a jump at a fixed temperature, as a moisture document does, so the comparison with
moisture gives that jump to the solver beside the inputs the document makes. The two-layer cell is solved as `mirrored_octant`: on this mesh the
opposite faces of `whole` do not match and it is refused; the share of each layer is the same. Both were changed after the
registration.

## Mesh check

**`W-HEAT-RESOLUTION`** checks the solve itself, as in [2D](thermal_regions2d.md). After the linear solve, the same problem is
solved again on the same mesh with quadratic (ten-node) elements, which are taken as the nearer answer. The highest and the
lowest temperature of the two solves give the error of the run at either end, as a share of the span: the rise above the lowest
temperature the document gives (a held temperature or an ambient), or the drop below the highest, whichever is larger. A heated
and a cooled body are judged alike. Beyond 3.5 % the warning is at `physics.<name>`. It gives the place the quadratic solve moves
most, by how much, the error, and an element size for that place, with the region it lies in: add
`{"select": "<region>", "element_size": "<size>"}` to `mesh.controls`, or give the whole mesh that size. A component that holds
only a `layers` feature takes no `mesh.controls` entry, so there it names `mesh.element_size`, and the layers feature's
`element_size` where it sets one. The size is for an
error of 2.5 %, with the error of linear elements taken to fall as the size. The result is returned as it is.

- The limit is 3.5 % here and 2.5 % in 2D. In 180 chips on a plate (2027-01-01), where the run was more than 5 % off a converged
  reference, the quadratic solve's estimate was 0.69 to 1.6 times the run's error, 0.92 to 0.99 times in the median. At 3.5 % it missed none of the 62 runs more than 5 % off, and it
  warned in 6 of 46 runs whose error could not be told apart from 5 %, against 17 of 46 at 2.5 %.
- Judged, with the criteria registered first, on 90 new chips on a plate and 30 layered slabs (2027-01-01), against quadratic
  elements on the mesh and on one refined once more. Of the 45 runs more than 5 % off on meshes it checks, none went
  unwarned: this warning sounded on 22 (20 chips, 2 slabs), and `W-SOURCE-RESOLUTION` or `W-CONVECTION-CORNER` had
  warned first on the other 23. It warned on none of the 21 chips within 2 %; on 12 of them another warning had answered
  first, and the check's estimate there was at most 1.5 %. The judged code read the quadratic solve at the mesh vertices
  only; a review then found a peak between two vertices unseen (six layers 43.5 % low with no warning), and the check now
  reads every node, the mid-edge nodes too. Recounted with that fix (after the judging), the counts above are unchanged;
  on 40 new documents with two or more thin layers, registered before they were run, none of the 21 runs more than 5 %
  off went unwarned (this warning on 14, another warning first on 7), and none of the 11 within 2 % was warned. Those two sorts of the slabs and of the thin layers took the right
  answer from quadratic elements at h and h/2, while the check compares with quadratic elements at h: a miss was
  excluded there by construction (the chips' graded reference was not). Sorted again against quadratic elements at h/3,
  the band from h/2 (after the judging, 2027-01-02), the slabs keep no silent run of 3 more than 5 % off (28 of 30
  sorted; 2 are too large for h/3), and the thin layers have 1 silent run of 24: its lowest temperature is 12 % of the
  span too high (15 % against h/5) where the check read 2.4 % of the other sign, as quadratic elements on that mesh are
  off the same way. Neither has a false alarm. Where quadratic elements on the mesh are wrong as well, this check does
  not see it. The advised size is registered, not met: run again at that size, 14 of 20 warned chips came within
  5 % (the criterion was 90 %); the other six stayed 5.2 to 9.2 % low, because refining that region alone lowers the error
  more slowly than the size. The advised size is thus an estimate for that region alone, and about 3 runs in 10 stayed
  more than 5 % off at it; all six warned again, so where the warning stays after the rerun, refine once more. The place it names is where the
  quadratic solve moves most, not always where the error comes from: on Studio's via card at 40 µm alone (before its via mesh control) it named `Si (top)` at
  9.6 µm, which removes the warning (3.1 % left) with 32,205 tetrahedra, while 4 to 8 µm on the via did it with 7,669
  to 9,816. On the two warned layered slabs the
  advice named `mesh.controls`, which a lone `layers` feature refuses; it now names `mesh.element_size`, and the two
  reruns, made after the judging, came within 0.9 and 1.9 %. The cost on layered slabs is registered, not met: 4 of 26
  checks took longer than both 1.5 times the run and 1 s, at most 1.95 s, as a slab's linear run takes a fraction of a
  second. On chips it was met: 0.26 times the run in the median, 0.73 at most, 412 MB more memory at most.
- Where `W-SOURCE-RESOLUTION` or `W-CONVECTION-CORNER` has already warned for the document, this check says nothing more.
- Each region's highest and lowest temperature is compared as well, from the same quadratic solve (no solve is added):
  at the region's vertices and mid-edge nodes, a node two regions share counting in both, against the value's rise above
  the lowest given temperature or below the highest, and at least 10 % of the span. This matters where given temperatures
  fix both ends (a held face and an ambient, or two held faces): there the ends are right on any mesh while a region
  inside is not. Beyond 3.5 % it is one warning: a warning of the whole model names those regions after its own end; else
  the warning names them, the worst first, says that both ends are within 3.5 %, and where the place it advises lies on a
  boundary, which regions meet there. After the first it names up to three more and counts the rest.
- The region part was judged with the criteria registered first (2027-01-02), against quadratic elements at h/3 and h/2.
  In 58 documents shaped as a reader might write them (plates with fins, chips, layers; one in four with two given
  temperatures), 3 (5.2 %; 95 % interval 1.1 to 14.4 %) were silent before with a region more than 5 % off, and none of
  the 4 such regions went unwarned; in 58 documents of the blind spot (two given temperatures each), 1 of 30 such regions
  went unwarned (a chip's lowest temperature 6.0 % low). None of 28 documents within 1 % everywhere was warned. Some
  warnings are new where both ends are within 2 % (3 of 4 in the natural sample): a reader who looks at the peak only can
  acknowledge one with `accept`. Run again at the size advised for a region, 18 of 23 came within 5 % and 5 stayed 5.0 to
  6.2 % off; an advised mesh above 90,000 tetrahedra (3 of the 23) is not checked again and says so with
  `W-CHECK-FAILED`, which is not a sign that it is right.
- The time the region part adds is registered, not met: two separate runs under load put it at a median of 0.6 and 3.1 %
  of the check and up to 67 and 91 %. Timed alone afterwards, it is 0.5 to 0.9 %.
- The region part took 24 ms of the check's 0.9 s on 211 regions (12,696 tetrahedra). Its memory was at most 0.54 MB
  (4,517 tetrahedra); at the check's limit of 90,000 it would be about 11 MB, a projection.
- Not checked, and `I-HEAT-RESOLUTION-SKIPPED` says which physics: a conductivity that depends on the temperature or on the
  direction, radiation, natural convection, radiation exchange, contact conductance, motion, and a held temperature that is not one
  value. Compare a run on a mesh refined once more instead. `check_resolution: false` turns the check off, with the same one line.
  The steady heat of a [multiphysics document](#in-a-multiphysics-document) is checked in the same way, in a loop once.
- On a mesh of more than 90,000 tetrahedra the check is not made and `W-CHECK-FAILED` says so; the result stands. The quadratic
  solve takes 5.2 to 5.6 MB more memory per thousand tetrahedra, some 500 MB at 90,000 and 1.1 GB at 200,000, which is why the
  limit is 90,000. `check_resolution: false` replaces that warning with one `I-HEAT-RESOLUTION-SKIPPED` line.
- A quadratic solve that fails (memory included) leaves `W-CHECK-FAILED`; the result stands. So does any other error
  of this check, of `W-SOURCE-RESOLUTION` or of `W-CONVECTION-CORNER` after the solve (one `W-CHECK-FAILED` with its
  reason, the answer bit for bit as without it), in every kind that makes them; a refusal is still a refusal.
- `physics.<name>.accept`: `{"W-HEAT-RESOLUTION": "<reason>"}` acknowledges the warning.
- The check costs one quadratic solve on the same mesh: about a quarter of the run's time in the median over 180 chips, at most 1.1 times it.
  Its memory is the limit, as above.

## Bodies that meet along an edge or at a point

Two bodies that touch along an edge or at a point only have no area in common for heat to pass. Linear elements share nodes there and
let heat through all the same, by an amount that depends on the mesh. A copper block of 4 × 4 × 2 mm heated with 1e7 W/m³, whose only own cooling is the radiation
of one side, and which touches a cold block along one edge, came out 1.6 K warm; without that heat it is 671 K warm.
The run then warns with `W-CONTACT-WITHOUT-AREA` at `physics.<name>`, with the two regions, the place and what the temperatures would be
with the contact open. Do not use the temperatures of such an answer: let the bodies overlap or share a face there, or leave a gap. The
answer itself is what it was without the warning.

- **What is a contact** is decided as [for a current](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point): the
  tetrahedra around every node and edge must be joined by faces, and a material that conducts more than 20 times less does not join
  them. A body that touches a face of fixed temperature along an edge or at a point counts too.
- **Whether it matters** is found by solving the same problem once more on the same mesh with the contact open, each body with nodes of
  its own. The run warns where a body's mean temperature, or the highest or the lowest temperature, then moves by more than 2 % of the span. In
  a [transient](thermal_transient3d.md) run this is asked at every time.
- **A body that nothing else holds.** Where a body has no fixed temperature, convection or radiation of its own, a steady problem with
  the contact open has no answer, and the run warns with those words.
- **Beside a poor conductor** the contact cannot be opened. There the run warns where more than 1 % of the heat that one of the parts
  exchanges with the outside goes over it. Contacts beside something that conducts 5 to 20 times less are not told and can be wrong, as
  [the table for a current](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point) shows.
- It takes one more solve where there is such a contact. In a transient run every step is judged as well: with 44,132 tetrahedra and 199 steps the check took
  18 s of 25.7 s, and a loop keeps the heat of every step for it, steps × tetrahedra numbers. Without such a contact it took 0.15 s in a run of 26 s (319,881 tetrahedra) and no more memory. `W-HEAT-RESOLUTION` is then not given: smaller elements do not mend it.
- `thermal.transient3d`, `mechanics.transient_thermoelastic3d` and the heat entries of a [multiphysics document](multiphysics_document.md), with a
  current before them, in a loop (once, at its end) or in a transient study, warn alike, and so does the heat of `joule.steady3d`, `joule.transient3d`
  (where the contact of its current is not told already) and `mechanics.thermoelastic3d` on tetrahedra. With `element_order` 2 the temperatures
  that the warning names are those of linear elements.
- **In the plane and in a fluid** something always fills the space beside the contact, so the share of 1 % decides: in
  `thermal.steady2d`, `thermal.transient2d` (at every step), `mechanics.thermoelastic2d`, `joule.steady2d` and `joule.temperature2d`, and among the solids of
  `thermal.conjugate3d`, where a solid counts from 5 times the conductivity of the fluid. A copper square of 4 mm with 1e7 W/m³ that meets a cold one
  at a point in a material that conducts 100 to 1e5 times less came out 1.7 to 2.6 K warm, by the mesh.
- **Not checked:** the hexahedra of a stress document, the heat of a thermal prestress, `thermal.conjugate2d` and its transient, heat with a phase change, and induction heating.
- `physics.<name>.accept`: `{"W-CONTACT-WITHOUT-AREA": "<reason>"}` acknowledges it.

Checks H1 to H11, fixed before the code ([`tests/simcase/test_heat_contact.py`](../../../tests/simcase/test_heat_contact.py); measured on Linux x86-64,
2027-01-02). The truth of H2 and H3 is a mesh with the contacts open that the test builds itself. H5, H8, H10 and H11 are met too: one warning in each
kind of chain, the name of a fixed face met along its edge, the words and `accept`, and 6 of 6 faults put in on purpose found.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| H1 the case that was found | the two blocks at 1, 0.5 and 0.25 mm, the hot one cooled by radiation, natural convection or convection; alone and with the stress | warned each time, at the edge | 9 of 9, and with the stress |
| H2 random boxes, steady | 2 to 4 boxes on a grid, random sources and sinks: 181 with a body's mean more than 5 % of the span off; 24 within 0.5 % | all warned; none warned | 181; 0 |
| H2 no answer without the contact | 37 more of these documents | told | 34; the other 3 have one temperature all through, and no heat |
| H3 random boxes, transient | the same through 8 steps: 49 more than 5 % off at some time; 12 within 0.5 % at all | all warned; none warned | 49; 0 |
| H4 shipped examples | the 7 documents that solve 3D heat this way | no warning | none |
| H6 the answers | the arrays and summaries of the 7 examples, and the arrays of a warned run | the same bits | the same |
| H7 cost without a contact | 319,881 tetrahedra, steady; 5 steps | 5 % more time and memory | 0.6 % and 0; 0.5 % and 0 |
| H9 a poor conductor beside it | a checkerboard, 10 and 100 times poorer | no; yes | no; yes |

The other kinds were judged on documents that were not used to choose the rules (2027-01-02; the tests are
[`test_contact_without_area_kinds.py`](../../../tests/simcase/test_contact_without_area_kinds.py)):

| Kinds | Case | Measured |
|---|---|---|
| the heat of `joule.steady3d`, `joule.transient3d`, `mechanics.thermoelastic3d` of order 1 and 2 | 50 documents of random boxes each, against the verdict of the plain heat document with the same heat | the same in all 200 |
| the five 2D documents, plane and, for the two thermal ones, about an axis | 561 random lattices; the share that goes over each corner counted from the temperatures alone | more than 1 % in 309, all told; no contact in 247, none told |
| `thermal.steady2d`, 77 more against a finite-volume solve that joins cells by their sides only | 38 with a contact and a temperature more than 5 % of the span off | all told |
| `thermal.conjugate3d` | 66 random solids in a duct | 28 pass more than 1 % over an edge or a point, all told; 20 share a face with another or the inlet, or are apart, and 18 end at the rim of the inlet: none told |

The order 2 row and the `thermal.conjugate3d` row are of a second set. On the first, order 2 differed in 3 of 50, as it compared quadratic temperatures with linear ones; one pair of
solids that conduct 6 times as well as the fluid was missed at a factor of 20; and the walls of 6 shipped examples were told where they end at the rim of an inlet. The three were mended and judged again.

## In a multiphysics document

In [the chain on a 3D component](multiphysics_document.md#the-same-chain-on-a-3d-component) the entry takes a
heat source per tetrahedron through its input port `heat_source_density` (W/m³, from `electric.steady3d`) and
gives its node `temperature` to a `mechanics.thermoelastic3d` entry. The coupled source goes where an authored
`heat_source_density` would, so every other key is read as in a document of its own; an authored
`heat_source_density` beside the coupling is refused (`E-CONTRACT`), and so is a temperature table of
`thermal_conductivity`, written out or named by reference. A mesh too coarse for the coupled source
warns with `W-SOURCE-RESOLUTION` at `physics.<name>.heat_source_density`, by the check `joule.steady3d` makes
of its own heat; `accept` acknowledges it. That check knows convection and a heat flux: the edges on a face
with `radiation`, `natural_convection` or `enclosure_radiation` are left out of it, as the edges on a face of
fixed temperature are, and it is not made where `thermal_conductivity` has a value for each direction. Where it says nothing,
the [mesh check](#mesh-check) solves the coupled heat once more on quadratic elements (`W-HEAT-RESOLUTION` at `physics.<name>`). The
summary line of the entry says `heat_source_density from a coupling`. On four-node tetrahedra only.

## Limits

- **The samples with layers used a reference refined by element size**, which can leave one element through a thin
  layer. Re-read afterwards against a one-dimensional solution, 4 of the 85 one-dimensional stacks of the earlier
  samples changed class, none to a silent wrong run. The 32 of the transient sample gave 10 wrong, all warned, and 20
  right, none warned. 39 stacks held or cooled on a side are not one-dimensional and were not re-read.
- **The judging looks at each region's highest and lowest temperature only.** It does not see an error inside a layer
  whose extremes lie on its faces, so runs counted as right can be off there. In one layer stack held below and heated in
  a thick layer that conducts badly, with one element through it (as `mechanics.thermoelastic3d`, 2027-01-02), the highest and lowest temperatures lay on
  the layer's faces and were within 0.17 %, while the temperature inside the layer was 25 % of the span low, and with it
  the displacement 23 % and the layer's von Mises stress 42 % low. `W-SOURCE-RESOLUTION` said so: its sentence gave a
  bend of 20.1 % of the span.
- **Three chips on a plate with no warning were off inside the plate** by 12 to 23 % of the span (as `mechanics.thermoelastic3d`, 2027-01-02,
  after the judging): their temperatures, judged right at each region's highest and lowest, were off only inside the elements.
- In 150 random documents (2027-01-01), before the [mesh check](#mesh-check), 1 of 57 layered stacks was more than 5 % off with no
  warning (a stack cooled on a side, 8.7 %). Of 89 chips on a plate, 5 were 9 to 22 % low with no warning. In each, the chip conducts
  20 to 4,900 times better than the plate, or a poor layer lies between them, and the plate is one or two elements thick. Above
  90,000 tetrahedra the check is not made: there, refine the plate under the chip and compare two runs.
- A mesh given to `solve_thermal3d` is compared with the document only as
  [What is compared with the document](#what-is-compared-with-the-document) says: the body, its
  regions and the names of its faces, and neither the element size nor the nodes inside a region.
- The Studio 3D heat route refuses a material whose `thermal_conductivity` is a temperature table, by
  name ([k(T) tables](thermal_conductivity_table.md#studio)), and a nonempty `enclosure_radiation`
  ([radiation exchange](thermal_enclosure_radiation.md#studio)).
- The Studio 3D heat route (`/api/model3d/run`) takes `radiation` and `natural_convection` and solves them:
  its balance values come from this summary and count both rates (relative residual 4.6e-14 and 4.9e-14 on a
  three-layer card, 2026-12-07). Its values give the totals `outward_convective_heat_rate`,
  `outward_radiative_heat_rate` and `outward_natural_convective_heat_rate` (W), each only when the document
  gives its key, as the 2D results do: one total per key, no rate per face name.
- The heat rate of one fixed-temperature name carries the discretization error of the solution;
  only the total over the names is exact. On the unstructured meshes measured, a name that shares
  an edge with another was 2e-4 to 4e-3 off ([how large](#how-large)).
- A refusal of the solve quotes galerkin's sentence as galerkin gives it. That sentence may name
  the solver's arguments and regions rather than the document's paths and materials (for example
  `electrical_conductivity['background']` for the material of the component's background).
- Above 10,000 free temperature unknowns (roughly 50,000 tetrahedra on the Studio cards) the linear
  system is solved by an iteration that is accepted by a correction test, and by the direct
  factorization of smaller models when the iteration is not accepted
  ([the rule, its cost and what was measured](../galerkin/thermal3d.md#linear-solve)). At or below
  10,000 unknowns results are those of earlier releases, bit for bit; above, they are the same bits
  only on the same machine, library versions and thread count. The result does not yet say which
  of the two solves ran.
- Card 1 at 40 µm alone (its default before its via mesh control) puts one tetrahedron layer through the
  10 µm oxide and under-predicts the Tmax rise by about 8 % against a converged scikit-fem P2 reference; about
  2.5 % at 7 µm ([table above](#independent-reference-scikit-fem-on-the-studio-3d-cards)).
  To reach 1 % on card 1, P1 needs both the oxide and the Si near the via refined. Refining the
  oxide and via alone to 1.7 µm leaves 1.2 % (X2′ above). Two ways reach it, both under the
  600,000 limit:
  - a [distance grading](geometry_engine3d.md#distance-grading) from the via, the recommended
    control: `{"select": {"feature": "via"}, "near": "1.5 um", "far": "40 um",
    "refinement_distance": "200 um"}` gives 47,156 tetrahedra in about 10 s and at most 0.71 %
    (0.78 % against L3); `near` 1 µm gives 86,406 tetrahedra and 0.43 % (X3 above). The shipped
    card meshes its via at 4 µm and the rest at 40 µm: 9,816 tetrahedra, Tmax 1177.65 K against 1196 to 1197 K
    converged, a rise about 2 % low, and the mesh check does not warn.
  - added box features that split the Si around the via, each with its own `element_size`. This
    is a study, not a gated check
    ([`studies/thermal_steady3d_card1_box_shells.py`](../../../studies/thermal_steady3d_card1_box_shells.py)):
    two nested shells at 5 and 2 µm give 54,485 tetrahedra and 0.83 % in about 13 s. A box is its
    own region, so `heat_source_density` must list each box cut out of a sourced region; a box left
    out gets no source, and the heat rate through `z0` falls short of the source total by exactly
    its share (3.984 W instead of 4 W for one 40 µm × 40 µm × 10 µm box; the script's `--forget`).
- With a grading, `I-THIN-LAYER` can stop reporting a layer that is refined only near the graded
  selection ([limits](geometry_engine3d.md#limits)): card 1 graded from its via no longer reports
  `SiO2`, although the oxide away from the via still has one tetrahedron layer through it.

- **Convection with a volume source (C4 above):** the P1 temperature next to a convective face carries an
  O(h²) error that a 1D model would not have: 2.49e-2, 7.04e-3 and 1.92e-3 of the rise at 0.25, 0.125
  and 0.0625 mm (orders 1.82, 1.87), against the registered 1e-3 at the finest. Registered, not
  met: 1.92e-3 > 1e-3 of the rise; it is recorded here and not asserted. The same mesh with both faces fixed is
  exact to 1e-14, and the same size of error appears with an exact heat flux instead of convection and
  on galerkin's `box_mesh`. So it is the error of P1 tetrahedra for a quadratic field next to a natural
  face, not of the convection term. The heat balance holds to 3.6e-15.
- Steady conduction with prescribed temperatures, convection and volumetric sources: no heat
  flux or transient yet, and no coupling but the one-way chain of a
  [multiphysics document](#in-a-multiphysics-document). Studio's 3D view runs this kind; it does not yet run
  `thermal.transient3d` or `joule.steady3d`.
- The meshloom route is experimental, and takes boxes, slab
  layers and rect, trapezoid and polygon extrudes ([3D boxes, slab layers and
  extrudes](geometry_engine3d.md)); the extrude route takes a lone stack of slab layers. The
  builder route takes meshloom's four builder shapes with one element size; its result's
  `mesh_route` is `"builder"` and its diagnostics carry `I-MESH-ESTIMATE` and one
  `I-SURFACE-SAMPLED` per sampled surface. General cylinders and spheres among prisms (slice 5)
  take the meshloom route with feature and background sizes, and carry the same diagnostics.
- On the meshloom and extrude routes the diagnostics name each region with fewer than two elements
  through its thickness (`I-THIN-LAYER`, info; [the definition and its limits](geometry_engine3d.md#limits)).
  The thickness is the smallest extent of the region's axis-aligned bounding box: a region thin only
  in part, or along a direction that is not an axis, is not detected. It is an aid, not a resolution
  guarantee.
- `simcase export` refuses the layout as unsupported.
