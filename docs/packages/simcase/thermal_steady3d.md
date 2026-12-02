# Steady heat on a 3D component (`thermal.steady3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_steady3d.md)

[Documentation home](../../README.md)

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

The result's `route` (and the summary's `mesh_route`) says which route ran. A lone `layers`
feature with footprint layers is not taken yet. On the extrude route the faces carry their
tags only, so `selections` and `boundary_tags` are refused there.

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
- `simcase.solve_thermal3d(doc, mesh, verbose=True)` solves a `thermal.steady3d` document on
  that mesh and returns the result `simcase.run` returns, bit for bit (nodes, tetrahedra,
  temperature, reaction heat rate and every summary value), with no mesh time. `run` itself
  is now the mesh step and then this same solve. A mesh of the other route or of another
  component is refused by name (`E-CONTRACT`).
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

## Keys

| Key | Meaning |
|---|---|
| `physics.<name>.prescribed_temperature` | `{boundary name: temperature}`. On the meshloom route a name is resolved by the [selector rules](geometry_document.md#selector-rules-frozen): a tag, a named boundary selection, a provenance name (`domain.z0`, `via.x1`, `stack.c.top`) or a feature id. On the extrude route it is one of the tags above. On the builder route it is a tag, an exterior part (`via.bottom`, `sa.surface`, `domain.z0`) or a feature id (all its parts). Required: at least one. |
| `physics.<name>.heat_source_density` | one value, or `{key: value}`. A key is a region string of the [selector rules](geometry_document.md#selector-rules-frozen): a named region selection (meshloom route), a region name, or a feature id (the regions it owns; a `layers` id: all its layers). Every key names whole regions. To heat one layer, give it a `region` (`{"name": "top", "material": "Si", "region": "Si_top"}`). Absent: no source |
| `materials.<m>.thermal_conductivity` | the conductivity of every region whose material is `m` |
| `mesh.element_size` | required; `mesh.element_count_limit` on every route (default 600,000 tetrahedra; on the extrude route checked against the exact count after the footprint mesh and before extruding); on the meshloom route also `mesh.controls`, as [build_mesh3d](geometry_engine3d.md#use) takes them. A component that holds only a `layers` feature (the extrude route) takes no `mesh.controls` entry: each is refused by name (`E-CONTRACT` at `mesh.controls[i]`: "a 3d component that holds only a layers feature takes no mesh.controls entry; set mesh.element_size or the layers feature's element_size, or add a feature"; a distance grading in its own words with the same remedy) by `estimate_mesh3d`, `build_thermal3d_mesh` and the run |

Every exterior face that no `prescribed_temperature` names is insulated; each default tag
left unnamed is reported once as `I-DEFAULT-BOUNDARY`. A node fixed by two names must get one
temperature.

Refused by name:
- a fixed temperature on an interior face (`E-CONTRACT`): `Fixed temperature needs an outer
  face; <name> is inside.` — galerkin fixes exterior nodes only;
- a name that selects no face (`E-SELECTION-UNKNOWN`);
- a source key that is unknown, that is both a region and a different feature's id, that selects only part of a region (`'<key>' selects part of region '<r>' (feature '<key>' shares it with '<other>'); a heat source key names whole regions`), that selects no meshed cell, or that selects a region another key already selects (`E-SELECTION-UNKNOWN`, at the key). Region keys and boundary keys are reported the same way: an engine refusal of the name keeps its words, with `E-SELECTION-UNKNOWN` at the key. Off the meshloom route a named selection as a key is refused naming the route;
- `inward_heat_flux`, `convection` and the other keys of the 2D kind (`E-KEY-UNKNOWN`), and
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

## Results

`summary.json` has `result_format` `thermal.steady3d-result-v1` and `field_layout`
`thermal3d-p1-node-tet-regions-v1`, with the shared envelope of format 0.3 results
(diagnostics, defaults, resolved inputs, extent, timing), `mesh_route`, the regions (material,
tetrahedra, volume), the materials, the prescribed temperatures, `reaction_heat_rate_by_boundary`
(W per `prescribed_temperature` name; a node fixed by two names counts under the first:
[how to read it](#heat-rate-per-fixed-temperature-name)),
`generated_heat_rate`, `outward_reaction_heat_rate`, `heat_rate_imbalance`,
`relative_conservation_residual`, the temperature and conductivity extremes, and the mesh
counts and tags. Rates are totals in W, under the plain names (there is no depth).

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

`simcase export` does not take this layout yet; read `fields.npz`.

## Heat rate per fixed-temperature name

`reaction_heat_rate_by_boundary` in `summary.json`, `result.heat_rates_by_boundary()` and Studio's
*Heat rate through* rows are the same numbers, one per `prescribed_temperature` name: the sum
of the nodal `reaction_heat_rate` over the nodes the name fixes. A negative value is heat leaving
the body. The run reads the names in the document's key order (the order of the JSON object as
written; Studio writes a fixed temperature's key when it is added) and counts a node that two names
fix once, under the first. `summary()`, the saved `summary.json` and Studio's values and rows keep
that order.

- **The total is exact in either order.** The sum over the names is the outward heat rate,
  `outward_reaction_heat_rate`, which balances the heat source to rounding.
- **A name that shares no node with another name** gets the heat through its own faces as the
  discrete solution carries it. For a linear temperature that is exact: a slab with k A ΔT / L =
  180 W reads 180 W to 5e-16 (C1 below).
- **A name that shares an edge or a corner with another name is not exact.** The reaction of the
  shared nodes is heat crossing both faces near the edge, and the nodal reactions do not say how it
  divides between them. The name read first takes all of it and the name read second none, and swapping the
  two keys moves exactly that amount from one to the other. When the shared nodes' heat flows the
  same way as both faces' heat, as in every case below, the first overstates its heat and the
  second understates it. Two names may share nodes only at one temperature (the run refuses two
  temperatures on one node), so this is the edge where two faces at one temperature meet.

### How large

`studies/thermal3d_shared_edge_heat_rates.py` reruns every case (Linux, one core, 2026-12-02;
about a minute). The errors are relative. "Total" is the sum over the names against the heat source
(or, for C1, against 180 W). "Read first" and "read second" are one name's error when its key comes
first or second in the document; "shared" is the shared nodes' reaction over the total.

| Case | Mesh | Total | Read first | Read second | Shared |
|---|---|---|---|---|---|
| S: unit cube, k = 1 W/(m K), Q = 1 W/m³, `x0` and `z0` at 300 K, the rest insulated; each face −0.5 W by symmetry | `galerkin.box_mesh` n = 4 | 4.1e-15 | 2.1e-2 (0.51042 W) | 2.1e-2 (0.48958 W) | 2.1e-2 |
| | n = 8 | 1.2e-14 | 5.2e-3 | 5.2e-3 | 5.2e-3 |
| | n = 16 | 6.8e-14 | 1.3e-3 (0.50065 W) | 1.3e-3 (0.49935 W) | 1.3e-3 |
| A: S on a 1 × 1 × 0.5 m box (thin in z); not symmetric: `x0` −0.1352077035 W, `z0` −0.3647922965 W (sine series, inner sum in closed form) | n = 4 (`x0`; `z0`) | 7.8e-16 | 7.3e-2; 3.0e-2 | 8.1e-2; 2.7e-2 | 4.2e-2 |
| | n = 16 | 2.7e-14 | 4.6e-3; 1.9e-3 | 5.1e-3; 1.7e-3 | 2.6e-3 |
| | n = 32 | 1.9e-13 | 1.1e-3; 4.7e-4 | 1.3e-3; 4.2e-4 | 6.5e-4 |
| K: S as a `thermal.steady3d` document (meshloom route; the meshes are not symmetric) | h = 0.25 m, 506 tetrahedra (`x0`; `z0`) | 3.3e-16 | 1.0e-2; 1.3e-2 | 1.3e-2; 1.0e-2 | 1.2e-2 |
| | h = 0.125 m, 3,349 | 2.2e-16 | 4.4e-4; 5.2e-4 | 5.2e-4; 4.4e-4 | 4.8e-4 |
| | h = 0.0625 m, 22,642 | 6.7e-16 | 3.8e-4; 1.0e-4 | 1.0e-4; 3.8e-4 | 2.4e-4 |
| KA: A as a document | h = 0.25 m, 279 (`x0`; `z0`) | 0 | 1.4e-2; 1.3e-2 | 3.4e-2; 5.3e-3 | 1.3e-2 |
| | h = 0.0625 m, 12,088 | 0 | 1.9e-3; 2.2e-4 | 5.9e-4; 7.2e-4 | 6.9e-4 |
| L: a re-entrant edge (the body's angle 270°): [0, 2]³ m less the void box [1, 2] × [0, 2] × [1, 2], `cut.x0` and `cut.z0` at 300 K, Q = 1 W/m³ (6 W); each face −3 W by symmetry | h = 0.5 m, 411 | 5.9e-16 | 4.0e-1 | 4.0e-1 | 4.0e-1 |
| | h = 0.25 m, 2,710 | 5.9e-16 | 2.3e-1 to 2.5e-1 | 2.3e-1 to 2.5e-1 | 2.4e-1 |
| | h = 0.125 m, 17,974 | 1.0e-15 | 1.5e-1 | 1.5e-1 | 1.5e-1 |
| | h = 0.0625 m, 126,313 | 3.0e-16 | 9.7e-2 to 9.8e-2 | 9.7e-2 to 9.8e-2 | 9.7e-2 |
| C1: no shared node: a slab 0.5 m thick, 2 m × 1.5 m, k = 3 W/(m K), 310 K on `x0`, 300 K on `x1`: k A ΔT / L = 180 W | h = 0.25 and 0.125 m, both orders | 4.7e-16 | ≤ 4.7e-16 | ≤ 4.7e-16 | none |
| C2: no source, `x0` and `z0` at 300 K: no heat | h = 0.25 m, both orders | 0 W | 0 W | 0 W | 0 W |
| C3: Q = 1 W/m³, `z0` alone: −1 W | h = 0.25 and 0.125 m | ≤ 2.2e-16 | ≤ 2.2e-16 | — | none |

The sum over the names is exact in every case. In watts, the two errors of one name (read
first, read second) add up to the shared nodes' reaction (in S they are exactly half each). That
reaction depends on the edge, not on the element:

- At the edges of S and A (90° inside the body) the shared reaction fell as h² (observed order 2.00
  between each pair of `box_mesh` sizes): 0.13 % of a face at n = 16 in S.
- At the re-entrant edge of L the flux is singular and the shared reaction fell only as about
  h^0.65 (0.73, 0.65, 0.65 between the sizes): each face still read 9.7 % off at h = 0.0625 m.
- A different rule gives a different error. `tests/galerkin/test_thermal3d_p2_order.py` sums the
  reaction over *every* node of `z1`, its rim included, with all six faces prescribed to a harmonic
  field node by node (a field the kind cannot state: its faces' temperatures vary): at n = 16 that
  sum is 13.6 % off with P1 and 4.65 % with P2 (order about 1), because beside `z1` the side faces'
  flux does not vanish. It is not the rule of this kind.

These are the measured cases; the order at other edges, materials and meshes is not known from them.

### Reading one name's value

- Use the total, or give faces that touch one name: the sum is exact.
- To read one face, keep it away from other fixed faces, or run the document twice with the two
  keys swapped. In every case above the true value lay between the two runs' values for that name,
  and their difference is the shared nodes' reaction. That holds when the heat through the shared
  nodes has the sign of both faces' heat; it is not guaranteed otherwise.
- Refining at the edge reduces the error; at a re-entrant edge slowly.
- In Studio the *Heat rate through* rows come in the document's order; the row of
  the fixed temperature added first carries the shared edge, and the row does not say so.

`tests/simcase/test_thermal3d_shared_edge_heat_rates.py` holds the current rule (S exactly as
above, the order kept from the JSON to the saved summary and Studio's values, the shared reaction
moving when the keys swap, C1–C3) and `tests/simcase/studio_model3d_heat_rate_order.cjs` the order
of Studio's rows. The study also reports two order-free splits for comparison; neither is what the
run reports.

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
| 40 µm (the card's default) | 6,774 | 7.7e-2 | 8.0e-2 | 2.4e-2 | 7.7e-2 |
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

## Limits

- The heat rate of a fixed-temperature name that shares an edge or a corner with another name
  carries the shared nodes' reaction when its key comes first in the document and none of it when
  it comes second; only the total over the names is exact ([how large](#how-large)).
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
- The default card-1 mesh (40 µm) puts one tetrahedron layer through the 10 µm oxide and
  under-predicts the Tmax rise by about 8 % against a converged scikit-fem P2 reference; about
  2.5 % at 7 µm ([table above](#independent-reference-scikit-fem-on-the-studio-3d-cards)).
  To reach 1 % on card 1, P1 needs both the oxide and the Si near the via refined. Refining the
  oxide and via alone to 1.7 µm leaves 1.2 % (X2′ above). Two ways reach it, both under the
  600,000 limit:
  - a [distance grading](geometry_engine3d.md#distance-grading) from the via, the recommended
    control: `{"select": {"feature": "via"}, "near": "1.5 um", "far": "40 um",
    "refinement_distance": "200 um"}` gives 47,156 tetrahedra in about 10 s and at most 0.71 %
    (0.78 % against L3); `near` 1 µm gives 86,406 tetrahedra and 0.43 % (X3 above). The shipped
    card keeps its 40 µm mesh.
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

- Steady conduction with prescribed temperatures and volumetric sources only: no flux,
  convection, transient or coupling yet. Studio's 3D view runs this kind; it does not yet run
  `thermal.transient3d` or `joule.steady3d`.
- The meshloom route is experimental until meshloom's acceptance, and takes boxes, slab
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
