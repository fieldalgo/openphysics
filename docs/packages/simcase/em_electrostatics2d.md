# 2D electrostatics documents (`em.electrostatics2d`)

[한국어](../../locales/ko/pages/packages/simcase/em_electrostatics2d.md)

`em.electrostatics2d` solves the electrostatic potential of conductors held at fixed potentials in
linear dielectrics, on the material regions of one version 1 component: `2d` (per metre of depth,
with totals for the component's `depth`) or `axisymmetric` ((r, z), totals over the full
revolution). The solve is galerkin's [`solve_electrostatics`](../galerkin/electrostatics.md)
(axisymmetric: [the 2πr form](../galerkin/electrostatics_axisymmetric.md)) on linear (P1)
triangles: `−div(ε0 εr grad V) = 0`, with no free charge.

```json
{
  "openphysics": "0.3",
  "name": "Parallel-plate capacitor with two dielectric layers",
  "geometry": {"version": 1, "components": {"capacitor": {
    "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2},
    "background": {"material": "air"},
    "features": [{"name": "substrate", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 1,
                  "material": "substrate"}]}}},
  "materials": {"air": {"relative_permittivity": 1}, "substrate": {"relative_permittivity": 4.4}},
  "physics": {"field": {
    "type": "em.electrostatics2d",
    "prescribed_electric_potential": {"bottom": "0 V", "top": "5 V"}}},
  "mesh": {"element_size": "0.25 mm"}
}
```

This is `examples/simcase/em_electrostatics_two_layer_capacitor.json`;
`examples/simcase/em_electrostatics_coax_axisymmetric.json` is a section of a coaxial capacitor on an
axisymmetric component (inner radius 1 mm at 1 V, outer radius 2 mm at 0 V).

## Input

- **Geometry**: one version 1 component, `2d` or `axisymmetric`, with a background material (the
  dielectric). A void feature (`material: null`) is a hole; its border is the boundary `outer`, an
  electrode when it is named. The mesh is the region mesh of the heat documents
  (`mesh.element_size`, `minimum_angle`, `controls`).
- **Materials**: local records or `"physmat:vacuum"`. `relative_permittivity`, real and > 0, per
  region; default 1 (vacuum). A complex permittivity is refused: this is a static, lossless solve.
- **`prescribed_electric_potential`** (at least one name): `{boundary: volts}`. Each name is one
  conductor, the nodes of its mesh edges held at that potential; the summary gives the charge on
  each. A boundary name is a side of the domain, a `boundary_tags` tag, `outer` or an exterior
  boundary selection.
- A boundary that no name holds is **insulated** (zero normal electric flux density D); each one is
  reported as `I-DEFAULT-BOUNDARY` at `physics.<n>.prescribed_electric_potential.<boundary>`.
- On an axisymmetric component the symmetry axis is not a boundary (its regularity is natural), and
  a name `axis` is refused.

## Example: the impedance of a circuit board trace

[`em_electrostatics_board_trace.json`](../../../examples/simcase/em_electrostatics_board_trace.json) is a trace 3 mm wide and 0.035 mm thick over
1.6 mm of FR-4 (relative permittivity 4.4), with the ground below. **Two runs give the impedance of such a line without losses**: one as it is, and one
with every `relative_permittivity` set to 1. At 1 V the charge on `signal` is the capacitance per metre, C and C₀. Then

Z₀ = 1 / (c √(C C₀)), effective permittivity = C / C₀, signal speed = c / √(C / C₀), with c = 299,792,458 m/s.

| Width | C | C₀ | Z₀ | Effective permittivity | Z₀ by Hammerstad's formula, trace without thickness |
|---:|---:|---:|---:|---:|---:|
| 2 mm | 95.5 pF/m | 30.0 pF/m | 62.3 Ω | 3.18 | 63.6 Ω |
| 3 mm | 121.5 pF/m | 36.9 pF/m | 49.8 Ω | 3.29 | 50.8 Ω |
| 4 mm | 147.1 pF/m | 43.6 pF/m | 41.7 Ω | 3.38 | 42.5 Ω |

With elements of half the size the 3 mm trace gives 49.9 Ω. The largest field of the run is no such value: it stands at the sharp corners of the trace,
where the field has no limit, and is 5.6, 8.7 and 12.0 kV/m on elements of 1, 1/2 and 1/4 of the size. The [`sipi` package](../sipi/overview.md) does this and the losses in one call of Python.

- **Draw a conductor as a void**, `"material": null`, and name its border in `selections`: `{"signal": {"boundary": "trace"}}`.
- **Two traces need two names.** `outer` is the border of all voids together, at one potential; the run says so when it holds more than one.
- Keep the outer sides several trace widths and board heights away, at 0 V.

## Shared nodes: the order of `prescribed_electric_potential` decides

**A node that two names both hold takes the potential of the name written first in the
document;** the later conductor leaves it out. Such nodes are the corners where two electrodes on
adjacent sides meet. galerkin itself refuses two conductors that share a node. The summary's
`corner_nodes_taken_from` says, for each name, how many of its nodes another name kept
(`{"bottom": {"left": 1}}` when `left` is written first). JSON objects keep their key order when
simcase reads and writes them. Only corners follow this rule: two names that share mesh edges, such as a
side and a selection on it, are refused unless they give the same potential.

Where the two names are at **one potential**, the charge of the shared node is divided between them in proportion to the
length of their edges there, times 2πr on an axisymmetric component. If three or more names meet at a node and one of them
has another potential, the node is not divided: it counts for the name written first. It counted whole for the name written first until 2026-12-23: two equal electrodes side by
side read 8.85 and 6.38 pC/m with 0.25 mm elements, and read 7.61 and 7.61 pC/m now. The sum has not changed.

**`W-POTENTIAL-JUMP`.** Where two names at different potentials share a node, the order hardly matters but the
charge has no limit: beside the corner D is ε V/(θ r) for an angle θ, so each name's charge grows by
(ε V/θ) ln 2 per metre at every halving of the element (2 ε V/π · ln 2 at a right angle). The charge, the stored
energy and the largest |E| are then values of the mesh, and the result carries this warning at the name written later.
Leave a gap between the two electrodes, or use the charge of an electrode away from the corner. Equal potentials and
electrodes with a gap give no warning; nor does a common point on the symmetry axis, where the charge is finite.
The largest |E| still grows as 1/h at such a point on the axis, so read it away from there.

## Not taken in documents

galerkin's solve takes more than a document gives; these keys are refused by name (`E-CONTRACT`):
`free_charge_density`, `element_order` (P1 only), `open_boundary`, `capacitance_matrix`. Use
`galerkin.electrostatics` directly for them.

## Refusals

Before the solve: no `prescribed_electric_potential` (`E-KEY-MISSING`); an unknown boundary name
(`E-SELECTION-UNKNOWN`); the axis; an interior selection; a complex (`E-VALUE-FORM`) or non-positive
(`E-DOMAIN`) permittivity; a material that is neither local nor `"physmat:vacuum"`
(`E-MATERIAL-UNKNOWN`); a void background; a flat geometry block; a study other than
`{"type": "single"}`; `results.plots`. After meshing: a name with no mesh edge
(`E-SELECTION-UNKNOWN`), a name all of whose nodes an earlier name holds, and galerkin's own refusals
at `physics.<n>` (`E-CONTRACT`) in its words.

## Results

`result_format` `em.electrostatics2d-result-v1`, `field_layout` `em-electrostatics2d-p1-v1` (planar)
or `em-electrostatics-axisymmetric-p1-v1`. `fields.npz`:

| Array | Shape | Unit / meaning |
|---|---|---|
| `node_coordinates` | (N, 2) | m; (x, y), or (r, z) |
| `triangles`, `triangle_regions` | (M, 3), (M,) | connectivity; region index (`region_names` in the summary) |
| `electric_potential` | (N,) | V at the nodes |
| `electric_field` | (M, 2) | V/m per triangle |
| `electric_flux_density` | (M, 2) | C/m² per triangle (D = ε0 εr E) |
| `relative_permittivity` | (M,) | per triangle |

The summary gives each conductor's node count and potential, `corner_nodes_taken_from`, the minimum
and maximum potential, the largest |E|, and the charge on each conductor and the stored energy:
`charge_per_depth` (C/m) and `stored_energy_per_depth` (J/m) with `charge` (C) and `stored_energy`
(J) for the component's depth on a planar component; `charge` and `stored_energy` over the
revolution on an axisymmetric one. The capacitance of two conductors is the charge over the
potential difference. Studio does not open these documents.

## Warning: a coarse mesh

**`W-FIELD-RESOLUTION`** (`mesh.element_size`): because of the mesh a conductor's charge or the stored energy is estimated to be off by more than 2 %. The message says which
and by how much, and names an element size to use, with one for each shape that has a size of its own. `--strict` ends with 3; once you have
judged it, give the reason: `"accept": {"W-FIELD-RESOLUTION": "only the ratio counts"}`. The summary has `estimated_mesh_error` (relative) and
`estimated_mesh_error_of`.

- The estimate is that of [electroquasistatics](em_electroquasistatic2d.md#warnings): the product of the errors of two solutions, the second with
  that conductor alone at 1 V. It is not a bound. Values below 0.5 % of the largest of their kind are not judged, nor is the field at a point.
- A charge in which large parts cancel is small and its relative error large; the estimate is relative to the value found, which can then be far too large itself.

## Validation (2026-12-16)

Registered before the implementation; `tests/simcase/test_em_electrostatics2d.py`.

| Check | Result |
|---|---|
| E1: `run` against a direct galerkin call on the mesh `run` passed, with the test's own arguments; SHA-256 of potential, E, D, εr and the charges | equal: both shipped documents |
| E2: closed forms P1 holds exactly, to 1e-10 of their scales: the two-layer plate capacitor (nodal potential, charge per depth V0 W / (d1/(ε0ε1) + d2/(ε0ε2)), energy, depth totals); the shared corner, both key orders | met |
| E3: coaxial capacitor (a = 1 mm, b = 2 mm, L = 4 mm, εr = 4) against Q = 2π ε0 εr L V0 / ln(b/a) and V = V0 ln(b/r)/ln(b/a): at h = 0.05 mm, \|ΔQ\|/Q ≤ 1e-3 and max \|ΔV\| ≤ 1e-3 V0; order ≥ 1.8 | met: \|ΔQ\|/Q 6.4e-4, 1.6e-4, 4.0e-5 at 0.2, 0.1, 0.05 mm (order 2.00); max \|ΔV\|/V0 8.9e-5 at 0.05 mm |
| E4: each refusal above, by code and path, the engine not called | met |
| E5: `save` writes `summary.json`, `model.json`, `log.txt`, `fields.npz`, and refuses a second save into the same directory | met |

The mesh warning, registered before the run on new seeds (2026-12-24); `tests/simcase/test_static_mesh2d.py`. 150 random documents, half of them axisymmetric, with a dielectric and one or two electrodes,
with elements 0.15 to 2 times their smallest side. True values are extrapolated from elements a quarter and an eighth of the size. Before, 20 of 20 documents that were more than 5 % off gave no warning.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| documents more than 5 % off that are not told | at most 5 % | 0 of 27 | met |
| documents within 1 % that are told | at most 5 % | 0 of 31 | met |
| estimate 0.5 to 2 times the error, where that is over 1 % | at least 85 % | 382 of 383 quantities, median 1.12 | met |
| at the named element size within 5 % | at least 95 % | 79 of 80; one 7.3 % off | met |
| time of the check over that of the solve, one or two electrodes, median | at most 1 | 0.81, at most 1.75 | met |
| shipped documents; arrays | quiet; the same | quiet; the same to the last bit | met |

Documents 1 to 5 % off were told in 54 of 92. The check factors a matrix for every electrode but one: with one to four electrodes, an independent review measured a median of
1.34 times the solve, at most 3.6.

Not verified: Studio, VTU export, installed wheels, macOS and Windows.

[Published problems as documents](published_problems.md) compares this page's documents with published values.
