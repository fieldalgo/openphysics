# 2D magnetostatics documents (`em.magnetostatics2d`)

[한국어](../../locales/ko/pages/packages/simcase/em_magnetostatics2d.md)

`em.magnetostatics2d` solves the magnetic field of conductors carrying steady currents in linear
magnetic media, on the material regions of one version 1 component: `2d` (the out-of-plane vector
potential A_z, per metre of depth, with totals for the component's `depth`) or `axisymmetric` (the
azimuthal A_phi on (r, z), totals over the full revolution). The solve is galerkin's
[`solve_magnetostatics`](../galerkin/magnetostatics.md) on linear (P1) triangles.

```json
{
  "openphysics": "0.3",
  "name": "Go and return busbars in a flux-wall box",
  "geometry": {"version": 1, "components": {"busbars": {
    "dimension": "2d", "length_unit": "mm", "depth": "100 mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10},
    "background": {"material": "air"},
    "features": [
      {"name": "go", "type": "rect", "x": 6, "y": 4, "w": 3, "h": 2, "material": "copper"},
      {"name": "return", "type": "rect", "x": 11, "y": 4, "w": 3, "h": 2, "material": "copper"}]}}},
  "materials": {"air": {"relative_permeability": 1}, "copper": {"relative_permeability": 1}},
  "physics": {"field": {
    "type": "em.magnetostatics2d",
    "conductors": {"go": {"region": "go", "current": "100 A"},
                   "return": {"region": "return", "current": "-100 A"}},
    "prescribed_magnetic_vector_potential": {
      "left": "0 Wb/m", "right": "0 Wb/m", "bottom": "0 Wb/m", "top": "0 Wb/m"}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

This is `examples/simcase/em_magnetostatics_busbar_pair.json`;
`examples/simcase/em_magnetostatics_solenoid_axisymmetric.json` is a section of a long solenoid on an
axisymmetric component (a winding shell from r = 2 mm to 2.5 mm carrying 1 A, every exterior
boundary natural).

## Input

- **Geometry**: one version 1 component, `2d` or `axisymmetric`, with a background material. The
  mesh is the region mesh of the heat documents (`mesh.element_size`, `minimum_angle`, `controls`).
- **Materials**: local records or `"physmat:vacuum"`. `relative_permeability`, real and > 0, per
  region; default 1. **Iron without it is solved as air**: `validate` and `run` name the materials that do not give it. A complex
  permeability is refused: this is a linear, lossless solve.
- **`conductors`**: `{name: {"region": <material region>, "current": <amperes>}}`. The total
  current flows through the region's cross-section, spread uniformly (one turn): out of the plane
  (+z) on a planar component, azimuthal (+φ) on an axisymmetric one. For a coil of N turns give N times the current of its wire (500 turns
  at 1 A: `"500 A"`); its own flux linkage is then N times, and its inductance N² times, the summary's. Two conductors may not share a
  region. A region is a feature name or `background`.
- **`prescribed_magnetic_vector_potential`**: `{boundary: Wb/m}`. A constant A is a flux wall (zero
  normal B). A planar document needs at least one name: it fixes the potential. On an axisymmetric
  component A_phi = 0 on the axis fixes it, so the key may be left out.
- A boundary no name holds is **natural** (zero tangential H, a magnetic wall); each one is reported
  as `I-DEFAULT-BOUNDARY` at `physics.<n>.prescribed_magnetic_vector_potential.<boundary>`.
- On an axisymmetric component the symmetry axis is not a boundary (galerkin holds A_phi = 0 there),
  and a name `axis` is refused.

## How far the box goes

Nothing says that the box is too small, and an open coil in a tight one is far off. Solve twice: with every outer side at `"0 Wb/m"` the magnetic energy
and the inductance are too low, and with the sides left natural too high. The value in open space lies between the two (linear materials, on a mesh fine
enough; on a planar component the currents add up to zero and one point needs its potential). Enlarge the box until they agree as closely as you need.
A coil of 500 turns, 6 to 12 mm in radius and 24 mm long, on 1 mm elements:

| Box: radius and half height | Flux walls | Natural |
|---|---|---|
| 16 mm | 1.271 mH | 2.223 mH |
| 40 mm | 1.857 mH | 1.920 mH |
| 120 mm | 1.899 mH | 1.901 mH |

Iron that closes the path of the flux, as the frame of a valve does, needs far less room.

## Iron past saturation

A constant `relative_permeability` holds to any flux density; real iron does not. Where a region with a constant permeability of 100 or more is above
2 T in 1 % or more of its volume, the run adds **`W-SATURATION`** at `materials.<m>.relative_permeability`, with that share, the largest flux density and its place, and the
mean. [`em.magnetostatics3d`](em_magnetic3d.md#b-h-curves), [`em.transient_eddy3d`](em_transient_eddy3d.md#saturable-iron), [`em.moving_conductor3d`](em_moving_conductor3d.md),
[`em.transient_eddy2d`](em_transient_eddy2d.md), [`em.eddy_current2d`](em_eddy_current2d.md), `em.eddy_current3d`, both induction heating kinds and
[the rotating machines](em_rotating_machine2d.md) do the same, each region at its worst time, rotor angle or frequency; at a frequency the largest |B| in a period counts. The solution is not changed; `physics.<n>.accept` acknowledges the warning. This kind takes no B-H curve: use
`galerkin.magnetostatics.solve_magnetostatics` (`magnetic_material`), or `em.magnetostatics3d` with one coil or conductor (`bh_model`).

The limit comes from figure 21 of NBS Monograph 47 (Sanford and Cooter, 1962): up to 15.9 kA/m soft iron, cast steel and cast irons stay below 2 T, so that B/(μ0 H) is below 100 there. Only
the iron-cobalt alloy keeps more: it reaches 2 T at 4 kA/m.

The rule was registered before it was measured (2026-12-24), on 120 random cores and rods of a constant permeability of 100 to 10,000, on 10 µm to 1 m. Each is compared on its own mesh with the curves
read from that figure. The mesher refused 14 of them:

| Gate | Measured |
|---|---|
| 95 % of the warned documents are more than 5 % from soft iron, in the flux linkage or the largest flux density | 55 of 55: met |
| Every region of a mean above 2.2 T is warned, and none whose 99 % quantile is below 1.95 T | 40 of 40 and 0 of 50: met |
| At most 1 % of the run | at most 0.5 %: met |

- **Limit: no warning does not mean that the iron is unsaturated.** Of 69 documents whose linkage was more than 5 % from soft iron's, 54 were warned. The other 15 had less than 1 % of the iron above 2 T; many steels are saturated well below that.
- **Limit: iron-cobalt.** With the curve of that alloy, 2 of the 55 warned documents had a linkage and a largest flux density within 5 % of the constant's.

An independent review (2026-12-24) with 155 other planar and axisymmetric documents, among them narrow necks and pot cores, found 1 needless warning in 103 and 7 of 52 silent documents more than 5 % from a soft
iron that bends at about 1.5 T. No random sample was run in 3D.

The kinds that are not at rest were added on 2026-12-25 with the same limits, registered first:

| Gate | Measured |
|---|---|
| 40 random solenoid valves without conduction, at the last instant of `em.transient_eddy2d` and in this kind: the same regions and shares | 40 of 40, 11 of them warned: met |
| The largest \|B\| in a period against 3,600 instants, 1,000 random phasors, 1e-5 | 3.8e-7: met |
| The arrays of 12 shipped documents are unchanged, bit for bit; none is warned | met |
| At most 1 % of the solve | 0.1 to 1.0 %, but 2.3 to 2.6 % (2 to 5 ms) for the two machine examples: not met |

## The force on a part

A document gives no force. In Python the result does, from the Maxwell stress in the air around the part
([`magnetic_force`](../galerkin/magnetostatics.md#permanent-magnets-and-magnetic-force)). For a valve whose plunger is the feature `plunger`:

```python
from simcase import Document, run

result = run(Document.load("valve.json"))
force = result.solved.magnetic_force(body="plunger", thickness=0.5e-3).force     # N, (r, z); F_z < 0 pulls down
```

- `thickness` (m) is that of a shell of air around the part: at most the smallest clearance to the next part. The part may touch nothing but air, so
  give a plunger its clearance in the guide. On a planar component the result is `force_per_depth` (N/m).
- Check it by energy: solve at a gap a little smaller and a little larger; at the same current the force is the change of `magnetic_energy` over the change
  of the gap (linear materials). A valve of 500 A, a 5 mm radius plunger with 0.5 mm clearance and a 2 mm gap gives 2.838 N by the shell and 2.836 N by energy with
  0.25 mm elements; the magnetic circuit without fringing gives 2.34 N.
- Above saturation both are far too large: heed `W-SATURATION`.

## Shared nodes: the order of `prescribed_magnetic_vector_potential` decides

Two names that share whole mesh edges must give them the same value; different ones are refused.
**A single node that two names both hold takes the value of the name written first in the document.**
galerkin refuses two different values at one node; the later name is handed to it as a callback
that returns the earlier value at the shared nodes. The summary's `corner_nodes_taken_from` counts
them per name.

## Not taken in documents

Refused by name (`E-CONTRACT`): `current_density`, `magnetic_material` (B–H curves),
`permanent_magnet`, `element_order` (P1 only), `reference_magnetic_vector_potential`,
`inductance_matrix`. Use `galerkin.magnetostatics` directly for them.

## Refusals

Before the solve: a planar document without `prescribed_magnetic_vector_potential`
(`E-KEY-MISSING`); an unknown boundary name or conductor region (`E-SELECTION-UNKNOWN`); a region two
conductors share; the axis; an interior selection; a complex (`E-VALUE-FORM`) or non-positive
(`E-DOMAIN`) permeability; a material that is neither local nor `"physmat:vacuum"`; a void
background; a flat geometry block; a study other than `{"type": "single"}`; `results.plots`. After
meshing: a name with no mesh edge, a conductor region with no triangle (`E-SELECTION-UNKNOWN`), and
galerkin's own refusals at `physics.<n>` (`E-CONTRACT`) in its words (for example an axisymmetric
part that touches neither the axis nor a prescribed boundary).

## Results

`result_format` `em.magnetostatics2d-result-v1`, `field_layout` `em-magnetostatics2d-p1-v1` (planar)
or `em-magnetostatics-axisymmetric-p1-v1`. `fields.npz`:

| Array | Shape | Unit / meaning |
|---|---|---|
| `node_coordinates` | (N, 2) | m; (x, y), or (r, z) |
| `triangles`, `triangle_regions` | (M, 3), (M,) | connectivity; region index (`region_names` in the summary) |
| `magnetic_vector_potential` | (N,) | Wb/m at the nodes: A_z, or A_phi |
| `magnetic_flux_density` | (M, 2) | T per triangle, (x, y) or (r, z) |
| `magnetic_field` | (M, 2) | A/m per triangle |
| `relative_permeability` | (M,) | per triangle |
| `current_density` | (M,) | A/m² per triangle (J_z, or J_phi) |

The summary gives each conductor's region and current, `corner_nodes_taken_from`, the largest |B|,
the magnetic energy, and per conductor the flux linkage (one turn, `int J_unit A` with the
conductor's 1 A uniform density) and the secant inductance (flux linkage over current; conductors
with zero current are left out): `magnetic_energy_per_depth` (J/m), `flux_linkage_per_depth`
(Wb/m), `secant_inductance_per_depth` (H/m), with `magnetic_energy`, `flux_linkage` and
`secant_inductance` for the component's depth on a planar component; the totals over the
revolution on an axisymmetric one. Studio does not open these documents. Its [2D magnetics](workspace.md#2d-magnetics) page runs the same coil, with its
`turn_count`, as [`em.transient_eddy2d`](em_transient_eddy2d.md): raise the current over a few steps, and without `electrical_conductivity` every instant is the static field.

On an axisymmetric component `W-AXISYMMETRIC-FLUX` says that the mesh is too coarse for the flux beside a large permeability: inductance and energy are too low, roughly by the
share it names ([why, and how large](../galerkin/magnetostatics.md#flux-beside-a-large-permeability)).

## Warning: a coarse mesh

**`W-FIELD-RESOLUTION`** (`mesh.element_size`): because of the mesh a conductor's flux linkage or the magnetic energy is estimated to be off by more than 2 %. The message says which
and by how much, and names an element size to use, with one for each shape that has a size of its own. `--strict` ends with 3; once you have
judged it, give the reason: `"accept": {"W-FIELD-RESOLUTION": "only the ratio counts"}`. The summary has `estimated_mesh_error` (relative) and
`estimated_mesh_error_of`.

- The estimate is that of [electroquasistatics](em_electroquasistatic2d.md#warnings): the product of the errors of two solutions, the second with
  that conductor alone at 1 A. It is not a bound. Values below 0.5 % of the largest of their kind are not judged, nor is the field at a point.
- Around the corners of a large permeability the field is singular, and flux linkages converge slowly: with a relative permeability of 200 the linkage of a coil was 32 % off with elements of 1.6 mm, and 24 % with 0.8 mm. There the estimate can be less than half the error, 0.25 times in the lowest case below.
- The check solves once more for each conductor.

## Validation (2026-12-16)

Registered before the implementation; `tests/simcase/test_em_magnetostatics2d.py`.

| Check | Result |
|---|---|
| M1: `run` against a direct galerkin call on the mesh `run` passed, with the test's own arguments (its own corner callbacks); SHA-256 of A, B, H, μr, J and the flux linkages | equal: both shipped documents |
| M2: closed forms P1 holds exactly, to 1e-10 of their scales: a planar uniform field (A linear in x, B = (0, −A0/W), energy B² W H / (2 μ0 μr), depth total); two permeability layers along x (H_y continuous); the shared corner, both key orders | met |
| M3: long solenoid (shell a = 2 mm < r < b = 2.5 mm, L = 10 mm, 1 A, r ≤ 4 mm, natural boundaries) against B_z = μ0 I / L inside and the closed-form flux linkage: at h = 0.05 mm both within 1e-3; order of the flux-linkage error ≥ 1.8 | met: mean B_z inside 4.7e-4, 1.5e-4, 3.5e-5; flux linkage 2.5e-3, 7.9e-4, 1.8e-4 at 0.2, 0.1, 0.05 mm (order 2.14 over the last pair) |
| M4: each refusal above, by code and path, the engine not called | met |
| M5: `save` writes `summary.json`, `model.json`, `log.txt`, `fields.npz`, and refuses a second save into the same directory | met |

The mesh warning, registered before the run on new seeds (2026-12-24); `tests/simcase/test_static_mesh2d.py`. 150 random documents, half of them axisymmetric, with two conductors and a block of relative permeability 1 to 10,000,
with elements 0.15 to 2 times their smallest side. True values are extrapolated from elements a quarter and an eighth of the size. Before, 20 of 20 documents that were more than 5 % off gave no warning.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| documents more than 5 % off that are not told | at most 5 % | 1 of 24, 5.2 % off with an estimate of 1.6 % | met |
| documents within 1 % that are told | at most 5 % | 0 of 60 | met |
| estimate 0.5 to 2 times the error, where that is over 1 % | at least 85 % | 183 of 211 quantities (86.7 %), median 0.93 | met |
| at the named element size within 5 % | at least 95 % | 49 of 49; one more needed too fine a mesh to try | met |
| time of the check over that of the solve, median | at most 1 | 1.30, at most 2.26 | **registered, not met** |
| shipped documents; arrays | quiet; the same | quiet; the same to the last bit | met |

The check takes long because every conductor is assembled and factored anew. Documents 1 to 5 % off were told in 27 of 66.

Not verified: Studio, VTU export, installed wheels, macOS and Windows.

[Published problems as documents](published_problems.md) compares this page's documents with published values.
