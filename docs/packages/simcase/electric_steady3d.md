# Steady electric conduction on a 3D component (`electric.steady3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/electric_steady3d.md)

[Documentation home](../../README.md)

`electric.steady3d` solves steady DC conduction, −∇·(σ∇V) = 0, on one `3d` component of a version 1
geometry block, in format 0.3 documents. It solves the conduction only: it is the electric solve of
[`joule.steady3d`](joule_steady3d.md) without the heat solve. The geometry, the mesh routes and the
boundary names are those of [`thermal.steady3d`](thermal_steady3d.md), the mesh is the one
`joule.steady3d` builds, and the solve is
[`galerkin.solve_steady_electric_3d`](../galerkin/electric_steady3d.md) with the same arguments. For
the same geometry, materials, potentials and mesh block the saved arrays equal the electric arrays
of a `joule.steady3d` document bit for bit ([ES1](#validation)). The command line and Python run it.
Studio runs it as a physics of the 3D chain on its multiphysics page
([the 3D chain in the workspace](workspace.md#the-3d-chain-electric-conduction--heat--thermal-stress)), not alone.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

The shipped example `electric_strip3d` is a copper strip 100 mm long, 10 mm wide and 1 mm thick with
40 mV between its ends. Its current is σ A ΔV / L = 232 A, its resistance 0.04 V / 232 A = 0.1724 mΩ and
its Joule power 9.28 W.

```json
{
  "openphysics": "0.3",
  "name": "A copper strip carries 232 A between two terminals 40 mV apart",
  "geometry": {"version": 1, "components": {"strip": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 1},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "strip", "thickness": 1, "material": "copper"}]}]}}},
  "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m"}},
  "physics": {"dc": {
    "type": "electric.steady3d",
    "prescribed_electric_potential": {"left": "40 mV", "right": "0 V"}}},
  "mesh": {"element_size": "2 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("strip.json"))
result.electric_potential                             # per node, V
result.current_density, result.joule_power_density    # per tetrahedron, A/m^2 and W/m^3
result.inward_current                                 # {"left": A, "right": A}, positive into the model
result.balance()["resistance"]                        # ohm, with two fixed-potential keys
result.save("out/")                                   # summary.json, fields.npz, model.json, log.txt
```

`simcase.build_joule3d_mesh(document)` makes the mesh the type solves on, and
`simcase.solve_joule3d(doc, mesh)` solves a document of this type on it, or on its
`mesh3d_from_arrays` read-back, and returns the result `simcase.run` returns, bit for bit
([on an existing mesh](thermal_steady3d.md#on-an-existing-mesh); [ES2](#validation)).

## Keys

| Key | Meaning |
|---|---|
| `physics.<name>.prescribed_electric_potential` | `{boundary name: potential}` in V. Required: at least one. |
| `physics.<name>.preconditioner` | `"diagonal"` or `"amg"`: solve a large model by iteration whatever its shape. Without it the shape decides, as for the electric solve of [`joule.steady3d`](joule_steady3d.md#large-models-by-iteration) |
| `materials.<m>.electrical_conductivity` | one constant value in S/m, more than zero, for every region whose material is `m`; in a multiphysics document that couples a temperature into this entry, also a `linear_resistivity` model or a physmat table ([there](multiphysics_document.md#a-conductivity-that-follows-the-temperature)) |
| `physics.<name>.initial_temperature` | K, where a coupled loop starts; required in such a loop, and taken only with a coupled temperature |
| `physics.<name>.accept` | `{code: reason}`: acknowledges a warning of the run, so that `run --strict` passes it. The type's own solve raises [`W-CONTACT-WITHOUT-AREA`](#conductors-that-meet-along-an-edge-or-at-a-point) and [`W-CURRENT-RESOLUTION`](#a-mesh-too-coarse-for-the-current); the mesh of a curved shape can raise `W-CURVED-VOLUME` |
| `mesh.element_size` | required, as for `thermal.steady3d` |

A boundary name is what `joule.steady3d` takes on the route: a tag on the extrude route; a tag, a
named boundary selection, a provenance name or a feature id on the meshloom route; a tag, an
exterior part or a feature id on the builder route. Every outer face without a fixed potential is
electrically insulating; each default tag left unnamed is reported as `I-DEFAULT-BOUNDARY` at
`physics.<n>.prescribed_electric_potential.<tag>`. The mesh's diagnostics are those of
[`thermal.steady3d`](thermal_steady3d.md#keys), `I-THIN-LAYER` included. A material property the
type does not read, a `thermal_conductivity` for example, is reported as `I-UNUSED-PROPERTY`.

Equal fixed potentials are a valid problem with a trivial answer: the run solves with no current and
reports `I-NO-CURRENT` at `physics.<n>.prescribed_electric_potential`
(`Every fixed potential is 1 V: no current flows.`).

Refused, in words, with a code and a path. The refusals that `joule.steady3d` has for its electric
solve are the same here, with this type's name:

| Case | Code, path | Words |
|---|---|---|
| a key of the heat solve: `prescribed_temperature`, `inward_heat_flux`, `convection`, `initial_temperature`, `iteration` | `E-CONTRACT`, `physics.<n>.<key>` | `electric.steady3d solves the conduction only and takes no <key>; joule.steady3d solves the conduction and the heat` |
| `heat_source_density` | `E-CONTRACT`, `physics.<n>.heat_source_density` | `electric.steady3d solves the conduction only: it has no heat equation and takes no heat_source_density` |
| `thermal_conductivity` or `electrical_conductivity` on the physics entry | `E-CONTRACT` at the key | `… reads no thermal_conductivity`; `electric.steady3d takes electrical_conductivity from materials.<m>` |
| `inward_current`, `inward_current_density` | `E-KEY-UNKNOWN` at the key | not taken yet: every outer face without a fixed potential is electrically insulating |
| no `prescribed_electric_potential` | `E-KEY-MISSING`, `physics.<n>.prescribed_electric_potential` | `physics.<n> needs prescribed_electric_potential` |
| an empty `prescribed_electric_potential` | `E-KEY-MISSING`, `physics.<n>.prescribed_electric_potential` | `an electric conduction document needs a fixed potential on at least one outer face` |
| a boundary name the route does not have | `E-SELECTION-UNKNOWN`, `physics.<n>.prescribed_electric_potential.<name>` | the names the route has |
| a fixed potential on an inner face | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential.<name>` | `Fixed potential needs an outer face; a.z1 is inside.` |
| two fixed-potential names whose faces share a node (checked on the mesh, at the run) | `E-CONTRACT`, the second name | `z0 and left share nodes; choose faces that do not touch.` |
| a group of connected tetrahedra with no fixed potential (at the run) | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential` | `the connected group of regions b has no fixed potential.` |
| a material without `electrical_conductivity` | `E-PROPERTY-MISSING`, `materials.<m>.electrical_conductivity` | `Electrical conductivity is missing for rod; electric.steady3d needs it (an insulator takes a small positive value).` |
| a conductivity model or a temperature table (`linear_resistivity`, `"physmat:copper_vs_temperature"`) | `E-CONTRACT`, `materials.<m>.electrical_conductivity` | a conductivity model needs an evaluation temperature, which this type does not have |
| a conductivity of zero (at the solve) | `E-DOMAIN`, `physics.<n>` | `the electric.steady3d solve needs a finite positive value here (…); check the material values.` |
| a `2d` component | `E-CONTRACT`, `geometry.components.<c>.dimension` | `electric.steady3d takes a 3d component; 2d regions take electric.steady2d` |
| a study other than `{"type": "single"}` | `E-CONTRACT`, `study.type` | `study: electric.steady3d supports only {"type": "single"}` |
| `results.plots` true | `E-CONTRACT`, `results.plots` | `electric.steady3d is headless; plots=true is not supported` |
| more elements than `mesh.element_count_limit` | `E-MESH-ESTIMATE`, `mesh.element_count_limit` | as for `thermal.steady3d` |
| a document of another format (`"openphysics": "0.2"`) | `E-FORMAT`, `openphysics` | `electric.steady3d reads format 0.3 documents only ("openphysics": "0.3")` |

A solve that cannot use the document's values is refused at `physics.<n>` in the words of
[`joule.steady3d`](joule_steady3d.md#keys) with this type's name.

## Results

`summary.json` has `result_format` `electric.steady3d-result-v1` and `field_layout`
`electric3d-p1-node-tet-regions-v1`, with the shared envelope of format 0.3 results, `mesh_route`,
the regions (material, tetrahedra, volume, `electrical_conductivity`), the materials, the fixed
potentials as given, `current_sign` and `balance`, in value objects. With `preconditioner` given,
`solver` says what was `requested` and, for the `electric` solve, the `preconditioner` its iteration
used (null when it was factorized without one), `iterations` and `factorized`.

| Key | Unit | Meaning |
|---|---|---|
| `inward_current` | A | per fixed-potential name, positive into the model |
| `current_imbalance` | A | the sum of `inward_current` |
| `potential_difference`, `resistance` | V, Ω | with exactly two fixed-potential names only: ΔV = V(first) − V(second) in document order, R = ΔV / `inward_current`(first), left out when the two potentials are equal (no current flows) or that current is zero (an open circuit: the two names on bodies that do not touch) |
| `inward_electric_power` | W | Σ V_k I_k, the power the terminals supply |
| `joule_power` | W | ∫ J·E dV over the tetrahedra |
| `electric_power_imbalance` | W | `inward_electric_power` − `joule_power` |
| `minimum_electric_potential`, `maximum_electric_potential` | V | extremes over the nodes |

The names are those of the 3D kinds (`inward_current`), not the per-depth names of
[`electric.steady2d`](electric_joule.md).

`fields.npz` holds the electric arrays of `joule.steady3d`, under the same names, in the same order
and with the same types:

| Array | Shape | Unit | Location |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | nodes |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | — | tetrahedra |
| `electric_potential` | (N,) | V | nodes |
| `electric_field`, `current_density` | (T, 3) | V/m, A/m² | tetrahedron centroids |
| `electrical_conductivity`, `joule_power_density` | (T,) | S/m, W/m³ | tetrahedron centroids |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | fixed-potential nodes |

`simcase.export` does not take this layout yet (refused as an unsupported layout); read `fields.npz`.

## Validation

Pre-registered checks ES1 to ES7 (`tests/simcase/test_electric_steady3d_documents.py`), fixed before the type
was written and measured on Linux x86-64 (2026-12-30). The measured column is an observation; each
check's gate is its threshold:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| ES1 the arrays of `joule.steady3d` | five mesh routes (two extruded layers, two meshloom boxes, a via in a slab on the builder route, a coaxial annulus on the general curved route, a spherical shell on the builder route): this type against a `joule.steady3d` document with the same geometry, materials, potentials and mesh block; also with `preconditioner: "diagonal"`, on the two boxes (factorized) and on the two layers at 14,739 nodes (solved by iteration) | the ten saved arrays have the same SHA-256; the terminal currents, `joule_power` and `inward_electric_power` are equal as floats; with `preconditioner` the same `solver.electric` record | the same on all five and on both with `preconditioner` (1,147 iterations at 14,739 nodes) |
| ES2 the engine called directly | two extruded layers and the via in a slab: `simcase.run` against `solve_steady_electric_3d` called with the same arguments, and `solve_joule3d` on the built mesh and on its `mesh3d_from_arrays` read-back | the same SHA-256 of the arrays; the same summary without `timing` | the same |
| ES3 cases P1 holds exactly | a bar 0.05 × 0.05 × 0.2 m along z, 2 V: uniform (10 S/m, I = 0.25 A), two materials in series (0.12 m of 10 S/m and 0.08 m of 0.5 S/m) and two in parallel; extrude and meshloom routes (in parallel: meshloom), h = 0.02, 0.01 and 0.005 m | max nodal \|V_h − V\| / V₀ ≤ 1e-10, in series also on the interface; current density and Joule power density of every tetrahedron (each material's own, in series and in parallel), current, power and resistance ≤ 1e-9 relative | potential 3.2e-14, interface 9.8e-15, current density 2.3e-13, Joule power density 4.5e-13, current, power and resistance 1.8e-13 (the largest over the cases) |
| ES4 a spherical shell | a = 0.4 m, b = 1 m, 10 S/m, 1 V between the two spheres, builder route: V = V₀ (1/r − 1/b) / (1/a − 1/b), I = 4πσV₀ / (1/a − 1/b) = 83.7758 A; h = 0.2, 0.1 and 0.05 m (2,708, 18,753 and 144,919 tetrahedra) | the relative L2 error of V and the relative error of I decrease; the observed order of each on the last pair ≥ 1.5; I within 5e-3 at h = 0.05 m | L2 7.30e-2, 1.44e-2, 3.58e-3 (orders 2.34, 2.01); current 5.58e-2, 1.09e-2, 2.45e-3 (orders 2.35, 2.16) |
| ES5 refusals | the cases of the table above and an unknown key | the code, the path and the words | 26/26 |
| ES6 notes | the five routes of ES1: the notes of this type against those of the `joule.steady3d` run that belong to the conduction and to the mesh; equal potentials; a `thermal_conductivity` the type does not read | the same set of (code, path); no note of a heat solve; `I-NO-CURRENT` and `I-UNUSED-PROPERTY` | the same on all five |
| ES7 saved result | the uniform bar saved | four files; `physics_type`, `result_format` and `field_layout`; the keys of the summary and of `balance` in order; the ten arrays first in `fields.npz`; no `temperature` | as stated |

ES4 has no gate on the general curved route. The coaxial annulus of ES1 (a = 0.2 m, b = 1 m, 0.5 m
long, I = 2πσLV₀ / ln(b/a) = 19.5198 A) gave, at h = 0.2, 0.1 and 0.05 m, L2 errors 3.55e-2, 1.03e-2,
3.00e-3 (orders 1.78, 1.78) and current errors 2.30e-2, 8.48e-3, 2.50e-3 (orders 1.44, 1.76): below
second order on these sizes. The same orders were seen with `joule.steady3d`'s electric solve before
the type was written, which is why the shell on the builder route carries the gate.

The conduction itself, its terminal currents and its behaviour next to an insulator are validated
with [`joule.steady3d`](joule_steady3d.md#validation) (JH1 to JH5) and with
[the engine](../galerkin/electric_steady3d.md): by ES1 those results hold for this type.

## In a multiphysics document

The type is the electric member of [the chain on a 3D component](multiphysics_document.md#the-same-chain-on-a-3d-component):
its `joule_power_density` output, the watts per cubic metre of each tetrahedron, is carried to the
`heat_source_density` input of a `thermal.steady3d` entry on the same mesh. The entry is written and solved as
in a document of its own; `electric_potential` and `current_density` are saved and not coupled.

## Limits

- In a document of its own, constant conductivity only: one value per material. A σ(T) model needs a temperature. It is
  taken by [`joule.steady3d`](joule_steady3d.md#temperature-dependent-conductivity), and by this type when a
  [multiphysics document](multiphysics_document.md#a-conductivity-that-follows-the-temperature) gives it the temperature of a
  heat entry, or of a [conductor that a fluid cools](multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature).
- No terminal current or current density input: every outer face without a fixed potential is
  insulating. A fixed potential needs a group of faces that touches no other.
- Every region conducts: a material without `electrical_conductivity` is refused (an insulator
  takes a small positive value, within the conductivity ratios
  [`joule.steady3d` is checked for](joule_steady3d.md#limits)). In a multiphysics document that carries the heat to a
  `thermal.conjugate3d` entry, the fluids and such a material are left out of the solve instead
  ([there](multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools)).
- A refusal of the solve quotes galerkin's sentence as galerkin gives it; it may name the solver's
  arguments and regions rather than the document's paths and materials.
- Two sentences of the kind name Joule for this type as well. A stage function of the 2D optical workflow
  called on a document of this type (`simcase.build_mesh`, for example) is refused with `build_mesh is an EM 2D
  stage; use run(document) for joule.steady3d`; `run(document)` is the call for this type too. And when the
  document has no `results` block, `summary.json` and `simcase explain` give the reason of the default as
  `structural default of Joule documents`.
- `solve_joule3d` refuses a mesh of the other route. On the extrude route it also compares the mesh with the
  component's layers, as for `joule.steady3d` and the other 3D kinds: the box of the nodes, the region names, and
  each region's height and volume ([what is compared](thermal_steady3d.md#what-is-compared-with-the-document)).
  The mesh of a bar twice as long or of another length unit is refused with both values in SI, and one with
  other region names by name (`E-CONTRACT`). A mesh of the same box and slabs is taken whatever its element size. On the
  meshloom and builder routes a mesh of another body is refused too.
- On the general curved route the observed order was below two on the sizes tried (Validation above).
- The meshloom and builder routes are experimental, as for `thermal.steady3d`. Studio runs the type only as
  a physics of the 3D chain, and `simcase.export` refuses the layout.

### Conductors that meet along an edge or at a point

Two conductors that touch along an edge or at a point only, or one that comes back and meets itself so, have no area in common for a
current to pass. Linear elements share nodes there and let a current through all the same, and how much depends on the mesh. The run
then warns with `W-CONTACT-WITHOUT-AREA` at `physics.<name>.prescribed_electric_potential`, with the two regions and the place.
Do not use the currents and the power of such an answer: let the two overlap or share a face there, or leave a gap or an insulator
between them. Where a tenth of a terminal's current or less goes over the contact, the message says how much, and the currents and the power are off by no more
than about that share (on 40 bars with pads and bridges, by at most a tenth of it); the current density near the contact is not to be used then either. The answer itself is what it was without the warning. At a heat entry the same code speaks of
[heat that passes so](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point).

- At every node, and around every edge, the tetrahedra that hold it must be joined by faces that hold it too. A material that
  conducts less than both by more than a factor of 20 does not join them.
- Only a contact that a current goes over is told: more than 1 % of the current of a terminal that the conductors are joined with.
  At a node, what the tetrahedra of one side bring to the current balance is what came over from the other. Insulators that touch
  along an edge in a void pass 1e-12 of it, and two conductors at the same potentials nothing. On a bar with pads, a dead strip or a
  block along its edge, the bar's current was 0.2 to 0.3 % off at a share of 0.7 %, and 0.2 to 3 % off at 4 to 7 %.
- A terminal counts too. Where a conductor touches its end along an edge or at a point only, and the terminal's own face there is on
  something that conducts more than 20 times less, the elements let the conductor draw from it. What it draws is told as what goes over
  a contact is, with the conductor and the boundary: let the boundary take a face of the conductor there, or end before it.
- The measure is the smallest such terminal current, so a small circuit beside a large one counts by its own. A terminal with less
  than a millionth of the largest current is no measure: a contact in such a circuit can go unsaid.
- The factor of 20 comes from a case with an exact answer: two squares of a checkerboard between two electrodes conduct √(σ₁σ₂) times
  the thickness. The current came out too high by these shares (squares of 1 mm):

  | σ₁/σ₂ | 0.5 mm | 0.25 mm | 0.125 mm | 0.0625 mm | Warned |
  |---|---|---|---|---|---|
  | 3 | 2.2 % | 0.9 % | 0.4 % | 0.1 % | no |
  | 10 | 18 % | 10 % | 5.5 % | 3.1 % | no |
  | 20 | 41 % | 26 % | 16 % | 11 % | no |
  | 30 | 61 % | 41 % | 27 % | 19 % | yes |
  | 100 | 165 % | 121 % | 90 % | 70 % | yes |
  | 1e6 | 250 times | 204 times | 170 times | 146 times | yes |

  **No warning is no proof.** The review of this check found cases that are not told and are about twice as far off as the table
  says: with a factor of 19 on one side and a void on the other, 56 % and 34 % at 0.25 and 0.125 mm; with a factor of 5 so, 13 %
  and 6 %. Where conductors meet at a corner beside anything that conducts 5 times less, or a void, compare two meshes.
- `joule.steady3d` and the 3D chains of a [multiphysics document](multiphysics_document.md#the-same-chain-on-a-3d-component) warn in the
  same words, a loop once. Where the heat goes to a `thermal.conjugate3d` entry, such a document is refused.
- **In 2D**, in `electric.steady2d`, `joule.steady2d`, `joule.temperature2d` and the 2D chains of a multiphysics document, the triangles at
  a node must be joined by sides that hold it, and only points are such contacts. The factor of 20 and the 1 % hold there too. The same
  checkerboard, with squares of 1 mm on triangles, came out too high by:

  | σ₁/σ₂ (2D) | 0.5 mm | 0.25 mm | 0.125 mm | 0.0625 mm | Warned |
  |---|---|---|---|---|---|
  | 3 | 1.9 % | 0.7 % | 0.3 % | 0.1 % | no |
  | 5 | 5.5 % | 2.4 % | 1.3 % | 0.5 % | no |
  | 10 | 16 % | 8.9 % | 5.6 % | 2.7 % | no |
  | 20 | 38 % | 24 % | 17 % | 9.5 % | no |
  | 30 | 57 % | 38 % | 28 % | 17 % | yes |
  | 100 | 156 % | 114 % | 92 % | 66 % | yes |
  | 1e6 | 241 times | 196 times | 172 times | 142 times | yes |

  A bar with two lugs and a block at its corners was 0.1 % off at a share of 0.6 %, 0.3 % at 1.6 to 1.9 %, and 4.5 to 5.3 % at 23 to 28 %.
- **Through times**, in `joule.transient3d` and `thermoelectric.transient3d`, every interval with a current is looked at, with the
  conductivities and the current of that interval, and the largest share is told, once. An interval with the voltage off says nothing and
  hides nothing. Where the shares of the intervals differ by more than a tenth, the message names the worst one.
- **With the Seebeck effect**, in `thermoelectric.steady3d` and `thermoelectric.transient3d`, a temperature difference drives the current too,
  so terminals at the same voltage do not keep a contact silent. Where a current goes round in a body and through no terminal, the measure is
  the current that goes round. Nodes of an interface with a `contact` resistance are not looked at: a contact without area that lies on
  such an interface goes unsaid.
- **An edge of one element.** In 3D, a contact along an edge that is one element long has no node of its own to measure the crossing at.
  The smaller of the two currents that flow beside it stands for it, so such a contact can be told although little goes over. A finer mesh
  settles it.
- Studio's CAD studies [tell of it too](cad_document_v17.md#13-conductors-that-meet-without-an-area), where a body fills the space beside
  the contact. Across an empty space their current is 0, as it should be.
- **Other types.** The electroquasistatic documents, `flow.mhd_duct2d`, `thermal.mhd_duct2d` and the electrochemistry documents warn by the same judgement: see
  [electroquasistatic, liquid-metal and electrochemical currents](contact_without_area_currents.md).
- `accept` in the entry acknowledges it.

### A mesh too coarse for the current

Linear elements hold one current density each. Where the current turns around a corner, crowds into a narrow neck or spreads from a
small terminal, they cannot follow it: with given voltages the current and the power come out too high. The run then warns with
`W-CURRENT-RESOLUTION` at `mesh.element_size` when the resistance is more than about 2 % off by estimate. The message gives the
estimated error, the place where most of it is lost and the element size that would bring it down. Nothing is solved again and the
answer is what it was. `electric.steady2d`, `joule.steady2d`, `joule.steady3d` and the chains and loops of a multiphysics document
warn in the same way, a loop once.

- **How it is judged.** In the exact answer the current that leaves an element through a side enters the next one, and none leaves through an
  insulated side. In the solved one some is lost at every side. The sum of h j²/σ over that lost current j, with h the height of the
  elements on the side, divided by 4 times the Joule power, is the estimate. The 4 and the limit of 2.25 % were chosen on one set of random conductors
  and counted on another.
- **How well.** 650 random conductors with bends, necks, holes, layers, inclusions, tabs and up to three terminals, against the same mesh
  split evenly two to five times and extrapolated:

  | Check | Gate | 2D | 3D |
  |---|---|---|---|
  | power more than 5 % off: warned | 95 % or more | 46 of 46 | 39 of 39 |
  | power less than 1 % off: warned | 2 % or less | 0 of 148 | 0 of 117 |
  | between: warned | none set | 61 of 139 | 90 of 161 |

  For nine of ten the estimate was 0.7 to 1.3 times the true error. On the exact answers of a right-angled bend and of a neck
  (conformal maps) it was within a third of it.
- **The advised size.** 207 of the documents that warned were solved again with it: the error was then below 5 % in 201.
  It is for the whole mesh. A smaller `element_size` on the shape at the place, or a `mesh.controls` entry, costs less.
- **Too small at a corner between conductors.** Where two good conductors meet at a corner only and what lies beside them conducts up to 20 times less, as
  on the checkerboard above, the error falls far slower than elsewhere, and the estimate and the advised size fall short. The review found, on
  squares of 1 mm with one of them void, 7.3 % estimated for 36 % (a factor of 19, 0.125 mm), 3.7 % for 6.8 % (a factor of 10, 0.025 mm) and no warning
  at 3.1 and 4.4 % on finer meshes. Compare two meshes there.
- **Long elements.** On meshes made with elements 30 times longer along the current, the review saw warnings where the error was below 1 %; the meshers of
  these documents do not make such elements, and a rectangle with elements up to 20 times longer gave none.
- **More than two terminals.** The estimate is that of the whole power. The current of a small terminal beside a large one can be further off:
  in 31 of 84 such documents one was more than 5 % off, 24 % at most, and nothing was said.
- **Not seen:** the shape of a circle or a sphere that the mesh draws with straight sides (`W-CURVED-VOLUME`), and a voltage that changes
  between two terminals that touch. Where conductors meet without an area, `W-CONTACT-WITHOUT-AREA` stands alone.
- **Time:** at most 4 % of the solve, where the solve takes more than 0.1 s.
