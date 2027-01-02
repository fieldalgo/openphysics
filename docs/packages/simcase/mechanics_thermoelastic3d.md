# Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_thermoelastic3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](mechanics_thermoelastic3d_tutorial.md).

`mechanics.thermoelastic3d` solves steady heat conduction on one `3d` component of a version 1
geometry block, then small-strain thermoelasticity (isotropic or [orthotropic](#orthotropic-materials)
materials) on the same mesh with the solved nodal temperature. It is a thin kind, like [`thermal.steady3d`](thermal_steady3d.md): the
same geometry, mesh routes and heat keys, plus convection and heat flux on outer faces, the
material constants of [region thermoelasticity in 2D](mechanics2d.md#material-regions-and-named-boundaries)
and two kinds of supports. The solves are `galerkin.solve_steady_heat_3d` and
[`galerkin.solve_thermoelasticity_3d`](../galerkin/thermoelasticity3d.md). The coupling is
one-way: no mechanical feedback to heat. Studio's
[3D model](studio_3d.md#solid-mechanics-thermal-stress) builds and runs models of this
kind, and **File › Open** opens a JSON document of it there.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Via in a layer stack, thermal stress",
  "geometry": {"version": 1, "components": {"stack3d": {
    "dimension": "3d", "length_unit": "um",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [
      {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "substrate", "thickness": 2, "material": "silicon"},
        {"name": "oxide", "thickness": 1, "material": "silicon_dioxide"},
        {"name": "top", "thickness": 1, "material": "silicon"}]},
      {"name": "via", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 2, "zmax": 3,
       "material": "copper"}]}}},
  "materials": {
    "silicon": {"thermal_conductivity": "150 W/(m K)", "youngs_modulus": "170 GPa", "poisson_ratio": 0.28,
                "linear_expansion_coefficient": "2.6 ppm/K"},
    "silicon_dioxide": {"thermal_conductivity": "1.4 W/(m K)", "youngs_modulus": "70 GPa", "poisson_ratio": 0.17,
                        "linear_expansion_coefficient": "0.5 ppm/K"},
    "copper": {"thermal_conductivity": "400 W/(m K)", "youngs_modulus": "120 GPa", "poisson_ratio": 0.34,
               "linear_expansion_coefficient": "17 ppm/K"}},
  "physics": {"stress": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
    "prescribed_temperature": {"z0": "300 K"},
    "convection": {"z1": {"heat_transfer_coefficient": "1000 W/(m^2 K)", "ambient_temperature": "300 K"}},
    "heat_source_density": {"via": "1e15 W/m^3"},
    "supports": {"z0": "fixed", "x0": "roller", "y0": "roller"}}},
  "mesh": {"element_size": "40 um"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_stress.json"))
result.displacement, result.stress, result.von_mises_stress   # (N, 3) m, (T, 3, 3) Pa, (T,) Pa
result.summary()["reaction_force_by_support"]                 # {"z0": {"unit": "N", "values": [...]}, ...}
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

## Geometry and mesh

The geometry, the [mesh routes](thermal_steady3d.md#mesh-routes) (`meshine.extrude`, meshloom,
builder) and the boundary names are those of `thermal.steady3d`. A name is resolved by the same
[selector rules](geometry_document.md#selector-rules-frozen): a tag, a named boundary
selection, a provenance name or a feature id on the meshloom route; one of `z0`, `z1`, `left`,
`right`, `bottom`, `top` on the extrude route; a tag, an exterior part or a feature id on the
builder route. Every boundary key of this kind names outer faces only. An interior name is
refused in words, for example "A support needs an outer face; via.z0 is inside".

`simcase.build_thermal3d_mesh(document)` makes the mesh this kind solves on.
`simcase.solve_thermoelastic3d(doc, mesh)` solves on that mesh, or on its
[`mesh3d_from_arrays`](thermal_steady3d.md#on-an-existing-mesh) read-back. It returns the
result `simcase.run` returns, bit for bit, with no mesh time. A mesh of another route is
refused by name, and so is a mesh of another body than the component's ([what is compared](thermal_steady3d.md#what-is-compared-with-the-document)).

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.thermal_conductivity` | k > 0 of every region of material `m`: one value, or three [along the material axes](thermal_steady3d.md#conductivity-along-the-material-axes) |
| `materials.<m>.youngs_modulus` | E > 0, such as `"170 GPa"` |
| `materials.<m>.poisson_ratio` | a bare number, −1 < ν < 0.5 (both exclusive; outside is `E-DOMAIN`) |
| `materials.<m>.linear_expansion_coefficient` | finite and signed, such as `"17 ppm/K"` |
| `materials.<m>.orthotropic` | in place of the last three: [orthotropic materials](#orthotropic-materials) |
| `physics.<name>.material_axes` | `{region: {"axis_1": [x, y, z], "axis_2": [x, y, z]}}` of orthotropic regions and regions with three conductivities; absent: the global axes |
| `physics.<name>.stress_free_temperature` | required, an absolute temperature above 0 K: the temperature at which the body is free of thermal strain |
| `physics.<name>.prescribed_temperature` | `{boundary: temperature}`; may be absent when a positive convection coefficient anchors the temperature |
| `physics.<name>.inward_heat_flux` | `{boundary: W/m^2}`, **positive into the body** |
| `physics.<name>.convection` | `{boundary: {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}` |
| `physics.<name>.heat_source_density` | one value, or `{region: value}` over the meshed regions; absent: no source |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.element_order` | `1` (linear tetrahedra; the default when absent) or `2` (ten-node tetrahedra): [element order](#element-order) |
| `physics.<name>.preconditioner` | `"diagonal"` (the default when absent) or `"amg"`, for the iterations of both large solves: [large models](mechanics_elasticity3d.md#large-models-and-the-amg-preconditioner) |
| `physics.<name>.check_resolution` | `true` (default) or `false`: whether the [temperature check](#temperature-check) is made; `false` leaves one `I-HEAT-RESOLUTION-SKIPPED` line |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too stiff linear cells](../galerkin/stress_recovery.md#in-documents); `W-SMALL-STRAIN`, of [small-strain theory](mechanics_elasticity3d.md#small-strain-theory), likewise; `W-P2-THIN-PLATE`, of [ten-node tetrahedra too long for a thin plate](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending), likewise; `W-THERMAL-BUCKLING`, of [a thin part that buckles](#buckling-of-a-thin-part), likewise |
| `mesh.element_size` | required, as for `thermal.steady3d` |
| `mesh.element_type` | `"hexahedron"`: both stages on a grid of [hexahedra](mechanics_elasticity3d.md#hexahedra), of 8 or 27 nodes at `element_order` 1 or 2, which is then required |

Every used material gives all four constants, or the conductivity and an `orthotropic` record; a missing one is `E-PROPERTY-MISSING`, for
example "copper gives no thermal expansion coefficient". Library materials (`physmat:...`)
are refused by name: [copy their numbers](../../modeling/materials.md#put-a-library-material-into-a-document). The material constants on the physics
entry, `prescribed_displacement`, `traction`, `gauge_pressure`, `body_force_density`,
`gravitational_acceleration`, `force` and `plane` are refused by name: this kind takes no loads
yet, and the thermal strain is its only source of stress. `outward_heat_flux` is refused with
the inward rule; the mean and volumetric expansion coefficients are refused by name.

A flux or convection name that is a face tag of the mesh is passed to galerkin as that tag.
Any other name, such as `domain.z1`, is passed as its triangles under an internal tag on a
shallow copy of the mesh; the summary's `boundary_tags` list only the mesh's own tags. One name
in both `inward_heat_flux` and `convection` acts on its faces twice, and the two add. Before any
solve, with `thermal.transient3d`'s rules and words:
- the same name as a fixed temperature: "…: z0 has a fixed temperature; a heat flux cannot act on a
  fully prescribed-temperature face";
- faces a fixed temperature holds under another name: "…: z1 names faces that domain.z1 holds at a
  fixed temperature; a heat flux cannot act on a fully prescribed-temperature face";
- two flux or convection names on one face: "z1 and domain.z1 share faces; give each outer face one
  heat flux or convection key.";
  each `E-CONTRACT` at the name's path.
  The held refusal names the first fixed-temperature name, in document order, that holds one of the
  faces.
  The shared refusal names the first name read before it, heat-flux names in document order and then
  convection names, so a document that lists convection first still gets the flux name. A name that
  selects no mesh face is refused with
  `E-SELECTION-UNKNOWN` at its path, printed once: "physics.s.convection.z0: selects no mesh face
  (E-SELECTION-UNKNOWN)". These checks are `simcase.thermal3d_natural`'s, the same as
  `thermal.transient3d` and `joule.steady3d` use.

An outer face with no thermal condition is insulated and is
reported once as `I-DEFAULT-BOUNDARY` at `physics.<name>.inward_heat_flux.<tag>`.

## Orthotropic materials

This kind, [`mechanics.elasticity3d`](mechanics_elasticity3d.md) and
[`mechanics.hygrothermal3d`](moisture3d.md) take a material whose stiffness and expansion
differ along three perpendicular axes 1, 2, 3, such as a carbon-fibre ply. A [0/90] laminate of one material:

```json
{
  "openphysics": "0.3",
  "name": "Cross-ply laminate, cooled by 100 K",
  "geometry": {"version": 1, "components": {"laminate": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2},
    "background": {"material": null},
    "features": [{"name": "plies", "type": "layers", "z0": 0, "layers": [
      {"name": "lower", "thickness": 1, "material": "cfrp", "region": "ply_0"},
      {"name": "upper", "thickness": 1, "material": "cfrp", "region": "ply_90"}]}]}}},
  "materials": {"cfrp": {"thermal_conductivity": "1 W/(m K)", "orthotropic": {
    "youngs_modulus": ["140 GPa", "10 GPa", "10 GPa"],
    "poisson_ratio": [0.3, 0.3, 0.45],
    "shear_modulus": ["5 GPa", "5 GPa", "3.4 GPa"],
    "linear_expansion_coefficient": ["0.5 ppm/K", "30 ppm/K", "30 ppm/K"]}}},
  "physics": {"stress": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "393 K",
    "prescribed_temperature": {"z0": "293 K"},
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "material_axes": {"ply_90": {"axis_1": [0, 1, 0], "axis_2": [-1, 0, 0]}}}},
  "mesh": {"element_size": "1 mm"}
}
```

- **The record** gives E₁, E₂, E₃; ν₁₂, ν₁₃, ν₂₃; G₁₂, G₁₃, G₂₃; and α₁, α₂, α₃. ν₁₂ is the contraction along axis 2
  under tension along axis 1, so ν₁₂/E₁ = ν₂₁/E₂. A data sheet's ν₂₁ is not ν₁₂. A ratio may exceed 0.5; it must satisfy
  |ν_ij| < √(E_i/E_j) and leave the strain energy positive, else `E-DOMAIN`. The expansion is required by this kind and
  is not used by `mechanics.elasticity3d` (`I-UNUSED-PROPERTY`). `thermal_conductivity` stays outside
  the record: one value, or three along the same axes.
- **The axes** are given per region: `axis_1` and `axis_2` are global directions of any length, and axis 3 is their
  cross product. They must be perpendicular (cosine at most 1e-9); a skew pair is refused, not corrected. Regions
  without an entry use the global x, y, z, noted once as `I-DEFAULT-AXES`.
- **Regions.** Layers of one material are one region, named by the material. To turn them separately, give each layer
  its own `region`, as above.
- **From a unit cell.** `simcase material` writes the record of a microstructure from the result of a
  [3D homogenization document](homogenization.md#use-the-result-as-a-material), with the expansion and the conductivity if the
  cell's materials gave them.
- **Mixed models.** Isotropic and orthotropic materials may be used together. One material gives isotropic constants or
  the record, not both.
- **Refused before any solve**, by name: a record without three values per property (two-value records are the plies of
  [plates and shells](mechanics_shell.md)); axes for a region that does not exist or is isotropic (one conductivity, too); an `orthotropic`
  record in any other 3D kind (modes, prestressed modes (`prestressed_modes3d`), rotating modes (`rotating_modes3d`),
  harmonic, transient, buckling, contact, plasticity, hyperelasticity, topology, transient thermal stress).
- **von Mises stress** is a measure for isotropic materials and does not judge the failure of an orthotropic one. The
  summary of a run with such regions says so (`von_mises_note`) and lists the axes it used (`material_axes`). `stress`
  holds global components; this release reports none on the material axes.
- A general anisotropic stiffness (a (6, 6) matrix) is available from
  [Python](../galerkin/anisotropic_elasticity3d.md) only.
  [Studio](studio_3d.md#moisture-swelling-and-orthotropic-materials) makes, edits and runs orthotropic materials and
  their axes.

## Supports

- `"fixed"` holds all three displacement components of every node of the boundary at zero.
- `"roller"` holds the normal component at zero. It is taken only on one plane face normal to
  x, y or z, decided on the mesh; anything else is refused in words: "a roller needs one plane
  face normal to x, y or z; ball.surface is not one".
- A support that selects no mesh face is refused with `E-SELECTION-UNKNOWN` at its path, printed
  once: "physics.stress.supports.x0: selects no mesh face (E-SELECTION-UNKNOWN)".
- An outer face with no support is traction free and is reported once as `I-DEFAULT-BOUNDARY`
  at `physics.<name>.supports.<tag>`. A tag counts as supported (or, for heat, as having a
  condition) when its faces lie within the faces the supports (or the heat conditions) select,
  whatever name selects them: `domain.z0` covers `z0`. A tag only some of whose faces are selected
  gets "boundary 'z0' is partly supported: 1 of 2 faces have no support; they are traction free"
  (for heat: "… is partly insulated: n of m faces have no thermal condition"), as `patch.z0` gives
  for `z0` in TS5. The faces are counted by `simcase.thermal3d.default_boundaries`, which only this
  kind calls today. The 3D heat kinds still compare tags by name: the same face named `domain.z0` is
  reported insulated by `thermal.steady3d` and not by this kind.
- A node held by two supports keeps each held component once. Its reaction is split between them:
  [reaction force per support](#reaction-force-per-support).

**Rigid-motion rule.** After meshing and before any solve, the supports must hold the mesh
against every free motion, counted exactly. A part joined by shared tetrahedron faces moves only
rigidly when unloaded: three translations and three rotations. A part alone is held when those six
have rank 6 at the held (node, component) pairs. Parts that meet only along an edge or at a point
share those nodes' displacement but can turn about the edge or the point, so their motions are
counted together: six per part, tied at every shared node, held when the rank is six times the
number of parts. Supports that leave a motion free are refused with `E-CONTRACT` at
`physics.<name>.supports`:
- "Supports leave stack3d free to move or turn in 3 independent ways (translation along x and y;
  rotation about z); fix one face, or add rollers on three faces, normal to x, y and z."
- "Supports leave stack3d free to move or turn in 1 independent way (translation along y); hold one face along y, with a
  roller on a face normal to it." when only translations are free.
- "Supports leave c free to move or turn in 1 independent way (rotation about z): parts of it meet
  only along an edge or at a point; join them by a face, or support each part." when parts meet only along an edge or
  at a point.

The number is how many independent motions are free: six for each face-connected part, less the
rank the rule computes (3 for one roller on z0, 1 for rollers on z0 and x0, 1 for two cubes meeting
at an edge, 4 for three meeting at an edge and a point). The brackets name them. A rotation is named by the
direction of its axis, which may pass anywhere; parts of one body share one list, so it can hold fewer names than the
number counts. A direction off the axes is written as a unit vector, such as "rotation about (0.707, 0.707, 0)".

The name is the component's. When the mesh holds several separate bodies (no shared node joins
them), the loose one is named by its regions, or on the extrude route by its layers: "Supports
leave membrane, a separate body of c, free to move or turn in 6 independent ways (translation along x, y and z;
rotation about x, y and z); fix one of its faces, or add rollers on three of its faces, normal to x, y and z." One fixed face, or rollers on three faces normal to x,
y and z, hold a box. The check took 0.19 s on Studio's card 1 at 10 µm, 129,462 tetrahedra (an
AVX-512 Xeon, Python 3.12, one BLAS thread, 2026-12-01).

**Temperature of each body.** After the rigid-motion rule and before any solve, every separate
body must have its temperature set: a node of a `prescribed_temperature`, or a face of a
`convection` with a positive coefficient. A body with neither is refused with `E-CONTRACT` at
`physics.<name>.prescribed_temperature`, named as above: "physics.s.prescribed_temperature:
membrane is a separate body with no fixed temperature and no convection, so its temperature is not
set; give one of its faces a prescribed_temperature or a convection, or join it by a face to a body
that has one." Several such bodies are named in one message. The check is
`simcase.thermal3d.check_anchors` (bodies found by `simcase.thermal3d.unanchored_bodies`); `thermal.steady3d`
and `joule.steady3d` call the same check with the same words.

**After the solve** the largest out-of-balance force at a free component must be at most 1e-8 of
the thermal load's nodal force scale (the largest 3Kα|T − T₀|V^(2/3) over the tetrahedra). The
rigid-motion rule, exact and before the solve, is what refuses free motions; this backstop catches
a solve that failed numerically. It does not detect a singular system on every BLAS core: with the
rank rule switched off, the edge-contact document's singular stiffness is refused at a free
residual of 0.47 of the load on OpenBLAS's default (SkylakeX) core, and solved to 3.5e-14 with a
result returned on its Haswell and Zen cores (an AVX-512 Xeon, 2026-12-01). A larger residual is
refused with `E-CONTRACT` at `physics.<name>`: "physics.s: the elastic system
is too ill-conditioned to solve accurately (free residual 3.98e-07 of the load); the supports hold
the body. A part much longer than it is thick, or very thin layers, cause this: make the part
shorter or thicker, or its layers thicker." With no thermal load (T = T₀ everywhere, or α = 0 in
every region) the scale is 0, u = 0 is returned, and the free residual must be exactly 0. The
denominator was fixed after the validation documents' ratios were seen: at most 3.8e-12 for those
documents. Slender parts come much closer to the line (Limitations).

**Checking supports without a solve.** Both functions take the document and a mesh as
`solve_thermoelastic3d` does: `build_thermal3d_mesh`'s result, or its `mesh3d_from_arrays`
read-back. Neither solves anything.

- `simcase.thermoelastic3d_supports(document, mesh)` returns the components each support holds,
  by support key in document order. A fixed support holds `("x", "y", "z")`; a roller holds its
  face normal, such as `("x",)`. It refuses a support that selects no face, and a roller that is
  not one plane face normal to x, y or z, with `run`'s code, path and words.
- `simcase.check_thermoelastic3d_supports(document, mesh)` refuses a mesh over the size bound
  (see Limitations), everything the first does, and the rigid-motion rule above, with `run`'s
  code, path and words. It returns `None` when they pass. `run` refuses one more thing before the
  solve that this check does not: a body whose temperature nothing sets (above).

```python
built = simcase.build_thermal3d_mesh(doc)
simcase.thermoelastic3d_supports(doc, built)       # {'z0': ('x', 'y', 'z'), 'x0': ('x',), 'y0': ('y',)}
simcase.check_thermoelastic3d_supports(doc, built) # None, or DocumentError as run raises it
```

### Reaction force per support

`reaction_force_by_support` (and `result.reaction_force_by_support()`) gives one force vector per
support, in the document's key order. Two supports hold the same (node, component) where their faces
meet and both hold that component: two fixed supports at their shared edge, a fixed support and a
roller in the roller's normal, or two rollers on one plane (a face split by features). The values do
not depend on the key order.

- **Each component is read on its own**, over the supports that hold it.
- **A support that shares no held pair with another** gets the nodal reaction summed over its nodes:
  the force through its own faces as the discrete solution carries it. It is exact where the stress
  is uniform (C1, C3 below).
- **Supports that share pairs** are read through the consistent boundary traction, the same rule as
  the [heat rate per fixed-temperature name](thermal_steady3d.md#heat-rate-per-fixed-temperature-name).
  For each component, the traction field t, linear on each boundary triangle of those supports, is
  the one whose boundary mass matrix gives the nodal reaction (M t = r). Each support gets t
  integrated over its own faces. The nodal reactions alone do not say how a shared node's force
  divides between two faces; t divides it by where on the faces the force acts.
- **The sum is exact.** Over all supports it is the total reaction, which balances the loads (zero
  for thermal strain alone). A face that two supports both select counts under each.

**Before result format v3.** Results before v3 (`mechanics.thermoelastic3d-result-v2` and `-v1`)
counted a shared pair once, under the support that comes first in `supports`; the other support got
none of it. Swapping the keys moved exactly the shared pairs' reaction. Unlike the heat rate at a
convex edge, the traction does not vanish at the shared edge, so that reaction fell only about as h.
A v2 summary keeps those values; run the document again for the current ones. The `reaction_sign`
text names the rule.

### How large

`studies/thermoelastic3d_shared_node_support_reactions.py` reruns every case (Linux, one core,
2026-12-04; about 30 s). Each case is a unit cube of one material (E = 100 GPa, ν = 0.3, α = 10 ppm/K)
on the meshloom route, 100 K over its stress-free temperature and no other load. Forces are in units
of F0 = E α ΔT × 1 m² = 1e8 N. "Now" is the value the run reports; it is equal in both key orders, to
the last bit, in every case. "Before v3" gives the earlier rule with the support's key first or
second.

| Case | h (m), tetrahedra | Support, component | Reference | Now | Before v3: key first | Key second |
|---|---|---|---|---|---|---|
| P: `z0` split by two box features into `pad.z0` (x < 0.5) and `rest.z0`, both rollers, with rollers on `z1`, `x0`, `y0`; σzz = −E α ΔT exactly | 0.25, 588 | `pad.z0`, z | 0.5 | 0.5 (error 2e-16) | 0.6074 | 0.3934 |
| | 0.125, 3,624 | | | 0.5 (2e-15) | 0.5485 | 0.4517 |
| | 0.0625, 25,040 | | | 0.5 (0) | 0.5242 | 0.4765 |
| S: `x0` and `z0` fixed; no closed form (by symmetry x0's Fx = z0's Fz) | 0.25, 506 | `x0`, x | — | 0.7305 | 0.7986 | 0.5920 |
| | 0.125, 3,349 | | | 0.7054 | 0.7410 | 0.6334 |
| | 0.0625, 22,642 | | | 0.6984 | 0.7180 | 0.6592 |
| D: `z0` fixed, `x0` and `y0` rollers (the pattern of the example above); no closed form | 0.25, 506 | `x0`, x | — | 0.4249 | 0.4697 | 0.3441 |
| | 0.125, 3,349 | | | 0.4282 | 0.4501 | 0.3842 |
| | 0.0625, 22,642 | | | 0.4303 | 0.4406 | 0.4081 |
| C1: rollers on `x0`, `x1` (x), `y0`, `z0`: no shared pair; σxx = −E α ΔT | 0.25, both orders | `x0`, x | 1 | 1 (error 8e-16) | the same | the same |
| C2: no temperature rise | 0.25 | every support | 0 | 0 | 0 | 0 |
| C3: P with `z0` as one roller | 0.25 | `z0`, z | 1 | 1 (error 2e-16) | the same | — |

- The sum over the supports was within 5e-15 F0 of zero in every case.
- In P, where the stress is uniform, the current value is exact at every size. The rule before v3
  read each half 21 %, 9.7 % and 4.8 % off; the shared reaction fell with observed order 1.14 and
  1.02.
- In S and D the current value lay between the two earlier values at every size. The two earlier
  values were still 0.059 (S) and 0.033 F0 (D) apart at h = 0.0625 m.
- The study also reports the shared reaction halved between the supports, an order-free rule for
  comparison: in P it is up to 4e-4 F0 off per half, and in S it gave 0.6953, 0.6872, 0.6886. It is not
  what the run reports.

These are the measured cases; the error at other geometries and meshes is not known from them.

**Convergence in S and D.** `--convergence` runs S and D at eleven sizes from 0.25 to 0.035 m (up to
23,383 nodes) and, up to 0.0625 m, an independent scikit-fem P2 solution on the same tetrahedra (the
`crosscheck` extra of galerkin). x0 Fx / F0:

| h (m) | 0.25 | 0.125 | 0.0625 | 0.05 | 0.04 | 0.035 |
|---|---|---|---|---|---|---|
| D, current value | 0.4249 | 0.4282 | 0.4303 | 0.4312 | 0.4316 | 0.4315 |
| D, P2 −∫σxx dA over x0 | 0.4436 | 0.4366 | 0.4348 | — | — | — |
| D, P2 reaction, shared x dofs under z0 / under x0 | 0.3997 / 0.4401 | 0.4154 / 0.4359 | 0.4241 / 0.4346 | — | — | — |
| S, current value | 0.7305 | 0.7054 | 0.6984 | 0.6984 | 0.6973 | 0.6966 |
| S, P2 reaction, shared x dofs under z0 / under x0 | 0.6459 / 0.7204 | 0.6669 / 0.7048 | 0.6801 / 0.6999 | — | — | — |

- D: from 0.2 to 0.0625 m the value moved between 0.4282 and 0.4306 with no trend, so the observed
  order 0.65 that three sizes gave earlier on this page described that scatter, not a rate. From
  0.05 m on it stayed within 2e-4 F0 of 0.4314. The P2 stress integral, which uses no split rule,
  approached from above and was 0.4348 at 0.0625 m, still falling; the finest current value is
  0.8 % below it, and the value at 0.0625 m 1.0 %.
- The shared edge is not where D is hard. The rollers on x0 and y0 are mirror planes: mirrored, D is
  a 2 × 2 × 1 box with a fixed bottom, and the edge where z0 meets x0 lies inside that flat fixed
  face, where the traction is smooth and z0's x traction is 0 at x = 0. z0's x force on the strip
  x ∈ [0, 0.125] fell from 0.047 to 0.0011 F0, about as h². z0's x traction is largest near x1, where
  the fixed bottom meets a free face and the stress is singular: the last eighth, x ∈ [0.875, 1],
  carried 39 % of the force at 0.035 m. There the force moved between strips by up to 0.1 F0 over the
  sizes while x0's total moved by 0.007 F0.
- S: the value fell by 0.034 F0 over the sizes and by 0.0018 F0 from 0.0625 to 0.035 m; at 0.0625 m it
  lay inside the P2 bracket. Both of S's supports are fixed faces that meet free faces. The stress
  integral over a fixed face did not converge usefully there (P2 0.882 to 0.743, P1 1.26 to 0.86), so S
  has no split-free reference here; its x0 Fx is known to a few percent.

**Reading one support's force.** The sum over the supports is exact. One support's force is the
discrete solution's force through its faces, with that solution's error, which is largest where a
fixed face meets a free face; refine the mesh there to check it. The key order does not matter. A
value from a v2 or v1 summary may carry a shared edge's force under one support; compare it with a
current run.

`tests/simcase/test_thermoelastic3d_shared_node_support_reactions.py` holds the rule:
- the sum, and both orders equal to the last bit;
- a support with no shared pair equal to its nodal sum;
- P exact at two sizes;
- S and D between the two earlier values, with a shrinking change between three sizes;
- C1–C3.

`tests/simcase/test_mechanics_thermoelastic3d.py` (TS1) checks the split against an independent dense
computation.

## Element order

`element_order: 2` solves both stages on ten-node tetrahedra: the same mesh, lifted once to galerkin's
straight-sided `QuadraticMesh3D` (the mesh nodes, then one node per edge). The heat stage is
`galerkin.solve_steady_heat_3d(..., element_order=2)`; the solid is `galerkin.solve_thermoelasticity_3d` on the
`QuadraticMesh3D` with the temperature of every ten-node dof, so the thermal strain varies quadratically inside a
tetrahedron. Absent or `1`, the run is the linear one, unchanged to the bit.

- **Every dof of a face is held.** A fixed temperature holds every vertex and edge node of its faces, and a
  support every vertex and edge node of its faces in the components it holds. Holding only the vertices, as a
  linear run does, would leave the edge nodes between them free.
- The rigid-motion rule, the temperature of each body and the other checks before the solve are the linear run's,
  on the same faces.
- **Reaction per support and heat rate per name** follow the [linear rule](#reaction-force-per-support) on the
  ten-node reaction: a support (or name) that shares no held dof with another gets the reaction summed over the
  dofs of its faces; supports that share dofs are read through the consistent boundary traction, now the six-node
  field on their faces whose boundary mass matrix gives the reaction. The sum over the supports is the total, and
  the key order changes no bit.
- **Results**: layout `thermoelastic3d-p2-node-tet-regions-v1`. The node arrays of `fields.npz` (`node_coordinates`,
  `temperature`, the heat rates, `displacement`, the forces, `thermal_prescribed_node_ids`) hold every ten-node dof;
  `tetrahedra` is (T, 10), vertices first, then the edges (v0 v1), (v1 v2), (v2 v0), (v0 v3), (v1 v3), (v2 v3);
  `strain` and `stress` are galerkin's volume means per tetrahedron and `heat_flux` is −k grad T at each centroid.
  The summary adds `element_order` (echoed whenever the document gives it, `1` included) and `mesh.quadratic_nodes`;
  `minimum_temperature` and `maximum_temperature` are over every dof.
- **Size**: counted in ten-node unknowns, 3 × every dof, by the [rule of the linear bounds](#limitations) on the
  compact cube solved with ten-node tetrahedra (Limitations). A ten-node mesh has about seven to eight times the
  dofs of its vertices, so a mesh that runs at `1` can be refused at `2`: "mesh.element_size: 362,595 ten-node dofs × 3 = 1,087,785 displacement unknowns at element_order 2; the limit
  is 820,000. Use a larger mesh.element_size or element_order 1; …" (the 10 mm cube at 0.27 mm).

## Run

The runner meshes once. It resolves the supports and checks the rigid-motion rule, then solves
`galerkin.solve_steady_heat_3d`. Conductivity comes by region, the prescribed nodes come in
node order, and flux and convection on face tags. The nodal temperature then goes to
`galerkin.solve_thermoelasticity_3d` with E, ν and α by region, the stress-free temperature
and `prescribed_displacement = {(node, component): 0.0}` sorted. A document run and these
direct calls give byte-identical arrays.

A steady temperature below 0 K (for example, a strong outward flux) stops the run after the heat
solve and before the elastic one, with `E-DOMAIN` at `physics.<name>`: "physics.<name>: the steady
temperature falls to … K, below 0 K; check the heat flux, sources and convection".

Nothing out of floating-point range is returned. A steady temperature that is not finite is refused
after the heat solve ("physics.<name>: the steady temperature is not finite; check the heat flux,
sources and convection"); a thermal strain, displacement, strain, stress, von Mises stress or
reaction that is not finite is refused before or after the elastic solve ("physics.<name>: the
thermal strain or the elastic solve is not finite; check linear_expansion_coefficient,
youngs_modulus and the temperatures"), each with `E-DOMAIN` at `physics.<name>`. Any other refusal
of the heat or elastic solver reaches `run` with `E-CONTRACT` at `physics.<name>` and the solver's own
sentence: "physics.stress: the steady heat solve failed: heat solve failed the normalized heat balance
tolerance" (a thermal conductivity of 1e300 W/(m K) on the card), or "… the elastic solve failed: …".

## Temperature check

At `element_order` 1 the steady heat solve gets the checks of [`thermal.steady3d`](thermal_steady3d.md#mesh-check), with the
same limits and sentences: `W-SOURCE-RESOLUTION` where a heat source bends the temperature within one element,
`W-CONVECTION-CORNER`, and `W-HEAT-RESOLUTION`, which solves the heat again on the same mesh with quadratic elements and
compares the highest and lowest temperature of the whole part and of each region. The displacement and stress of the run come
from that temperature: where it warns, they are off as well, by an amount it does not give. Refine where it says and run again.
The checks change no array of the result, bit for bit, and the solve time leaves them out.

- **Bodies that meet along an edge or at a point only** let heat through that depends on the mesh; `W-CONTACT-WITHOUT-AREA` [tells of it](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point).
- `check_resolution: false` turns `W-HEAT-RESOLUTION` off with one `I-HEAT-RESOLUTION-SKIPPED` line. Above 90,000 tetrahedra
  it leaves `W-CHECK-FAILED`, and a conductivity along material axes is not compared, as in `thermal.steady3d`.
- Not made at `element_order: 2` (its heat solve is quadratic already), on hexahedra, or where a coupling gives the
  temperature (the entry that solved it has its checks).
- Judged on 200 random plates with fins, chips on plates and layer stacks (seed 130, 2027-01-02), against the same document
  on meshes refined twice and four times: of 73 runs whose temperature was more than 5 % off, 72 now warn (41 by
  `W-HEAT-RESOLUTION`, 31 by `W-SOURCE-RESOLUTION`); one is missed, a chip whose lowest temperature is 8.3 % of its rise
  low. None of 45 runs judged within 2 % gets `W-HEAT-RESOLUTION`. `W-SOURCE-RESOLUTION`, which had no criterion, came on 2 of
  the 45; in one, the temperature inside a layer was 25 % of the span low ([limitations](#limitations)). Result arrays were the same bits
  in all 200.
- Of the runs whose displacement or stress was more than 5 % off with no warning of the solid, 15 of 69 had a wrong
  temperature and now warn; 35 had one judged right, and still get no warning ([limitations](#limitations)).
- The check took a median 13 % of the run, at most 120 MB.
- The time limit of 1.5 times the run is registered, not met: 1 run of 200, measured under load, took 2.2 times.
- Timed alone afterwards, that run took 0.22 to 0.39 times.

## Results

The result format is `mechanics.thermoelastic3d-result-v3` (v2 before shared support pairs were split: [reaction force per support](#reaction-force-per-support); v1 before shared heat edges were split: [3D steady heat](thermal_steady3d.md#heat-rate-per-fixed-temperature-name)), layout
`thermoelastic3d-p1-node-tet-regions-v1`. `summary.json` has the envelope, field maps, route,
regions, materials and mesh of `thermal.steady3d`, the echoed inputs (`stress_free_temperature`,
`prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`, `supports`)
and these values:

| Summary key | Meaning |
|---|---|
| `minimum_temperature`, `maximum_temperature`, `minimum_thermal_conductivity`, `maximum_thermal_conductivity`, `generated_heat_rate`, `outward_reaction_heat_rate`, `reaction_heat_rate_by_boundary` | as in `thermal.steady3d` ([a name that shares an edge with another](thermal_steady3d.md#heat-rate-per-fixed-temperature-name)) |
| `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | W out of the body through the flux and convection faces |
| `heat_rate_imbalance`, `relative_conservation_residual` | the heat balance with flux and convection included (the residual can exceed 1e-10 on a large mesh: [the rounding floor](../galerkin/thermal3d.md)) |
| `thermal_prescribed_nodes`, `prescribed_dofs` | the number of nodes held at a fixed temperature (`thermal_prescribed_node_ids`), and of (node, component) pairs held for the solid (`prescribed_node_ids`, `prescribed_components`) |
| `maximum_displacement`, `maximum_displacement_node`, `maximum_displacement_position` | the largest nodal \|u\| (m), its node (the first on ties) and its position (m) |
| `maximum_von_mises_stress_by_region` | the largest per-tetrahedron von Mises stress of each region (Pa) |
| `reaction_force_by_support` | `{support: {"unit": "N", "values": [Fx, Fy, Fz]}}`, the force the support exerts on the body; the supports add up to `reaction_force` |
| `reaction_moment_by_support` | `{support: {"moment": {"unit": "N m", …}, "about": {"unit": "m", …}}}`: the moment of the support's traction about the centroid of its faces, `about`; with the forces it balances the loads about any point |
| `reaction_sign` | the sign convention, in words: "reaction_force: force the support exerts on the body, positive along each axis; a prescribed (node, component) that two supports hold is split between them by the consistent boundary traction" |
| `reaction_force`, `force_imbalance`, `maximum_residual_force` | the total reaction, applied plus reaction force, and the largest free residual (N) |
| `rounding` | `checked`, and how far rounding can still have moved the displacement and the strain, relative ([rounding in slender bodies](../galerkin/elasticity3d.md#rounding-in-slender-bodies)); the numbers are null when `checked` is false, and the printed report says so |

`fields.npz` holds:

- the mesh: `node_coordinates`, `tetrahedra`, `tetrahedron_regions`;
- the heat stage: `temperature`, `heat_flux`, the heat rates `generated_heat_rate`,
  `reaction_heat_rate`, `residual_heat_rate`, `outward_prescribed_heat_rate`,
  `outward_convective_heat_rate`, and `thermal_prescribed_node_ids` with
  `prescribed_temperature`;
- the solid: `displacement` (N, 3), the total `strain` and `stress` (T, 3, 3) as galerkin returns
  them (tensor shear, tensile positive), `von_mises_stress` (T,), and the forces
  `applied_force`, `reaction_force`, `residual_force` (N, 3);
- the held components: `prescribed_node_ids` and `prescribed_components`.

Export to other formats refuses this layout as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_mechanics_thermoelastic3d.py` holds the checks fixed before implementation:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| TS1 | The document above (`model3d-via-stack.json`, the 3D view card "Via in a layer stack, version 1 geometry", plus solid mechanics, 1132 tetrahedra on the meshloom route) through `simcase.run`, against the heat solve and `solve_thermoelasticity_3d` called directly; also through `solve_thermoelastic3d` on the `mesh3d_from_arrays` read-back | SHA-256 of u, σ and the reactions identical | identical |
| TS2 | One material, uniform 350 K, stress free at 300 K, rollers on x0, y0 and z0 (3-2-1), on the extrude, meshloom and builder routes, against u = αΔT(x − x₀) | \|u − u_ref\| ≤ 1e-10 relative, \|σ\| ≤ 1e-6·EαΔT | about 2e-15 and 7e-15 |
| TS3 | The [powered bar](../galerkin/electrothermomechanical_3d.md) with its source Q = 1000 W/m³ given directly (bar along z, k = 2 W/(m K), z0 at 300 K, z1 convecting at h = 20 W/(m² K)), ν = 0, rollers on both ends and the four sides, at 50, 25 and 12.5 mm, against σ = E(ε − αθ I) with ε_zz = α(θ − mean θ) and the end forces ±Eα·mean θ·A = ±7 kN | at the finest size: σ ≤ 15 %, u ≤ 5 %, end forces ≤ 3 %, decreasing | σ 22.3, 12.0, 6.2 %; u 3.2, 0.88, 0.18 %; forces 3.1, 0.77, 0.19 % |
| TS4 | Four support sets that free a translation or a rotation: a roller on z0; rollers on z0 and x0; rollers on the four sides; rollers on both ends. Also a material without `linear_expansion_coefficient` and ν ∈ {0.5, −1, 0.7, −1.5} | refused in words before any solve | 4/4, and both refusals |
| TS6 | A 10 mm steel cube (E 200 GPa, ν 0.3, α 12 ppm/K) at a uniform 350 K, stress free at 300 K, rollers on x0, x1, y0, y1 and z0, on the extrude and meshloom routes, against σ_xx = σ_yy = −EαΔT/(1 − ν), σ_zz = 0, ε_zz = αΔT(1 + ν)/(1 − ν), von Mises EαΔT/(1 − ν) and the reactions ±\|σ_xx\|A | each ≤ 1e-9 relative | ≤ 9.5e-15 |

The errors are normalized as in the galerkin powered-bar test: by \|σ_zz\| = 2.8 MPa, by the
peak axial displacement, and by the end force.

### Ten-node tetrahedra (element_order 2)

Registered before the implementation (2026-12-15); `tests/simcase/test_mechanics_thermoelastic3d_p2.py` and
`tests/simcase/test_crosscheck_skfem_thermoelastic3d_p2.py` hold them, and `studies/thermoelastic3d_p2.py` the
three too large for a test file. A registered gate that was not met is printed by the test with its value, not
asserted, and listed below with its number.

**Case L** (closed form). A box of layers along z, 2 mm wide: L1 one steel layer (k 50 W/(m K), E 200 GPa,
ν 0.3, α 12 ppm/K) 4 mm tall with a uniform source of 2e8 W/m³; L3 three 1 mm layers (E 170, 5 and 120 GPa,
ν 0.28, 0.35 and 0.34, α 2.6, 50 and 17 ppm/K, k 150, 0.3 and 400 W/(m K)) with 5e7 W/m³ in the middle one.
T = 300 K on z0, convection 2000 W/(m² K) to 300 K on z1, stress free at 300 K, rollers on x0, x1, y0, y1 and z0.
Then θ = T − 300 K is piecewise quadratic in z, u_x = u_y = 0, σ_xx = σ_yy = −Eαθ/(1 − ν), σ_zz = 0,
u_z = ∫ αθ(1 + ν)/(1 − ν) dz, and x0 carries F = −∫σ_xx dA. Both routes, element_size 1, 0.7, 0.5, 0.35 and
0.25 mm. e_T and e_u are the largest nodal errors over every dof (relative to the largest rise and |u_z|); e_σ is
the volume-weighted L2 error of each tetrahedron's stress against the exact volume mean; slopes are least squares
over the five sizes.

| Check | Gate | Measured |
|---|---|---|
| TQ0: element_order absent or `1` against main before the option (TS1, XS4, TS6 on two routes, L1 at 0.5 mm) | every `fields.npz` array and `summary.json` identical (timings and the echoed key aside) | identical |
| TQ1: TS2 (three routes) and TS6 (two routes) at `2` | TS2's and TS6's gates | met |
| TQ2 (L1) and TQ3 (L3), P2 | e_T ≤ 1e-9 and the centroid flux within 1e-8 at every size | ≤ 1.7e-12, ≤ 5.4e-12 |
| | e_σ(0.25 mm) ≤ 1e-2 (L3 2e-2) | L1 1.1e-4, 9.3e-5; L3 1.5e-3, 1.5e-3 |
| | slope e_σ ≥ 1.7 | L1 2.08 (extrude), **1.54 (meshloom, not met)**; L3 2.08, 2.35 |
| | e_u(0.25 mm) ≤ 1e-3 | L1 1.4e-5, 2.2e-5; **L3 1.49e-3, 2.05e-3 (not met)** |
| | slope e_u ≥ 2.5 | L1 2.91, **2.26 (meshloom, not met)**; L3 2.94, 2.76 |
| | e_F(0.25 mm) ≤ 1e-2 | ≤ 3.6e-12 |
| TQ2 and TQ3, P1 | slope e_σ ≥ 0.8 | L1 0.97, **0.72 (meshloom, not met)**; L3 **0.75 (extrude, not met)**, 0.98 |
| | slope e_u ≥ 1.7 | L1 2.02, **1.62 (meshloom, not met)**; L3 1.78, 1.84 |
| TQ2 and TQ3 | e_σ P2 ≤ e_σ P1 / 5 at 0.25 mm | met: L1 1.1e-4 against 2.9e-2 and 9.3e-5 against 2.0e-2; L3 1.5e-3 against 5.0e-2 and 4.3e-2 |
| TQ4: scikit-fem `ElementTetP2` heat and `ElementVector(ElementTetP2)` solid on the same mesh (card 1 at 40 µm, the powered bar at 25 mm, L3 at 0.5 mm; card 2 at 0.1 m in the study) | T and u at every dof, volume-mean stress, each support's reaction, each name's heat rate, convective and flux rates ≤ 1e-9 | ≤ 2.3e-11 (card 2 ≤ 1.3e-11) |
| TQ5: case P at `2`, h 0.25 and 0.125 m | pad.z0 F0/2 within 1e-12 F0, sum 0, key order changes no bit | met |
| TQ6: the run against galerkin called directly, and on the mesh and its read-back | identical bytes | identical |
| TQ7: element_order 0, 3, 1.5, "2", true; a mesh over the ten-node bound | refused at the path before meshing; `E-MESH-COUNT` before any solve | met |
| TQ8 (study): TS5's strip | P2 curvature error at 0.4 mm ≤ 10.05 % (half P1's) | 1.23 % (P1 20.07 %); 1.07 % at 0.2 mm |
| TQ9, registered 2026-12-23 before its runs: L1 on meshloom at 0.85, 0.6, 0.42, 0.3 and 0.21 mm, slopes against the mean tetrahedron size (cube root of the mean volume) | P1 e_σ ≥ 0.8, e_u ≥ 1.7; P2 e_σ ≥ 1.7, e_u ≥ 2.5 | P1 0.95, **1.65 (e_u, not met)**; P2 1.82, 2.56 |
| TQ10, registered with TQ9: L3 extrude at P1, sizes that divide the 1 mm layers (0.5, 0.25, 0.125 mm) | slope e_σ ≥ 0.8 | 0.83 |
| TQ11, registered with TQ9: L3 at P2, 0.18 mm | e_u ≤ 1e-3 | 4.1e-4 (extrude), 8.3e-4 (meshloom) |

- The meshloom route does not halve its tetrahedra between the sizes (1,646 to 10,872 dofs at P2 for L1 over
  the five), so its slopes rest on an irregular ladder; the errors at the finest size meet their gates in L1.
- The slopes in bold above compare errors with `element_size`, which the meshes do not follow exactly (measured 2026-12-23). On meshloom's L1 the mean
  tetrahedron size falls 3.4 times while `element_size` falls 4 times. On L3 extrude a 1 mm layer has two elements at both 0.7 and 0.5 mm, so e_σ rises
  between those levels. TQ9 to TQ11 repeat the checks without that mismatch and do not replace the rows above. TQ9's P1 e_u stays below its
  threshold; it is the largest nodal error on irregular meshes, and why it falls short was not isolated. TQ9 to TQ11 are study runs, not tests.
- In L3 the stiff copper and silicon sit on a soft middle layer: the displacement error at 0.25 mm is 1.5e-3 and
  2.0e-3 of the largest |u_z|, above the registered 1e-3, while it falls at the registered rate (slopes 2.94 and
  2.76).
- The first run of TQ5 found the per-support split depending on the key order in the last bits (the faces were
  assembled in the order the supports listed them); they are now taken in a fixed order, and TQ5 was met.
- Discriminating power, registered as fault injections run once at the verdict and not committed: each of four
  temporary defects failed registered gates. Supports holding only the vertices of their faces failed TQ1 (TS6),
  TQ2, TQ3, TQ4, TQ5 and TQ6; fixed temperatures holding only the vertices were refused by the galerkin entry in
  every run; a solid taking the vertex temperatures only (a thermal strain linear per tetrahedron) failed TQ2, TQ3
  and TQ4; per-support forces read from vertex-lumped reactions with the linear boundary mass failed TQ4 on card 1,
  where supports share held dofs.

**TS5 (study, recorded only, no gate).** `tests/simcase/test_mechanics_thermoelastic3d_study.py`
models a quarter of a three-layer strip with ν = 0 at ΔT = 50 K:
- layers of 0.3, 0.4 and 0.3 mm with E = 200, 70 and 120 GPa and α = 12, 23 and 17 ppm/K;
- 10 × 1 mm, with symmetry rollers on x0 and y0 and a roller on a 0.5 × 0.5 mm patch of the
  bottom.

It compares the curvature fitted on the top face with `refsol.bimetal.curvature`
(0.3910 1/m):

| Element size | Tetrahedra | Curvature error |
|---|---|---|
| 0.4 mm | 2346 | 20.1 % |
| 0.2 mm | 10805 | 9.1 % |
| 0.1 mm | 67475 | 3.1 % |

The observed slope is 1.34. No pass is claimed.

### Orthotropic materials

`tests/simcase/test_anisotropic3d_documents.py` and `test_crosscheck_skfem_anisotropic3d_documents.py`. The criteria and
meshes were fixed before the implementation (2026-12-23). Carbon-fibre constants as in the example above; errors are
relative to the largest reference value.

| Case | Criterion | Measured |
|---|---|---|
| isotropic constants in a record against the isotropic document, both kinds, three mesh routes | ≤ 1e-11 | 5.3e-15 |
| a document against galerkin called on its mesh: an isotropic layer and one turned 30°, both kinds, `element_order` 2 too | identical bits | identical |
| a box held on six faces and heated 100 K, axes turned 0.7 rad about [1, 2, 3], against −C α ΔT | ≤ 1e-9 | 1.1e-15 |
| tension along and across the fibre: E₁, E₂ and the Poisson ratios | ≤ 1e-9 | 4e-15 |
| curvatures of a [0/90] laminate, 2 × 1 mm, 40 mm square, cooled by 100 K, `element_order` 2: ±1.2576 1/m | ≤ 1 % | 0.18 % |
| scikit-fem weak form on the same mesh, linear and ten-node (no evidence of convergence) | ≤ 1e-9 | 1.3e-14 |
| swapped axes; ignored rotation | caught by the heated box | 23 %; 12 % off |
| reversed order of the shear moduli | see below | 9.3 % off |

The laminate is a quarter plate on a soft pad under its centre, because supports hold whole faces; the pad's influence
is part of the error. The reversed shear order was registered to be caught by the heated box or the laminate. It cannot
be: C α of an orthotropic material holds no shear modulus, and the laminate's curvature depends on none to first order.
A layer under a skew traction, compared with the reference stiffness, catches it; that check was added after the
measurement. Documents without orthotropic materials give the same bits as before (42 documents).

### Independent reference: scikit-fem on the same mesh

`tests/simcase/test_crosscheck_skfem_thermoelastic3d.py` compares this kind, run through
`simcase.run`, with scikit-fem on the same mesh. Its checks were fixed before measuring.
scikit-fem assembles the heat stage (`ElementTetP1`) and the solid
(`ElementVector(ElementTetP1)`, λ and μ per tetrahedron, the load of the tetrahedron-mean
thermal strain) and solves both. The solid uses scikit-fem's own temperature. Coefficients come
from the document, and supports and faces are found by coordinate. A fixed face holds three
components, and a roller holds the normal one. Reactions are K u − f at the held components, with
the engine's sign. For a component held by two supports, the reference independently recovers
P1 traction from the boundary mass matrix and integrates it on each face. The comparison uses
the same discretization in both tools.

| Case | Supports | Gated (1e-9 unless stated) | Result |
|---|---|---|---|
| XS1, card 1 at 40 µm | z0 fixed, x0 and y0 rollers | u; stress per tetrahedron; reaction of each support; T; z0 heat rate; convective rate | passed (≤ 1.6e-13) |
| XS2, powered bar at 25 mm | rollers on all six faces | the same | passed (≤ 8.6e-13) |
| XS3, card 1 at 40 µm | x0, y0 and z0 rollers (3-2-1) | u, stress, T and heat rates | passed (≤ 1.6e-13) |
| XS3, check (c) | | the reaction of each support, relative to the largest one | **failed** as registered (0.32 to 1.2); now reported only |
| XS3-n | | nodal reactions at every held component; each support's sum against that tool's largest nodal reaction (1e-12) | passed (1.53e-13; ≤ 2.33e-14) |
| XS4, card 2 geometry at 0.1 m (builder route), 100 W/m² into z1, no source | z0 fixed, z1 roller | u; stress; reaction of each support; T; z0 heat rate; flux rate against q A | passed (≤ 3.2e-13) |
| XS5, two 1 mm steel cubes touching along an edge or at a point | x0 fixed on the first cube | exact number of free modes in the scikit-fem stiffness after eliminating x0; corresponding run refusal | 1 (edge), 3 (point) |

On 2026-12-04 the original XS1(c) reference assigned each shared component to the first
support and failed against result format v3 (maximum relative difference 1.693e-2).
The v3 check was registered before remeasurement with the same 1e-9 gate and normalization.
The relative differences using the independently integrated tractions were 9.60e-14 on z0,
9.33e-14 on x0 and 4.31e-14 on y0.

In XS3 every axis is held by one roller and the thermal load is self-equilibrated, so each
support's net reaction is zero by statics. Both tools give about 1e-20 N against nodal
reactions of 1.7e-6 N. Check (c) divided by that round-off, so it could not pass. XS3-n was
registered after that result and before it was measured. The nodal-reaction comparison is also
reported for XS1 (9.1e-14) and XS2 (8.2e-13).
Before XS4's first run, the normaliser of the heat-rate gates was corrected. It was the
generated heat, which is zero in a source-free case, and is now the generated heat plus |q A|.
XS1–XS3 have no flux, so their values did not change.

## Buckling of a thin part

A thin part whose ends cannot move apart buckles when it is warmed enough: it bends out sideways. The linear solve of this type
knows nothing of it. A copper strip of 40 × 8 × 0.5 mm between two walls buckles when it is about 30 K warmer, and at 60 K it
stands out by about 0.6 mm, where the run gives 0.006 mm. For a strip with clamped ends

ΔT = (π²/3) (t/L)² / α, with the thickness t, the free length L and the expansion coefficient α.

The run warns with `W-THERMAL-BUCKLING` at `physics.<name>` when that happens below its own temperatures. The message gives the
temperature change at which the part starts to bend out, where it bends most, and what helps: let an end slide, make the part
thicker or shorter, or keep the temperature change smaller. The result itself is the linear one, warned or not.

- **How it is found.** The run measures the thickness of the solid under every outer face and looks at the compression there. Beside a
  material more than ten times softer a layer counts by itself, so that a copper foil in silicone or on a pad is found. Thin parts with
  a step between them count as one as well, since a neck between two bars bends like a hinge. Only
  when a thin part is under enough compression does it solve again: the first buckling factor of the same mesh with ten-node
  tetrahedra, whatever `element_order` and `mesh.element_type` the run has. Four-node tetrahedra are no use here: on 4 to 0.5 mm
  elements they buckle the strip above at 827 to 120 K, ten-node ones at 31.6 to 30.7 K. Where the elements are too long for the
  shape the part buckles into, they are cut in two and the factor is found again.
- **Flat elements.** Where a thin plate has elements much longer than it is thick, ten-node ones are too stiff as well: on a plate
  held on all sides, 1,000 times as wide as thick, with 20 elements to a side, the factor is 1.9 times too high, and with 8, 30 times. The
  check knows this bound. It then says "at most about", or that buckling was not checked.
- **What the factor multiplies.** Only the temperature change T − `stress_free_temperature`, in every part of the body alike. The
  [force of a fluid](multiphysics_document.md#the-force-of-the-fluid-on-the-part) stays as it is; when that force alone buckles the
  part, the message says so. [`mechanics.buckling3d`](mechanics_buckling3d.md#thermal-prestress) multiplies every load together.
- **What it costs.** Nothing is solved again for a part that is not thin or not compressed. For a thin part the check takes about 1 s
  at 20,000 ten-node unknowns, 7 s at 90,000 and some 20 s at its limit of 250,000.
- **When it cannot tell.** Above that limit, when elements would have to be cut into more than 60,000 unknowns, or when the solve
  fails, the run ends as usual. If an estimate from the thickness, length and compression of the part, with clamped ends, lies
  below twice the temperature change, `W-CHECK-FAILED` says that buckling was not checked and gives this estimate. It is that of a
  flat strip, or of the cross section where the part has the same one all along: a tube, a box, a channel, an angle. A frame, a tube
  with a window and other shapes count as strips of their wall. They can hold far more, and one that is safe may get this line. Elements
  of at most a twentieth of the part's length and 20 times its thickness are enough for the check. Farther from buckling nothing is said.
- **Over time.** [`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md) and a transient multiphysics study name
  the time at which the part buckles. Not every time is checked: the stress of a time that is c times that of a checked one plus a rest
  buckles the part only if those two together can, and the rest is judged by its compression alone. The time that is nearest to buckling
  by this bound is checked first, and mostly settles all others. The stress is linear in the temperature, so that of a study time without
  the structure's solve is a sum of the solved ones. Where their temperatures do not add up to its own, the structure is solved at a
  few more times, until what is left cannot matter: a short neck between two long bars takes up all that the bars expand by. Where it
  buckles at several times, the worst of them is named, to within about 5 %. At most 6 times are checked and 50 more solved; where that is not enough,
  `W-CHECK-FAILED` names the likeliest time left.
- **What it can miss.** Three or more thin necks in a row between thick bars: the bars turn as stiff links on the necks, and only the
  necks are looked at, each by itself. With three necks of 2 × 1 × 0.3 mm and two bars of 20 × 5 × 5 mm, which buckle at 4.9 K, nothing
  was said at 20 K, and the warning came at 40 K. In three other such chains it came at 1.5 to 6 times the limit.
  [`mechanics.buckling3d`](mechanics_buckling3d.md#thermal-prestress) finds it.
- **What it does not say.** The factor is that of a perfect part. A real one is a little crooked and starts to bend out before it,
  so leave room even where there is no warning. The bent shape and the stresses beyond buckling are not solved;
  [`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md) follows a thin plate that is modelled as a shell.

Judged on closed forms and random bodies
([`tests/simcase/test_thermal_buckling_warning.py`](../../../tests/simcase/test_thermal_buckling_warning.py),
[`tests/galerkin/test_thermal_buckling3d.py`](../../../tests/galerkin/test_thermal_buckling3d.py); criteria fixed before the code):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| TW1 closed forms | four copper strips 0.25 to 1 mm thick on 2 mm elements; two square plates held on all sides, 10 elements to a side | 5 % | 2.2 %; 3.0 % |
| TW2 random bodies | 280 random bodies against a finer mesh | none that buckles below 0.9 of its temperature change unmentioned; none above 1.1 said to buckle; none below 1 left without a solve | 0; 0; 0. On 44 coarse meshes the check could not tell |
| TW3 cost where nothing is thin | blocks and a strip 3 mm thick | no second solve; 2 % of the run | no second solve; 0.2 to 0.4 % at `element_order` 2, **2.0 to 7.3 % (4 to 200 ms) with linear tetrahedra: registered, not met** |
| TW4 cost of a thin part | plates, on one thread | 5 s up to 50,000 unknowns; 30 s at the limit | 2.4 s at 38,025; 19 s at 233,289 |

The strips were 40 × 8 × 0.5, 60 × 10 × 0.3, 40 × 8 × 1 and 100 × 10 × 0.25 mm (30.2, 4.84, 121 and 1.21 K), the plates 100 × 1 and
50 × 0.4 mm, against 5.33 π² (t/b)² / (12 (1 + ν) α) with the side b (19.2 and 12.3 K). On smaller elements the values fall, the last
time by at most 0.7 %; on 4 mm elements the thinnest but one is 7.8 % high. The random bodies were strips, plates, stepped bars, plates
between blocks, L shapes, two layers, directional materials, soft coats and pads, and plates up to 1,500 times as wide as thick, with sliding and free ends and uneven temperatures. Also checked: the
same warnings on tetrahedra and hexahedra of both orders, none on the twelve shipped examples of this type, a strip whose ends are
pushed together as well, and the same result files as before for 13 documents.

**Cause of the TW3 miss:** the search for thin parts follows a ray inwards from every outer face, which takes milliseconds, and a small
linear run takes little longer.

## In a multiphysics document

In [the chain on a 3D component](multiphysics_document.md#the-same-chain-on-a-3d-component) the entry takes its
node temperature through the input port `temperature` (K, from `thermal.steady3d`) and solves no heat. The
elastic solve, its checks and its notes are those of a document of its own. With the coupling:

- `prescribed_temperature`, `inward_heat_flux`, `convection` and `heat_source_density` are refused
  (`E-CONTRACT`, `give heat inputs on the coupled thermal.steady3d entry`, or `thermal.conjugate3d`);
- `mesh.element_type` `"hexahedron"` is refused: the temperature is carried on four-node tetrahedra. `element_order` 2
  solves the structure on the same mesh [with ten nodes to a tetrahedron](multiphysics_document.md#the-structure-on-ten-node-tetrahedra),
  in the layout `thermoelastic3d-coupled-p2-node-tet-regions-v1`. `W-P1-LOCKING` names smaller elements only, where a document
  of its own is advised `element_order` 2 first;
- a material's `orthotropic` record is read by this entry alone: the electric and heat entries of the chain do
  not see it;
- the result is `mechanics.thermoelastic3d-coupled-result-v1`, layout
  `thermoelastic3d-coupled-p1-node-tet-regions-v1`: `node_coordinates`, `tetrahedra`, `tetrahedron_regions`,
  `temperature` (the one it was given), `displacement`, `strain`, `stress`, `von_mises_stress`, `applied_force`,
  `reaction_force`, `residual_force`, `prescribed_node_ids` and `prescribed_components`, and the summary keys of
  the elastic solve with the temperature extremes. It holds no array and no key of a heat solve.

The temperature may also come from a `thermal.conjugate3d` entry, whose flow cools the part
([a part that a fluid cools](multiphysics_document.md#a-part-that-a-fluid-cools)). The entry then solves the solid regions
only, its supports hold outer faces of solids, and the faces that touch the fluid are traction free unless a second coupling
brings [the force of the fluid](multiphysics_document.md#the-force-of-the-fluid-on-the-part). Only then does the entry take
`system_gauge_pressure`, how far the pressure of the real system is above the surroundings.

An entry of a multiphysics document that no coupling feeds solves its own heat and gives this page's result.
The kind's `temperature` port is this input: every document of the kind still saves `temperature`.

## Limitations

- **The judging looks at each region's highest and lowest temperature only.** It does not see an error inside a layer
  whose extremes lie on its faces, so runs counted as right can be off there. In one layer stack held below and heated in
  a thick layer that conducts badly, with one element through it (2027-01-02), the highest and lowest temperatures lay on
  the layer's faces and were within 0.17 %, while the temperature inside the layer was 25 % of the span low, and with it
  the displacement 23 % and the layer's von Mises stress 42 % low. `W-SOURCE-RESOLUTION` said so: its sentence gave a
  bend of 20.1 % of the span.
- **Three chips on a plate with no warning were off inside the plate** by 12 to 23 % of the span (2027-01-02, after the
  judging): their temperatures, judged right at each region's highest and lowest, were off only inside the elements.
- **35 runs whose displacement or stress was more than 5 % off with no warning of the solid had a temperature judged
  right; they still get no warning**, with the highest von Mises stress of a region off by up to 71 % (then 60 to 65 % in
  five more). The temperature check does not answer for them. This is a limit of this kind.
- P1 (linear) tetrahedra are stiff in bending and lock in thin layers, which the run reports as
  `W-P1-LOCKING` when it [sees it in the stress](../galerkin/stress_recovery.md#in-documents). TS5 still misses the
  strip curvature by 3 % with three to four elements through each layer. Check bending-dominated
  results by mesh refinement, or with `element_order: 2`, which misses it by 1.23 % on the coarsest mesh
  (TQ8). A layer thinner than the mesh is noted as `I-THIN-LAYER` on every route, as
  `thermal.steady3d` notes it.
- **A small bending beside a large uniform growth can be wrong without a warning.** The mesh is not symmetric through the
  thickness, so growth held at a support bows the part a little, and the check, which looks at the energy, does not see it. A
  20 × 6 × 1 mm aluminium plate held at one end, with 0.25 K across its thickness, bows by 1.22 µm. Warmed by a further 40 K,
  which must not change that, linear tetrahedra give 10.9 and 4.87 µm on 1 and 0.5 mm elements, with the warning, and
  1.94 µm on 0.25 mm without it (estimated ratio 0.928). `element_order: 2` gives 1.61 µm on 1 mm and 1.38 µm on 0.5 mm. The
  problem is linear, so run it once more with `stress_free_temperature` at the mean temperature: that gives the bow of the
  gradient alone (1.23 and 1.22 µm at `element_order: 2`).
- **The deflection of a part that buckles is not solved.** Where the temperature is enough to buckle a thin part, the linear
  deflection is far too small; `W-THERMAL-BUCKLING` says so ([Buckling of a thin part](#buckling-of-a-thin-part)).
- Ten-node tetrahedra are straight-sided: a curved face is the polygonal face of the mesh at either order.
- **No curved closed-form check.** A thick cylinder or sphere with a radial temperature would need supports
  that hold its in-plane rigid motions. This kind takes one `3d` component, meshloom cylinders stay whole
  circles, and rollers exist only on plane faces normal to x, y or z, so a hollow cylinder leaves two
  translations and a rotation free and is refused by the rigid-motion rule. The closed forms are layered boxes;
  curved geometry is checked only against scikit-fem on the same mesh (card 1's via and card 2's cylinder).
- **Size at element_order 2**: the bounds are set by the rule of the linear ones on the same compact cube
  at element_order 2 (`studies/thermoelastic3d_p2.py cube`, one fresh process per point, VmHWM, one BLAS thread,
  this 4-core 15 GiB Linux container, 2026-12-15; other test processes shared the machine for part of the ladder,
  which can lengthen the times, not the memory). Every elastic system factored, the points passed up to 76,386
  ten-node unknowns (16,307 tetrahedra, 2,953 MiB, elastic solve 151 s) and 96,066 used 4,222 MiB: the
  **factored bound is 76,000** (rounded down). With the iteration alone the size bound is set by the same rule
  on the same cube (`cube SIZE iterated`, 2026-12-18, with the P1 assembly by chunks of the linear bound):
  362,949 unknowns at 0.4 mm 1,498 MiB and 407 s, 515,775 at 0.35 mm 2,037 MiB and 688 s, 821,868 at 0.3 mm
  3,194 MiB and 1,346 s, and 1,087,785 at 0.27 mm over both lines (4,235 MiB, 2,017 s for the elastic solve), so
  the **size bound is 820,000**, below the linear kind's 1,500,000, which the rule never exceeds. (Before,
  1,477 MiB and 359 s at 362,949 unknowns was the last point run, and the bound was the linear kind's 340,000.) Up to 76,000 unknowns a run solves as at element_order 1 (the iteration
  where it is entered, else the factorization); above it the iteration alone, refused in the words of the linear
  kind with "ten-node dofs" and "element_order 2" when it does not solve the model.
- No loads yet: no traction, pressure, body force or prescribed nonzero displacement. Only the
  thermal strain loads the body, and supports hold only zero displacement.
- Rollers only on plane faces normal to x, y or z; no inclined or curved rollers, no springs, no
  contact.
- The force of one support carries the discretization error of the solution; only the sum over the
  supports is exact. Where a fixed face meets a free face the stress is singular and one support's
  force converges slowly: at h = 0.0625 m, D's was 1 % below an independent P2 estimate, and S's lay
  in a 3 % bracket ([how large](#how-large)).
- One-way coupling with constant, linear materials, isotropic or orthotropic: no temperature-dependent
  constants, no mechanical feedback to heat, and small strain only.
- Bonded at every interface: the conformal mesh shares nodes across regions, so there is no
  sliding or debonding.
- **Slender parts.** The free residual grows with how slender a part is, and a long, thin part
  can be refused as ill-conditioned though its supports hold it. Measured on a two-layer
  cantilever strip 0.2 mm wide at 0.2 mm (one element through each layer), held at one end, 1 K
  over its stress-free temperature, the ratio is 2.2e-11 at length/thickness 200, 1.2e-10 at 400,
  1.03e-08 at 2,400 and 4.0e-07 at 36,000 (the line is 1e-8). Near the line the outcome can differ
  between unit spellings of one problem and between CPUs: the 240 × 0.2 × 0.1 mm strip is refused
  at 1.03e-08, the same strip written as 2400 × 2 × 1 µm solves at 7.09e-09, and with OpenBLAS's
  Haswell or Zen kernel the mm spelling solves at 7.22e-09 (numpy 2.5.4, scipy's SuperLU, an
  AVX-512 Xeon, 2026-11-29). A part this slender is better modelled shorter or thicker, or as a
  plate.
- Heat limits it shares with the 3D heat kinds: two different fixed temperatures on faces that
  share an edge are refused ("physics.<name>.prescribed_temperature: conflicting temperatures at
  node 46 (…)"), since the shared nodes take one temperature; and every separate body needs its own
  fixed temperature or convection (above), since no heat crosses a gap.
- The results of `run` are not exported to other formats.
- **Size.** Above 10,000 free unknowns the elastic system is first solved by preconditioned
  conjugate gradients, accepted by a correction test; the direct sparse factorisation is built only
  when that is not accepted or the iteration is not entered, and below that size it is always used
  (galerkin's [linear solve](../galerkin/elasticity3d.md#linear-solve) gives the conditions). The
  factorisation's memory and time grow quickly with the mesh, and a refused iteration falls back to
  it, so it sets a bound on what may be factored: **100,000 displacement unknowns** (3 × nodes).
  Up to that count a run solves as just described. Above it a run iterates and never factors (the
  paragraphs after the first table), up to the size bound of **1,500,000 displacement unknowns**:
  after meshing and before any solve, on every route, a larger mesh is refused with `E-MESH-COUNT`
  at `mesh.element_size`: "mesh.element_size: 500,001 nodes × 3 = 1,500,003 displacement unknowns; the
  limit is 1,500,000. Use a larger mesh.element_size; …". The rest of this paragraph and the first
  table are about the factored bound. It counts unknowns and is set by the
  costliest shape, a compact cube. A thin part with the same unknowns needs much less (TS5's
  67,475-tetrahedron strip, 44,490 unknowns, factorised its elastic system in 4.6 s, the whole run in
  17.7 s, on the same machine, 2026-12-01), so the factored bound keeps some meshes
  that would fit from being factored. It stays while the factorisation is the fallback: the iteration lowers what
  a run usually costs, not what it may cost. The bound says where the measured compact cube, factorised, crossed 4 GiB on the
  machine below (its largest passing point uses
  3,939 MiB, 96 % of the line). It is not a promise that every model under it fits in 4 GiB, since
  another shape or mesh with more fill per unknown could need more, nor that a model over it would
  not fit. Nothing is measured between rungs. On the extrude route nothing is measured between
  94,743 unknowns (3,878 MiB) and 190,170, so a document near 100,000 unknowns on that route may
  peak somewhat above 4,096 MiB. Studio's card 1 (`model3d-layer-stack-3d.json`) with solid
  mechanics at 10 µm, 129,462 tetrahedra and 78,516 unknowns, is accepted; measured the same way
  (one fresh process, one BLAS thread) on 2026-12-01, before the iteration, its factorised elastic
  solve took 47.74 s and the run peaked at 1,932.8 MiB. What runs just under the bound cost through
  Studio, with the iteration and with it off, is measured in Studio's
  [absolute caps](studio_3d.md#solid-mechanics-thermal-stress).

  The bound is 3N of the largest point of the union of two compact-cube ladders, sorted by
  unknowns, that with every smaller point keeps peak memory within 4,096 MiB and the elastic solve
  within 1,800 s, rounded down to two significant figures: 102,531 → 100,000. The first failing
  points are 111,960 (meshloom, 5,753 MiB) and 190,170 (extrude, 11,334 MiB); time binds nowhere.
  The cube: 10 mm, one steel (200 GPa, 0.3, 12 ppm/K), z0 fixed at 350 K, stress free at 300 K, on
  the extrude route (layers) and the meshloom route (a box), one fresh process per point, each
  printing the files it imported and its meshloom kernel's sha256; each route stops at its first
  point over 4 GiB. Peak memory is the process's VmHWM, and the factor's size is `SuperLU.nnz`,
  read without building L or U. The size bound itself was lifted inside the measuring process for
  the points above 67,000 unknowns (the bound then shipped); below that it was in place and never
  reached. Machine: 4 cores, 15 GB, Python 3.12, one BLAS thread, nothing else running
  (2026-11-29, 15:34–16:36 UTC). The same 23 points give the same unknown counts on the tree this
  page describes. An earlier table measured its harness's copies of L and U, and is replaced.

| route | size | tetrahedra | nodes | unknowns 3N | heat s | elastic s | factor s | SuperLU nnz | peak MiB | |
|---|---|---|---|---|---|---|---|---|---|---|
| extrude | 1 mm | 15,360 | 3,179 | 9,537 | 0.13 | 0.64 | 0.47 | 6,308,322 | 218 | ✓ |
| extrude | 0.85 mm | 18,432 | 3,757 | 11,271 | 0.17 | 0.94 | 0.74 | 8,617,830 | 254 | ✓ |
| extrude | 0.7 mm | 46,080 | 8,720 | 26,160 | 0.83 | 8.63 | 8.07 | 40,020,714 | 610 | ✓ |
| extrude | 0.6 mm | 52,224 | 9,810 | 29,430 | 0.87 | 12.58 | 11.96 | 49,614,972 | 716 | ✓ |
| extrude | 0.55 mm | 58,368 | 10,900 | 32,700 | 1.41 | 14.79 | 14.05 | 59,456,430 | 754 | ✓ |
| meshloom | 0.45 mm | 58,682 | 12,305 | 36,915 | 1.03 | 15.16 | 14.37 | 64,669,098 | 807 | ✓ |
| meshloom | 0.42 mm | 71,263 | 14,773 | 44,319 | 1.84 | 25.91 | 24.85 | 89,017,380 | 1,056 | ✓ |
| meshloom | 0.39 mm | 87,123 | 17,779 | 53,337 | 2.64 | 39.30 | 38.09 | 119,045,052 | 1,763 | ✓ |
| meshloom | 0.375 mm | 97,499 | 19,729 | 59,187 | 3.50 | 57.45 | 55.94 | 143,797,878 | 2,122 | ✓ |
| meshloom | 0.365 mm | 104,937 | 21,089 | 63,267 | 4.27 | 54.93 | 53.29 | 153,499,272 | 2,260 | ✓ |
| meshloom | 0.355 mm | 113,124 | 22,589 | 67,767 | 4.33 | 69.65 | 67.88 | 179,220,726 | 2,474 | ✓ |
| extrude | 0.5 mm | 122,880 | 22,869 | 68,607 | 5.30 | 90.41 | 88.75 | 189,493,848 | 2,604 | ✓ |
| extrude | 0.48 mm | 129,024 | 23,958 | 71,874 | 6.53 | 114.47 | 112.92 | 215,171,760 | 2,788 | ✓ |
| meshloom | 0.34 mm | 127,968 | 25,346 | 76,038 | 6.46 | 117.52 | 115.53 | 237,921,678 | 2,901 | ✓ |
| extrude | 0.45 mm | 141,312 | 26,136 | 78,408 | 8.40 | 138.73 | 136.74 | 248,299,764 | 3,082 | ✓ |
| extrude | 0.42 mm | 147,456 | 27,225 | 81,675 | 12.14 | 134.99 | 132.67 | 251,944,470 | 3,192 | ✓ |
| meshloom | 0.33 mm | 139,441 | 27,505 | 82,515 | 7.21 | 159.24 | 156.80 | 278,585,022 | 3,220 | ✓ |
| extrude | 0.4 mm | 153,600 | 28,314 | 84,942 | 9.46 | 160.48 | 158.42 | 266,850,438 | 3,346 | ✓ |
| meshloom | 0.32 mm | 153,006 | 30,068 | 90,204 | 8.83 | 134.36 | 132.00 | 278,542,026 | 3,424 | ✓ |
| extrude | 0.37 mm | 172,032 | 31,581 | 94,743 | 14.73 | 235.71 | 232.82 | 342,848,292 | 3,878 | ✓ |
| meshloom | 0.31 mm | 171,739 | 34,177 | 102,531 | 12.88 | 177.16 | 174.33 | 341,077,620 | 3,939 | ✓ |
| meshloom | 0.3 mm | 188,509 | 37,320 | 111,960 | 13.67 | 272.06 | 268.72 | 416,446,878 | 5,753 | over 4 GiB |
| extrude | 0.35 mm | 356,352 | 63,390 | 190,170 | 75.14 | 1229.61 | 1223.80 | 1,034,302,740 | 11,334 | over 4 GiB |

  The two routes' fill per unknown agrees where they meet: 1,818 (extrude, 0.55 mm) and 1,752
  (meshloom, 0.45 mm) at 32,700 and 36,915 unknowns.

  **Above 100,000 unknowns** (2026-12-08) a static run passes `direct_fallback=False` to galerkin
  ([Without a factorization](../galerkin/elasticity3d.md#without-a-factorization-direct_fallbackfalse)):
  the iteration alone solves the elastic system, whatever the supports' reach, and nothing is
  factored. A model the iteration does not solve is refused with `E-MESH-COUNT` at
  `mesh.element_size`: "mesh.element_size: 107,537 nodes × 3 = 322,611 displacement unknowns are
  above 100,000, where the elastic system is solved by iteration alone, and the iteration did not
  solve this model. Use a larger mesh.element_size; very thin or soft layers, and parts far from
  every support, make the iteration slow." So above 100,000 unknowns a run either returns a solution
  the correction test accepted or stops in those words; its memory is the iteration's, not a
  factorization's. Which models the iteration solves is not known before the run: the compact cube
  and Studio's card 1 are solved (below), a package model with a stack of three dies and 50 µm bond layers at 322,611
  unknowns is not (the message above is its refusal), and galerkin's table shows cantilevers of 7:1
  and longer reaching the cap.

  The size bound of **1,500,000 unknowns** is set by the same rule on the same cube, solved as a run
  above 100,000 unknowns solves it, since the P1 elastic stiffness and the mesh's face passes are
  assembled by chunks ([assembly memory](../galerkin/elasticity3d.md#assembly-memory)): 1,597,632 →
  1,500,000. The first failing points are 1,697,484 (extrude, 4,350 MiB) and 1,912,869 (meshloom,
  4,782 MiB); time binds nowhere (889 s for the elastic solve at most). The meshloom points from
  0.2 mm on exceed the default `mesh.element_count_limit` of 600,000 tetrahedra, which was raised for
  them, so a document reaches the bound on that route only with that limit raised. Machine: the
  4-core 15 GiB Linux container of the ten-node ladder, one BLAS thread, one fresh process per point,
  VmHWM, 2026-12-18. Before that change the same ladder on this machine passes 343,332 unknowns
  (meshloom, 3,934 MiB) and fails at 394,242 (meshloom, 4,504 MiB) and 519,675 (extrude, 6,184 MiB):
  the rule then gave the bound of 340,000 that the arm64 laptop's ladder below had set; 343,332 now
  peaks at 993 MiB.

| route | size | tetrahedra | unknowns 3N | elastic s | run s | peak MiB | |
|---|---|---|---|---|---|---|---|
| extrude | 0.25 mm | 983,040 | 519,675 | 178.9 | 187.9 | 1,409 | ✓ |
| extrude | 0.22 mm | 1,130,496 | 595,725 | 213.9 | 223.7 | 1,578 | ✓ |
| extrude | 0.2 mm | 1,228,800 | 646,425 | 234.5 | 247.5 | 1,702 | ✓ |
| meshloom | 0.15 mm | 1,425,439 | 784,545 | 330.8 | 563.3 | 2,028 | ✓ |
| meshloom | 0.14 mm | 1,744,354 | 952,887 | 478.1 | 760.9 | 2,426 | ✓ |
| meshloom | 0.13 mm | 2,159,840 | 1,169,397 | 639.2 | 1,056.0 | 2,951 | ✓ |
| extrude | 0.18 mm | 2,752,512 | 1,422,891 | 691.3 | 718.3 | 3,640 | ✓ |
| meshloom | 0.12 mm | 2,733,495 | 1,468,809 | 889.2 | 1,385.3 | 3,689 | ✓ |
| extrude | 0.16 mm | 3,096,576 | 1,597,632 | 803.0 | 832.8 | 4,063 | ✓ |
| extrude | 0.15 mm | 3,293,184 | 1,697,484 | 862.0 | 894.4 | 4,350 | over 4 GiB |
| meshloom | 0.11 mm | 3,559,396 | 1,912,869 | 1,277.8 | 1,914.3 | 4,782 | over 4 GiB |

  The bound of 340,000 before (2026-12-08) was set by the same rule on an arm64 laptop: 343,332 →
  340,000. Its first failing points were 423,771
  (meshloom, 4,439 MiB) and 545,025 (extrude, 4,595 MiB); time binds nowhere (79 s at most). The
  extrude point at 507,000 unknowns passes (3,508 MiB) but lies above the first failing point of
  the union, so it does not set the bound. That ladder ran on another machine than the first table:
  an arm64 laptop, 16 GiB, macOS, Python 3.12, one BLAS thread, one fresh process per point, peak
  memory by `ru_maxrss` (macOS has no VmHWM), 2026-12-08. Every point iterated and none factored.
  Studio's card 1 with solid mechanics,
  through `simcase.run` on that laptop: 8 µm (144,828 unknowns) 24.7 s, 1,972 MiB; 7 µm (207,948)
  37.7 s, 2,523 MiB; 6 µm is refused by the tetrahedron limit before meshing.

| route | size | tetrahedra | unknowns 3N | iterations / cap | factorizations | run s | peak MiB | |
|---|---|---|---|---|---|---|---|---|
| meshloom | 0.45 mm | 58,682 | 36,915 | 1,222 / 3,252 | 0 | 5.4 | 650 | ✓ |
| meshloom | 0.4 mm | 81,625 | 50,250 | 1,338 / 3,613 | 0 | 7.6 | 873 | ✓ |
| meshloom | 0.36 mm | 109,365 | 65,667 | 1,470 / 3,959 | 0 | 9.7 | 1,128 | ✓ |
| extrude | 0.45 mm | 141,312 | 78,408 | 1,711 / 4,220 | 0 | 3.8 | 1,067 | ✓ |
| meshloom | 0.33 mm | 139,441 | 82,515 | 1,599 / 4,280 | 0 | 12.5 | 1,143 | ✓ |
| extrude | 0.4 mm | 153,600 | 84,942 | 1,761 / 4,339 | 0 | 4.2 | 1,192 | ✓ |
| meshloom | 0.3 mm | 188,509 | 111,960 | 1,741 / 4,736 | 0 | 17.6 | 1,509 | ✓ |
| meshloom | 0.28 mm | 228,656 | 133,800 | 1,855 / 5,033 | 0 | 21.7 | 1,781 | ✓ |
| meshloom | 0.26 mm | 281,386 | 162,516 | 1,963 / 5,378 | 0 | 25.2 | 2,202 | ✓ |
| extrude | 0.36 mm | 344,064 | 183,831 | 2,362 / 5,620 | 0 | 11.8 | 1,989 | ✓ |
| extrude | 0.33 mm | 380,928 | 202,848 | 2,418 / 5,814 | 0 | 13.4 | 2,311 | ✓ |
| meshloom | 0.24 mm | 355,353 | 202,890 | 2,126 / 5,798 | 0 | 32.1 | 2,557 | ✓ |
| extrude | 0.3 mm | 417,792 | 221,865 | 2,476 / 5,996 | 0 | 15.8 | 2,274 | ✓ |
| extrude | 0.28 mm | 442,368 | 234,543 | 2,515 / 6,111 | 0 | 16.5 | 2,566 | ✓ |
| meshloom | 0.22 mm | 463,298 | 263,865 | 2,298 / 6,331 | 0 | 43.5 | 2,674 | ✓ |
| meshloom | 0.2 mm | 610,707 | 343,332 | 2,530 / 6,921 | 0 | 60.0 | 3,259 | ✓ |
| meshloom | 0.185 mm | 762,496 | 423,771 | 2,712 / 7,433 | 0 | 78.6 | 4,439 | over 4 GiB |
| extrude | 0.26 mm | 958,464 | 507,000 | 3,330 / 7,907 | 0 | 46.5 | 3,508 | ✓ (above the first failure) |
| extrude | 0.24 mm | 1,032,192 | 545,025 | 3,362 / 8,105 | 0 | 49.4 | 4,595 | over 4 GiB |
