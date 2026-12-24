# Static stress under loads on a 3D component (`mechanics.elasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_elasticity3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](mechanics_elasticity3d_tutorial.md).

`mechanics.elasticity3d` solves small-strain linear elasticity on one `3d` component of
a version 1 geometry block, with isotropic or
[orthotropic](mechanics_thermoelastic3d.md#orthotropic-materials) materials, under surface tractions, gauge pressures and a uniform body force, with
no heat. It is the kind `mechanics3d`. Geometry, mesh routes, boundary names and supports are
those of [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md), which lives in the same
module. The solve is [`galerkin.solve_elasticity_3d`](../galerkin/elasticity3d.md) on linear
tetrahedra. The 2D sibling is [`mechanics.elasticity2d`](mechanics2d.md). Studio's
[3D model](studio_3d.md#structure-and-natural-frequencies) builds and runs models of this
kind, and **File › Open** opens a JSON document of it there.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Via in a layer stack, loaded",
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
    "silicon": {"youngs_modulus": "170 GPa", "poisson_ratio": 0.28},
    "silicon_dioxide": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.17},
    "copper": {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34}},
  "physics": {"load": {"type": "mechanics.elasticity3d",
    "supports": {"z0": "fixed"},
    "traction": {"x1": ["1 MPa", "0 MPa", "0 MPa"]},
    "body_force_density": ["0 N/m^3", "0 N/m^3", "-1e9 N/m^3"],
    "element_order": 2}},
  "mesh": {"element_size": "1 um", "element_type": "hexahedron"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_load.json"))
result.displacement, result.stress, result.von_mises_stress   # (N, 3) m, (cells, 3, 3) Pa, (cells,) Pa
result.summary()["reaction_force_by_support"]                 # {"z0": {"unit": "N", "values": [...]}}
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

It takes about two seconds on [hexahedra](#hexahedra), and no node is off by more than 1.1 % of the largest displacement (against cells half as
long). Linear tetrahedra are too stiff in bending. The run reports it as `W-P1-LOCKING` when it is off by about 4 % or more
([what it counts and misses](../galerkin/stress_recovery.md#in-documents)). A 100 × 10 × 10 mm cantilever
under an end shear deflects 17.3 % less at its tip than beam theory with 4 elements through its height, 5.2 % less with 8
and 3.5 % less with 10.
Refine until the result stops changing. Or use [hexahedra](#hexahedra) if every
face is normal to x, y or z. This kind has no second-order tetrahedra;
[`mechanics.plasticity3d`](mechanics_plasticity3d.md) with `element_order` 2 and a yield stress that is not reached
gives the linear answer, within 0.2 % of beam theory with 2 elements through the height.

## Geometry and mesh

As in [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#geometry-and-mesh): the
geometry, the three mesh routes (`meshine.extrude`, meshloom, builder), the selector rules and the
outer-face rule. An interior name is refused in words, for example "A load needs an outer face;
via.z0 is inside" or "Pressure needs an outer face; …".

`simcase.build_thermal3d_mesh(document)` makes the mesh. `simcase.solve_elasticity3d(doc, mesh)`
solves on it, or on its [`mesh3d_from_arrays`](thermal_steady3d.md#on-an-existing-mesh)
read-back, and returns the result `simcase.run` returns, bit for bit, with no mesh time.

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus` | E > 0, such as `"170 GPa"` |
| `materials.<m>.poisson_ratio` | a bare number, −1 < ν < 0.5 (both exclusive; outside is `E-DOMAIN`) |
| `materials.<m>.orthotropic`, `physics.<name>.material_axes` | in place of E and ν: [orthotropic materials](mechanics_thermoelastic3d.md#orthotropic-materials) and their axes per region |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}`. A bolt hole held `"fixed"` does not give the force of its bolt: use [rigid links](mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket) |
| `physics.<name>.traction` | `{boundary: [x, y, z]}` in Pa: the total traction σ·n, a global Cartesian vector |
| `physics.<name>.gauge_pressure` | `{boundary: p}` in Pa, **positive into the body**: traction = −p n, n the outward normal |
| `physics.<name>.body_force_density` | `[x, y, z]` in N/m³ over every region; absent: none |
| `physics.<name>.preconditioner` | `"diagonal"` (the default when absent) or `"amg"`, for the iteration of a large solve: [large models](#large-models-and-the-amg-preconditioner) |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too stiff linear cells](../galerkin/stress_recovery.md#in-documents); `W-SMALL-STRAIN`, of [small-strain theory](#small-strain-theory), likewise; `W-JOINT-OPENS`, `W-JOINT-SLIPS` and `W-BOLT-PUSHES`, of [bolted joints](mechanics_connections3d.md), too |
| `physics.<name>.bolts`, `.joints`, `.connections` | [bolt preload, the state of a joint, links and springs](mechanics_connections3d.md) |
| `mesh.element_size` | required, as for `thermal.steady3d` |
| `mesh.element_type`, `physics.<name>.element_order` | `"hexahedron"` with 1 or 2: a grid of [hexahedra](#hexahedra). Tetrahedra take order 1 only |

Every used material gives E and ν or an `orthotropic` record; a missing one is `E-PROPERTY-MISSING`, for example
"copper gives no Young's modulus; mechanics.elasticity3d needs youngs_modulus for every
material". Other material constants, such as a thermal conductivity, are ignored. Refused by
name: E and ν on the physics entry ("… takes it from materials.<m>"); `prescribed_displacement`;
`gravitational_acceleration` (give the weight as `body_force_density`, such as
`["0 N/m^3", "0 N/m^3", "-77000 N/m^3"]`); `force` (no point loads; a [link](mechanics_connections3d.md) takes one); `plane`; `absolute_pressure`
(`E-ABSOLUTE-AS-LOAD`); and every heat key, `stress_free_temperature`, `prescribed_temperature`,
`inward_heat_flux`, `convection`, `heat_source_density` and `linear_expansion_coefficient` ("…
has no heat; use mechanics.thermoelastic3d").

A traction is three entries; two are refused with `E-VALUE-FORM`: "traction is a global [x, y, z]
vector of three entries; for a normal load on a plane face use gauge_pressure". One boundary
with both a traction and a gauge pressure is refused: "'x1' also has a traction; give that
boundary one entry".

## Supports

`"fixed"` and `"roller"`, with the rules, words and rigid-motion check of
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#supports). An outer face that no
support or load names is traction free, reported once as `I-DEFAULT-BOUNDARY` at
`physics.<name>.supports.<tag>`: "boundary 'z1' has no support: it is traction free".
`simcase.elasticity3d_supports(doc, mesh)` gives the components each support holds;
`simcase.check_elasticity3d(doc, mesh)` refuses as `run` does before the solve, without solving.

## Loads

- **Traction** acts on the triangles its name selects, as given.
- **Gauge pressure** is taken only on one plane face normal to x, y or z, decided on the mesh. It
  becomes the constant traction −p s e_a, with e_a the axis and s the sign of the outward normal
  along it, read from the tetrahedron that owns each triangle (never from the winding). Anything
  else is refused: "a pressure needs one plane face normal to x, y or z; rod.side is not one (give
  a traction)".
- **Body force** is one constant vector over the whole mesh.

A load name that is a face tag of the mesh is passed to galerkin as that tag. Any other name,
such as `domain.x1`, is passed as its triangles under an internal tag on a shallow copy of the
mesh. Its triangles are taken out of the tags they overlap, because galerkin tags each outer face
once. The summary's `boundary_tags` list only the mesh's own tags.

Refused on the mesh before the solve, each `E-CONTRACT`:
- two load names sharing a mesh triangle: "'x1' and 'domain.x1' share mesh faces and both carry a
  traction or gauge pressure; give that face one entry";
- a load with a nonzero component on faces of a support that holds that component: "…:
  loads the z component of a face whose z displacement support 'z1' holds". A corner triangle
  between two held sides is no face of a support: a plate clamped all round takes its pressure on
  a coarse mesh too.

## Run

The runner meshes once. Before any solve, in this order, it applies:

1. the size bound (`E-MESH-COUNT`);
2. the supports;
3. the rigid-motion rule;
4. the load rules.

It then calls `galerkin.solve_elasticity_3d` with E and ν by region, the sorted
`prescribed_displacement = {(node, component): 0.0}`, the tractions by tag and the body force. A
document run and this direct call give byte-identical arrays. Any refusal of the solver reaches
`run` as `E-CONTRACT` at `physics.<name>` with its own sentence ("physics.load: the elastic solve
failed: …"). A result that is not finite is refused with `E-DOMAIN`.

After the solve, as in `mechanics.thermoelastic3d`, a backstop refuses a free residual above 1e-8
of the load's scale ("the elastic system is too ill-conditioned to solve accurately …"). Here the
scale is the largest, over tetrahedra, of max |σ_ij| · V^(2/3), a stress times an element area.
With no load it is zero, and only an exactly zero residual is accepted: a document without loads
answers zeros.

`"results": {"mesh_check": true}` solves the document again with every tetrahedron split in eight and says how much the displacement
changed, and whether a finer mesh would settle the largest stress ([3D documents](mesh_check.md#3d-documents)).

## Warning of too few elements in bending

Static documents (`elasticity3d`, `thermoelastic3d`) and `modes3d` on linear tetrahedra are judged by
[their own stress](../galerkin/stress_recovery.md#in-documents) after the solve, and those with
[bolts or links](mechanics_connections3d.md#how-accurate-is-a-bolted-joint) for the tightening and the loads apart. This section is about the
other 3D structure kinds, and frequencies with `connections`.

There `W-P1-LOCKING` (a warning, at `mesh.element_size`) is raised from the mesh and the supports alone when, along x, y or z, a body

- reaches at least 2 thicknesses from its supports: the distance, in the plane normal to that axis, from its
  farthest node to the nearest node whose displacement along the axis is held. It is 0 for a body fixed over its base; and
- has fewer than 6 elements across that thickness: its extent along the axis over the element size.
  Half of the body's volume is in tetrahedra of at least that size, a tetrahedron's size being its largest extent along x, y or z.

| Elements across | Tip deflection, cantilevers 2 to 5 thicknesses long | First frequency, width = thickness | First frequency, width = length |
|---|---|---|---|
| 1 | −65 to −76 % | +28 to +50 % | +61 to +93 % |
| 2 | −42 to −45 % | +10 to +13 % | +29 to +34 % |
| 4 | −18 to −19 % | +3 to +4 % | +10 to +11 % |
| 6 | −8 to −10 % | +2 to +3 % | +5 % |
| 8 | −5 to −6 % | +1 % | +3 % |

The reference is a mesh of 27-node hexahedra. The thresholds were chosen from this table. On three cases that were not
used for it (a beam held at both ends, a plate held on its sides, a strip of ten layers), 4 elements left the
deflection 7 to 17 % short, with the warning, and 7 elements 4 to 7 %, without it.

The kinds that raise it on linear tetrahedra: `transient_thermoelastic3d`, `buckling3d`,
`harmonic3d`, `transient3d`, `response_spectrum3d`, `random_vibration3d`, `hygrothermal3d`,
`prestressed_modes3d`, `prestressed_harmonic3d` and `rotating_modes3d`. At `element_order: 2`,
`thermoelastic3d`, `buckling3d`, `hygrothermal3d`, `prestressed_modes3d`, `prestressed_harmonic3d` and `rotating_modes3d` raise `W-P2-THIN-PLATE` instead, for a thin plate on long ten-node tetrahedra: the
element size squared exceeds the thickness times the reach. The rule of both is
[`galerkin.slender_solid3d.slender_solids`](../galerkin/slender_solid3d.md), with measurements up to 1000 thicknesses.

On linear tetrahedra `buckling3d`, `harmonic3d`, `transient3d`, `response_spectrum3d` and `random_vibration3d` also judge
the [stress of their solution](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff). When both find
the mesh too coarse there is one warning, at `mesh.element_size`, with the size to use and the error the solution shows.

The check does not see the load. It also warns for a bar in pure tension or compression, where `accept` acknowledges it;
`simcase run --strict` exits 3 when it is not acknowledged. It reads the outer box of each separate body, so it
misses a thin part of a thick body, a tube, a shell, an L-shape and a body that is thin along another direction. A
body shorter than 2 thicknesses is not reported either, although a coarse mesh of it is inaccurate too: a cube
pushed sideways deflects 33 % too little with 2 elements. The warning changes no result.

### Large models and the AMG preconditioner

Above 10,000 free unknowns the elastic system is mostly solved by iteration, and above 100,000 only so. `"preconditioner": "amg"`
preconditions it with galerkin's [algebraic multigrid](../galerkin/elasticity3d.md#optional-amg-preconditioner), which knows the
six rigid motions of a solid. It needs the optional PyAMG (`galerkin[amg]`); without it the document is refused before meshing.
In `mechanics.thermoelastic3d` the heat solve takes it too, at either `element_order`. Which systems are iterated, what is accepted and the
size bounds stay as they are, and a document without the key gives the same bits.

A heated 10 mm cube of `mechanics.thermoelastic3d`, the whole run with its files, one thread of a 4-core Linux x86-64 machine:

| Unknowns | Iterations, `"diagonal"` / `"amg"` | Time | Peak memory |
|---|---|---|---|
| 221,865 | 2,481 / 91 | 43 to 54 s / 35 to 39 s (three runs each) | 0.86 / 1.11 GiB |
| 1,497,780 | 4,730 / 120 | 616 and 686 s / 297 and 326 s | 3.7 / 6.9 GiB |

So it pays from about 200,000 unknowns on, and costs memory: twice the default's peak at the size bound. Smaller cubes, of 70,000
unknowns, take longer with it.

It also solves models that the default refuses: a 20 × 20 × 1 mm cantilever plate of 299,538 unknowns and a 40 × 4 × 4 mm bar
of 262,701. The refusal names the key.

The summary of a document that gives the key says in `solver` what the elastic solve did: `requested`, the `preconditioner` its
iteration used (null when it was factorized without one), `iterations` and `factorized`. A line is printed too. Up to 100,000
unknowns a body that reaches far from its supports is factorized as before, and the key changes nothing there.

Judged on 22 documents fixed before any was solved (2026-12-23): cubes in µm, mm and m, on rollers, Poisson ratios 0.49 and 0.499, layers
softer by 1e3 to 1e6, a thin bond, plates, bars, heated stacks, ten-node tetrahedra. The reference of the small ones is a
factorization refined in long double.

| Check | Result |
|---|---|
| Accepted answers of the 17 small and ten-node documents: displacement within 1e-9, stress within 1e-8 of the reference | met: 3e-11 and 1e-10. The default is within 2e-9, where a layer 1e5 times softer is factorized |
| Large documents (215,475 to 299,538 unknowns) that the default solves: the same answers | met: 2e-14 and 5e-14, three documents |
| Large documents that the default refuses | both solved; a 1000 times stricter correction moves them by 2e-11 |
| Four faults put into the iteration: no wrong answer accepted | met: 1e-11 at most; two of them end in the factorization |

A layer 1e6 times softer is refused with either preconditioner, as too ill-conditioned.
Documents on hexahedra and documents with bolts or connections do not take the key.

## Results

The result format is `mechanics.elasticity3d-result-v1`, layout
`elasticity3d-p1-node-tet-regions-v1`. `summary.json` has the envelope, field maps, route,
regions, materials and mesh of `mechanics.thermoelastic3d`, the echoed `supports`, `traction`,
`gauge_pressure` and `body_force_density` (null when absent), and these values:

| Summary key | Meaning |
|---|---|
| `maximum_displacement`, `maximum_displacement_node`, `maximum_displacement_position` | the largest nodal \|u\| (m), its node and its position |
| `maximum_von_mises_stress_by_region` | the largest per-tetrahedron von Mises stress of each region (Pa) |
| `reaction_force_by_support` | `{support: {"unit": "N", "values": [Fx, Fy, Fz]}}`, split as in [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#reaction-force-per-support) |
| `reaction_moment_by_support` | `{support: {"moment": {"unit": "N m", …}, "about": {"unit": "m", …}}}`: the moment of the support's traction about the centroid of its faces, `about`; with the forces it balances the loads about any point. For the force of a bolt see [the bolts of a bracket](mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket) |
| `reaction_sign` | the sign convention, in words, as in `mechanics.thermoelastic3d` |
| `reaction_force`, `force_imbalance`, `maximum_residual_force` | the total reaction, applied plus reaction force, and the largest free residual (N) |
| `rounding` | `checked`, and how far rounding can still have moved the displacement and the strain, relative ([rounding in slender bodies](../galerkin/elasticity3d.md#rounding-in-slender-bodies)); the numbers are null when `checked` is false, and the printed report says so |
| `applied_force` | the sum of the nodal body force and traction (N) |
| `strain_energy` | ½ Σ V σ:ε (J); with zero prescribed displacement it equals ½ u · f |

`fields.npz` holds the mesh (`node_coordinates`, `tetrahedra`, `tetrahedron_regions`), the solid
(`displacement`, `strain`, `stress`, `von_mises_stress`, `applied_force`, `reaction_force`,
`residual_force`) and the held components (`prescribed_node_ids`, `prescribed_components`), as
`mechanics.thermoelastic3d` names them, without the heat arrays. Export to other formats refuses
this layout as unsupported; read `fields.npz`.

## Small-strain theory

`W-SMALL-STRAIN` (a warning, at `physics.<name>`) follows the solve when the solution itself turns or strains too much for
the theory it was solved with. Results do not change.

| Types | Reported when |
|---|---|
| `mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d`, `mechanics.thermoelastic3d`, `mechanics.transient3d` (at its largest deflection) | 1 % of the volume turns by more than 0.3 rad or strains by more than 5 % |
| `mechanics.plate2d`, `mechanics.shell3d` | a rotation above 0.3 rad |
| `mechanics.frame3d` | equilibrium on the deformed frame changes a displacement, a member's deflection or the force that moves a support by more than a few per cent, or the loads are above the buckling load ([its own test](frame3d.md#what-a-run-says-about-its-own-answer)) |
| `mechanics.plate2d` with a temperature | also a deflection above half the thickness |
| `mechanics.elasticity2d` (supports at zero), `mechanics.elasticity3d`, `mechanics.shell3d` and `mechanics.plate2d` without a temperature | also when large-deformation theory would change the deflection by more than about 10 %; not checked with an orthotropic material |

A cantilever with an end load is about 4 % off in deflection at an end rotation of 0.3 rad and 10 % at 0.5. A document whose
deflection reached 95 % of the length ran in silence before. `"accept": {"W-SMALL-STRAIN": "reason"}` acknowledges it.
[`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md) follows large deformation, and
[`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md) that of plates and shells.

**No warning is not a proof against buckling.** A column above its buckling load is reported only when a side load bends it
enough, except in `mechanics.frame3d`, which tests it. Use [`mechanics.buckling3d`](mechanics_buckling3d.md) or
[`mechanics.frame_buckling3d`](frame3d.md).

**A thin body whose ends cannot move in** stretches as it bends, at rotations far below the bound: a strip 20 times as long as thick,
clamped at both ends, is given 32 % too much deflection by linear theory at a linear deflection of 0.93 thicknesses. The two
elasticity types judge that too, at the cost of a second linear solve when the deflection of a slender body is large enough to matter.
The message gives the ratio; [what it is and what it misses](../galerkin/large_deflection.md). **Heated shells and the thermoelastic
types do not judge it.** Shells do, at 1 to 2 % of the solve. Documents with bolts, links or springs are judged with them.

A plate document cannot state whether its edges can move in. The estimate takes the supported edges as unable to (a laminate's
`membrane_supports` are used as given), so a plate between two opposite supports that can slide in is reported although linear
theory is right for it. If the supports let the edges move in, accept the warning. Modes, buckling, contact and plasticity documents are not judged.

## Hexahedra

`"mesh": {"element_size": "0.5 mm", "element_type": "hexahedron"}` with `element_order` 1 (8 nodes a cell) or 2 (27 nodes)
solves the same document on a grid of box cells with [`galerkin.hexahedra`](../galerkin/hexahedra.md). The key is taken by
`mechanics.elasticity3d`, [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md) (heat and solid on one mesh) and
[`mechanics.modes3d`](mechanics_modes3d.md); every other type refuses it by name. Absent, or `"tetrahedron"`, nothing changes.
`element_order` is required with it. No mesher is needed: boxes run without meshloom.

**When to use it.** Tetrahedra of this type are too stiff in bending. The same documents, against a fine 27-node mesh (which is
0.09 % from beam theory on the cantilever):

| Model, `element_size` | Tetrahedra | Hexahedra, order 1 | Hexahedra, order 2 |
|---|---|---|---|
| Cantilever 10 × 1 × 1 mm, end shear, tip deflection, 1 mm | −66 %, 204 unknowns | −0.54 %, 132 | −0.18 %, 567 |
| the same, 0.25 mm | −17 %, 5,460 | −0.27 %, 3,075 | −0.03 %, 19,683 |
| Plate 20 × 10 × 0.5 mm clamped on one side, first frequency, 1 mm | +118 %, 3,366 | +0.04 %, 1,386 | +0.07 %, 7,749 |

| Model | Use |
|---|---|
| Plates, strips, cantilevers, layer stacks: anything that bends, or cells wider than a layer is thick | hexahedra, `element_order` 2. Across the thickness: 1 cell for displacements, frequencies and `corner_stress`; 6 for the cell means `stress` and `von_mises_stress` |
| the same where every unknown counts | hexahedra, 1. The cells of this grid are always boxes, so 8-node cells do not lock here |
| A compact block | hexahedra 2; for thermal stress ten-node tetrahedra are as good |
| Many small boxes scattered over a wide body | count the cells first (below) |
| Curved or sloped faces | tetrahedra |

**Shapes.** Boxes, slab layers, rectangular extrudes, a background and voids: every face normal to x, y or z. A cylinder, a sphere, a
circular, trapezoidal or polygonal extrude and footprint layers are refused as `E-3D-COMBINATION` at the feature, before any
meshing. They are never meshed with tetrahedra instead.

**The grid.** Grid lines run through every face, across the whole component, and each interval is cut into the fewest equal parts at
most `mesh.element_size` long; a thin layer gets one cell. Boundary names, selections, boundary tags and region names are
those of the tetrahedral mesh of the same document. `simcase.build_hexahedra3d(document)` gives the grid without solving,
`simcase.quadratic_hexahedra3d` of it the 27-node mesh, and `simcase.estimate_hexahedra3d(document)` the exact numbers of
cells and nodes, or the refusal of a size over a limit, without building it. Small
boxes multiply the cells, because their lines cross the component. A 100 × 100 × 4 µm stack with 2 µm vias at 5 µm:

| Vias | 1 | 4 | 16 | 64 |
|---|---|---|---|---|
| Cells | 1,452 | 1,872 | 5,040 | 42,822 |

`I-MESH-ESTIMATE` gives the exact count and the longest side of a cell over its shortest. Above
`mesh.element_count_limit` the run is refused before any cell is built (`E-MESH-ESTIMATE`). `W-MESH-ASPECT` warns of a cell over
10,000 times as long as thick and names the two faces that nearly coincide.

**Results.** `fields.npz` holds `hexahedra` (H, 8 or 27) and `hexahedron_regions` in place of the tetrahedra, in the node order of
[`galerkin.hexahedra`](../galerkin/hexahedra.md#mesh-format), under the layouts `elasticity3d-hex8-node-cell-regions-v1`,
`-hex27-` and their thermal and modal counterparts. `stress`, `strain` and `von_mises_stress` are the mean of each cell, which leaves out
the bending inside it. `corner_stress` (H, 8, 3, 3) is the stress at the corners of each cell, `hexahedra[:, :8]`, and
`maximum_corner_von_mises_stress_by_region` its largest von Mises stress. The largest bending stress of the 10 × 1 × 1 mm cantilever
under a 1 MPa end shear is 60 MPa at the clamp and 30 MPa halfway by beam theory (Poisson ratio 0.3 here):

| Cells across, `element_order` | Largest cell mean, von Mises | Corner σ_xx at the clamp | Corner σ_xx halfway |
|---|---|---|---|
| 1, 1 | 1.7 MPa | 54.4 MPa | 32.8 MPa |
| 1, 2 | 1.7 MPa | 59.7 MPa | 30.3 MPa |
| 2, 1 | 28.7 MPa | 57.4 MPa | 31.4 MPa |
| 2, 2 | 27.6 MPa | 62.9 MPa | 30.1 MPa |
| 4, 2 | 42.8 MPa | 71.5 MPa | 30.0 MPa |

The value at the clamp grows with refinement because the exact 3D stress is infinite along a clamped edge. `W-CELL-MEAN-STRESS` (a warning, at
`mesh.element_size`) is raised when a body reaches at least 2 thicknesses from its supports with fewer than 6 cells across; with n cells the
means leave out about one part in n of the largest bending stress. `accept` acknowledges it, and `simcase run --strict` exits 3 otherwise. A body shorter than
that is not reported, nor a thin part of a thick body, because the thickness is the whole body's: a 0.5 mm fin on a 4 mm block gave 17.5 MPa as the largest
cell mean and 135 MPa at the corners, 120 MPa by beam theory, without a word. The load is not looked at, so a bar clamped at one end and only pulled is reported too. `strain_energy` is half the work of the nodal forces.

**Limits.**

- One `mesh.element_size` for the whole grid: `mesh.controls` and a feature's own `element_size` are refused (a lone `layers`
  feature keeps its own). `results.derived` and `results.mesh_check` are refused. A temperature-dependent conductivity table and an
  `orthotropic` material are refused.
- Studio takes `mechanics.elasticity3d` and `mechanics.modes3d` on hexahedra
  ([how](studio_3d.md#on-hexahedra)), not `mechanics.thermoelastic3d`; `simcase.export` does not convert these layouts. Both name the reason.
- `solve_elasticity3d` and its siblings take a given mesh of tetrahedra only.
- `W-CONVECTION-CORNER` of [coarse elements where convection meets a fixed temperature](thermal_regions2d.md#convection-beside-a-fixed-temperature) is raised as on tetrahedra. Its
  factors were fitted to triangles and tetrahedra. On hexahedra, at corners of 90, 180 and 270 degrees, the share told was 0.46 to 1.9 times
  the true one, and none above 5 % was missed.
- [Small-strain theory](#small-strain-theory) is judged as on tetrahedra, on the strains of these cells. A strip of 60 × 10 × 1 mm clamped at both
  ends and pressed with 300 bar deflected by 59.5 mm without a word until 2026-12-24.
- Size, in displacement unknowns (3 × nodes): at most 520,000 in a static solve at order 1 and 310,000 at order 2; above 65,000 and 73,000 it is solved by iteration alone (at order 2 a thin or slender grid may still be factored, next item), and those are the bounds of `mechanics.modes3d` (`E-MESH-COUNT`, before the mesh is built). They are the largest points of a steel cube that kept the peak memory of a fresh process within 4,096 MiB, one thread: static 526,848 (2,751 MiB, 157 s) and 311,469 (3,772 MiB, 156 s), modes 65,856 (4,077 MiB, 229 s) and 73,167 (3,449 MiB, 200 s). The next points, 862,488, 397,953, 73,167 and 89,373, were over
- A static solve of order 2 above 73,000 unknowns may still be factored when its memory is estimated at 3 GiB or less. The estimate counts the smallest
  cross-section of the grid, so a board of 41 × 31 × 3 cells (80,463 unknowns) is solved in 14 s in all (other shapes near the limit took 17 to 116 s), where the iteration alone
  gave up after 80 s because of its flat cells. A first limit of 4 GiB was registered, not met: a grid of 22 × 22 × 9 cells took 4.54 GiB, above the
  4,096 MiB it was to stay in. With 3 GiB six new shapes took 3.38 GiB at most.
- Near a Poisson ratio of 0.5 and for very flat cells see the [limits of the elements](../galerkin/hexahedra.md#limits).

**Validation.** Registered before the implementation; `tests/simcase/test_mechanics_hexahedra3d.py`.

| Check | Registered | Measured |
|---|---|---|
| D0 seven documents without the key, before and after | every array identical | identical |
| D1 a run against `galerkin.hexahedra` called directly, three types, both orders | identical | identical |
| D2, D3 volumes of regions, areas of boundary names and selections against the geometry's exact integers | 1e-12 | met |
| D4 uniform tension and free expansion on overlapping boxes | 1e-10 | met |
| D5 cantilever 10 thicknesses long, 2 cells across, against Timoshenko | 2 % | −1.3 % (order 1), −0.8 % (2) |
| D6 first frequency of a strip 40 thicknesses long, 2 cells across, against Euler–Bernoulli | 1 % | −0.03 %, −0.04 % |
| D7 curvature of a three-layer strip (0.5, 0.02, 0.3 mm) at 1 mm | 0.5 % | −0.002 %, 0.000 % |
| D8 column under its weight: order of the displacement; exact at order 2 | 1.8; 1e-10 | 2.00; met |
| D8 axial modes of the column: order | 1.8, 3.5 | 2.00, 3.93 |
| D9 layered wall with fixed temperature or flux, and convection: temperature and heat | 1e-10 | met |
| D10 reactions against loads and moments; the same model in µm and m | 1e-9 | met |
| D11–D13 refusals: shapes, orders, other types, free motions | code and path; free motions in the words of the tetrahedral run | met |
| D14 the count before and after | equal | equal |
| D15, D16 what Studio does not take it refuses by name; no meshloom needed | as stated | met |

A box inside another has no exact solution here beyond D4: a via stack was compared with ten-node tetrahedra on finer and finer meshes
only (largest displacement 9.07e-11 m at order 2 and 0.5 µm against 9.02e-11 m on tetrahedra at 0.6 µm, both still rising).

## Validation

`tests/simcase/test_mechanics_elasticity3d.py` holds the checks fixed before implementation
(2026-12-04). Measured on Linux, 2026-12-04:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| ME1 | The document above on tetrahedra (`model3d-via-stack.json` with z0 fixed and a traction on x1; meshloom route) through `simcase.run`, against `solve_elasticity_3d` called directly; also through `solve_elasticity3d` on the `mesh3d_from_arrays` read-back | SHA-256 of u, σ and the reactions identical | identical |
| ME2 | One material (E 200 GPa, ν 0.3), rollers on x0, y0, z0, a 10 MPa traction on x1, on the extrude, meshloom and builder routes, against σ = t eₓeₓ, u = (t x/E, −ν t y/E, −ν t z/E) | u ≤ 1e-10 relative; σ ≤ 1e-9 t | u ≤ 2.3e-15, σ ≤ 8.6e-15 |
| ME3 | ME2 with a 10 MPa gauge pressure on x1, and on x0 with the roller moved to x1 | as ME2; the loaded face moves into the body | as ME2 |
| Cube | Rollers on x0, y0, z0, the same pressure on x1, y1, z1 (extrude, meshloom), against σ = −p I and ε = −p(1 − 2ν)/E I | u ≤ 1e-10; σ ≤ 1e-9 p; ε ≤ 1e-10 | ≤ 2.2e-15; ≤ 3.9e-15; ≤ 7.6e-15 |
| ME4 | A column 0.1 × 0.1 × 0.4 m along z (E 200 GPa, ν 0 so the 3D solution is the 1D one), z0 fixed, the four sides on rollers, its weight b = 7850 × 9.81 N/m³ along −z, at 50, 25 and 12.5 mm (extrude route), against u_z = −(b/E)(L z − z²/2), σ_zz = −b(L − z) | RMS centroid displacement order ≥ 1.8 per halving; RMS centroid stress ratio ≤ 0.75 per halving (or error ≤ 1e-10 bL); tetrahedra ≥ 4× and z levels ≥ 2× per halving; the reaction equals the weight within 1e-10 | orders 1.98 and 1.99; ratios 0.508 and 0.504; 384, 3072, 24576 tetrahedra and 9, 17, 33 levels; passes |
| ME5 | Supports that free a motion (four sets), a pressure on a curved face, a load on a held component, two loads on one face, a load inside the body, a missing E, ν ∈ {0.5, −1, 0.7, −1.5} | refused in words before any solve | all |
| ME6 | The document above with a traction (1, 0.3, −0.2) MPa and a body force (1e9, 0, −2e9) N/m³: \|Σ(applied + reaction)\| / \|Σ applied\| | ≤ 1e-8 | 6.5e-16 |

The finest column has 12,768 free unknowns, so galerkin solves it iteratively. Its backstop
ratio is checked against the discretization error at each size: at most 1e-3 of it (measured
3.9e-14, 1.0e-13 and 5.8e-13).

**Independent reference.** On the same mesh, scikit-fem agrees with this kind within 7.1e-15 for
a traction, a pressure and a body force (gate 1e-9):
[3D solid mechanics with loads](../../reference-comparisons.md#3d-solid-mechanics-with-loads). The
engine's own scikit-fem check is `tests/galerkin/test_crosscheck_skfem_elasticity3d.py`.

**ME7 and ME8 (study, recorded only, no gate).** `tests/simcase/test_mechanics_elasticity3d_study.py`:

- ME7, a cantilever 10 × 1 × 1 mm (E 200 GPa, ν 0.3), fixed on its left end, a 1 MPa shear along −z
  on its right end, against the Euler–Bernoulli tip deflection P L³/(3 E I) = 2.0e-5 m (shear
  deformation adds about 1 % at this L/h, and the error below includes it):

  | Element size | Tetrahedra | Tip deflection | Error |
  |---|---|---|---|
  | 0.5 mm | 984 | 1.097e-5 m | 45.1 % |
  | 0.25 mm | 7032 | 1.654e-5 m | 17.3 % |
  | 0.125 mm | 56208 | 1.895e-5 m | 5.2 % |

  Slopes 1.38 and 1.73 per halving. No pass is claimed.
- ME8, the backstop's ratio on the two strips that set the 1e-8 line for
  `mechanics.thermoelastic3d`, loaded by a 1 kPa end shear instead of heat (the
  [table under Limitations](#limitations)).

## Limitations

- **Linear tetrahedra are stiff in bending.** ME7's cantilever misses the Euler–Bernoulli tip
  deflection by 45 %, 17 % and 5.2 % at 0.5, 0.25 and 0.125 mm. The run reports it as `W-P1-LOCKING`, but [not always](../galerkin/stress_recovery.md#limits):
  check bending-dominated results by mesh refinement.
- **The backstop's margin on a slender, traction-loaded cantilever is about 6×, against about
  100× for `mechanics.thermoelastic3d`.** The scale was registered as the largest applied nodal
  force; on a held strip that put the free residual 79 to 200 times above the 1e-8 line (ME8's stop
  condition), because in bending the internal forces exceed the applied nodal forces by about
  length / thickness. The scale was changed after measuring to the largest stress times an element
  area. Free residual over each scale, end shear 1 kPa:

  | Scale | 40 × 0.2 × 0.1 mm at 0.2, 0.1, 0.05 mm | 360 × 0.2 × 0.01 mm at 0.2 mm |
  |---|---|---|
  | largest applied nodal force (registered) | 7.9e-7, 1.4e-6, 2.0e-6 | 0.22 |
  | largest reaction | 6.7e-10, 1.4e-9, 1.6e-9 | 7.8e-7 |
  | largest max \|σ_ij\| · V^(2/3) (used) | 1.25e-9, 1.42e-9, 1.68e-9 | 9.6e-6 |

  The 360 mm strip at 0.1 and 0.05 mm is over the size bound. The thermal kind measured 7.6e-11 to
  1.2e-10 on the 40 mm strip. A part more slender than this can be refused though its supports hold
  it; model it shorter or thicker, or as a plate.
- **The column's end displacement is recorded, not gated.** It was registered as falling at an
  order of at least 1.8 at each halving, or being exact at the nodes as 1D linear elements are.
  It fell at 1.70 and 1.84. The layered tetrahedral mesh is not nodally exact: the largest nodal
  errors are 5.1e-3, 1.6e-3 and 4.4e-4 of the end value. The gate was changed after seeing these
  numbers, to a strict decrease only. ME4's RMS displacement order and stress ratio remain the
  gated convergence evidence.
- Gauge pressure only on plane faces normal to x, y or z; a curved or inclined face takes a
  traction. One constant traction vector per name and one body force for the whole mesh: no
  per-region body force, no gravity from density, no point loads, no prescribed nonzero
  displacement.
- Rollers only on plane faces normal to x, y or z, as in `mechanics.thermoelastic3d`. Bonded at
  every interface, small strain, constant isotropic or orthotropic materials.
- The size bound of 1,500,000 displacement unknowns (`E-MESH-COUNT`) is that of
  `mechanics.thermoelastic3d`, and so is the rule above 100,000 unknowns: the elastic system is
  solved by iteration alone, and a model the iteration does not solve is refused
  ([Limitations](mechanics_thermoelastic3d.md#limitations)).
- The results of `run` are not exported to other formats.
