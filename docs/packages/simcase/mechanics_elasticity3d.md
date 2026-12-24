# Static stress under loads on a 3D component (`mechanics.elasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_elasticity3d.md)

[Documentation home](../../README.md)

`mechanics.elasticity3d` solves small-strain isotropic linear elasticity on one `3d` component of
a version 1 geometry block, under surface tractions, gauge pressures and a uniform body force, with
no heat. It is the kind `mechanics3d`. Geometry, mesh routes, boundary names and supports are
those of [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md), which lives in the same
module. The solve is [`galerkin.solve_elasticity_3d`](../galerkin/elasticity3d.md) on linear
tetrahedra. The 2D sibling is [`mechanics.elasticity2d`](mechanics2d.md). Studio's
[3D model](studio_3d.md#structure-and-natural-frequencies) builds and runs models of this
kind, and **File › Open** opens a JSON document of it there.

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
    "body_force_density": ["0 N/m^3", "0 N/m^3", "-1e9 N/m^3"]}},
  "mesh": {"element_size": "40 um"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_load.json"))
result.displacement, result.stress, result.von_mises_stress   # (N, 3) m, (T, 3, 3) Pa, (T,) Pa
result.summary()["reaction_force_by_support"]                 # {"z0": {"unit": "N", "values": [...]}}
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

Linear tetrahedra are too stiff in bending. A 100 × 10 × 10 mm cantilever
under an end shear deflects 17.3 % less at its tip than beam theory with 4 elements through its height, 5.2 % less with 8
and 3.5 % less with 10. The run warns of it ([`W-P1-LOCKING`](#warning-of-too-few-elements-in-bending)).
Refine until the result stops changing. This kind has no second-order elements;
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
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.traction` | `{boundary: [x, y, z]}` in Pa: the total traction σ·n, a global Cartesian vector |
| `physics.<name>.gauge_pressure` | `{boundary: p}` in Pa, **positive into the body**: traction = −p n, n the outward normal |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the [warning](#warning-of-too-few-elements-in-bending) |
| `physics.<name>.body_force_density` | `[x, y, z]` in N/m³ over every region; absent: none |
| `mesh.element_size` | required, as for `thermal.steady3d` |

Every used material gives E and ν; a missing one is `E-PROPERTY-MISSING`, for example
"copper gives no Young's modulus; mechanics.elasticity3d needs youngs_modulus for every
material". Other material constants, such as a thermal conductivity, are ignored. Refused by
name: E and ν on the physics entry ("… takes it from materials.<m>"); `prescribed_displacement`;
`gravitational_acceleration` (give the weight as `body_force_density`, such as
`["0 N/m^3", "0 N/m^3", "-77000 N/m^3"]`); `force` (no point loads); `plane`; `absolute_pressure`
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

## Warning of too few elements in bending

`W-P1-LOCKING` (a warning, at `mesh.element_size`) is raised before the solve when, along x, y or z, a body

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

The other 3D structure kinds on linear tetrahedra raise it too: `thermoelastic3d`, `transient_thermoelastic3d`, `buckling3d`,
`harmonic3d`, `transient3d`, `response_spectrum3d`, `random_vibration3d` and
`topology3d`. At `element_order: 2`,
`thermoelastic3d` and `buckling3d` raise `W-P2-THIN-PLATE` instead, for a thin plate on long ten-node tetrahedra: the
element size squared exceeds the thickness times the reach. The rule of both is
[`galerkin.slender_solid3d.slender_solids`](../galerkin/slender_solid3d.md), with measurements up to 1000 thicknesses.

The check does not see the load. It also warns for a bar in pure tension or compression, where `accept` acknowledges it;
`simcase run --strict` exits 3 when it is not acknowledged. It reads the outer box of each separate body, so it
misses a thin part of a thick body, a tube, a shell, an L-shape and a body that is thin along another direction. A
body shorter than 2 thicknesses is not reported here either (a cube pushed sideways deflects 33 % too little with 2 elements);
the check after the solve, below, reports it. The warning changes no result.

### After the solve: stress that jumps between the elements

`elasticity3d`, `thermoelastic3d`, `plasticity3d`, `hyperelasticity3d` and `finite_strain_plasticity3d` on linear tetrahedra also read their
solution and raise `W-P1-LOCKING` when the mesh was not reported before the solve. This check sees the load. The stress is
constant in a linear tetrahedron; its volume-weighted average at the nodes, within each region, is a better stress. The elastic
energy of the difference, over itself plus that of the stress, is the share the warning gives. It is reported from 4 % on, and from 2 %
on when a material has a Poisson ratio of 0.45 or more, on the most loaded step of a path. Where the stress is uniform the
share is 0 whatever the Poisson ratio is, so a confined block or a stretched bar does not warn.

It finds what the first check misses: a stubby body, and linear tetrahedra that lock near a Poisson ratio of 0.5. Measured on random documents
with closed forms or a fine ten-node mesh as the reference (the seeds were fixed before the run, 12 kinds of model):

| Linear tetrahedra | Result |
|---|---|
| Error over 5 %, no warning | 0 of 373 |
| Error within 1 %, warned | 1 of 156 (a bimetal strip, by the first check) |
| Blocks with a Poisson ratio of 0.48 to 0.4995, 2 to 7 elements across | all 60 wrong by 10 to 69 %, all warned |
| Warned models solved with `element_order: 2` and 3 or more elements across | within 4.4 % (46 models; 5 more pass the size limit of ten-node runs) |
| Warned models with a Poisson ratio below 0.45, refined until the warning goes | within 4 % |
| Warned models with a Poisson ratio above 0.49, elements halved | still up to 31 % too stiff |

Both limits were set after looking at other random models. The energy of the jumps is not the error itself: near the limits a warned model can be
4 % off. Only displacements were compared, not stresses. `contact3d` and the vibration and transient kinds do not have this check. The document at the top of this page warns: its
4 µm stack has about one element per layer, and its largest displacement is 4 % too small.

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
| `reaction_sign` | the sign convention, in words, as in `mechanics.thermoelastic3d` |
| `reaction_force`, `force_imbalance`, `maximum_residual_force` | the total reaction, applied plus reaction force, and the largest free residual (N) |
| `applied_force` | the sum of the nodal body force and traction (N) |
| `strain_energy` | ½ Σ V σ:ε (J); with zero prescribed displacement it equals ½ u · f |

`fields.npz` holds the mesh (`node_coordinates`, `tetrahedra`, `tetrahedron_regions`), the solid
(`displacement`, `strain`, `stress`, `von_mises_stress`, `applied_force`, `reaction_force`,
`residual_force`) and the held components (`prescribed_node_ids`, `prescribed_components`), as
`mechanics.thermoelastic3d` names them, without the heat arrays. Export to other formats refuses
this layout as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_mechanics_elasticity3d.py` holds the checks fixed before implementation
(2026-12-04). Measured on Linux, 2026-12-04:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| ME1 | The document above (`model3d-via-stack.json` with z0 fixed and a traction on x1; meshloom route) through `simcase.run`, against `solve_elasticity_3d` called directly; also through `solve_elasticity3d` on the `mesh3d_from_arrays` read-back | SHA-256 of u, σ and the reactions identical | identical |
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
  deflection by 45 %, 17 % and 5.2 % at 0.5, 0.25 and 0.125 mm. `W-P1-LOCKING`
  reports it, with [these gaps](#warning-of-too-few-elements-in-bending). Check bending-dominated results by mesh refinement.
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
  every interface, small strain, constant isotropic materials.
- The size bound of 1,500,000 displacement unknowns (`E-MESH-COUNT`) is that of
  `mechanics.thermoelastic3d`, and so is the rule above 100,000 unknowns: the elastic system is
  solved by iteration alone, and a model the iteration does not solve is refused
  ([Limitations](mechanics_thermoelastic3d.md#limitations)).
- The results of `run` are not exported to other formats.
