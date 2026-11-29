# Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_thermoelastic3d.md)

[Documentation home](../../README.md)

`mechanics.thermoelastic3d` solves steady heat conduction on one `3d` component of a version 1
geometry block, then small-strain isotropic thermoelasticity on the same mesh with the solved
nodal temperature. It is a thin kind, like [`thermal.steady3d`](thermal_steady3d.md): the
same geometry, mesh routes and heat keys, plus convection and heat flux on outer faces, the
material constants of [region thermoelasticity in 2D](mechanics2d.md#material-regions-and-named-boundaries)
and two kinds of supports. The solves are `galerkin.solve_steady_heat_3d` and
[`galerkin.solve_thermoelasticity_3d`](../galerkin/thermoelasticity3d.md). The coupling is
one-way: no mechanical feedback to heat. Studio does not open this kind yet.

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
result `simcase.run` returns, bit for bit, with no mesh time. A mesh of another route or
component is refused by name.

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.thermal_conductivity` | k > 0 of every region of material `m` |
| `materials.<m>.youngs_modulus` | E > 0, such as `"170 GPa"` |
| `materials.<m>.poisson_ratio` | a bare number, −1 < ν < 0.5 (both exclusive; outside is `E-DOMAIN`) |
| `materials.<m>.linear_expansion_coefficient` | finite and signed, such as `"17 ppm/K"` |
| `physics.<name>.stress_free_temperature` | required, an absolute temperature above 0 K: the temperature at which the body is free of thermal strain |
| `physics.<name>.prescribed_temperature` | `{boundary: temperature}`; may be absent when a positive convection coefficient anchors the temperature |
| `physics.<name>.inward_heat_flux` | `{boundary: W/m^2}`, **positive into the body** |
| `physics.<name>.convection` | `{boundary: {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}` |
| `physics.<name>.heat_source_density` | one value, or `{region: value}` over the meshed regions; absent: no source |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}` |
| `mesh.element_size` | required, as for `thermal.steady3d` |

Every used material gives all four constants; a missing one is `E-PROPERTY-MISSING`, for
example "copper gives no thermal expansion coefficient". Library materials (`physmat:...`)
carry no mechanical constants and are refused by name. The material constants on the physics
entry, `prescribed_displacement`, `traction`, `gauge_pressure`, `body_force_density`,
`gravitational_acceleration`, `force` and `plane` are refused by name: this kind takes no loads
yet, and the thermal strain is its only source of stress. `outward_heat_flux` is refused with
the inward rule; the mean and volumetric expansion coefficients are refused by name.

A flux or convection name that is a face tag of the mesh is passed to galerkin as that tag.
Any other name, such as `domain.z1`, is passed as its triangles under an internal tag on a
shallow copy of the mesh; the summary's `boundary_tags` list only the mesh's own tags. Flux
and convection on one face add. An outer face with no thermal condition is insulated and is
reported once as `I-DEFAULT-BOUNDARY` at `physics.<name>.inward_heat_flux.<tag>`.

## Supports

- `"fixed"` holds all three displacement components of every node of the boundary at zero.
- `"roller"` holds the normal component at zero. It is taken only on one plane face normal to
  x, y or z, decided on the mesh; anything else is refused in words: "a roller needs one plane
  face normal to x, y or z; ball.surface is not one".
- An outer face with no support is traction free and is reported once as `I-DEFAULT-BOUNDARY`
  at `physics.<name>.supports.<tag>`.
- A node held by two supports keeps each held component once. Its reaction counts under the
  first support in document order that holds it.

**Rigid-motion rule.** After meshing and before any solve, every connected part of the mesh
must be held against all six rigid motions: three translations and three rotations about the
part's centroid. The test is the rank of the six motions at the held (node, component) pairs.
Supports that leave one free are refused with `E-CONTRACT` at `physics.<name>.supports`:
"Supports leave stack3d free to move or turn; fix one face, or add rollers on three faces."
The name is the component's. One fixed face, or rollers on three faces normal to x, y and z,
hold a box.

## Run

The runner meshes once. It resolves the supports and checks the rigid-motion rule, then solves
`galerkin.solve_steady_heat_3d`. Conductivity comes by region, the prescribed nodes come in
node order, and flux and convection on face tags. The nodal temperature then goes to
`galerkin.solve_thermoelasticity_3d` with E, ν and α by region, the stress-free temperature
and `prescribed_displacement = {(node, component): 0.0}` sorted. A document run and these
direct calls give byte-identical arrays.

## Results

The result format is `mechanics.thermoelastic3d-result-v1`, layout
`thermoelastic3d-p1-node-tet-regions-v1`. `summary.json` has the envelope, field maps, route,
regions, materials and mesh of `thermal.steady3d`, the echoed inputs (`stress_free_temperature`,
`prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`, `supports`)
and these values:

| Summary key | Meaning |
|---|---|
| `minimum_temperature`, `maximum_temperature`, `minimum_thermal_conductivity`, `maximum_thermal_conductivity`, `generated_heat_rate`, `outward_reaction_heat_rate`, `reaction_heat_rate_by_boundary`, `prescribed_nodes` | as in `thermal.steady3d` |
| `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | W out of the body through the flux and convection faces |
| `heat_rate_imbalance`, `relative_conservation_residual` | the heat balance with flux and convection included |
| `maximum_displacement`, `maximum_displacement_node`, `maximum_displacement_position` | the largest nodal \|u\| (m), its node (the first on ties) and its position (m) |
| `maximum_von_mises_stress_by_region` | the largest per-tetrahedron von Mises stress of each region (Pa) |
| `reaction_force_by_support` | `{support: {"unit": "N", "values": [Fx, Fy, Fz]}}`, the force the support exerts on the body; the supports add up to `reaction_force` |
| `reaction_force`, `force_imbalance`, `maximum_residual_force` | the total reaction, applied plus reaction force, and the largest free residual (N) |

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
| TS1 | The document above (card 1 of Studio's 3D view plus solid mechanics, 1132 tetrahedra on the meshloom route) through `simcase.run`, against the heat solve and `solve_thermoelasticity_3d` called directly; also through `solve_thermoelastic3d` on the `mesh3d_from_arrays` read-back | SHA-256 of u, σ and the reactions identical | identical |
| TS2 | One material, uniform 350 K, stress free at 300 K, rollers on x0, y0 and z0 (3-2-1), on the extrude, meshloom and builder routes, against u = αΔT(x − x₀) | \|u − u_ref\| ≤ 1e-10 relative, \|σ\| ≤ 1e-6·EαΔT | about 2e-15 and 7e-15 |
| TS3 | The [powered bar](../galerkin/electrothermomechanical_3d.md) with its source Q = 1000 W/m³ given directly (bar along z, k = 2 W/(m K), z0 at 300 K, z1 convecting at h = 20 W/(m² K)), ν = 0, rollers on both ends and the four sides, at 50, 25 and 12.5 mm, against σ = E(ε − αθ I) with ε_zz = α(θ − mean θ) and the end forces ±Eα·mean θ·A = ±7 kN | at the finest size: σ ≤ 15 %, u ≤ 5 %, end forces ≤ 3 %, decreasing | σ 22.3, 12.0, 6.2 %; u 3.2, 0.88, 0.18 %; forces 3.1, 0.77, 0.19 % |
| TS4 | Four support sets that free a translation or a rotation: a roller on z0; rollers on z0 and x0; rollers on the four sides; rollers on both ends. Also a material without `linear_expansion_coefficient` and ν ∈ {0.5, −1, 0.7, −1.5} | refused in words before any solve | 4/4, and both refusals |

The errors are normalized as in the galerkin powered-bar test: by \|σ_zz\| = 2.8 MPa, by the
peak axial displacement, and by the end force.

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

### Independent reference: scikit-fem on the same mesh

`tests/simcase/test_crosscheck_skfem_thermoelastic3d.py` compares this kind, run through
`simcase.run`, with scikit-fem on the same mesh. Its checks were fixed before measuring.
scikit-fem assembles the heat stage (`ElementTetP1`) and the solid
(`ElementVector(ElementTetP1)`, λ and μ per tetrahedron, the load of the tetrahedron-mean
thermal strain) and solves both. The solid uses scikit-fem's own temperature. Coefficients come
from the document, and supports and faces are found by coordinate. A fixed face holds three
components, and a roller holds the normal one. Reactions are K u − f at the held components, with
the engine's sign and attribution. These are code-to-code checks, not convergence evidence.

| Case | Supports | Gated (1e-9 unless stated) | Result |
|---|---|---|---|
| XS1, card 1 at 40 µm | z0 fixed, x0 and y0 rollers | u; stress per tetrahedron; reaction of each support; T; z0 heat rate; convective rate | passed (≤ 1.6e-13) |
| XS2, powered bar at 25 mm | rollers on all six faces | the same | passed (≤ 8.5e-13) |
| XS3, card 1 at 40 µm | x0, y0 and z0 rollers (3-2-1) | u, stress, T and heat rates | passed (≤ 1.4e-13) |
| XS3, check (c) | | the reaction of each support, relative to the largest one | **failed** as registered (0.32 to 1.2); now reported only |
| XS3-n | | nodal reactions at every held component; each support's sum against that tool's largest nodal reaction (1e-12) | passed (1.5e-13; ≤ 2.3e-14) |
| XS4, card 2 geometry at 0.1 m (builder route), 100 W/m² into z1, no source | z0 fixed, z1 roller | u; stress; reaction of each support; T; z0 heat rate; flux rate against q A | passed (≤ 3.2e-13) |

In XS3 every axis is held by one roller and the thermal load is self-equilibrated, so each
support's net reaction is zero by statics. Both tools give about 1e-20 N against nodal
reactions of 1.7e-6 N. Check (c) divided by that round-off, so it could not pass. XS3-n was
registered after that result and before it was measured. The nodal-reaction comparison is also
reported for XS1 (9.1e-14) and XS2 (8.2e-13).
Before XS4's first run, the normaliser of the heat-rate gates was corrected. It was the
generated heat, which is zero in a source-free case, and is now the generated heat plus |q A|.
XS1–XS3 have no flux, so their values did not change.

## Limitations

- P1 (linear) tetrahedra are stiff in bending and lock in thin layers. TS5 still misses the
  strip curvature by 3 % with three to four elements through each layer. Check bending-dominated
  results by mesh refinement.
- No loads yet: no traction, pressure, body force or prescribed nonzero displacement. Only the
  thermal strain loads the body, and supports hold only zero displacement.
- Rollers only on plane faces normal to x, y or z; no inclined or curved rollers, no springs, no
  contact.
- One-way coupling with constant, isotropic, linear materials: no temperature-dependent
  constants, no mechanical feedback to heat, and small strain only.
- Bonded at every interface: the conformal mesh shares nodes across regions, so there is no
  sliding or debonding.
- Headless only: Studio does not open this kind, and the results are not exported to other
  formats.
