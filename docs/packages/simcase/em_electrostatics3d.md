# 3D electrostatics documents (`em.electrostatics3d`)

[한국어](../../locales/ko/pages/packages/simcase/em_electrostatics3d.md)

`em.electrostatics3d` solves the electrostatic potential of conductors held at fixed potentials in
linear dielectrics on one version 1 `3d` component, and optionally their Maxwell capacitance
matrix. The solve is galerkin's [`solve_electrostatics_3d` and `capacitance_matrix_3d`](../galerkin/electrostatics_3d.md)
on linear (P1) tetrahedra: `−div(ε0 εr grad V) = 0`, with no free charge. Charges are in C, the
stored energy in J and the matrix in F.

```json
{
  "openphysics": "0.3",
  "name": "Spherical capacitor",
  "geometry": {"version": 1, "components": {"capacitor": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -15, "xmax": 15, "ymin": -15, "ymax": 15, "zmin": -15, "zmax": 15},
    "background": {"material": null},
    "features": [
      {"name": "shell", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 10, "material": "ptfe"},
      {"name": "core", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 5, "material": null}]}}},
  "materials": {"ptfe": {"relative_permittivity": 2.1}},
  "physics": {"field": {
    "type": "em.electrostatics3d",
    "prescribed_electric_potential": {"core": "1 V", "shell": "0 V"},
    "capacitance_matrix": {"ground": ["shell"]}}},
  "mesh": {"element_size": "1 mm"}
}
```

This is `examples/simcase/em_electrostatics3d_spherical_capacitor.json`: a PTFE shell between a
void sphere of radius 5 mm (the inner conductor, its wall named by the feature id `core`) and the
outer sphere surface (`shell`). `examples/simcase/em_electrostatics3d_layered_plate.json` is a
10 mm × 10 mm plate capacitor with two dielectric layers on the `meshine.extrude` route.

## Input

- **Geometry**: one version 1 `3d` component, meshed on the routes of
  [`thermal.steady3d`](thermal3d.md): a lone slab `layers` feature on `meshine.extrude` (tags `z0`,
  `z1`, `left`, `right`, `bottom`, `top`), every other component on meshloom (boxes, prisms,
  cylinders and spheres; experimental). A void feature (`material: null`) is a hole; its wall is a
  solid conductor when its feature id is named. `mesh.element_size` is required.
- **Materials**: local records or `"physmat:vacuum"`. `relative_permittivity`, one real number > 0 per
  material; default 1 (vacuum). A complex permittivity or a tensor is refused: this is a static,
  lossless, isotropic solve.
- **`prescribed_electric_potential`** (at least one name): `{boundary: volts}`. Each name is one
  conductor: the nodes of the exterior faces it selects (a domain side or tag, a feature id or a part
  name on the meshloom routes). The summary gives the charge on each.
- Every exterior face no name holds is **insulated** (zero normal electric flux density D); each mesh
  tag with such faces is reported as `I-DEFAULT-BOUNDARY` at
  `physics.<n>.prescribed_electric_potential.<tag>`.
- **`capacitance_matrix`** (optional): `{"ground": [name, ...]}`. The ground names are names of
  `prescribed_electric_potential` and form the 0 V reference; the matrix conductors are the other
  names, in the order written. Column `j` is the solve with conductor `j` at 1 V and every other
  conductor and the ground at 0 V; entry `(i, j)` is the charge on conductor `i`. The potentials
  written in `prescribed_electric_potential` do not enter the matrix.

## Shared nodes: the order of `prescribed_electric_potential` decides

As in [2D](em_electrostatics2d.md), **a node that two names both hold takes the potential of the
name written first**; the later conductor leaves it out (galerkin refuses conductors that share a
node). The summary's `corner_nodes_taken_from` counts these nodes per name. A name left with no node
of its own is refused.

## Not taken in documents

These keys are refused by name (`E-CONTRACT`); use galerkin directly for them:
`free_charge_density`, `element_order` (P1 only), `open_boundary` and `plane` (the
[open-space solve](../galerkin/electrostatics_3d_open.md)), `reference_electric_potential` and a
`relative_permittivity` in the physics entry. Interior surfaces (zero-thickness sheets) are not taken
as conductors: a name must select exterior faces.

## Refusals

Before the solve: no `prescribed_electric_potential` (`E-KEY-MISSING`); an unknown boundary name
(`E-SELECTION-UNKNOWN`); an interior surface; a complex or tensor (`E-VALUE-FORM`) or non-positive
(`E-DOMAIN`) permittivity; a material that is neither local nor `"physmat:vacuum"`
(`E-MATERIAL-UNKNOWN`); a ground name that is not a conductor or is listed twice, or a ground that
leaves no matrix conductor; a component that is not `3d`; a study other than `{"type": "single"}`;
`results.plots`. After meshing: a mesh above 100,000 nodes (`E-MESH-COUNT` at `mesh.element_size`:
every solve factors the stiffness), a name that selects no face or none of its own, and galerkin's
own refusals at `physics.<n>` (`E-CONTRACT`) in its words.

## Results

`result_format` `em.electrostatics3d-result-v1`, `field_layout`
`em-electrostatics3d-p1-node-tet-regions-v1`. `fields.npz`:

| Array | Shape | Unit / meaning |
|---|---|---|
| `node_coordinates` | (N, 3) | m |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | connectivity; region index (`region_names` in the summary) |
| `electric_potential` | (N,) | V at the nodes |
| `electric_field` | (T, 3) | V/m per tetrahedron |
| `electric_flux_density` | (T, 3) | C/m² per tetrahedron (D = ε0 εr E) |
| `relative_permittivity` | (T,) | per tetrahedron |
| `capacitance` | (K, K) | F, with `capacitance_matrix` only |

The summary gives the mesh route, each region's material, volume and εr, each conductor's node count
and potential, `corner_nodes_taken_from`, the minimum and maximum potential, the largest |E|, the
`charge` on each conductor (C) and the `stored_energy` (J), and with `capacitance_matrix` the matrix
`capacitance` (`unit` F, `values` `[i][j]`), `capacitance_conductors`, `capacitance_ground` and `matrix_layout`. Studio's 3D run does not take these
documents (it refuses them by kind); they run headless (`results.plots` false).

## Validation (2026-12-16)

Registered before the implementation and before any measurement; `tests/simcase/test_em_electrostatics3d.py`.

VALIDATION_TABLE

Not verified: Studio, VTU export, installed wheels, macOS and Windows; meshes above 26,000 nodes.
