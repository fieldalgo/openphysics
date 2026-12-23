# Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/moisture3d.md)

[Documentation home](../../README.md)

Two types on one `3d` component of a version 1 geometry block:

- `moisture.transient3d` solves how a solid takes up moisture (Fick's law), for the relative humidity in the material;
- `mechanics.hygrothermal3d` solves the same diffusion, then the stress of the swelling at every study time, alone or
  with a uniform temperature change.

The solves are those of [`galerkin.moisture3d`](../galerkin/moisture3d.md), which gives the equations. Metals and dies
take up no moisture: their material says `"impermeable": true`. The coupling is one way: stress does not move moisture.

```json
{
  "openphysics": "0.3",
  "name": "Moulding compound on copper, 85 % relative humidity",
  "geometry": {"version": 1, "components": {"package": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 1.5},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
      {"name": "frame", "thickness": 0.5, "material": "copper"},
      {"name": "mould", "thickness": 1, "material": "compound"}]}]}}},
  "materials": {
    "copper": {"impermeable": true, "youngs_modulus": "120 GPa", "poisson_ratio": 0.34},
    "compound": {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3",
                 "hygroscopic_expansion_coefficient": "2e-4 m^3/kg", "youngs_modulus": "24 GPa", "poisson_ratio": 0.3}},
  "physics": {"moisture": {"type": "mechanics.hygrothermal3d", "initial_relative_humidity": "0 %",
    "prescribed_relative_humidity": {"z1": "85 %"}, "supports": {"z0": "fixed"}}},
  "study": {"type": "transient", "time": {"unit": "h", "values": [0, 24, 96, 168], "maximum_step": "1 h"}},
  "mesh": {"element_size": "0.25 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("package.json"))
result.time, result.relative_humidity          # (S,) s, (S, N)
result.moisture_mass                           # (S,) kg
result.displacement, result.stress             # (S, N, 3) m, (S, T, 3, 3) Pa; mechanics.hygrothermal3d only
result.save("out/")                            # summary.json, fields.npz, model.json, log.txt
```

## Keys

The geometry, [mesh routes](thermal_steady3d.md#mesh-routes) and boundary names are those of `thermal.steady3d`.

| Key | Meaning |
|---|---|
| `materials.<m>.diffusion_coefficient` | D > 0, such as `"1e-12 m^2/s"`, or three values along the material axes 1, 2, 3, such as `["8e-12 m^2/s", "8e-12 m^2/s", "1e-12 m^2/s"]` |
| `materials.<m>.saturated_moisture_concentration` | C_sat > 0, what the material holds at 100 % relative humidity, such as `"4 kg/m^3"` |
| `materials.<m>.hygroscopic_expansion_coefficient` | swelling strain per concentration, such as `"2e-4 m^3/kg"`; `mechanics.hygrothermal3d` |
| `materials.<m>.impermeable` | `true` in place of those three; 0 is not taken for D or C_sat |
| `materials.<m>.youngs_modulus`, `poisson_ratio`, or `orthotropic` | `mechanics.hygrothermal3d`; [orthotropic materials](mechanics_thermoelastic3d.md#orthotropic-materials) with `material_axes` |
| `physics.<name>.material_axes` | optional: `{region: {"axis_1": [x, y, z], "axis_2": [x, y, z]}}`, the axes of three diffusion values and of an `orthotropic` record alike; the global x, y, z without it (`I-DEFAULT-AXES`) |
| `materials.<m>.linear_expansion_coefficient` | needed for every material when `temperature` is given |
| `physics.<name>.initial_relative_humidity` | required, uniform: `"0 %"`, `"40 %"` or a number from 0 to 1 |
| `physics.<name>.prescribed_relative_humidity` | required: `{boundary: humidity}`, held from the first study time on |
| `physics.<name>.supports` | required by `mechanics.hygrothermal3d`: the [supports](mechanics_thermoelastic3d.md#supports) and rigid-motion rule of `mechanics.thermoelastic3d` |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`, for `mechanics.hygrothermal3d`: acknowledges the warning of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) (`W-P1-LOCKING` and `W-P2-THIN-PLATE`) |
| `physics.<name>.temperature`, `stress_free_temperature` | optional, both or neither: one uniform temperature during the exposure |
| `physics.<name>.stress_free_relative_humidity` | optional: the humidity without swelling strain; the dry state by default |
| `physics.<name>.element_order` | `1` (default) or `2` (ten-node tetrahedra) for the stress; the diffusion is linear |
| `study.time` | `{"unit", "values", "maximum_step"}`: 2 to 200 stored times and the longest time step |
| `mesh.element_size` | required |

- **Time steps.** `values` are the times that are stored. The solver divides every interval between them into equal steps
  of at most `maximum_step`, a quantity with its own unit. Without it the stored times are the time steps, and a
  warning, `W-STEP-UNBOUNDED`, gives the shortest diffusion time (thickness²/D, the thickness being the smallest side of
  a region's bounding box) and advises 1/200 of it. Times much earlier than the diffusion time need shorter steps.
- **Boundaries.** An outer face without a humidity is sealed (`I-DEFAULT-BOUNDARY`). A name acts on its faces of permeable
  regions; a name whose faces are all impermeable is refused. Two names that share nodes must give them one value.
- **Refused before any solve**, by name: `impermeable` together with a moisture property; a permeable material without
  one of its properties; a humidity outside 0 to 1; one temperature of the two; loads and heat keys. Other physics
  types refuse the moisture keys of a material.

## Results

Formats `moisture.transient3d-result-v1` and `mechanics.hygrothermal3d-result-v1`. `fields.npz` holds `time`,
`relative_humidity` (S, N), `moisture_mass` (S,) and `inward_moisture_mass_rate` (S − 1, N), the mean rate over each
stored interval; `mechanics.hygrothermal3d` adds `displacement`, `strain`, `stress`, `von_mises_stress` and
`reaction_force`, time first. At `element_order` 2 the node arrays of the solid hold every ten-node dof, the mesh
vertices first, and the moisture arrays the vertices.

- **Concentration** jumps between materials, so the fields hold the humidity w, which is continuous; C = w C_sat of the
  region. The summary gives `maximum_moisture_concentration_by_region` and `mean_moisture_concentration_by_region`.
- **Mass balance.** Where the prescribed humidity differs from the initial one the exposure is sudden: the mesh stores
  `exposure_mass` at once, a part that vanishes with the element size. `moisture_mass_imbalance` is what
  `moisture_mass[k] − moisture_mass[0] = exposure_mass + Σ Δt Σ inward_moisture_mass_rate` leaves.
- `relative_humidity` is 0 at nodes of impermeable regions alone; `minimum_relative_humidity` and
  `maximum_relative_humidity` cover the other nodes.
- `simcase.solve_moisture3d(document, mesh)` solves on `build_thermal3d_mesh`'s mesh, or its read-back, with the same bits.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

`tests/simcase/test_moisture3d_documents.py` and `test_crosscheck_skfem_moisture3d_documents.py`. The criteria and meshes
were fixed before the implementation (2026-12-23). The convergence of the equations is on
[galerkin's page](../galerkin/moisture3d.md#validation).

| Case | Criterion | Measured |
|---|---|---|
| a package (orthotropic board, compound, copper die, 85 °C) against galerkin called on its mesh and on the read-back, linear and ten-node | identical bits | identical |
| two layers (1 mm: D 1e-12, C_sat 4; 0.5 mm: 3e-12, 10) exposed on both faces, 48 elements through the thickness, 125 s steps, at 2e4, 5e4 and 2e5 s against the exact series | L2 error of w ≤ 1 % | 0.23 %, 0.10 %, 0.02 % |
| the same document in ms, cm²/s and % | identical bits | identical |
| mass balance with an impermeable post; its humidity and swelling | ≤ 1e-10; 0 | 1.2e-16; 0 |
| 1 mm of saturated compound on 0.5 mm of copper, 30 mm square, ten-node: curvature 0.79646 1/m | ≤ 1 % | 0.002 % |
| scikit-fem weak forms on the same mesh and steps (no evidence of convergence) | ≤ 1e-9 | 7.2e-16 (w), 2.1e-14 |
| D of three values, in turned regions, regions on the global axes and beside a scalar one, both types, against galerkin called directly (`test_moisture3d_anisotropic_documents.py`) | identical bits | identical |
| `maximum_step` ignored; `impermeable` ignored | caught | 15 % off the series; humidity 0.23 in the post |

The bent plate is a quarter model on a soft pad under its centre, whose influence is part of the error.

## Limitations

- **Resolve the thickness.** The curvature of a plate exposed on one face needed about 32 linear layers for 1 %
  ([measurements](../galerkin/moisture3d.md#limits)); `I-THIN-LAYER` warns only below two.
- With steps shorter than about h²/(6 D), h the element size, the humidity next to a sudden exposure can leave 0 to 1 by
  some hundredths; it is reported as solved.
- The stress at the edge of an interface between two materials is singular: its largest value grows as the mesh is
  refined and is no material property.
- Constant properties, one uniform temperature, no humidity history, no surface transfer coefficient, no vapour pressure
  or delamination, no loads. `hygroscopic_expansion_coefficient` is one number per material.
- **Size.** At most 100,000 time steps; at most 2e7 humidity values (time steps × nodes) and, for the stress, 5e7 stored
  values, refused with `E-MESH-COUNT`. Each stored time factors or iterates the elastic system anew.
- [Studio](studio_3d.md#moisture-swelling-and-orthotropic-materials) makes, edits, runs and shows these types;
  orthotropic records and material axes are edited in the file.
