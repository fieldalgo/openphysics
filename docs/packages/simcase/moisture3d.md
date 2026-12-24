# Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/moisture3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](moisture3d_tutorial.md).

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
  "mesh": {"element_size": "0.125 mm"}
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
  a region's bounding box) and advises 1/200 of it. Times much earlier than the diffusion time need shorter steps. With a
  `maximum_step` the run checks it: `W-STEP-UNBOUNDED` appears after the solve when the last step alone brought 15 % or
  more of the moisture taken up by a study time.
- **Mesh after a sudden exposure.** An exposed node takes its humidity at once, so the elements at the surface hold
  moisture that the body has not taken up yet. Until the moisture has gone deeper than about an element, the uptake and
  the swelling, its forces and its curvature come out too high: 1 mm of compound (D = 1e-12 m²/s) with four elements
  through the thickness takes up 2.1 times the true amount in the first hour, 26 % too much in six and 7 % in 24.
  The run warns with `W-EXPOSURE-MESH`. It names the study times, estimates the excess and gives the element size for the
  first of them, 0.6 √(D t) with the smallest D among the regions that matter. Of a coefficient of three values the one normal to the exposed face counts. For very early times that size can be out
  of reach; do not use those times then. `accept` acknowledges it.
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

### The warnings of an unresolved exposure

After the solve three numbers are formed for each study time t: the storage rate times l²/D, summed over the tetrahedra (l
their extent along the humidity gradient), over the moisture taken up (limit 0.2); what the mesh held at once over
2 √(D t/π) C_sat |Δw| times the exposed area (0.6); and the share of the last time step (0.15). The limits were chosen on
320 runs. The criteria were then fixed and judged on 460 other random documents at three times each (2026-12-24): slabs, two
layers and blocks, element counts 1 to 40, with and without `maximum_step`, against series, a fine one-dimensional solve
and plate theory. Tests: `tests/simcase/test_moisture3d_resolution.py`.

| Criterion | Measured |
|---|---|
| uptake or lateral force more than 5 % off without a warning: at most 2 %, none above 20 % | 8 of 878 (0.9 %), the largest 13.8 %; 7 of the 8 are of the 254 with two layers |
| at most 10 % warnings where the error is below 2 % | **registered, not met**: 51 of 250 (20.4 %); below 1 %, 25 of 171 |
| the stated excess is within 0.5 to 2 times the true one in at least 85 % | 95.1 % of 759. An independent review found it far too small on blocks exposed on several sides (1 % for a true 21 %), where the edges were counted twice; without that, on 320 new documents, 96.0 % of 647, 97.9 % on blocks |
| the named element size, with 100 steps, gives at most 5 % | first **registered, not met**: 4 of 55 were 13 to 47 % off (two layers). The size then took the least diffusive region that matters; on 60 new documents all 50 that could be meshed were within 3.5 % |
| curvature of a plate more than 5 % off without a warning: at most 5 % | 1 of 97, 14 % off |
| arrays and summary unchanged | bit for bit in 62 documents |
| no new warning on this page's example | **registered, not met**: with its 0.25 mm elements the uptake was 7 % too high at 24 h; it now has 0.125 mm |
| at most 5 % more solve time | 1.0 to 2.5 % (27,000 and 61,000 nodes, 3 to 199 study times); 18 % with 60 study times before resolved times were passed over |

In 35 of the 51 needless warnings both the mesh and the steps were too coarse and their errors offset each other: with 300
steps 34 of the 35 were more than 2 % off. Not judged: a body with an impermeable part inside, a partly exposed face, the
largest stress.

## Limitations

- **Resolve the thickness.** The curvature of a plate exposed on one face needed about 32 linear layers for 1 %
  ([measurements](../galerkin/moisture3d.md#limits)); `I-THIN-LAYER` warns only below two.
- With steps shorter than about h²/(6 D), h the element size, the humidity next to a sudden exposure can leave 0 to 1 by
  some hundredths; it is reported as solved.
- **The largest stress** next to an exposed face is one value per tetrahedron and came out up to 24 % too low in 60 runs. The
  exposure warning does not judge it.
- The stress at the edge of an interface between two materials is singular: its largest value grows as the mesh is
  refined and is no material property.
- Constant properties, one uniform temperature, no humidity history, no surface transfer coefficient, no vapour pressure
  or delamination, no loads. `hygroscopic_expansion_coefficient` is one number per material.
- **Size.** At most 100,000 time steps; at most 2e7 humidity values (time steps × nodes) and, for the stress, 5e7 stored
  values, refused with `E-MESH-COUNT`. Each stored time factors or iterates the elastic system anew.
- [Studio](studio_3d.md#moisture-swelling-and-orthotropic-materials) makes, edits, runs and shows these types.
