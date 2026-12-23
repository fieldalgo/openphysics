# 3D particle tracing documents (`em.charged_particles3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/tracing3d.md)

[Documentation home](../../README.md)

A tracing document follows particles through one version 1 `3d` component from JSON, without Python. The one physics
entry holds both the field and the particles: when the field has to be solved, the document solves it first, on the
same mesh, and then traces.

| Type | Engine | Field |
|---|---|---|
| `em.charged_particles3d` | [`trace_charged_particles_3d`](../galerkin/particle_tracing.md) | electrostatic, solved from `prescribed_electric_potential` or uniform; uniform magnetic |

```json
{
  "openphysics": "0.3",
  "name": "Electrons between two plates",
  "geometry": {"version": 1, "components": {"gap": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "vacuum", "thickness": 10, "material": "physmat:vacuum"}]}]}}},
  "physics": {"beam": {
    "type": "em.charged_particles3d",
    "prescribed_electric_potential": {"z0": "0 V", "z1": "100 V"},
    "releases": {"cathode": {
      "grid": {"origin": ["2 mm", "2 mm", "1 um"], "first_edge": ["6 mm", "0 mm", "0 mm"],
               "second_edge": ["0 mm", "6 mm", "0 mm"], "counts": [4, 4]},
      "initial_velocity": ["0 m/s", "0 m/s", "0 m/s"],
      "particle_charge": "-1.602176634e-19 C", "particle_mass": "9.1093837139e-31 kg"}},
    "wall_actions": {"z1": "stop"},
    "steps_per_interval": 400}},
  "mesh": {"element_size": "2.5 mm"},
  "study": {"type": "transient", "time": {"unit": "ns", "values": [0, 1, 2, 3, 4, 5]}}
}
```

This is `examples/simcase/tracing_electron_gap.json`: 16 electrons released at rest above one plate, stopped at the
other. `tracing_proton_cyclotron.json` turns a proton in a uniform magnetic field.

```sh
simcase run examples/simcase/tracing_electron_gap.json -o gap
```

```
16 particles: 16 stopped
  at z1: 16 stopped, 0 escaped; arrival time 3.3719614e-09 to 3.3719614e-09 s, arrival speed 5930673.1 to 5930673.1 m/s
```

## Geometry and mesh

One version 1 `3d` component, meshed by `mesh.element_size` on the routes of
[`thermal.steady3d`](thermal_steady3d.md): a lone slab `layers` feature on `meshine.extrude` (face tags `z0`, `z1`,
`left`, `right`, `bottom`, `top`), every other component on meshloom, where a boundary is also named by a feature id
or a part. Paths cross region boundaries unchanged.

## Releases

`releases` names groups of particles, at least one:

| Key | Meaning |
|---|---|
| `position` | the starting points, a list of `[x, y, z]` |
| `grid` | in place of `position`: `origin`, `first_edge`, `second_edge` and `counts` [n, m]; the points are origin + first_edge i/(n − 1) + second_edge j/(m − 1), j running fastest. A count of 1 stays at the origin's side |
| `initial_velocity` | one `[x, y, z]` for the group, at most a tenth of the speed of light |
| `particle_charge`, `particle_mass` | of each particle of the group; the charge is signed |

A starting point outside the mesh is refused by its release and its number in it, before any field is solved.

## Walls

`wall_actions` gives a boundary one of `"escape"` (the particle leaves there), `"stop"` (it stays there) or `"reflect"`
(it bounces, keeping its speed). **Every other exterior face lets particles escape**, reported per mesh tag as
`I-DEFAULT-BOUNDARY`. Two names that share mesh faces are refused.

## Times

`study` is `{"type": "transient", "time": {...}}` with the output times; the first is the start. `steps_per_interval`
(default 1) equal steps lie between two of them. A path is stored at the output times only, but walls are met at the
exact point on the way: arrival times do not depend on where the output times lie.

## `em.charged_particles3d`: the field

- **`prescribed_electric_potential`**: `{boundary: volts}`, solved exactly as an
  [`em.electrostatics3d`](em_electrostatics3d.md) document with the same boundaries: same shared-node rule, same
  insulated remainder, same `relative_permittivity` from materials (default 1), same 100,000-node limit.
- **`electric_field`**: a uniform `[x, y, z]` instead. Not both.
- **`magnetic_flux_density`**: a uniform `[x, y, z]`.
- With none of the three the particles fly straight.

Relative permittivities shape the solved field only; the particles are not slowed by a material. Not taken:
magnetic fields solved in the document, space charge, gravity, flows. For these fields use
[galerkin directly](../galerkin/particle_tracing.md), whose field arguments also take arrays and callables.

## Limits, checked before meshing

10,000 particles; 2,000,000 stored points (particles × output times); 100,000 steps (`steps_per_interval` ×
intervals). Larger documents are refused at the key that makes them so (`E-DOMAIN`).

## Results

`result_format` `em.charged_particles3d-result-v1`, `field_layout` `tracing3d-particles-v1`. P is the number of
particles, S of output times, N of nodes, T of tetrahedra.

| Array | Shape | Meaning |
|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | the mesh |
| `electric_potential`, `electric_field` | (N,), (T, 3) | the solved field, only when one was solved |
| `release_index` | (P,) | the release of each particle, an index into the summary's `release_names` |
| `time` | (S,) | s |
| `position`, `velocity` | (S, P, 3) | m, m/s; after its end a particle repeats its last state |
| `final_status` | (P,) | how it ended, an index into the summary's `statuses` |
| `arrival_boundary` | (P,) | where it arrived, an index into `boundary_names`; −1 for nowhere |
| `end_time` | (P,) | s |
| `reflection_count`, `final_tetrahedron` | (P,) | |
| `step_rotation` | (P,) | rad, the largest turn of one step about the magnetic field: how fine the steps were |

The summary's `arrivals` gives, for each boundary, its wall action, the number `stopped` and `escaped`, and the
minimum, mean and maximum `arrival_time` and `arrival_speed`. **Where nothing arrived these are `null`, not 0.**
`count_by_status` counts every way to end, and `count_not_arrived` those that reached no wall:

| Status | Meaning |
|---|---|
| `completed` | still inside at the last output time |
| `stopped`, `escaped` | arrived at a wall |
| `reflection_limit` | more than 100 reflections in one step |
| `speed_limit` | about to pass a tenth of the speed of light, where the solve does not hold |
| `lost` | the walk through the mesh failed |

The last three come with a warning of the engine. Every engine warning becomes one `W-TRACE-LIMITED` diagnostic at the
physics entry, in the summary and in `log.txt`.

The types run headless; Studio does not open them.

## Validation

Registered before the implementation; `tests/simcase/test_tracing3d.py`.

| Check | Limit | Measured |
|---|---|---|
| every traced array against a direct engine call with the test's own arguments: solved, uniform, crossed and no field, two releases, two regions, a named sphere on the meshloom route | same bits | same |
| the solved field against the `em.electrostatics3d` document | same bits | same |
| flight time between plates, s = a t²/2 | 1e-6 | 1.3e-8 |
| cyclotron radius m v/(q B) over 41 times | 1e-10 | 4.4e-15 |
| the same document written in mm, µm and m | 1e-12 uniform, 1e-9 solved | 0, 0 |
| the arrival table against a recount from the arrays; counts add up to P | exact | exact |
| refusals, by code and path; sizes refused before meshing | all | all |

The physics of the engine itself is validated on [its own page](../galerkin/particle_tracing.md#validation).
