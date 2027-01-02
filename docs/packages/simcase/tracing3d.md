# 3D particle and ray tracing documents (`em.charged_particles3d`, `flow.particles3d`, `em.rays3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/tracing3d.md)

[Documentation home](../../README.md)

A tracing document follows particles or light rays through one version 1 `3d` component from JSON, without Python. The
one physics entry holds both the field and what is traced: when the field has to be solved, the document solves it first, on the
same mesh, and then traces.

| Type | Engine | Field |
|---|---|---|
| `em.charged_particles3d` | [`trace_charged_particles_3d`](../galerkin/particle_tracing.md) | electrostatic, solved from `prescribed_electric_potential` or uniform; uniform magnetic |
| `flow.particles3d` | [`trace_drag_particles_3d`](../galerkin/particle_tracing.md) | a flow solved from `flow_model` and its boundary data or uniform; gravity; uniform electric |
| `em.rays3d` | [`trace_rays_3d`](../galerkin/ray_tracing.md) | the `refractive_index` of each region's material |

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
other. `tracing_proton_cyclotron.json` turns a proton in a uniform magnetic field, and
`tracing_settling_duct.json` lets glass beads settle while a Stokes flow carries them along a duct. The beads are only 2.5 times as dense
as the water, so a `W-TRACE-LIMITED` says that their added mass (20 % of their own) is left out; the file accepts it with its reason
(an `accept` covers every `W-TRACE-LIMITED` of a run, so read them again after a change). With the added
mass the beads respond in 67 µs instead of 56 µs, and fall for 1.0 to 1.5 s: their arrival times change by under 0.01 % and their paths by up to 0.11 µm. `tracing_glass_ball_rays.json` focuses parallel rays with
a glass ball.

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

`releases` names groups of particles or rays, at least one:

| Key | Meaning |
|---|---|
| `position` | the starting points, a list of `[x, y, z]` |
| `grid` | in place of `position`: `origin`, `first_edge`, `second_edge` and `counts` [n, m]; the points are origin + first_edge i/(n − 1) + second_edge j/(m − 1), j running fastest. A count of 1 stays at the origin's side |
| `initial_velocity` | particles: one `[x, y, z]` for the group; for charges at most a tenth of the speed of light |
| `particle_charge`, `particle_mass` | `em.charged_particles3d`: of each particle of the group; the charge is signed |
| `particle_diameter`, `particle_density` | `flow.particles3d`: of each sphere; the density not below the fluid's |
| `ray_direction` | `em.rays3d`: one `[x, y, z]` for the group, of any length but zero (or one whose square overflows) |
| `particle_charge` | `flow.particles3d`: with `electric_field`, required then and refused without it |

A starting point outside the mesh is refused by its release and its number in it, before any field is solved.

## Walls

`wall_actions` gives a boundary one of `"escape"` (it leaves there), `"stop"` (it stays there) or `"reflect"`
(it bounces, keeping its speed; for rays a mirror). **Every other exterior face lets what reaches it escape**, reported per mesh tag as
`I-DEFAULT-BOUNDARY`. Two names that share mesh faces are refused.

## Times

Rays have no time: their `study` is `{"type": "single"}`, the default. For particles `study` is `{"type": "transient", "time": {...}}` with the output times; the first is the start. `steps_per_interval`
(default 1) equal steps lie between two of them. A path is stored at the output times only, but walls are met at the
exact point on the way: arrival times do not depend on where the output times lie.

**The default of one step is often too coarse.** The method is second order in a smooth field; a solved electric field
jumps from tetrahedron to tetrahedron, and there the error falls only in proportion to the step. A run reports
`W-TRACE-LIMITED` at `steps_per_interval`, with the number of steps to give, when the coarsest step of a charge

- turns it by more than 0.1 rad about the magnetic field: about 0.5 % of the gyration radius per turn at that limit,
  12 % at 0.5 rad, and more than the radius itself at 3 rad;
- or changes its velocity by more than 0.05 of its largest speed in a solved electric field. An electron from rest
  across two layers of relative permittivity 1 and 4 then arrives with the right speed to about 1.5 %; with a change of
  0.4 the error was 9 %. A uniform electric field is exact at any step;
- or when the energy of a charge, kinetic and potential, varies along its path by more than 0.03 of its largest kinetic
  energy. In a solved electrostatic field, with or without a magnetic field, it should not vary at all. It does when a
  step jumps over a thin layer: the field is read once a step, in the middle, and a layer that holds no such point is
  not felt. The limit was set after the first cases were measured: a missed layer gave 0.07 to 0.34, sound runs up to
  0.02. Between those, a missed layer that made the arrival speed 1.4 % wrong was not reported and one of 1.8 % was.

These limits catch wrong paths, not every loss of accuracy. Compare with a finer run in which a step is **shorter than the
thinnest layer** the charges cross (speed times the interval, divided by `steps_per_interval`). Doubling the steps alone
does not show a missed layer: with 1, 2, 3 and 5 steps across 0.4 mm of vacuum between two layers of relative permittivity
1000 the answers agreed with each other and the arrival speed was 13.6 % too small. The energy is that of the traced,
non-relativistic motion; at the engine's limit of a tenth of the speed of light that itself is about 0.8 % off in kinetic
energy, which this check cannot see. Nor does it see a path that leaves at
the potential it entered at, as through an electrostatic lens: where the angle matters, compare with a finer run. For spheres with drag there is no such report: drag takes energy out of the motion,
so the energy tells nothing (`check_steps`, below, works for them), and the drag itself is integrated exactly; with one step the reviewed shear-flow case was off by
2 µm in 1 mm, with ten by 0.1 µm. Look at `steps_per_relaxation_time` and refine in the same way.

**`"check_steps": true`** traces charges or spheres once more with every step halved, at three times the cost in all. The summary then gives
`largest_half_step_change`, the fields `half_step_change`, and a path that moves by more than 2 % of its size
([how it is taken](../galerkin/particle_tracing.md#limitations)) is one more `W-TRACE-LIMITED`. Without it the summary and the log say that the steps were not checked. It cannot see a thin layer
that both runs step over; for charges in a solved field the energy above does.

## `em.charged_particles3d`: the field

- **`prescribed_electric_potential`**: `{boundary: volts}`, solved exactly as an
  [`em.electrostatics3d`](em_electrostatics3d.md) document with the same boundaries: same shared-node rule, same
  insulated remainder, same `relative_permittivity` from materials (default 1), same 100,000-node limit.
  Where two boundaries at different potentials share a node, the electric field grows as the inverse of the element
  size: the largest field, and the path of a particle that passes close to the corner, are values of the mesh.
  `W-POTENTIAL-JUMP` says so at the boundary written later. Leave a gap between the two.
- **`electric_field`**: a uniform `[x, y, z]` instead. Not both.
- **`magnetic_flux_density`**: a uniform `[x, y, z]`.
- With none of the three the particles fly straight.

Relative permittivities shape the solved field only; the particles are not slowed by a material. Not taken:
magnetic fields solved in the document, space charge, gravity, flows. For these fields use
[galerkin directly](../galerkin/particle_tracing.md), whose field arguments also take arrays and callables.

## `flow.particles3d`: the flow and the forces

```json
"beads": {
  "type": "flow.particles3d",
  "flow_model": "stokes",
  "prescribed_velocity": {"z0": ["0 m/s", "0 m/s", "2 mm/s"], "left": ["0 m/s", "0 m/s", "0 m/s"], "...": "..."},
  "releases": {"beads": {"grid": {"...": "..."}, "initial_velocity": ["0 m/s", "0 m/s", "0 m/s"],
                         "particle_diameter": "20 um", "particle_density": "2500 kg/m^3"}},
  "gravitational_acceleration": ["0 m/s^2", "-9.81 m/s^2", "0 m/s^2"],
  "wall_actions": {"bottom": "stop"},
  "steps_per_interval": 100
}
```

- **`flow_model`** `"stokes"` or `"navier_stokes"`, with `prescribed_velocity` and optional `traction` per boundary:
  solved exactly as a [`flow.stokes3d` or `flow.navier_stokes3d`](flow3d.md) document with the same boundary data and
  the same limit of 300,000 unknowns. The particles move on that solve's mesh in its P2 velocity.
- **`advection_velocity`**: a uniform `[x, y, z]` instead; `[0, 0, 0]` m/s is a fluid at rest. Not both.
- **Fluid**: every region's material gives `dynamic_viscosity` and `mass_density`, the same in every region.
- **`drag_law`**: `"schiller_naumann"` (default, for Re ≤ 1000) or `"stokes"`.
- **`gravitational_acceleration`**: `[x, y, z]`, with buoyancy; absent means none.
- **`electric_field`**: a uniform `[x, y, z]`; every release then gives its `particle_charge`.

The coupling is one way: particles do not act on the flow or on each other. The added mass is not modelled, so a
particle lighter than the fluid is refused and one less than ten times as dense is warned about. Not taken: a magnetic
field, a solved electric field, a body force of the fluid.

**The solved flow is laminar.** In a straight round or rectangular duct its Reynolds number ρ v D_h / μ (the solved
mean speed) is in the summary's `duct_flow`, and above 2300 `W-LAMINAR-LIMIT` says at the physics entry that the real
flow is usually turbulent and the particle paths may then not be the ones traced: as
[`flow.navier_stokes3d`](flow3d.md#reynolds-number-of-a-straight-duct) judges it, with the same number. Other shapes are
not judged ([what the laminar limit does not judge](flow2d.md#what-the-laminar-limit-does-not-judge)). If the check itself fails, `W-CHECK-FAILED` at the physics entry says so and the paths stand.
**A `"stokes"` flow is judged for its left-out inertia** as a [`flow.stokes3d`](flow3d.md) document is, with the same
number (summary `inertia_check`): above 0.0447 `W-CREEPING-INERTIA` says the flow is likely off by more than about 1 % and
to take `"flow_model": "navier_stokes"`. In the shipped settling duct the `"stokes"` and `"navier_stokes"` flows move the
beads apart by at most 0.022 mm at its duct Reynolds number of 2, 0.045 mm at 10 and 0.078 mm at 30, while a bead
travels 3.3, 1.05 and 0.64 mm on average; the warning starts between a duct Reynolds number of 8 (0.0388, quiet) and 10 (0.0485).

## `em.rays3d`: the medium

```json
"rays": {
  "type": "em.rays3d",
  "surface_normals": "smooth",
  "releases": {"bundle": {"grid": {"...": "..."}, "ray_direction": [0, 0, 1]}},
  "wall_actions": {"z1": "stop"}
}
```

- **Index**: each region's material gives `refractive_index`, one real number of at least 1; `"physmat:vacuum"` is 1.
  Rays are straight in a region, bend by Snell's law where the index changes, and reflect totally where they must.
  Outside the mesh there is no medium: a ray that escapes leaves along the direction it had inside.
- **`surface_normals`**: `"facet"` (default) refracts at the plane mesh faces, exact for plane surfaces; `"smooth"`
  interpolates vertex normals, for curved ones. A ray that meets a curved surface with `"facet"` gives a `W-TRACE-LIMITED`; so do planes that
  really meet at a shallow angle, where `"facet"` is right.
- **`maximum_path_length`**: where to end a ray that finds no way out; absent means 100 diagonals of the mesh.

Not taken: a dispersion model, a complex or graded index, exact normals of a shape, polarization, amplitude, partial
reflection. For graded media and exact normals use [galerkin directly](../galerkin/ray_tracing.md).

## Limits, checked before meshing

10,000 particles or rays; 2,000,000 stored points (particles × output times); 100,000 steps (`steps_per_interval` ×
intervals). Larger documents are refused at the key that makes them so (`E-DOMAIN`).

## Results

The `result_format` is `em.charged_particles3d-result-v1` (`field_layout` `tracing3d-charged-particles-v1`) or
`flow.particles3d-result-v1` (`tracing3d-drag-particles-v1`), and for rays, further down, `em.rays3d-result-v1`
(`tracing3d-rays-v1`). P is the number of particles or rays, S of output times, N of nodes, T of tetrahedra, E of
edges.

| Array | Shape | Meaning |
|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | the mesh |
| `electric_potential`, `electric_field` | (N,), (T, 3) | the solved field, only when one was solved |
| `advection_velocity`, `pressure`, `edges` | (N + E, 3), (N,), (E, 2) | the solved flow, at the nodes and then the edge midpoints |
| `release_index` | (P,) | the release of each particle, an index into the summary's `release_names` |
| `time` | (S,) | s |
| `position`, `velocity` | (S, P, 3) | m, m/s; after its end a particle repeats its last state |
| `final_status` | (P,) | how it ended, an index into the summary's `statuses` |
| `arrival_boundary` | (P,) | where it arrived, an index into `boundary_names`; −1 for nowhere |
| `end_time` | (P,) | s |
| `reflection_count`, `final_tetrahedron` | (P,) | |
| `step_velocity_change` | (P,) | charges: m/s, the largest change of velocity by the electric field in one step |
| `step_rotation` | (P,) | charges: rad, the largest turn of one step about the magnetic field, how fine the steps were |
| `steps_per_relaxation_time` | (P,) | spheres: the fewest steps within the drag relaxation time. The drag is integrated exactly, so a value below 1 is stable; it means that the start-up of the slip is not resolved |
| `particle_reynolds_number` | (P,) | spheres: the largest Reynolds number of the slip |

Rays save the mesh, `release_index`, `final_status`, `arrival_boundary`, `reflection_count` and `final_tetrahedron` as
above, and:

| Array | Shape | Meaning |
|---|---|---|
| `position`, `ray_direction` | (P, 3) | the end point in m, and the unit direction there |
| `path_length`, `optical_path_length` | (P,) | m; the second is the index integrated along the ray |
| `refraction_count` | (P,) | surfaces refracted at; `reflection_count` holds total reflections and mirrors |
| `facet_normal_count` | (P,) | with `"smooth"`, surfaces where the face's own normal had to be used |
| `path_position`, `path_offsets` | (V, 3), (P + 1,) | the vertices of all paths; ray k has the rows `path_offsets[k]:path_offsets[k+1]` |

The summary's `arrivals` gives, for each boundary, its wall action, the number `stopped` and `escaped`, and the
minimum, mean and maximum `arrival_time` and `arrival_speed`, or for rays `optical_path_length`. **Where nothing arrived these are `null`, not 0.**
`count_by_status` counts every way to end, and `count_not_arrived` those that reached no wall:

| Status | Meaning |
|---|---|
| `completed` | particles: still inside at the last output time |
| `stopped`, `escaped` | arrived at a wall |
| `path_limit` | rays: reached `maximum_path_length` (no warning) |
| `interaction_limit` | rays: met 1,000 surfaces, as a trapped ray does |
| `reflection_limit` | particles: more than 100 reflections in one step |
| `speed_limit` | charges: about to pass a tenth of the speed of light, where the solve does not hold |
| `lost` | the walk through the mesh failed |

The last four come with a warning of the engine, which also warns when the slip leaves the range of the drag law, when
the density ratio is below 10 and when a smooth normal had to be replaced. Every engine warning becomes one `W-TRACE-LIMITED` diagnostic at the
physics entry, in the summary and in `log.txt`, naming the release and the point of the first path it means.

Studio opens these documents, runs them and draws their paths in time on its own page, without editing them:
[Particles and rays](workspace.md#particles-and-rays).

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

Registered before the implementation; `tests/simcase/test_tracing3d.py`.

| Check | Limit | Measured |
|---|---|---|
| every traced array against a direct engine call with the test's own arguments: solved, uniform, crossed and no field, two releases, two regions, a named sphere on the meshloom route; Stokes, Navier–Stokes (on a mesh with split corner tetrahedra) and uniform flow; rays through a plate, between mirrors and through a meshed ball | same bits | same |
| the solved field against the `em.electrostatics3d`, `flow.stokes3d` or `flow.navier_stokes3d` document | same bits | same |
| flight time between plates, s = a t²/2 | 1e-6 | 1.3e-8 |
| cyclotron radius m v/(q B) over 41 times | 1e-10 | 4.4e-15 |
| Stokes settling speed (ρp − ρf) g d²/(18 μ) | 1e-10 | 1.1e-16 |
| the same document written in mm, µm and m | 1e-12 uniform, 1e-9 solved | 0, 0 |
| Snell's law at both faces of a plate: exit point (of 20 mm), direction, optical path | 1e-12 | 1.7e-16, 1.9e-17, 0 |
| two dielectric layers, E₁ = V/(d₁ + d₂ ε₁/ε₂) | 1e-10 | 1.3e-14 |
| the arrival table against a recount from the arrays; counts add up to P | exact | exact |
| refusals, by code and path; sizes refused before meshing | all | all |
| the laminar limit of a solved flow (2027-01-02, `tests/simcase/test_laminar_limit_carried_flows.py`): the settling duct with its viscosity divided by 1 to 5000 (Re 2 to 10,000), `"stokes"` and `"navier_stokes"`, against the same flow as a `flow.stokes3d` / `flow.navier_stokes3d` document | the same code and Reynolds number; none silent above 2300 | the same, bit for bit; warned at 2400 and above, not at 2300.0 |
| the same: existing tests and shipped examples; added time | no new warning, arrays bit-identical; below 1 % of the run | 0 new warnings, arrays identical; 2.8 ms of 1.6 s (0.17 %) |
| the creeping-flow inertia of a `"stokes"` flow, judged as `flow.stokes3d` judges it | the same number and code at viscosities / 1, 43, 1150 and 1200 | bit for bit |
| the creeping-flow inertia of a `"stokes"` flow: its cost | added time below 1 % of the run | 50 ms of 1.6 s (3.1 %): **registered, not met**. Shipped all the same, a departure from the registration's "not met, not shipped": the check costs 0.05 s a run, and without it a Stokes flow's paths move with no word |

The glass ball (n = 1.5, radius 5 mm) is reported, without a limit, because its mesh comes from the mesher: 16 rays
within 2.8 mm of the axis, rms distance from the exact ray in the plane 10 mm behind the centre.

| `mesh.element_size` | Tetrahedra | `"facet"` | `"smooth"` |
|---|---|---|---|
| 2 mm | 2,579 | 772 µm | 85 µm |
| 1.4 mm (the example) | 6,747 | 373 µm | 57 µm |
| 1 mm | 16,964 | 251 µm | 23 µm |

**What this means for a focus.** The same ball with 60 rays spread over a round beam of the given radius. The focus is
the plane where the rms distance of the rays from their centre is smallest; exact rays put it 7.486, 7.444 and 7.270 mm
behind the centre for the three beams, and their spots there are 0.2, 1.9 and 16.0 µm (the ball's own spherical
aberration). With `"smooth"` normals:

| `mesh.element_size` | Focus error, beam 0.5 / 1 / 2 mm | Relative to the focal distance | Spot, beam 0.5 / 1 / 2 mm |
|---|---|---|---|
| 2 mm | −173 / −165 / −169 µm | 2.2–2.3 % | 0.8 / 3.5 / 17.2 µm |
| 1.4 mm | −55 / −82 / −93 µm | 0.7–1.3 % | 0.7 / 2.8 / 18.0 µm |
| 1 mm (a fifth of the radius) | −32 / −36 / −44 µm | 0.4–0.6 % | 0.5 / 2.0 / 16.3 µm |

At a fifth of the radius, then, read a focal position to about 0.6 %, and do not read a spot, or an aberration, below
about 2 µm: the three meshes add 0.1 to 2 µm to the exact spot. The focus came out short on every mesh. **`"facet"` normals do not give a
focus of a curved surface**: on the same meshes the spot is 158 to 488 µm and the focus 0.2 to 2.2 mm short. For
sub-micrometre work pass the exact normals to [galerkin](../galerkin/ray_tracing.md). These are measurements of one
ball, not a bound for other shapes.

The physics of the engines themselves is validated on their own pages: [particles](../galerkin/particle_tracing.md#validation),
[rays](../galerkin/ray_tracing.md#validation).
