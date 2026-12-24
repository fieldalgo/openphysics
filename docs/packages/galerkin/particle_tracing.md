# Particle tracing in given 3D fields

**English** | [한국어](../../locales/ko/pages/packages/galerkin/particle_tracing.md)

`galerkin.particle_tracing` follows particles through a tetrahedral mesh in fields that are already known,
for example from an electrostatic, magnetostatic or flow solve:

- `trace_charged_particles_3d`: charges in an electric and a magnetic field, in vacuum;
- `trace_drag_particles_3d`: small spheres in a flow, with drag, gravity, buoyancy and an optional electric force.

The coupling is one-way: particles do not change the fields and do not meet each other.

```python
import numpy as np
from galerkin.electrostatics3d import solve_electrostatics_3d
from galerkin.mesh3d import box_mesh
from galerkin.particle_tracing import trace_charged_particles_3d

mesh = box_mesh(0.01, 0.01, 0.01, 4, 3, 3)                       # metres
plates = solve_electrostatics_3d(mesh, relative_permittivity=1.0, ground=mesh.boundary["x0"],
                                 conductors={"anode": (mesh.boundary["x1"], 100.0)})
paths = trace_charged_particles_3d(
    mesh, position=[[1e-5, 0.004, 0.006]], initial_velocity=(0.0, 0.0, 0.0),
    particle_charge=-1.602e-19, particle_mass=9.109e-31, time=np.linspace(0.0, 5e-9, 6),
    steps_per_interval=200, electric_field=plates.electric_field, wall_actions={"x1": "stop"})
paths.status, paths.wall_tag, paths.end_time                     # stopped at x1 after about 3.4 ns
```

## Fields

`electric_field`, `magnetic_flux_density` and `advection_velocity` (the fluid's velocity) each take

| Form | Meaning |
|---|---|
| three numbers | uniform |
| a callable `f(points, time)` | points (P, 3) m and times (P,) s to values (P, 3) |
| an array (T, 3) | constant on each tetrahedron, like `electric_field` of `solve_electrostatics_3d` or `magnetic_flux_density` of `solve_magnetostatics_3d` |
| an array (N, 3) | at the vertices, linear in each tetrahedron |
| an array (N + E, 3) | at the P2 nodes, like `velocity` of `solve_navier_stokes_3d` |
| `ParticleField(values, location, time=None)` | names the location (`"element"`, `"vertex"`, `"p2_node"`), needed when two of the lengths above coincide, and may hold samples in time |

Samples in time, (S, M, 3) with `time` (S,), are joined linearly, so the history of
`solve_transient_navier_stokes_3d` can be used. They must cover the traced interval: nothing is
extrapolated.

## Method

- **Finding particles.** The starting tetrahedra come from the grid search of
  [`galerkin.coupling.transfer3d`](coupling.md#transfer-between-tetrahedral-meshes). After that each straight
  piece of a path is walked from face to face, so the first wall it meets is found exactly.
- **Charges.** `m dv/dt = q (E + v x B)`. A step is half a drift, the Boris velocity update with the fields at
  the middle, and half a drift. It is second order; without E it keeps the speed to rounding in any B.
- **Drag.** `dv/dt = k (u - v) + (1 - rho_f/rho_p) g + q E/m` with `k = 18 mu f/(rho_p d²)`; `f = 1` for
  `drag_law="stokes"` and `1 + 0.15 Re^0.687` for `"schiller_naumann"` (the default), `Re = rho_f |u - v| d/mu`.
  A two-stage exponential step holds k and lets the flow and the force vary linearly, so a step may be much
  longer than the relaxation time 1/k.

`time` gives the output times; each interval takes `steps_per_interval` equal steps. `step_resolution` in the
result tells whether they were fine enough: for charges the largest rotation angle |q| B dt/m of a step (keep it
well below 1), for drag the smallest number of steps per relaxation time. `step_velocity_change` is the largest
|q| E dt/m of a step (m/s, 0 for drag): in a field that varies in space keep it well below the speed. Neither is
checked by the solver, and neither shows a step that jumps over a thin layer of an element field, which is read once a
step, in the middle: keep a step (speed times dt) shorter than the thinnest layer, or check that
`m v²/2 + q phi` stays constant along the path. In a uniform B the endpoint is off by 0.5 % of the gyration radius per turn at 0.1 rad, 12 % at
0.5 rad, and the error falls with the square of the step.

## Walls and endings

Walls are the exterior faces. `wall_actions` maps face tags to `"escape"`, `"stop"` or `"reflect"`, and
`default_wall_action` (`"escape"`) covers the rest. Faces between regions are crossed freely. A reflection turns the
normal velocity around; a charge then flies on for the rest of its half drift, and a particle with drag takes
the rest of its step anew from the wall.

Every particle ends with one `status`:

| `status` | Meaning |
|---|---|
| `completed` | followed to the last time |
| `stopped`, `escaped` | ended at a wall, named by `wall_tag`, at `end_time` |
| `reflection_limit` | met walls more than 100 times in one step; a `RuntimeWarning` says so |
| `speed_limit` | a charge would have passed a tenth of the speed of light; it keeps the state before that step, and a `RuntimeWarning` says so. The others go on |
| `lost` | the walk through the mesh failed; a `RuntimeWarning` says so |

`position` and `velocity` keep the last values after `end_time`.

## Limitations

- **Not in the model:** space charge, collisions, particle contact, turbulent dispersion, relativity, a magnetic
  force together with drag (refused). 3D only.
- **Light particles.** Added mass, history (Basset) force, the force of the fluid's acceleration, lift and
  Brownian motion are left out. A particle lighter than the fluid, such as a bubble, is refused. Below ten times the
  fluid's density a warning gives the size of the missing added mass; a steady settling speed does not depend on it.
- **Drag laws** hold up to Re = 1000 (Schiller–Naumann) and 0.1 (Stokes, then 3 % low). Beyond that the same
  formula is used, with a warning; `maximum_reynolds_number` gives each particle's largest value.
- **Speed.** A charge that starts above a tenth of the speed of light is refused; one accelerated to it ends as
  `speed_limit`.
- **Stiff Schiller–Naumann drag.** When the step is much longer than the relaxation time and the particle starts
  with slip, the unresolved start makes the method first order.
- **Reflection in a field.** The bounce of a charge uses the constant velocity of its half drift, so its path is first
  order after a reflection.
- **Particles settling on a mirror.** With drag, a particle pressed against a reflecting wall bounces ever faster
  and ends as `reflection_limit`. Use `"stop"` where particles should come to rest.
- **Steps that are too long give a wrong path without a word** unless `check_steps=True`. It traces once more with every step halved
  (three times the cost in all), gives the change as `half_step_change` and warns when a path moves by more than 2 % of
  its size, or ends more than 2 % earlier or later. The size is the smaller of its largest distance from the start and the
  most that it leaves the straight flight at its first velocity; a change below a millionth of the way is ignored. In 120 random cases (a trap, a gyration, a shaken and a rotating flow, a graded rod, a beam through a short lens
  field) 1 of the 78 that were more than 5 % off passed, a ray in a graded rod 5.1 % of its amplitude
  off, and none of the 25 within 1 % was reported. It cannot see a thin layer of the field that both runs step over.
- **Small particles in gas.** Drag is that of a continuum: the slip correction (Cunningham) is left out. In air at room
  conditions a sphere of 5 µm settles about 3 % too slowly, one of 1 µm 15 %, 0.5 µm 25 % and 0.1 µm 66 %. No warning says so,
  because the mean free path is not an input.
- **Fields constant on each tetrahedron** limit the accuracy to that of the mesh. Curved walls are flat triangles.

## Validation

The criteria were fixed before the code was written. All were met.

| Check | Criterion | Measured |
|---|---|---|
| 112,000 segments through a regular and an irregular mesh, some aimed through vertices, edges and faces | none lost; barycentric coordinates at the end ≥ −1e-12; exit points within 1e-12 of the closed form¹ | 0 lost; −2.0e-15; 6.0e-15 |
| Field evaluation: P1 on linear, P2 on quadratic fields; P1 against `interpolate_points` | 1e-12 | 1e-15 |
| Cyclotron motion, 1,000 turns of 20 steps | radius and energy 1e-11; phase against `2 atan(ω dt/2)` per step 1e-10; order ≥ 1.9 | 6.5e-14, 1.2e-13; 1.1e-12; 2.00 |
| E × B drift | 1e-12 | 4.4e-15 |
| Penning trap, closed form | order ≥ 1.9; energy error at the end ≤ 1.1 times that at the start | 1.99; 1.00 |
| Magnetic field with a gradient, against SciPy DOP853 | order ≥ 1.9; speed 1e-11 | 2.00; 2.3e-15 |
| Stokes drag in a uniform flow, 0.05 to 40 relaxation times per step | 1e-11 | 1.7e-15 |
| Schiller–Naumann settling speed, against the force balance; order at dt ≤ τ/4 | 1e-10; ≥ 1.8 | 3.3e-16; 1.95 |
| Settling through Poiseuille flow, τ/dt = 10 and 1e-3 | order ≥ 1.8 | 2.00, 2.00 |
| Flight time and impact speed between plates from `solve_electrostatics_3d` | 1e-6 | 3.1e-8, 3.1e-8 |
| Settling through the flow of `solve_navier_stokes_3d`, against the exact P2 field | 1e-8 | 2.2e-16 |
| Harmonic potential, E constant per tetrahedron, four meshes | order in h ≥ 0.9 | 1.57 or more |
| 165 mirror reflections, against the unfolded line | position 1e-10; speed 1e-12 | 3.2e-13; 8.9e-16 |
| VTK 9.7.3 `vtkLagrangianParticleTracker`, same mesh and drag law, both converged in time | 1e-4 of the path length | 2.2e-5 |
| PlasmaPy 2026.2.0 `BorisIntegrator`, same steps | 1e-10 | 7.4e-15 |
| A particle's path does not depend on the others traced with it (array fields) | bit for bit | identical |

¹ About 2 % of the segments slide along a wall or end within 1e-9 of one. They have no single exit point and are
checked for the other two criteria only.

Reported, without a criterion:

- **Order after reflections in a field** (40 particles, one or two bounces each): 0.75 to 1.16 for charges, 1.95 to 2.02
  with drag.
- **Cost:** 10,000 particles, 1,000 steps, 105,456 tetrahedra on one thread of a Linux machine: 14 s for charges
  and 20 s with drag, with a peak of 0.35 GB.

PlasmaPy also takes Boris steps, so it checks the implementation; the closed forms and DOP853 check the method. VTK
is independent in cell search, interpolation and time integration. Both are stored values
(`tests/galerkin/reference_values/vtk/particle_drag.json`, `tests/galerkin/reference_values/plasmapy/particle_boris.json`)
made on Linux by the generators beside them.
