# Ray tracing through 3D regions of given index

**English** | [한국어](../../locales/ko/pages/packages/galerkin/ray_tracing.md)

New here? Start with the guided example: [First ray tracing: a flat rod that focuses light](ray_tracing_tutorial.md).

`galerkin.ray_tracing.trace_rays_3d` carries rays of geometrical optics through a tetrahedral mesh: straight where
the refractive index is constant, curved where it varies, refracted or totally reflected where it jumps. It gives
paths, directions and optical path lengths, **not intensities**: there are no Fresnel coefficients, polarization,
absorption or ray splitting. **Diffraction is left out**, so it suits only structures much larger than the wavelength.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.ray_tracing import trace_rays_3d

box = box_mesh(0.02, 0.01, 0.01, 6, 3, 3)                        # metres
glass = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.01).astype(int)
mesh = Mesh3D(box.nodes, box.tets, regions=glass, region_names=["air", "glass"], tagged_faces=box.tagged_faces)
rays = trace_rays_3d(mesh, position=[[0.002, 0.002, 0.005]], ray_direction=(1.0, 0.4, 0.0),
                     refractive_index={"air": 1.0, "glass": 1.5})
rays.path(0)                                                     # start, the point on the glass, the exit
rays.ray_direction, rays.optical_path_length, rays.wall_tag
```

## Refractive index

`refractive_index` is one value for the whole mesh or `{region name: value}`. It is real and at least 1; give the
value at your wavelength. A value is

- a number: rays are straight, and one step reaches the next surface;
- an array (N,) at the vertices, linear in each tetrahedron. Only the region's own vertices are read. Where the
  index jumps between two graded regions, give each region its own array;
- a callable `f(points) -> (index, gradient)` with shapes (P,) and (P, 3), the gradient in 1/m.

The last two need `step_length`, in metres. At a surface the index is taken at the point met, on each side separately.

## Surfaces and their normals

Rays turn at faces between tetrahedra of different regions and at exterior faces set to `"reflect"`. Such faces
are flat triangles, so a curved lens needs better normals than theirs. `surface_normals` takes

| Value | Normal used in Snell's law | Error of a focus with the mesh size h |
|---|---|---|
| `"facet"` (default) | the triangle's | first order |
| `"smooth"` | interpolated between vertex normals; triangles more than 40° apart are not averaged | second order on a sphere; on other surfaces it falls towards first order when the mesh is irregular |
| `{("air", "glass"): f}` | yours: `f(points) -> (P, 3)`, any length, either sign | second order |

A dict takes pairs of region names and exterior face tags as keys, and `"facet"`, `"smooth"` or a callable as values;
surfaces it does not name use `"facet"`. A given normal must be finite, not zero and within 30° of the triangle's,
otherwise `ValueError` names the point.

**When the normal and the triangle disagree.** The flat triangle always decides which side a ray is on. A smooth or
given normal can contradict it at grazing incidence: the ray comes from behind the normal, refracts back through the
triangle, or reflects through it. That one interaction then uses the triangle's normal. `facet_normal_count` counts
these per ray, and a `RuntimeWarning` gives their number.

**Edges and vertices.** A ray leaves a tetrahedron through the face it reaches first. If it reaches several at once,
it takes the face opposite the vertex with the lowest local number, and the rule repeats in the next tetrahedron,
possibly over zero length. It refracts at each face where the region changes. The same mesh and ray always give the
same path.

## How a ray ends

`wall_actions` maps exterior face tags to `"escape"`, `"stop"` or `"reflect"` (a mirror); `default_wall_action`
(`"escape"`) covers the rest.

| `status` | Meaning |
|---|---|
| `escaped`, `stopped` | reached the exterior face tag `wall_tag` |
| `path_limit` | followed over `maximum_path_length` (default: 100 diagonals of the mesh) |
| `interaction_limit` | met 1,000 surfaces, as a ray trapped by total reflection does; a `RuntimeWarning` says so |
| `lost` | the walk through the mesh failed; a `RuntimeWarning` says so |

## Method

With `p = n dr/ds` and `dσ = ds/n`, a ray obeys `dr/dσ = p`, `dp/dσ = ∇(n²)/2`. A step is half a drift, an update of
p at the middle and half a drift: second order. A step that meets a surface ends there, p is brought to that point,
and a new step starts behind it. The walk from face to face is shared with [particle tracing](particle_tracing.md).

## Limitations

- No intensities, polarization, absorption, scattering, dispersion or diffraction. An index below 1 is refused.
- 3D only, with flat triangles: rays meet a curved surface up to second order in h beside its true place.
- With an index linear on each tetrahedron the gradient is constant there, which limits the accuracy to that of the mesh. With 4, 8 and
  16 cells across a graded rod rays ended 137, 50 and 6 % of their amplitude off after 1.3 periods. A `RuntimeWarning` says when the
  gradient varies by more than 8 % within a tetrahedron. In 60 random rods it passed none more than 10 % off.
  **Registered criterion not met:** at most 10 % of the rods whose rays are right within 3 % were to be warned about; 9 of 13 are,
  because short rods hide a rough gradient. Refine, or give the index as a callable.
- **`"facet"` on a curved surface** scatters the directions from face to face. The default stays `"facet"`, which is exact for plane
  surfaces; a `RuntimeWarning` says when a ray met a curved surface with it. Use `"smooth"` there. The warning
  goes by the angle between neighbouring faces, so it also comes where planes really meet at a shallow angle, as on a low roof, a flat
  prism or a Fresnel lens. There `"facet"` is exact and `"smooth"` is wrong: do not follow it.
- **`step_length`** is not judged unless `check_steps=True`, which traces once more with half of it (three times the cost in all) and
  gives `half_step_change`. It warns when the end of a ray moves by more than 2 % of the most that the ray leaves a straight line, or
  when its direction changes by more than 0.02 rad.
- |p| equals n only to the second order of the step. See G6 below.

## Validation

The criteria, and the way orders are measured, were fixed before the code was written. All were met except G6.

| Check | Criterion | Measured |
|---|---|---|
| G1 Snell's law at a plane, 0 to 89°, both ways, with optical length | 1e-12 | 9.2e-16; 8.9e-16 |
| G2 shift by a plate, deviation by a prism | 1e-11 | 2.7e-15; 8.9e-16 |
| G3 total reflection 1e-6 rad either side of the critical angle; corner and right-angle reflectors | right side; 1e-12 | right; 2.2e-16 |
| G4 graded rod n² = n0²(1 − g²r²), closed form; error of \|p\|² − n² at the end over that at the start | order ≥ 1.9; ≤ 1.1 | 1.93; within 1.1 |
| G5 Maxwell fish eye: distance from the image point, optical length | order ≥ 1.9 | 1.92; 1.96 |
| G6 layered index: n sin θ kept | 1e-11 | rms 3.0e-6 to 5.0e-5 for steps of 0.01 to 0.04 m: registered, not met |
| G7 the rod with vertex values, four meshes | order in h ≥ 0.9 | 1.27 or more |
| G8 glass ball, 40 rays at the focal plane against exact spheres | order: facet ≥ 0.9; smooth and given ≥ 1.8 | 1.02; 1.98, 1.98 |
| G9 glass ellipsoid, irregular mesh, given normal | order ≥ 1.8 | 1.94 |
| G10 paraxial focus of the ball, finest mesh | 1e-3 | 4.2e-4 |
| G11 rays run backwards | 1e-10 | 4.2e-16 |
| G12 Optiland 0.7.0, the ball of G8 | falls with h; ≤ 1e-3 of the focal length | 6.5e-4 (n = 32), 1.8e-4 (n = 64) |
| G13 a wrong index ratio, normal sign or gradient is caught | caught | caught |
| G14 trapped rays, edges, vertices, the three normal conflicts | named and counted | as described above |
| G15 a ray's path does not depend on the others (numbers and arrays) | bit for bit | identical |
| G16 refusals | an error that names the cause | as described above |

G6 is not met as registered. The momentum along the layers is kept to 3.3e-16, but the direction and the index at
the end of a ray give n sin θ only to the second order of the step, because |p| = n holds only to that order. The
order measured on 60 rays is 1.94 to 2.09. A shorter step reduces the error; no change of the method is planned.

G8, G9 and G12 use a box of n³ cubes with n = 8, 16, 32, 64 (1,572,864 tetrahedra, 5.3 GB). The order is the slope of
log error against log h over the last three meshes. Root mean square errors, in units of the box's half width:

| Lens, mesh, normal | n = 8 | 16 | 32 | 64 | Order |
|---|---|---|---|---|---|
| ball, regular, facet | 6.1e-2 | 3.7e-2 | 1.7e-2 | 8.8e-3 | 1.02 |
| ball, regular, smooth or given | 6.9e-3 | 2.1e-3 | 4.9e-4 | 1.3e-4 | 1.98 |
| ball, irregular, facet | 7.2e-2 | 3.7e-2 | 1.9e-2 | 9.3e-3 | 0.99 |
| ball, irregular, smooth | 1.4e-2 | 2.3e-3 | 5.3e-4 | 1.3e-4 | 2.05 |
| ball, irregular, given | 7.9e-3 | 2.3e-3 | 5.3e-4 | 1.3e-4 | 2.05 |
| ellipsoid, regular, smooth | 1.7e-2 | 1.5e-3 | 4.4e-4 | 1.2e-4 | 1.84 |
| ellipsoid, regular, given | 5.7e-3 | 1.7e-3 | 4.6e-4 | 1.2e-4 | 1.88 |
| ellipsoid, irregular, smooth (reported) | 3.8e-2 | 1.6e-3 | 5.3e-4 | 2.0e-4 | 1.50 |
| ellipsoid, irregular, given | 6.1e-3 | 1.8e-3 | 4.9e-4 | 1.2e-4 | 1.94 |

The tests run these cases up to n = 32.

Reported, without a criterion:

- **Two graded layers with a jump between them:** order in the step 1.73, 2.14, 1.92 (40 rays).
- **Cost:** 10,000 rays through the ball, 131,712 tetrahedra, one thread of a Linux machine: 1.4 s, and 2.5 s with graded
  glass at a step of 0.01, with a peak of 0.5 GB.

Optiland intersects exact spheres without a mesh. Its stored values
(`tests/galerkin/reference_values/optiland/ball_lens.json`), made on Linux by the generator beside them, agree with the
tests' own exact trace to 7.8e-16.
