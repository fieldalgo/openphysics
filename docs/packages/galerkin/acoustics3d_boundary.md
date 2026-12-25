# Exterior 3D acoustics by boundary elements

[한국어](../../locales/ko/pages/packages/galerkin/acoustics3d_boundary.md)

`galerkin.acoustics3d_boundary` computes the sound that closed bodies radiate or scatter into an unbounded fluid. It
needs only a triangle mesh of their surface: no fluid mesh, no absorbing layer.

> **Sign of the velocity.** A positive `outward_normal_velocity` leaves the fluid, as in
> [`galerkin.acoustics3d`](acoustics3d.md). A body that **expands** into the fluid therefore has a **negative** value.

## Example

A sphere of radius 0.1 m that pulsates with 1 mm/s at 1 kHz in air. The test suite runs this code.

```python
import numpy as np
from galerkin.acoustics3d_boundary import ClosedSurface3D, PlaneWave, solve_acoustic_exterior_3d

# an octahedron, every face split into 64 triangles, projected to the sphere
corners = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
faces = np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4], [1, 0, 5], [2, 1, 5], [3, 2, 5], [0, 3, 5]])
nodes, triangles = corners, faces
for _ in range(3):
    a, b, c = nodes[triangles].transpose(1, 0, 2)
    points = np.concatenate([a, b, c, (a + b) / 2, (b + c) / 2, (c + a) / 2])
    n = np.arange(len(points)).reshape(6, -1)
    split = np.concatenate([n[[0, 3, 5]].T, n[[3, 1, 4]].T, n[[5, 4, 2]].T, n[[3, 4, 5]].T])
    _, first, same = np.unique(points.round(9), axis=0, return_index=True, return_inverse=True)
    nodes, triangles = points[first], same.ravel()[split]
nodes = 0.1 * nodes / np.linalg.norm(nodes, axis=1)[:, None]

surface = ClosedSurface3D(nodes, triangles, face_tags={"skin": np.arange(len(triangles))})
result = solve_acoustic_exterior_3d(
    surface, frequency=1000.0, mass_density=1.2, speed_of_sound=343.0,
    outward_normal_velocity={"skin": -1e-3})           # expanding: negative

result.acoustic_pressure                                # (N,) Pa at the surface nodes
result.acoustic_pressure_at([[1.0, 0.0, 0.0]])          # Pa at points in the fluid
result.far_field_amplitude([[1.0, 0.0, 0.0]])           # Pa m: p -> F exp(ikr)/r
result.radiated_power                                   # W

# the same sphere, rigid, in a plane wave of 1 Pa travelling along +z
echo = solve_acoustic_exterior_3d(surface, frequency=1000.0, mass_density=1.2, speed_of_sound=343.0,
                                  incident=PlaneWave(direction=(0, 0, 1), acoustic_pressure=1.0))
```

## Contract

- **Surface.** `ClosedSurface3D(nodes, triangles, face_tags=None)` holds one or more separate bodies. The triangles'
  normals point out of the bodies, into the fluid. `Mesh3D.outward_boundary_faces()` gives such triangles for a
  tetrahedral mesh of a body, after its unused nodes are dropped. Refused with a named reason: an open surface, an
  edge with more than two triangles, two sheets that touch in one node, inward or mixed winding, a degenerate
  triangle, an unused node, a body inside another, and two bodies that touch. Faces that cut through each other are
  **not** detected.
- **Velocity.** `outward_normal_velocity` is `{face tag: complex m/s}` or one complex value per triangle, and zero
  (rigid) where it is not given. A rigid translation with velocity U is `-(normals @ U)`, with the normals pointing
  into the fluid.
- **Incident wave.** `PlaneWave(direction, acoustic_pressure)` is p = A exp(ik d·x), or `None`. With it,
  `acoustic_pressure` and `acoustic_pressure_at` are total pressures, and `far_field_amplitude` is that of the
  radiated and scattered wave only.
- **Power.** `radiated_power` is the mean power the moving surface gives to the fluid. Without an incident wave that is
  the power radiated to infinity. With one, it also holds the work done against the wave's pressure on the body held
  rigid, and can be negative. It is zero for rigid bodies.
- **Points.** `acoustic_pressure_at` refuses a point inside a body or on the surface.
- **Memory.** The matrix is dense: 16 bytes per pair of nodes. The estimated peak (the matrix, factored in place, and
  the integration's temporary arrays) is compared with `memory_limit` before the matrix is allocated, and a larger
  problem raises `MemoryError`. The default, 4 GiB, admits about 16,000 nodes.
- **Warnings.** The computation goes on, with a warning, in seven cases:
  - the longest edge is over 1/6 of the wavelength;
  - two bodies are closer than the longest edge there (the message names the smallest gap);
  - facing surfaces of one body, across a thin part or a slit, are closer than half the longest edge there, or than a fifth of it where they
    are 30 to 40 degrees from parallel;
  - more than 60 % of a body's surface is sides with one element across, from one sharp edge (over 75 degrees) to another;
  - if a body is round, its flat faces change its volume by more than 2.5 % where it moves, or 3.5 % where it only scatters a wave. The radiated power of a moving one is
    then off by about twice as much. It is estimated from the turns of less than 55 degrees between neighbouring faces, so that splitting a flat face changes nothing: draw the round
    shape with more sides. Ignore it if the body itself has these flat faces;
  - the far-field integral of `radiated_power` would take too long (see [Method](#method));
  - a field point is closer to the surface than the longest edge of its nearest triangle.

Not in this version: impedance surfaces, open or thin sheets, half-spaces, point-source incidence, coupling to
structures, and matrix compression.

## Method

With n pointing into the fluid, G = exp(ikr)/(4πr) and q = ∂p/∂n, the solver tests the Burton–Miller combination

(½ − K + αW) p = p_inc + α ∂p_inc/∂n − V q − α(½ + K′) q

with continuous P1 functions; q is constant per triangle. V, K and K′ are the single, double and adjoint double layers.
W is minus the hypersingular operator, integrated by parts on the closed surface, so that only weakly singular
integrals remain.

- **Why the combination.** Without it (α = 0), the equation has no unique solution at the resonances of the body's
  interior with zero pressure on its surface, although the sound outside has nothing special there. Any α with a
  nonzero imaginary part removes them.
- **α = i / max(k, 1/a)**, with a = √(surface area/4π). The usual i/k grows without bound at low frequency and
  multiplies the discretization error: 2.6e-2 against 1.9e-3 for a pulsating sphere at ka = 1e-3 with 642 nodes.
- **Quadrature.** Triangle pairs that share a vertex, an edge or all vertices use Sauter–Schwab coordinates with 4
  Gauss points per direction. Pairs with centroids closer than 2.5 longest edges use 9 × 9 points, all others 3 × 3.
- **Solve.** One LU factorization in place. A velocity and an incident wave are two loads of it.
- **Power.** The power of the surface's own sound is the integral of |F|²/(2ρc) over all directions, F the far-field
  amplitude, with a Gauss rule whose order follows k times the size of the bodies. The surface integral of pressure and
  velocity is the same quantity, but at low frequency the part of the pressure in phase with the velocity is far below
  the discretization error: for a sphere of 642 nodes translating at ka = 0.01 it gives 77 times the power. Only the
  work of an incident wave is integrated on the surface.
  - Bodies far apart are integrated one by one, with cross terms. The product of two bodies' amplitudes has harmonics up
    to a degree set by their sizes, so the harmonics of the phase between them above it integrate to zero. The number of
    directions therefore does not depend on the distance, and the value is that of the whole integral.
  - The integral is bounded: its evaluations (surface points times directions, and the pairs) may not exceed the larger
    of 2e8 and 2T², T the number of triangles, nor the directions 100,000. Beyond that `radiated_power` is integrated on
    the surface, with a warning. This happens with meshes far too coarse for the frequency or with very many bodies, and
    is unreliable where the bodies are small against the wavelength.
- **Points near the surface.** Triangles are cut into pieces no longer than their distance to the point before they are
  integrated, so the quadrature holds at any distance.

The blocks of the matrix run on [worker threads](threads.md); the result is bit for bit the same at any thread count.

## Validation

The criteria were registered before the code. Errors are relative L2 norms over the surface. The spheres have radius
1 m, and ka is the wavenumber times the radius. "Finest" is 2,562 nodes unless stated, and the order is that of the last
halving of the mesh.

| Criterion | Reference | Threshold | Measured |
|---|---|---|---|
| pulsating sphere, ka = 1, 3, 8 | closed form | order ≥ 1.8; finest ≤ 2e-3, 5e-3, 4e-2 | 2.00, 1.94, 1.91; 3.9e-4, 3.8e-4, 5.2e-4 |
| oscillating sphere, ka = 1, 3, 8 | closed form | same | 1.98, 1.98, 1.97; 5.8e-4, 9.4e-4, 1.2e-3 |
| rigid sphere in a plane wave, ka = 1, 3, 8 | series | same | 1.98, 1.98, 1.97; 4.6e-4, 3.2e-3, 1.9e-2 |
| its far field at 37 angles | series | order ≥ 1.8; ka = 3 ≤ 1e-2 | 2.00, 2.01, 2.11; 2.7e-3 |
| its pressure at r = 1.1, 1.5 and 3 m, ka = 3 | series | order ≥ 1.8; ≤ 2e-2, 1e-2, 1e-2 | 2.02 each; 1.5e-3, 1.2e-3, 5.4e-4 |
| oscillating sphere's power, ka = 3: surface against closed form, far field against closed form, far field against surface | closed form | ≤ 1e-2 | 1.6e-3, 1.6e-3, 3.9e-6 |
| optical theorem of the rigid sphere, ka = 3 | extinction = scattering | ≤ 1e-2 | 8.1e-5 |
| power of a translating and a pulsating sphere, ka = 1e-3 to 3, 642 nodes | closed form | ≤ 3e-2; order ≥ 1.8 from 162 nodes | at most 1.7e-2 and 9.6e-3; 1.96 to 1.98 |
| power of a sphere translating in a plane wave, ka = 0.01 to 3, four phases, 642 nodes | closed form | ≤ 3e-2 of own power + size of the wave's work | at most 1.3e-2; at most 3.0e-2 of the total, also with 1,000 times more work than own power |
| power of two spheres with point sources of equal or opposite strength inside: k = 0.01 at 2.5 m, k = 3 rad/m at 2.5, 100 and 1,000 m; 1,284 nodes | closed form | ≤ 3e-2 | at most 9.9e-4 |
| power by body against the whole integral: two and three bodies of different size, 2.5 to 30 m, k = 0.01 to 3 | the whole integral | ≤ 1e-9 | 2.2e-12 |
| time of the power, two spheres of 2,884 nodes, 100 and 1,000 m apart, ka = 3 | — | ≤ 10 % of the solve | at most 4.1 % |
| pressure 1e-1 to 1e-6 m from a cube with a point source inside, k = 2 rad/m, 98 to 1,538 nodes | exact | ≤ 2 times the mesh's largest nodal error; quadrature ≤ 1e-6 | at most 1.15 times; 2.0e-11 |
| interior resonances | see below | see below | met |
| 61 frequencies, ka = 2 to 7, 162 nodes, rigid sphere | mean of the two neighbours | error ≤ 1.2 times; condition number ≤ 10 | at most 1.00 times; at most 3.94 |
| point source inside a unit cube, k = 2, 6 rad/m, 1,538 nodes | exact | order ≥ 1.8; ≤ 1e-2 | 1.99, 2.07; 1.4e-3, 3.3e-3 |
| point sources inside two spheres 0.5 m apart, k = 2 rad/m, 2,884 nodes | exact | order ≥ 1.8; ≤ 1e-2 | 1.99; 3.1e-3 |
| pulsating sphere, ka = 1e-3 and 1e-2, 642 nodes | closed form | ≤ 3e-3 | 1.9e-3 |
| finer quadrature, 642 nodes, ka = 1, 3, 8 | — | change ≤ 5 % of the discretization error | at most 2.0 % |
| rotated mesh and wave; mesh moved by 100 m | the unmoved solution | ≤ 1e-9; ≤ 1e-8 | met |
| Bempp-cl 0.4.2 on the same mesh, two rigid spheres and a rigid cube | stored values | finer quadrature ≤ 1e-5; default ≤ 1e-3 | 1.9e-7, 4.8e-6; 6.0e-5, 2.6e-4 |
| same velocity number as `solve_acoustic_pressure_3d`, pulsating sphere, ka = 1 | finite elements to r = 4 m with an absorbing face | ≤ 0.25 (a check of the sign) | 0.19 |
| peak memory, 2,562 and 10,242 nodes | the estimate | ≤ 1.15 times | 0.47, 0.86 times |

The power and near-point rows, the warning for thin parts and the refusal of touching bodies were registered on
2026-12-23, after an independent review found those defects in the first version; the rows on two
and three bodies followed the same day, when the direction count was found to grow with the distance. The values are the same, to the
digits shown, with OpenBLAS's Haswell and SkylakeX kernels.

### Interior resonances

A mesh of flat triangles has its interior resonances slightly off the smooth body's, and the failure of the uncombined
equation is so narrow that a test at the smooth body's frequency misses it. These runs first find the resonance of the
mesh itself, k_h, as the wavenumber where the uncombined matrix is nearest to singular. The sphere has 642 nodes and
the unit cube 602.

| Resonance | k_h / smooth − 1 | Error with α = 0 | Error of the solver | Against the mean at 0.97 and 1.03 k_h (≤ 1.1) | Condition number (≤ 10, cube ≤ 20) |
|---|---|---|---|---|---|
| sphere, π | 2.9e-3 | 0.346 | 1.36e-2 | 1.00 | 2.6 |
| sphere, 4.4934 | 2.9e-3 | 0.275 | 2.57e-2 | 1.00 | 2.1 |
| sphere, 2π | 2.9e-3 | 0.347 | 4.76e-2 | 1.00 | 2.1 |
| cube, π√3 | −3.2e-6 | 6.27 | 7.4e-3 | 1.00 | 3.0 |
| cube, π√6 | −9.8e-6 | 1.53 | 1.43e-2 | 1.00 | 2.6 |

The condition number is the 2-norm one of D^(−1/2) A D^(−1/2), D the row sums of the P1 mass matrix. Scaled by the full
mass matrix instead it is 4.4 to 8.1. The hypersingular term makes that number grow as 1/h when the mesh is refined.

### Cost

One frequency with an incident wave and a velocity, on a virtual machine with 4 CPUs (Intel Xeon, 2.30 GHz),
Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1 and `OPENPHYSICS_GALERKIN_THREADS=4`:

| Nodes | Time | Peak memory | Estimate |
|---|---|---|---|
| 2,562 | 19 s | 0.21 GiB | 0.45 GiB |
| 10,242 | 186 s | 1.95 GiB | 2.27 GiB |

The far-field integral of the power takes 0.5 s and 3.5 s of it. Time grows with the square of the number of triangles, and with its cube once the factorization dominates.

### Wrong answers without a warning

Random problems, registered before each run (2026-12-24). Wrong means more than 5 % off in the radiated power, the far field in 26 directions or the
pressure at 1.5 and 3 radii of the body; silent means no warning at all. The reference is the exact field of point sources inside the bodies, the
series of a rigid sphere, or the same body on two finer meshes. Before the warning for sides with one element across:

| Sample | Compared | Wrong | Of them silent | Largest silent error |
|---|---|---|---|---|
| within 1e-2 of an interior resonance of a box or a sphere | 30 | 0 | 0 | 2.0 % |
| thin plates, 0.1 to 2 elements thick | 29 | 8 | 0 | 4.0 % |
| coarse spheres, boxes and L-shapes, 5 to 20 elements per wavelength | 30 | 1 | 1 | 6.0 % |
| two or three bodies, gaps of 0.5 to 5 elements | 30 | 0 | 0 | 2.1 % |
| one to three elements along the shortest side | 30 | 0 | 0 | 2.9 % |
| thin bars with three or five sides | 27 | 19 | **19** | 33 % |
| rigid boxes and L-shapes in a plane wave | 30 | 2 | 2 | 7.3 % |

With it, on new problems of the same seven kinds, bars with three to six sides:

| Check | Registered | First round, 203 compared | Second round, 203 compared |
|---|---|---|---|
| wrong answers that are silent | at most 5 % | 5 of 22: **registered, not met** | 4 of 25: **registered, not met** |
| answers within 1 % that a new warning names | at most 5 % | 4 of 79: **registered, not met** | 0 of 68: met |

The limit for sides 30 to 40 degrees from parallel was narrowed between the rounds. The four silent ones of the second round are rigid spheres drawn with 26 or 56
nodes, 8 to 21 % off because their volume is not the sphere's. The warning for few triangles on a round body was made after it, and judged on new problems of the
seven kinds and on 60 rigid spheres, ellipsoids and cylinders of 8 to 20 sides in a plane wave, against the smooth body:

| Check | Registered | Third round, 266 compared, limit 6.5 % |
|---|---|---|
| wrong answers that are silent, round bodies included | at most 5 % | 5 of 63: **registered, not met** (32 without the warning for round bodies) |
| answers within 1 % on bodies with flat faces that the warning for round bodies names | at most 5 % | 0 of 43: met |

The five were cylinders drawn with 11 to 13 sides, 5.2 to 6.0 % off. An independent review then found that the warning went away when the flat sides were split into more elements, and that a
moving round body is off by twice its missing volume in power. The estimate now takes the triangles of one plane as one face, and its limits are 2.5 % and 3.5 % instead of 6.5 %.
Judged again on new problems of the seven kinds and on 100 round bodies drawn with 7 to 24 sides or 26 to 98 nodes, their flat faces split up to twice, two thirds of them moving and one
third in a wave, against the smooth body:

| Fourth round | Compared | Wrong | Silent without this warning | Silent | Largest silent error |
|---|---|---|---|---|---|
| sphere | 20 | 19 | 18 | 0 | none |
| ellipsoid | 20 | 20 | 19 | 0 | none |
| cylinder | 17 | 8 | 8 | 0 | none |
| cone | 21 | 10 | 9 | 3 | 12 % |
| frustum | 20 | 15 | 10 | 3 | 14 % |
| the seven kinds above | 206 | 26 | 4 | 1 | 7 % |

| Check | Registered | Fourth round, 304 compared |
|---|---|---|
| wrong answers that are silent, all kinds | at most 5 % | 7 of 98: **registered, not met** (68 without this warning) |
| answers within 1 % on bodies with flat faces that this warning names | at most 5 % | 0 of 42: met |

After this round a small chamfer no longer counts as rounding the whole side beside it: a box of 1 m whose twelve edges are cut by 5 cm had been said to lack 65 % of its volume,
and is quiet now; cut by 10 cm it is told 3.8 %, about what edges rounded that far would lack. A belt of small turns round a finely divided sphere is no longer taken for one flat face.
The counts above, taken again with the changed warning on the same bodies, are the same. An independent review counted 5 of 72 wrong answers silent on 125 other bodies.

The silent round ones are cones and frustums with 18 to 20 sides, 6 to 14 % off: they are off by more than their missing volume tells. A cylinder drawn with six sides is silent as well,
because nothing tells it from a real six-sided bar. Where the drawn polyhedron itself was the body, 28 right answers on spheres had the warning without need: the solver cannot know which
body is meant. The five silent ones of the first round were bodies of 26 to 64 nodes, 6 to 19 % off; no measure of the mesh that was tried told
those with too few elements per wavelength from the many equally coarse ones that are right. The pressure on the surface itself is worse on coarse meshes: up to 27 % off in L2 with no warning.

### What runs where

`tests/galerkin/test_acoustics3d_boundary.py` runs the same quantities on 162 and 642 nodes, with four times the
finest-mesh thresholds, and the rigid sphere at ka = 3 to 2,562 nodes. The rest of the table comes from
`studies/acoustics3d_boundary_judgement.py` and is **not** repeated by the test suite.

## Limitations

- Flat triangles: errors fall as h². The rigid sphere's surface error was 1.2 % with 13 longest edges per wavelength
  (ka = 3, 642 nodes) and 1.9 % with 9 (ka = 8, 2,562 nodes).
- A thin body, or two facing surfaces closer than their elements, needs elements as small as the gap. On a rigid plate
  the surface pressure was off by 0.4 % at a thickness of 0.3 edges, 12 % at 0.1 and about 87 % at 0.02, against a finer
  quadrature. The solver warns below 0.5.
  - The warning looks for faces whose normals are opposite within 40 degrees, so it does not see that a bar with three sides is thin. On a
    given mesh, a triangular bar 1 m long with elements of 1/3 m along it was off by 1.9 % at a circumradius of 0.05 m and
    9.5 % at 0.02 m. The other warning, for sides with one element across, names such a bar.
- **One element across a side** leaves no node inside it, and the pressure cannot change sign over the cross-section. A triangular bar moving
  sideways was up to 33 % off in power, whatever the quadrature. Give every side at least two elements each way.
- **Few elements on a round body** change its volume: a rigid sphere drawn with 26 nodes scattered 20 % off at low frequency. A sphere of 66 nodes that moves to and fro radiated 17 % too little. The solver takes the
  triangles as the body, and warns above 2.5 % of the volume (3.5 % for scattering alone). Splitting the flat faces does not help.
- With an incident wave, the error of `radiated_power` is a small part of the sum of the body's own power and the size
  of the wave's work (table above), not of their total: where the two nearly cancel, or the wave's work is large and
  out of phase, the total is less accurate. That size is the amplitude ½|∮ p v* dS|, not the work done, which is its
  real part. A wave whose work is nearly zero only because of its phase still brings an error in proportion to the
  amplitude: 4 % of the body's own power at ka = 1 with an amplitude 100 times that power, and 60 % in an independent
  review's case at ka = 0.03.
- **Net flow at low frequency.** Check the sum of velocity times area over the triangles of each body. A motion that
  should displace no net volume, such as a bending mode carried over from a structural solve, usually leaves a small
  remainder when it is sampled per triangle, and at low frequency that remainder radiates far more than the motion. A
  quadrupole motion of a sphere, on an irregular mesh of 642 nodes with a mean velocity of 5e-6 of the peak left over,
  gave 132 times the power at ka = 0.003, and 1.00 times once the mean was subtracted; a coarser mesh in the review gave
  5,700 times. The solver solves the velocity it is given, and does not warn. A rigid translation has no net flow.
- Every frequency is assembled and factored again.
- macOS and Windows are not measured here.
