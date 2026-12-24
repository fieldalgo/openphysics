# Steady heat conduction on tetrahedral meshes

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thermal3d.md)

Explicit imports are `galerkin.thermal3d` and `refsol.thermal3d`. The module
solves isotropic stationary conduction with P1 tetrahedra on any mesh of the
[tetrahedral mesh format](mesh3d_format.md):

```text
-div(k grad T) = Q,       q = -k grad T
T = prescribed value on Dirichlet nodes
q.n = h (T - T_ambient) - inward_heat_flux on specified natural faces
q.n = 0 on the remaining faces
```

It reuses `Mesh3D`, the P1 tetrahedron stiffness `assemble_stiffness_3d` and
the Dirichlet solver; the source load is assembled in the module. It is the 3D
counterpart of [steady 2D heat](thermal_steady2d.md), and the solver behind the layered conduction check of
`meshine.extrude`.

## API and SI units

```python
from meshine import Domain, box_sides, extrude, generate, rectangle
from galerkin import from_mesher
from galerkin.kernels import dirichlet_from_faces
from galerkin.thermal3d import solve_steady_heat_3d

d = Domain(size=0.1)
d.add_region("chip", rectangle(0, 0, 1.0, 0.8))
mesh = from_mesher(extrude(generate(d, box_sides(0, 1.0, 0, 0.8)), [0.0, 0.2, 0.3, 0.6],
                           {"chip": ["substrate", "die", "mold"]}, size=0.1))
result = solve_steady_heat_3d(
    mesh,
    thermal_conductivity={"substrate": 1.0, "die": 0.01, "mold": 0.5},
    prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 320.0, "z1": 300.0}),
    heat_source_density={"substrate": 0.0, "die": 2e5, "mold": 0.0},
)
```

| Input | Contract / units |
| --- | --- |
| mesh | `galerkin.Mesh3D` in metres: `from_mesher` of a meshine or gmshio mesh, or `box_mesh`. Natural boundary maps use `mesh.tagged_faces`. |
| thermal_conductivity | finite k > 0 in W/(m K), or `{region name: k}` with exactly the entries of `mesh.region_names`; k may be a (3, 3) tensor ([below](#direction-dependent-conductivity)) |
| prescribed_temperature | `{node index: temperature K}`; every node on the exterior boundary and each connected component needs a fixed node or a face with positive h |
| heat_source_density | Q in W/m^3, `{region name: Q}`, a finite real `(T,)` array in `mesh.tets` order, or a callable taking the read-only `(T, 3)` tetrahedron centroids and returning `(T,)` values; default `None`, no source |
| inward_heat_flux | `{face tag: flux}` in W/m^2, positive into the body |
| convection | `{face tag: (h, T_ambient)}`, h >= 0 in W/(m^2 K), ambient in K |
| thermal_contact_conductance | Map each pair of matching face tags to its finite contact conductance per area in W/(m² K). Zero insulates the pair. |
| radiation | `{face tag: (emissivity, T_ambient)}`, 0 <= emissivity <= 1, ambient > 0 K: surface radiation to the surroundings, solved by Newton ([surface radiation](thermal_radiation.md#steady-3d)) |
| natural_convection | `{face tag: (h0, T_ambient)}` or `(h0, T_ambient, n)`, h0 >= 0, 0 <= n <= 1 (default 1/4): natural convection h0 \|T − T_ambient\|^n (T − T_ambient), solved by Newton ([natural convection](thermal_radiation.md#natural-convection-ht-steady-3d)) |
| enclosure_radiation | `{face tag: (emissivity, T_ambient)}`, constants as for radiation: grey diffuse exchange between the listed faces (view factors with ray occlusion) and with the surroundings, solved by Newton ([radiation exchange between surfaces, 3D](enclosure_radiation_3d.md)) |

Values are constant on each selected tag. Flux and convection on the same triangle
are additive. Unknown, empty, or non-exterior selections and duplicate faces within
one condition type raise `ValueError`. A triangle whose three nodes are all prescribed
(the corner triangle of a face where two fixed faces meet) is accepted and counted. Its
flux or convection load reaches only prescribed nodes, so it changes the reactions and
the natural heat rates (`outward_prescribed_heat_rate` holds −q times the tag's whole
area), never a free temperature. A tag that covers a fixed face and more is accepted:
the heat given on its fixed part enters and leaves through the reactions. A tag whose
every triangle is fully prescribed would change no temperature and raises `ValueError`:
a flux on a fixed face, or on a face that is not fixed but one element across between two
fixed faces (every node of it lies on one of them). The words are *inward_heat_flux on
'z0' lies entirely on prescribed-temperature nodes (every face fully prescribed), so it
changes no temperature; it needs a face with at least one node that is not fixed*. The same rule holds in
`solve_transient_heat_3d`.
Natural boundary data are supported on static meshes. For elementwise Joule
heating, pass the one-dimensional J·E array from the same mesh as
`heat_source_density`. Its total power is `density @ mesh.volumes()` in W.

`dirichlet_from_faces(mesh, {face tag: T})` turns tags into the node map and
refuses a node that two tags would set to different temperatures. It is a helper of
the internal `galerkin.kernels` (consistent units: kelvin here), not of the public API.

| Result field (`SteadyHeat3DResult`, frozen) | Meaning and units |
| --- | --- |
| `temperature` | `(N,)` K |
| `heat_flux` | `(T, 3)` W/m^2, `-k grad T` per tetrahedron |
| `generated_heat_rate` | `(N,)` W, the source load `Q V / 4` per node of each tetrahedron |
| `reaction_heat_rate` | `(N,)` W, the full system residual on the Dirichlet nodes, zero elsewhere; positive injects heat |
| `residual_heat_rate` | `(N,)` W, the full system residual, including natural boundary terms |
| `thermal_conductivity`, `heat_source_density` | `(T,)` values used |
| `outward_prescribed_heat_rate` | `(N,)` W, nodal integrals of minus the prescribed inward flux |
| `outward_convective_heat_rate` | `(N,)` W, nodal integrals of h (T - T_ambient) |
| `relative_conservation_residual` | absolute sum of generated plus reaction minus both outward rates, divided by the sum of absolute nodal rates |
| `prescribed_node_ids` | sorted node indices that were fixed |
| `contact_heat_rate` | With a contact pair, signed nodal heat rates in W, positive leaving that side. Zero away from the contacts. Omitted contact data give `None`. |

Nodal heat rates are watts, not per depth, so the fields have no `_per_depth`
(asking for one raises an `AttributeError` that says why); `.units` maps each
quantity field to its SI unit. The solver raises `ValueError` when
the free residual exceeds `1e-10` of the system scale or the heat balance exceeds
`1e-10` of the heat throughput plus the rounding floor of its own sum, `4 eps` times the sum of the nodal residual
scales `|K + H| |u| + |rhs|` (each rate comes from a residual rounded at that scale; with thermal contact each
solid's balance keeps its `32 eps` term; the floor counts at most `1e-6` of the throughput, since a larger one
means the rates are dominated by rounding), so a returned result has passed both. The floor matters only where the
conductance terms dwarf the throughput: an exact solution of a 4 m rod in 1 mm cells has a relative imbalance of
2.3e-10 and is accepted. Where a refused balance leads to another solve in the same call (the solve from
re-estimated references, or the direct solve after the iteration), the relative `1e-10` alone still decides whether
it does; the floor decides only the solve that ends the call.
A balance refusal carries the value that failed as
the exception's `balance_error` attribute (a float): |the sum of the nodal heat rates (sources,
reactions at prescribed nodes, prescribed flux, convection)| divided by the sum of their
magnitudes; its message and type (`ValueError`) are as before.

The floor is the real rounding of the sum, so on long, finely meshed bodies it is what the check tolerates. The
largest imbalance accepted, relative to the throughput, on the exact solution of a rod of 1 mm cells (1 mm x 1 mm
section, 300 K and 310 K at the ends, k = 130 W/(m K), 1e6 W/m^3 source), with the measured imbalance:

| cells | P1: imbalance | P1: accepted up to | P2: imbalance | P2: accepted up to |
|---|---|---|---|---|
| 1000 | 2.19e-11 | 5.48e-10 | 5.84e-11 | 2.39e-9 |
| 2000 | 5.38e-11 | 1.88e-9 | 5.7e-11 | 9.2e-9 |
| 3000 | 1.16e-10 | 4.1e-9 | | |
| 4000 | 2.33e-10 | 7.21e-9 | 1.55e-10 | 3.64e-8 |
| 8000 | 7.18e-10 | 2.85e-8 | | |

The solver works with the increment from each
connected component's reference temperature (with thermal contact, of each strongly linked
region): its first prescribed temperature, or the ambient of a positive convection when it has none. The stiffness annihilates constants, so the shift is
exact. The residual and the reactions then carry rounding of the increment instead of the
absolute temperature, so a small load near 300 K balances. Before this change a solve with only
prescribed temperatures used absolute temperature. A 10 x 10 x 1 mm plate with 1 W/m^3 (1e-7 W)
then gave a balance of 1.15e-8 and was refused; it now gives 6.6e-17.

A component (with thermal contact, a strongly linked region) of several conductivities is divided
further into regions of equal conductivity (a node on an interface belongs to the more conductive
side, and traces joined by a strong contact take the larger conductivity of the two and stay in one
region, so a strong contact never carries a reference difference), and each region with a
prescribed node takes its own first prescribed temperature as reference. In a component held only by
convection, a region takes the ambient of its first positive convection; the other regions keep the
component's. Inside a region the shift drops out as above; between regions it enters the
right-hand side as `sum_j K_ij (T_ref,j - T_ref,i)` over the edges that cross, which lie only in the
less conductive material. When all prescribed temperatures of a component are equal, nothing
changes, bit for bit (cards 1 and 2 of the tables below were checked: the same digests). When a
region has no prescribed temperature of its own, the solve is repeated once from its own temperature
if it is refused with a finite temperature or if its rounding bound
`eps sum_i ((|K| + |H|) |T - T_ref|)_i` (`H` the convection matrix) reaches `1e-12` of the heat-rate
scale: nodes whose convection row outweighs their conduction row, and that are not prescribed, get
regions of their own (one per connected set inside a region), and each region without a prescribed
temperature takes its temperature in the first solve, weighted by the rows `sum_j |K_ij| + |H_ij|`,
as reference. That result or refusal is final. A reference guessed before the solve (an ambient, the
component's) can sit far from a region, and one reference cannot serve a soft region whose faces a
large `h` holds at different ambients. Because these references come from the solution, a heat sink
hidden in the conductance would balance against them: before anything is solved, each row of the
assembled conductance must sum to zero within `64 eps` of the row's absolute sum (assembled rows
measured at most `2.2 eps` over 324 jittered box meshes with conductivities `1e-3` to `1e8`), or the
solve is refused at the heat balance. With one reference per
component a highly conductive region was stored as a large increment over a small variation (40 K
over 1e-7 K at a conductivity ratio of 1e8), and the reaction `K u - f` lost that variation: a 1 m
cube with k = 1 and k = r on its two halves, 300 K and 340 K on the ends, was refused at the balance
gate for r = 1e6 and 1e8 with 4 and 8 elements per edge (balance up to 1.5e-7 when not gated), and
r = 1e4 with 8 elements was accepted with a hot-face reaction 1.6e-10 from the series value. The
temperature was right to 5e-13 K throughout; the free residual gate, scaled by `|K| |u|`, did not
see the loss. Each face reaction is now within 7e-15 of the series resistance's heat rate
(`test_thermal3d_high_contrast.py`).

The flux inside a thin layer that conducts far better than its neighbours comes from a temperature variation that is a
tiny part of the variation across the body, and neither check above sees an error of it. After a solve without
thermal contact the heat that the temperature differences bring to each free node is therefore added up. Where the
largest sum is above `1e-10` of the largest sum of its terms, `heat_flux` is taken from corrected temperature
differences: up to 20 more solves with the same matrix, kept in an array of their own. `temperature` and the nodal
rates stay those of the solve. A sum still above `1e-8` is refused (after an accepted iteration, the direct solve
follows first). Against the same discrete problem in 80-bit arithmetic, over 2,353 random problems that were answered
(conductivity ratios up to 1e12, layers down to 1e-6 of a cell), `heat_flux` in each material is within 1.1e-5 of the
largest there. Before, 10 of them were wrong by 4.4 % to 67 % inside a layer, all at ratios of 8e6 and
more. The solve with thermal contact, `element_order=2` and transient heat have no such correction.

- Registered, not met: the correction changes the flux alone. With the iteration, 5 of 783 answers changed their
  temperatures too.

In those 5 the iteration did not accept the correction and the direct solve followed, so the temperatures are the
direct solve's. With the direct solve all 1,176 kept theirs bit for bit.

JAX or PyTorch values raise
`TypeError`; the one derivative path is a shape derivative, `motion=MeshMotion(...)` with a
JAX or PyTorch t ([shape derivatives](shape_derivative.md#3d-steady-heat)).

### Direction-dependent conductivity

`thermal_conductivity` may be a symmetric positive definite (3, 3) tensor on the global axes, alone or in the region
table beside scalars. `galerkin.anisotropic_material.principal_tensor` makes one from the values along the material axes:

```python
import numpy as np
from galerkin.anisotropic_material import principal_tensor
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

board = box_mesh(0.04, 0.04, 0.0016, 8, 8, 4)                     # metres
k = principal_tensor(principal_values=(18.0, 18.0, 0.35))          # W/(m K): in the plane, in the plane, through it
bottom = {int(n): 300.0 for n in np.flatnonzero(board.nodes[:, 2] == 0)}
result = solve_steady_heat_3d(board, thermal_conductivity=k, prescribed_temperature=bottom, inward_heat_flux={"z1": 1e3})
```

`orientation` is a rotation matrix whose columns are the material axes in global coordinates, as for the
[anisotropic solids](anisotropic_elasticity3d.md#conventions). The heat flux is −K grad T, not along the gradient in
general, and the result's `thermal_conductivity` is `(T, 3, 3)`. A tensor must be symmetric to 1e-12 of its largest entry, and
its smallest eigenvalue above 1e-12 of it; it is not made symmetric silently.

`solve_steady_heat_3d`, with `element_order` 1 or 2, and [`solve_transient_heat_3d`](transient_heat3d.md) take a tensor with a
heat source, prescribed flux and convection. A conductivity model, radiation, natural convection, thermal contact, `motion`,
`interval_iteration` and JAX or PyTorch values are refused by name with it, and so is a tensor in the adaptive, hexahedral,
Joule, induction and reduced-basis solves. A scalar conductivity gives the same arrays as before, bit for bit.

On a closed form with turned axes, ten-node tetrahedra have a relative temperature error of 7.5e-6 at 16 cells a side, which
falls with order 3.0 from 8 cells; the error of the flux at the element centroids falls with order 2.0.

### Ten-node tetrahedra (`element_order=2`)

`solve_steady_heat_3d(mesh, ..., element_order=2)` solves on the straight-sided ten-node space of
the mesh (`QuadraticMesh3D`: the mesh nodes, then one node per edge). The mesh must pass
`Mesh3D.check`. A `CurvedMesh3D` in its place is solved on its own nodes, with
[curved edges](quadratic_elasticity3d.md#curved-edges). It takes `thermal_conductivity` and `heat_source_density` (constants, region tables
or per-tetrahedron values), `inward_heat_flux`, `convection` and `preconditioner`. A face tag in
`prescribed_temperature` fixes every vertex and edge node of its faces; an integer key is one
ten-node dof. A P1-style dict of vertices that names both ends of an exterior edge is refused, since
it would leave the node between them free. Motion, thermal contact, radiation, natural convection,
enclosure radiation, a conductivity model and JAX or PyTorch values are refused by name, for example
"solve_steady_heat_3d: element_order=2 does not take radiation".

The result is a `QuadraticSteadyHeat3DResult`. Its `SteadyHeat3DResult` fields are on the mesh
nodes: the vertex temperatures, and the nodal rates lumped by giving half of each edge dof's value
to each end, which keeps every total. `prescribed_node_ids` lists the fixed vertices. The same
quantities on every dof are `full_temperature` and the `full_*` rates, with `prescribed_dof_ids`
and `quadratic_mesh`. `heat_flux` is −k grad T at each tetrahedron's centroid. The public entry
returns the arrays of the internal solve (`galerkin._thermal3d_p2.solve_steady_heat`) to the bit
(`tests/galerkin/test_thermal3d_p2_public.py`), and a temperature quadratic in z is reproduced at
every dof within 1e-12 of its rise. The iteration, accuracy and order of that solve are described
[below](#iteration-for-the-ten-node-solve) and in `tests/galerkin/test_thermal3d_p2_*.py`.

## Linear solve

A model with more than 10,000 free temperature unknowns and no thermal contact is solved by an
iteration; every smaller model, every model with thermal contact and the shape-derivative path are
solved by the direct solve: SuperLU with a symmetric ordering and no pivoting
([factor ordering](elasticity3d.md#factor-ordering)), which agrees with the earlier `spsolve` to rounding;
with thermal contact as before. A result does not say which path produced it.

The Newton solves with radiation or natural convection (steady, and transient with radiation) use the same symmetric ordering without
pivoting since 2026-12-24: on 35,904 nodes one radiating solve went from 49 to 18 s and from 0.72 to 0.52 GB. The
tangent of a temperature-dependent conductivity is not symmetric; in the steady solve it takes the symmetric ordering with pivots of at least a
tenth of the largest entry of their column (63 to 32 s, 0.96 to 0.73 GB). The results changed by rounding, by at most
1.1e-14 of the largest value in five compared cases, with the same Newton iterations. A large conductivity ratio or a very
thin layer lets them differ by more, as any two pivot orders do there: over 2,805 random problems (ratios 1e-6 to 1e6, layers
down to 1e-5) half of the temperatures changed by less than 9.0e-14 of their span and 99 % by less than 6.9e-6. In 24 extreme
problems at the edge of the balance and residual tolerances the refusal changed: 18 refused before are solved, 6 solved
before are refused. An exactly singular factor, every solve
with `enclosure_radiation`, whose exchange couples all its faces, and the transient solve with a conductivity model take
SciPy's default ordering as before: with the symmetric one that transient solve took a fourth correction, at rounding
level, where at most three are registered.

The iteration, on the free block of the system for the increment from the reference temperature:

0. The iteration is entered only when every diagonal entry of the block is at least 2^-960 (about
   1e-289) and finite; otherwise the solve is the direct one. Below that the stored entries
   themselves lose digits, and a correction test on such a matrix says nothing about the model.
   The floor is a statement about the stored matrix only. A mesh whose element volumes are below the
   smallest normal number (2.2e-308 m^3) loses digits inside the element arithmetic, before
   assembly, on either path and with diagonals far above the floor: a unit box of 24^3 elements with
   perturbed interior nodes, scaled to an edge of 1e-104 m with the source scaled so that the
   temperature stays the same (volumes 1.5e-318 to 3.0e-317 m^3, diagonal about 1e-106), is returned
   5.7e-9 of the largest increment from the answer at an edge of 1 m by the direct solve and by the
   iteration alike, and 8.4e-6 at 1e-105 m (measured 2026-12-01).
1. The block and its right-hand side are scaled by powers of two, which is exact, so that a
   conductivity of 1e-200 or 1e+200 W/(m K) neither underflows nor overflows in a product.
2. Conjugate gradients with the diagonal as preconditioner, from zero, until the recursively updated
   residual is at most `1e-13` of the right-hand side in the 2-norm.
3. The residual is then computed from the matrix and the solution, a correction is solved from it by
   the same iteration and added, and the result is accepted when that correction changed no nodal
   value by more than `1e-10` of the largest increment. The largest increment is the largest
   `|T - T_ref|` over the nodes, where `T_ref` is the reference temperature of the node's connected
   component (its first prescribed temperature, or the ambient of its convection), or of its region
   of equal conductivity when that has its own (above). Up to three
   corrections.
4. All solves of one call together take at most `ceil(100 n^(1/3))` iterations (n the number of free
   unknowns: 3,028 at 27,763, 4,472 at 89,417).

The iteration is not accepted when the cap is reached, when a number is not finite or a step is not
a descent, when the correction test is not met, or when the result fails one of the solver's checks
above (residual, heat balance). The solve is then the direct one, as below 10,000 free unknowns, and
its result or refusal is final; it carries no correction test. So a document that the direct solve
solves is solved, with the direct solve's numbers when the iteration is not accepted.

A result obtained by the iteration has passed the correction test of step 3: one more solve on the
residual of the assembled system changed no nodal temperature by more than `1e-10` of the largest
increment. The test is an estimate, not a bound, and an accepted result can sit at the acceptance
level: a 1 mm cube of ten alternating layers (1 and 1000 W/(m K)) with 1e6 W/m^3, held only by
convection on z0 at h = 100 W/(m^2 K) (29,791 unknowns), which the direct solve refuses at the
heat-balance gate, was accepted with a last correction of 9.0e-11 and an error of 1.04e-10 of the
largest increment against the exact solution of the assembled system (2026-12-01, NumPy's default and
baseline dispatch; 4.8e-11 and 5.8e-11 under OpenBLAS's Haswell kernels). Since 2026-12-05 that result
is not returned: its rounding bound reaches 1e-12 of the heat rates, so the solve is repeated from it
(above); the repeated iteration ends with a correction of 3.7e-14, and the returned temperature moved by
9.6e-11 of the largest increment. On the 22 results of the
iteration in the tables below, measured against that exact solution under the default dispatch, the
error was at most 16 times the last correction and at most 4.0e-11 of the largest increment.

Why 10,000: it is the largest size at which the direct solve's factorization took under 1 s
(12,220 unknowns, 0.63 s, measured 2026-11-29), rounded down to one significant figure.

Measured on 2026-12-01, one thread (4-core Intel Xeon 2.10 GHz, 15 GB, Linux, Python 3.12.3, NumPy
2.5.4, SciPy 1.18.1); no test asserts a time or a memory figure. "Error" is the largest difference
from the exact solution of the assembled system (the factorization refined with the residual
accumulated in extended precision) over the largest increment. The whole run also meshes: 25 to 97 s
on the meshloom and builder routes at these sizes, 1 to 3 s on the extrude route.

| Case | Tetrahedra | Free unknowns | `solve_steady_heat_3d`, direct / iteration (s) | Iterations (cap) | Last correction | Error, iteration | Error, direct |
| --- | ---: | ---: | --- | --- | ---: | ---: | ---: |
| Card 1 ("Via in a layer stack"), 9.7 um | 141,409 | 27,763 | 4.17 / 1.30 | 701 (3,028) | 6.3e-15 | 2.1e-15 | 3.6e-14 |
| Card 1, 7.5 um | 296,041 | 56,517 | 22.8 / 3.02 | 879 (3,838) | 2.5e-14 | 1.6e-14 | 3.2e-13 |
| Card 1, 6.36 um | 476,892 | 89,417 | 75.7 / 5.23 | 1,030 (4,472) | 4.6e-15 | 1.3e-14 | 4.6e-13 |
| Card 2 ("Copper via through a slab"), 0.055 m | 125,583 | 21,061 | 4.21 / 0.92 | 399 (2,762) | 1.9e-12 | 2.9e-14 | 3.5e-14 |
| Card 2, 0.045 m | 224,944 | 37,814 | 13.6 / 1.73 | 481 (3,357) | 2.2e-12 | 2.9e-14 | 3.7e-14 |
| Card 2, 0.035 m | 459,994 | 77,031 | 92.3 / 4.00 | 592 (4,255) | 5.6e-12 | 2.9e-14 | 5.3e-14 |
| Layer stack alone (oxide 0.5 um), 12 um | 159,744 | 28,340 | 7.69 / 1.25 | 761 (3,049) | 1.9e-14 | 1.5e-14 | 3.7e-13 |
| Layer stack alone, 9.5 um | 399,360 | 70,785 | 75.0 / 3.09 | 1,070 (4,137) | 1.0e-14 | 9.2e-15 | 1.6e-12 |
| Layer stack alone, 7.8 um | 485,376 | 86,031 | 98.9 / 4.28 | 1,120 (4,415) | 1.8e-14 | 1.5e-14 | 1.9e-12 |

Every case took one correction and no direct solve, under NumPy's default and baseline CPU dispatch
and under OpenBLAS's Haswell kernels alike. The last correction is the error of the first solve,
which the correction removes: on card 2 at 0.035 m the result was 5.6e-12 from the exact solution
before it and 2.9e-14 after. The correction costs as many iterations again as the first solve. The
direct solve's factorization needed 2.7 GB at 476,892 tetrahedra (1.3 GB at 296,041, 0.47 GB at
141,409; measured 2026-11-29); an accepted iteration needs no factorization, and a solve that is not
accepted needs the direct solve's memory as before. Its heat balance on the nine cases was at most
4.2e-13 (direct solve: 1.8e-12), and each heat rate by boundary was within 1.0e-14 of the exact
solution's, relative to the sum of the absolute nodal rates.

Bodies much longer than wide reach the cap: a 1 m x 1 mm rod of 4000 x 1 x 1 elements (15,996
unknowns) used all 2,520 iterations (0.5 s) before the direct solve, which takes 0.07 s there.

Other cases, recorded on the same machine and date (direct solve's outcome, then the result):

| Case | Iterations (cap) | Last correction | Outcome |
| --- | --- | ---: | --- |
| Card 1 at 9.7 um, oxide conductivity lowered to a contrast of 1e5 and 1e8 | 715, 723 (3,028) | 6.8e-15, 2.2e-14 | solved by both; errors 5.0e-15 and 2.5e-14 (direct: 2.5e-13, 6.0e-14) |
| Layer stack at 12 um with a 0.5 um and a 0.05 um oxide, one element through | 761, 770 (3,049) | 1.9e-14, 1.8e-14 | solved by both |
| Card 1 at 9.7 um held only by convection on z0, h = 1e6 and 1e4 W/(m^2 K) | 760, 842 (3,054) | 6.9e-15, 1.7e-13 | solved by both; errors 6.4e-15 and 2.1e-13 (direct: 6.3e-14, 3.4e-12) |
| The same, h = 10 W/(m^2 K) (1e7 K above ambient) | 1,080 (3,054) | 9.2e-11 | direct solve refused at the heat-balance gate (1.6e-9); the iteration passes at 92% of the correction limit, error 4.0e-11. This row is NumPy's default and baseline dispatch; under OpenBLAS's Haswell kernels it took two corrections and 1,615 iterations, last correction 6.9e-11, error 9.9e-11. Not a dependable acceptance |
| The same, h = 1e-3 and 1e-6 W/(m^2 K) | 3,054 (3,054) | 5.1e-7, none | not accepted; the direct solve refuses both, as before |
| Layer stack at 7.8 um, oxide 0.001 W/(m K), 485,376 tetrahedra | 1,212 (4,415) | 1.3e-13 | direct solve refused at the heat-balance gate (1.26e-10 against `1e-10`); the iteration is accepted with a balance of 1.4e-11 and an error of 2.9e-13 |
| An 11,638-node box with a conductivity of 1e-200 and 1e+200 W/(m K) | 413 (2,155) | 2.5e-13 | solved by both; the iteration is accepted with an error of 5.7e-15 (without the power-of-two scaling its recurrence fails on both) |
| A unit box of 24^3 elements with 300 K and 340 K on two opposite faces (14,375 free unknowns; smallest free diagonal 0.056 times the conductivity) at 1e-288 W/(m K) and smaller (1e-287 is entered, in all three settings) | not entered | none | the diagonal is below 2^-960: the direct solve decides, as in earlier releases. It solves down to 1e-306 (2.4e-12 from the answer at an ordinary conductivity there) and refuses 1e-307 and smaller ("nonfinite heat solution or residual") |
| A 1 mm cube of ten alternating layers (1 and 1000 W/(m K)) held only by convection, h = 10 | 3,100 (3,100) | 4.5e-10, 2.8e-10 | not accepted. The direct solve refused it at the heat-balance gate until regional references (2026-12-03): it is now repeated once with each layer at its mean temperature and accepted, balance 2.2e-16 and 8.7e-16, error 7.2e-11 and 1.9e-9 of the increment with the k = 1 and the k = 1000 layer on z0 (with the mean weighted by the conductance rows since 2026-12-05: balance 4.3e-16 and 8.7e-16, temperatures within 5.7e-16 of the increment of those results). No solver reaches 1e-10 of the increment in both orders here (the direct solve before: 6.1e-9) |

The repeated solve of [the references](#api-and-si-units) (2026-12-05) changes the card 1 rows held only by
convection and the conductivity contrasts in the last digits, not their outcomes: against the exact
solution of the assembled system on the same machine's mesh, h = 1e6, 1e4 and 10 give 9.4e-15,
6.0e-14 and 4.1e-11 of the largest increment (2.4e-15, 2.1e-13, 4.1e-11 before), the contrasts 1e5
and 1e8 give 1.0e-14 and 5.1e-15 (1.2e-14, 3.3e-14), and no temperature moved by more than 1.6e-13
of the increment; h = 1e-3 and 1e-6 are still refused.

So some documents that the direct factorization refused are now solved (the 0.001 W/(m K) stack;
the alternating layers by the repeated solve); none that it solved is refused. An accepted iteration is
within the correction test of the exact solution, which is not always closer to it than the direct
solve is. Where a body is held only by a weak convection its temperature level, not its shape,
is poorly determined, for every solver: relative to `T_max - T_min` the error of any solve there is
far larger than relative to the largest increment (the alternating layers: 0.28 K across the body,
100 K above ambient).

Reproducibility above 10,000 free unknowns: the same machine, library versions and thread count give
the same bits; other thread counts, machines and platforms give results that differ in the last
digits (1 against 4 threads on card 1 at 7.5 um: 1e-14 of the increment, measured 2026-11-29 on the
solve before the correction was added). macOS and Windows were not measured.

### Without a factorization (`direct_fallback=False`)

`solve_steady_heat_3d` takes `direct_fallback`, `True` by default. With `False`, a system of more than 10,000 free unknowns whose
iteration is not accepted raises `ValueError` ("... direct_fallback is off, so nothing was factorised") instead of the direct
solve, whose memory grows about as the unknowns to the power 4/3. Where the iteration is accepted the result is the same, bit
for bit, and at or below 10,000 unknowns the argument changes nothing. Solves that factorise by nature refuse `False` by name: radiation,
natural convection, a conductivity model, thermal contact, a motion, JAX or PyTorch values and `element_order=2`.
simcase's [mesh check](../simcase/mesh_check.md#3d-documents) uses it.

### Asked before the fallback factorization (`before_factorization`, ten-node elements)

With `element_order=2`, `solve_steady_heat_3d` takes `before_factorization`, None by default or a callable
`before_factorization(free)`. It is called with the number of free unknowns just before the factorization that follows an
iteration (above 10,000 free unknowns) whose result was not accepted or was refused by a check. What it raises ends the solve
unchanged and nothing is factored; a return lets the factorization go on, to the same bits as without it. It is not called
where the iteration is accepted or the system is solved directly at its size. A caller uses it to refuse a factorization that
would not fit its memory: Studio's second-order heat does, by the rule of
[CAD document version 16 section 15.4](../simcase/cad_document_v16.md). With `element_order=1` it raises `ValueError`.

### Optional AMG preconditioner

`solve_steady_heat_3d(..., preconditioner="amg")` replaces the diagonal preconditioner of the
iteration above by one V-cycle of smoothed-aggregation algebraic multigrid from
[PyAMG](https://github.com/pyamg/pyamg) (MIT), an optional dependency: `pip install "galerkin[amg]"`.
Without it the call raises `galerkin._amg.AMGUnavailableError`, an `ImportError` that names the extra;
the default `"diagonal"` never imports PyAMG. Any other value raises `ValueError`.

Only the preconditioner changes. The entry test, the power-of-two scaling, the correction rounds, the
iteration cap, the gates and the direct fallback are those of the iteration above, so a result is
accepted on the same terms. The option applies only where the iteration does: above 10,000 free
unknowns, without contact, radiation, natural convection or motion. Elsewhere the solve is the
direct one and gives the same bits as without the option.

The hierarchy is set up with `symmetry="hermitian"`, constant near-null vector, symmetric strength of
connection with threshold 0, standard aggregation, Jacobi prolongation smoothing with `omega = 4/3`
and `weighting="local"`, symmetric block Gauss-Seidel pre- and post-smoothing, at most 10 levels and a
pseudo-inverse coarse solve. `weighting="local"` is chosen because PyAMG's default `"diagonal"`
estimates a spectral radius from a random start vector; with `"local"` the setup draws no random
number, and two fresh single-thread processes give the same bits (checked by
`test_thermal3d_amg.py`). The V-cycle is symmetric, as the conjugate gradient method needs.

On the 11,638-node box of `test_thermal3d_iterative_solve.py` (k = 130 W/(m K), 10,001 free
unknowns) the AMG iteration is accepted after 46 iterations and one correction (last correction
7.4e-14), with 3 levels and an error of 5.7e-15 of the largest increment, against 413 iterations
(last correction 2.5e-13, the same error) with the diagonal preconditioner (Linux x86_64, PyAMG 5.4.1,
2026-12-07). PyAMG has wheels for Linux x86_64, macOS and Windows x86_64, not for Linux aarch64,
Windows ARM64 or Python 3.15. macOS and Windows were not run.

**For a large model, take `"amg"`.** The diagonal iteration's count grows with the mesh, the AMG one's hardly. A unit cube of
one material, held on one face and heated throughout, on one thread, one run each (2026-12-23):

| Free unknowns | `"diagonal"`: iterations, whole solve, peak memory | `"amg"` |
|---|---|---|
| 67,240 | 769, 2.1 s, 0.2 GiB | 55, 1.9 s, 0.3 GiB |
| 223,260 | 1,175, 9.5 s, 0.5 GiB | 62, 6.9 s, 0.7 GiB |
| 1,248,048 | 1,967, 98.9 s, 2.5 GiB | 78, 48.2 s, 3.0 GiB |

Both are accepted by the same rule and their temperatures differ at rounding level. `thermal.steady3d` documents take the
same choice as the key [`preconditioner`](../simcase/thermal_steady3d.md#large-models-and-the-amg-preconditioner).

A result has `solver_path`, a read-only `{preconditioner, iterations, factorized}`: what preconditioned the iteration (`None`
when nothing was iterated), its iterations, and whether the system was factorized. It is `None` for a Newton solve and with
`motion`.

### Iteration for the ten-node solve

The internal ten-node (P2) solve, `galerkin._thermal3d_p2.solve_steady_heat(..., preconditioner=None)`,
keeps the direct solve at every size by default; the public `element_order=2` passes the
`preconditioner` of `solve_steady_heat_3d` (default `"diagonal"`). `"diagonal"` or `"amg"` take the P1 iteration above
10,000 free unknowns (correction limit 1e-10; `"amg"` builds one smoothed-aggregation hierarchy on the
P2 matrix with a constant near-null vector). A result that is not accepted, or that the residual or
heat-balance check refuses (including a balance accepted only by the rounding floor), goes to the direct
solve, which decides; the retry with estimated regional references does the same. At or below the
threshold the result is the direct one, bit for bit. The default never imports PyAMG.

On the harmonic field of `test_thermal3d_p2_order.py` (12 x 12 x 12 Kuhn mesh, 12,167 free unknowns)
`"amg"` takes 61 iterations on 3 levels and `"diagonal"` 276, one correction each, 9.4e-16 and 1.2e-15 of
the largest increment from the exact solution of the assembled system; two fresh single-thread `"amg"`
processes give the same bytes (Linux x86_64, PyAMG 5.4.1). The size ladder and the high-contrast cases
above the threshold were not part of these checks; macOS and Windows were not run.

`tests/galerkin/test_thermal3d_p2_g3prime.py` holds the registered balance gate G3': the iterated result's
`relative_conservation_residual` is at most max(1e-11, 2 B_ex), B_ex being that of the same call with every
system answered by the exact solution of the assembled system (the balance error's floor is the rounding of
the free residual rates). CI runs Q1 (the harmonic field) and Q2 (two solids, conductivity ratio 1e8) at
n = 14 with both preconditioners; every registered row (Q1 n = 14 to 26, Q2 ratio 1e4 and 1e8 at n = 14 and
18, Q3 a middle layer of ratio 1e8 at n = 16) runs with `OPENPHYSICS_P2_G3PRIME_ALL=1` (about 8 GB for the
Q1 n = 26 reference). The registration's fault injection (refusals off, accepted iterates scaled by
1 + 1e-6) is asserted only where it is caught, Q1 n = 14. Registered, not met: G3' injection Q2r8-14 not
caught (the injected run's balance 5.15e-15 is not above the threshold 1e-11; the exact solution's is
7.46e-15); it is not asserted.

### Assembly memory

Above 131,072 tetrahedra the P1 conductance (and `assembly3d`'s P1 stiffness and mass) is assembled
straight into CSR from a pattern built from the tetrahedra's edges, 16 entries per tetrahedron added a
chunk of 65,536 tetrahedra at a time, without the COO list and its copy. The matrix has the COO route's
pattern and index type and agrees with it within 1e-14 of the largest entry; up to 131,072 tetrahedra it
is the matrix of before, bit for bit ([3D elasticity](elasticity3d.md#assembly-memory)). The connected
components that place the reference temperatures are found from each node pair of a tetrahedron once,
not from the six edge rows of every tetrahedron: the same components and labels, about a fifth of the rows on a box mesh.

## Finite thermal contact between solids

Give the two sides separate node IDs so that their temperatures can differ. Tag each side as an outward-facing surface of its own solid. Both sides must have the same triangle geometry and vertex coordinates, with opposite outward normals. The solver matches triangles geometrically, so the tags can list their faces in different orders. Shared nodes enforce continuous temperature for a perfectly bonded interface.

For tags named `heater_contact` and `substrate_contact`, pass `thermal_contact_conductance={("heater_contact", "substrate_contact"): 2000.0}` to the steady solver. Heat flux leaving the heater is the conductance times the local heater-to-substrate temperature difference. This example coefficient gives an area-specific thermal resistance of 0.0005 m² K/W. To obtain total power leaving the heater through this contact, sum `result.contact_heat_rate` over the heater-side nodes. The substrate receives the same power. Where several contact patches meet at a node, the reported nodal rate includes all of them. For a uniform interface flux the temperature jump equals the flux divided by the conductance.

Each set of coincident nodes joined by strong contacts is solved for one common temperature, carried
by the node with the largest stiffness diagonal (the lowest index on a tie), and the differences of
the other traces from it. With the lower-numbered node always carrying it, as before, a highly
conductive solid's small variation was the sum of a softer neighbour's increment and a jump: two
bodies of k = 1 and 1e8 (1 m cube halves, h = 100 W/(m² K), 300 K and 340 K on the ends) were refused at
the heat balance with 4 and 8 elements per edge, with 8.4e-7 K of temperature error when not gated.
With regional references and this choice each face and contact heat rate is within 7e-15 of the series
resistance's for h = 1e2 and 1e8 and k ratios 1e4 and 1e8 (k ratio 1: 2.8e-14, as before)
([tests](../../../tests/galerkin/test_thermal_contact3d_high_contrast.py)); bodies of equal
conductivity give rounding-level changes only.

Positive conductance thermally connects the bodies. Each connected assembly needs a prescribed temperature or positive external convection. Zero conductance leaves the bodies separately anchored. Apply external flux or convection to faces outside the chosen contact. The [heater and substrate example](../../../examples/galerkin/thermal_contact_3d.py) builds the two sets of nodes and compares their interface temperatures with a series thermal resistance calculation.

The example applies 2 W over 80 mm² and holds the substrate base at 300 K. At contact conductances of 500, 5,000 and 50,000 W/(m² K), the computed area-mean interface jumps are 50, 5 and 0.5 K. Each agrees with the series resistance result. Both sides carry 2 W in opposite directions. The [analytical tests](../../../tests/galerkin/test_thermal_contact3d.py) also check a slab with a volume source and an external convective sink. An [independent scikit-fem comparison](../../../tests/galerkin/test_crosscheck_skfem_thermal_contact3d.py) uses an oblique interface where the heat flow changes direction across the surface.

## Validation

`tests/galerkin/test_thermal3d_boundaries.py` also compares a homogeneous
slab at three mesh resolutions with a direct linear solution and the independent
`refsol.thermal_boundary` references. It checks face-integrated rates, the signed
balance, and the total elementwise source power. With a uniform volume source and both
natural terms on the same face, comparison with the independent SciPy
`solve_bvp` collocation solver gives observed orders of 2.18 for RMS nodal
temperature and 0.975 for volume-weighted RMS axial flux at element centroids.

A tensor conductivity is checked on material axes turned by 30° and 40° against the box
(`tests/galerkin/test_tensor_conductivity3d.py`): the solution cos(ξ₁/2) cosh(√2 ξ₂) cos(2 ξ₃) along those axes for
K = (4, 1, 0.25) W/(m K) has L2 errors 0.33 %, 0.082 % and 0.021 % on 8, 16 and 32 cells a side, order 2.00; a linear field
has the flux −K g to 1e-11. An independent scikit-fem assembly of two rotated materials on the same mesh, steady and
transient, agrees to 1e-9 (`test_crosscheck_skfem_tensor_conductivity3d.py`).

`refsol.thermal3d` provides two independent closed forms:

- `sine_product(points, *, length, thermal_conductivity, reference_temperature, temperature_difference)`:
  `T = T0 + A sin(pi x/Lx) sin(pi y/Ly) sin(pi z/Lz)` with its flux and source
  `Q = k pi^2 (1/Lx^2 + 1/Ly^2 + 1/Lz^2) (T - T0)`, `T = T0` on the six faces.
- `layered_slab(points, *, position, thermal_conductivity, prescribed_temperature)`:
  series conduction along z without a source (`position` the layer boundaries from the
  bottom face, `prescribed_temperature` the pair (bottom, top)); piecewise-linear temperature and a
  uniform flux `(T_bottom - T_top) / sum(d_i / k_i)`, exact in P1 when the layer
  boundaries are node planes.

`tests/galerkin/test_thermal3d.py` grades the solver on meshes that
`meshine.extrude` builds from an unstructured footprint of the 1.0 x 0.8 x 0.6 m
box (no Gmsh), with the pre-registered gates of the 3D opening:

| Check | Gate | Measured (Linux, this change) |
| --- | --- | --- |
| Sine product, k = 2.5, sizes 0.2, 0.1, 0.05 m, source at centroids | L2 order >= 1.8, H1 order >= 0.9 (least-squares slope over the three meshes) | L2 errors 6.12e-2, 1.70e-2, 4.46e-3 (order 1.889); H1 errors 8.17e-1, 4.30e-1, 2.20e-1 (order 0.946) |
| Three-layer slab 0.2 / 0.1 / 0.3 m with k = 1, 0.01, 0.5, 320 K to 300 K, size 0.15 m | temperature error <= 1e-10 of the 20 K drop; flux <= 1e-9; hot-face reaction = flux x area | passes (roundoff) |
| Every solve | `relative_conservation_residual <= 1e-10` | enforced by the solver |
| Small loads with only prescribed temperatures (`test_thermal3d_reference_shift.py`, `tests/simcase/test_thermal_steady3d_small_load.py`): 1 W/m^3 and 1e-3 W/m^3 at 300 K; the heat stage of a Joule plate with a conductivity ratio of 1e4 and 1e6 | balance <= 1e-14, reaction = generated heat to 1e-12, equal to the 0 K solve + 300 K to 1e-12 of 300 K; a hidden sink of 1e-6 of the diagonal is still refused | passes |
| Two solids, k = 1 and r on the halves of a 1 m cube, 300 K and 340 K on the ends (`test_thermal3d_high_contrast.py`): r = 1, 1e4, 1e6, 1e8 with 4 and 8 elements per edge, mirrored (k = r at 340 K on x0), 320 K on both ends; a k = r middle layer touching no fixed face; convection on the stiff face and across the interface; 22 elements per edge (the iteration); a hidden sink of 1e-6 of the diagonal | nodal temperature <= 1e-10 of 40 K; each face reaction within 1e-10 Q of the series value Q = 40 / (0.5 + 0.5/r) W with the hot face positive, their sum within 1e-10 of 2Q; element flux within 1e-8 Q; equal temperatures give zero to 1e-12; one prescribed value gives the single-reference bits; the sink is refused | passes. Two solids and mirrored: at most 2.8e-13 K, reactions 3.1e-14 Q, flux 3.4e-14 Q (the largest at r = 1, unchanged; r >= 1e4: 1.1e-13 K, 6.4e-15 Q, 1.3e-14 Q). Middle layer: at most 2.8e-13 K, 1.5e-14 Q, 1.9e-14 Q (n = 4, r = 1e8); n = 8, r = 1e4 was returned from a first solve that passed the gates at 9.2e-10 K, 4.6e-11 Q, 6.9e-11 Q and is now repeated, 5.7e-14 K, 3.6e-16 Q, 2.8e-15 Q. 22 elements: 3.5e-12 K, 1.7e-13 Q, 6.0e-13 Q (before: 3.3e-12 K, 1.6e-13 Q, 6.3e-13 Q) |
| Two bodies in thermal contact, k = 1 and r, h = 1e2 and 1e8 W/(m² K), 4 and 8 elements per edge, r = 1, 1e4, 1e8 (`test_thermal_contact3d_high_contrast.py`); the `motion=` path on the two solids with W = (x, 0, 0), whose hot-face reaction has the exact derivative -Q (`test_shape_derivative_3d_high_contrast.py`) | as the row above, the contact heat rate within 1e-10 Q; the derivative within 1e-10 Q; a hidden sink still refused | passes. Contact: at most 2.3e-13 K, 2.8e-14 Q at r = 1 (as before); r >= 1e4: 1.1e-13 K, 6.2e-15 Q. `motion=`: reactions and flux at most 1.4e-15 Q, derivative 2.0e-15 Q (before: 1.4e-8, 4.9e-8 and 5.5e-7 at r = 1e8) |
| Two solids held only by convection, (h, 300 K) on x0 and (h, 340 K) on x1, k = 1 and r, h = 1e2 and 1e8 W/(m² K), 4 and 8 elements per edge, r = 1, 1e4, 1e8 (`test_thermal3d_high_contrast_convection.py`), Q = 40 / (2/h + 0.5 + 0.5/r); the two bodies in contact with one end or both held by convection h_a = 1e2 and 1e8 instead (72 cases, `test_thermal_contact3d_high_contrast.py`); a hidden sink of 1e-6, 1e-8 and 1e-10 of the diagonal | as above, with the convective heat rates in place of the reactions; the sinks are refused | passes. One mesh: at most 3.4e-13 K, 2.8e-14 Q, flux 3.7e-14 Q (r = 1, h = 1e2, 8 elements). Contact: at most 2.3e-13 K, 3.0e-14 Q, 3.3e-14 Q. Before this change: r = 1e8, h = 1e2, 8 elements was returned with flux 1.2e-8 Q, one material at h = 1e8 was refused at the balance, and 27 of the 72 contact cases were refused at the balance (24) or up to 1.7e-10 Q off (3, flux 1.6e-9 Q); earlier still, r = 1e8 was refused or accepted with flux 4.7e-7 Q |
| The reproducer plate against the 1D slab `T = 300 + q (2 L z - z^2) / (2 k)`, element size 1, 0.5, 0.25 mm | max nodal error / peak rise <= 0.15, 0.05, 0.015, decreasing, order >= 1.5 (set after measuring: a regression guard on the discretization, not new evidence) | 0.102, 0.0319, 0.00942 |

`tests/refsol/test_thermal3d_reference.py` checks the references themselves:
flux and source against finite differences, the slab against the series formula,
and that the module imports only NumPy.

Run from the repository root:

```sh
python -m pytest -q tests/galerkin/test_thermal3d.py tests/refsol/test_thermal3d_reference.py
```

## Limits

- The conductivity is constant within a region, isotropic or a [tensor](#direction-dependent-conductivity), except with a [conductivity model](thermal_nonlinear_conductivity.md). Finite thermal contact uses matching faces on a static mesh.
- A callable source is sampled once per tetrahedron (its centroid), which keeps
  the P1 orders above but is not an exact integral of a varying source.
- Dirichlet nodes must lie on the exterior boundary; interior nodes are refused.
- A tetrahedron volume below the smallest normal float (2.2250738585072014e-308 m³; a regular
  tetrahedron of edge 5.7e-103 m) is refused by name, on both the direct and the iterative path,
  before anything is assembled ([smallest element volume](mesh3d_format.md#smallest-element-volume)).
- The references of a region without its own prescribed temperature are re-estimated once, from the
  first solve; a case whose repeated solve still fails a gate is refused, not iterated further. A
  first solve whose rounding bound stays below `1e-12` of the heat rates is returned as is. The three
  limits recorded here before (a k = 1e4 middle layer returned 4.6e-11 of Q off, a convection-held
  pair returned with the element flux 1.2e-8 of Q off, one material between very different ambients
  through h = 1e8 refused) now meet the criteria of the table above.
- The shape-derivative path (`motion=`) has no refused first solve to repeat: a region without its
  own prescribed temperature takes its mean temperature in the base solve as reference there.

## Platform limits

Recorded from the report-only platform run 49356487510 (main `edf38e58d`); the threshold is unchanged and the
test stays as it is, so on the platforms named below it fails in report-only runs.
`tests/galerkin/test_heat_balance_floor.py::test_f1_the_3d_rod_is_accepted[3000]` asserts that the 3000-cell
rod's relative conservation residual is above 1e-10, so that the case is one the purely relative gate refused
and the rounding floor accepts. Measured residual: Linux 1.164e-10; macOS-15 6.49e-11. On macOS the rounding
of that sum is smaller, so the case does not reach the floor there; the 4000- and 8000-cell rods still do.
Windows-2022 met it in that run.

## Strong convection on coarse meshes

On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or radiating face is
the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine measured, with or without a
temperature out of bounds. This solve issues `galerkin.TemperatureBoundWarning` after the solve and records
`temperature_bounds` on its result; no number changes. The measured table, the advice (h dx/k of about 1 or less
near an edge where the surface temperature jumps), the causes and the limits are in
[Steady 2D boundary heat flux and convection](thermal_flux_robin.md).
