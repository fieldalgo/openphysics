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
| thermal_conductivity | finite k > 0 in W/(m K), or `{region name: k}` with exactly the entries of `mesh.region_names` |
| prescribed_temperature | `{node index: temperature K}`; every node on the exterior boundary and each connected component needs a fixed node or a face with positive h |
| heat_source_density | Q in W/m^3, `{region name: Q}`, a finite real `(T,)` array in `mesh.tets` order, or a callable taking the read-only `(T, 3)` tetrahedron centroids and returning `(T,)` values; default `None`, no source |
| inward_heat_flux | `{face tag: flux}` in W/m^2, positive into the body |
| convection | `{face tag: (h, T_ambient)}`, h >= 0 in W/(m^2 K), ambient in K |
| thermal_contact_conductance | Map each pair of matching face tags to its finite contact conductance per area in W/(m² K). Zero insulates the pair. |

Values are constant on each selected tag. Flux and convection on the same triangle
are additive. Unknown, empty, or non-exterior selections, duplicate faces within
one condition type, and natural data on fully fixed triangles raise `ValueError`.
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
`1e-10`, so a returned result has passed both. The solver works with the increment from each
connected component's reference temperature (with thermal contact, of each strongly linked
region): its first prescribed temperature, or the ambient of a positive convection when it has none. The stiffness annihilates constants, so the shift is
exact. The residual and the reactions then carry rounding of the increment instead of the
absolute temperature, so a small load near 300 K balances. Before this change a solve with only
prescribed temperatures used absolute temperature. A 10 x 10 x 1 mm plate with 1 W/m^3 (1e-7 W)
then gave a balance of 1.15e-8 and was refused; it now gives 6.6e-17. JAX or PyTorch values raise
`TypeError`; the one derivative path is a shape derivative, `motion=MeshMotion(...)` with a
JAX or PyTorch t ([shape derivatives](shape_derivative.md#3d-steady-heat)).

## Linear solve

Up to 10,000 free unknowns the free block is solved by SuperLU (`scipy.sparse.linalg.spsolve`), as in
earlier releases, and the result is the same bit for bit. Above 10,000 free unknowns without thermal
contact:

1. Conjugate gradients on the free block, preconditioned with its diagonal, from zero, until
   `||b - K x||_2 <= 1e-13 ||b||_2`, for at most `ceil(100 n^(1/3))` iterations (n the number of free
   unknowns: 3,028 at 27,763, 4,472 at 89,417).
2. The residual of the whole system on the free rows is then computed from K, the solution and the
   load, in the measure the solver already gates (its maximum over the maximum of `|K| |x| + |f|`),
   and must be at most `1e-12`.
3. When the iteration reaches its cap or the residual is above that limit, SuperLU factors the block
   in symmetric mode (`MMD_AT_PLUS_A` ordering, no pivoting) and solves it.

In short: a model with more than 10,000 free temperature unknowns and no thermal contact is solved by
the iteration; every smaller model, and every model with thermal contact, by the direct solve. The
residual and heat-balance refusals above apply to the result of either path, unchanged. The result
does not yet record which path ran (step 1 alone, or step 3 after it). A solve with thermal contact, the shape-derivative path and
every other solver keep their direct solve.

Why 10,000: it is the largest size at which the direct solve's factorization took under 1 s in the
measurement below (12,220 unknowns, 0.63 s), rounded down to one significant figure. Why `1e-13`: the
solver's own gates and the tests of this page pass with `1e-12`, `1e-13` and `1e-15` and fail with
`1e-11`, so `1e-13` leaves one decade.

Cost of `solve_steady_heat_3d` and of the factorization alone, one thread (4-core Intel Xeon 2.10 GHz,
15 GB, Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, 2026-11-29; measured, not asserted by any
test). "Before" is the direct solve of earlier releases on the same assembled system. The whole run
also meshes: 25 to 97 s on the meshloom and builder routes at these sizes, 1 to 3 s on the extrude
route. The fill and memory columns were measured on 2026-11-29 on the same systems, for six of the nine
cases. Card 2 at 0.045 m and the layer stack at 12 and 9.5 um were not among the sizes of that
measurement, so their two cells read "not measured".

| Case | Tetrahedra | Free unknowns | Whole solve before / now (s) | Iterations (cap) | Factor fill before, nnz(L+U)/nnz(K) | Peak memory of the solve before (MB) |
| --- | ---: | ---: | --- | --- | ---: | ---: |
| Card 1 ("Via in a layer stack"), 9.7 um | 141,409 | 27,763 | 3.89 / 1.04 | 359 (3,028) | 63 | 468 |
| Card 1, 7.5 um | 296,041 | 56,517 | 21.3 / 2.44 | 451 (3,838) | 101 | 1,290 |
| Card 1, 6.36 um | 476,892 | 89,417 | 70.3 / 4.14 | 530 (4,472) | 140 | 2,707 |
| Card 2 ("Copper via through a slab"), 0.055 m | 125,583 | 21,061 | 4.11 / 1.01 | 192 (2,762) | 68 | 431 |
| Card 2, 0.045 m | 224,944 | 37,814 | 13.8 / 1.75 | 229 (3,357) | not measured | not measured |
| Card 2, 0.035 m | 459,994 | 77,031 | 88.2 / 3.42 | 274 (4,255) | 165 | 2,517 |
| Layer stack alone (oxide 0.5 um), 12 um | 159,744 | 28,340 | 7.16 / 0.77 | 379 (3,049) | not measured | not measured |
| Layer stack alone, 9.5 um | 399,360 | 70,785 | 67.2 / 2.91 | 538 (4,137) | not measured | not measured |
| Layer stack alone, 7.8 um | 485,376 | 86,031 | 90.3 / 3.21 | 555 (4,415) | 147 | 2,706 |

The direct solve asks SuperLU for no ordering, so SciPy's default (`COLAMD`) applies; its fill grows
with size, and at 583,788 tetrahedra the factorization took 102 s and 3.3 GB where the iteration took
1.5 s and 0.1 GB. The symmetric-mode factorization of step 3 took 40 s and 1.8 GB there.
`MMD_AT_PLUS_A` without symmetric mode is not an alternative: it was 23 times slower than the default
at 12,220 unknowns.

Against the direct solve of the same system, on the nine cases
(`tests/simcase/test_thermal_steady3d_solver_gates.py`, main tier): the largest temperature difference
is 5.6e-12 of the temperature rise (bound `1e-10`), the free residual measure at most 8.0e-15 (bound
`1e-12`), the heat balance at most 4.2e-13 (bound `1e-12`; the direct solve gives 4.4e-13 on the same
stack), each heat rate by boundary within 1.4e-12 of the sum of absolute nodal rates (bound `1e-10`),
and no case took step 3.

Hard cases, recorded (same machine and date):

| Case | Iterations (cap) | Result |
| --- | --- | --- |
| Card 1 at 9.7 um, oxide conductivity lowered to a contrast of 1e5 and 1e8 | 364, 363 (3,028) | within the bounds above (2.5e-13 and 5.5e-14 of the rise) |
| Layer stack at 12 um with a 0.5 um and a 0.05 um oxide, one element through | 379, 388 (3,049) | within the bounds (3.6e-13, 3.7e-13) |
| Card 1 at 9.7 um held only by convection on z0, h = 1e6 and 1e4 W/(m^2 K) | 383, 423 (3,054) | 7.1e-14 and 4.2e-11 of the rise |
| The same, h = 10, 1e-3 and 1e-6 W/(m^2 K) (temperatures of 1e7 K and more) | 621, 843, 1,731 (3,054) | the direct solve is refused at the heat-balance gate in all three (1.6e-9, 1.7e-5, 1.7e-2); the iteration is accepted at h = 10 (4.6e-11) and refused in the other two (1.4e-7, 7.1e-5) |
| Layer stack at 7.8 um, oxide 0.001 W/(m K), 485,376 tetrahedra | 603 (4,415) | the direct solve is refused at the heat-balance gate (1.26e-10 against `1e-10`); symmetric-mode SuperLU gives 2.3e-11 and the iteration 1.4e-11, both accepted |

So some documents that the direct factorization failed for conservation are now solved; none that it
solved is refused (the nine cases, these ten, and every 3D heat test document). The values h = 1e6 and
1e4 were added after the first three were seen. With h = 1e4 the margin to the `1e-10` bound is 2.4:
a model held only by a weak convection has its temperature level, not its shape, poorly determined,
and that level is the direction in which two solvers differ. No hard case reached the iteration cap
(at most 1,731 of 3,054), so step 3 is tested by forcing the cap
(`tests/galerkin/test_thermal3d_iterative_solve.py`).

Reproducibility above 10,000 free unknowns: the same machine, library versions and thread count give
the same bits (two processes each at 1 and at 4 threads, card 1 at 7.5 um); 1 against 4 threads
differed by 8.6e-12 K on an 870 K rise (1e-14). Across machines and platforms expect agreement to
`1e-10` of the temperature rise, not bit for bit; macOS and Windows were not measured.

## Finite thermal contact between solids

Give the two sides separate node IDs so that their temperatures can differ. Tag each side as an outward-facing surface of its own solid. Both sides must have the same triangle geometry and vertex coordinates, with opposite outward normals. The solver matches triangles geometrically, so the tags can list their faces in different orders. Shared nodes enforce continuous temperature for a perfectly bonded interface.

For tags named `heater_contact` and `substrate_contact`, pass `thermal_contact_conductance={("heater_contact", "substrate_contact"): 2000.0}` to the steady solver. Heat flux leaving the heater is the conductance times the local heater-to-substrate temperature difference. This example coefficient gives an area-specific thermal resistance of 0.0005 m² K/W. To obtain total power leaving the heater through this contact, sum `result.contact_heat_rate` over the heater-side nodes. The substrate receives the same power. Where several contact patches meet at a node, the reported nodal rate includes all of them. For a uniform interface flux the temperature jump equals the flux divided by the conductance.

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
| The reproducer plate against the 1D slab `T = 300 + q (2 L z - z^2) / (2 k)`, element size 1, 0.5, 0.25 mm | max nodal error / peak rise <= 0.15, 0.05, 0.015, decreasing, order >= 1.5 (set after measuring: a regression guard on the discretization, not new evidence) | 0.102, 0.0319, 0.00942 |

`tests/refsol/test_thermal3d_reference.py` checks the references themselves:
flux and source against finite differences, the slab against the series formula,
and that the module imports only NumPy.

Run from the repository root:

```sh
python -m pytest -q tests/galerkin/test_thermal3d.py tests/refsol/test_thermal3d_reference.py
```

## Limits

- The steady solver uses isotropic, temperature-independent conductivity, constant within a region. Finite thermal contact uses matching faces on a static mesh.
- A callable source is sampled once per tetrahedron (its centroid), which keeps
  the P1 orders above but is not an exact integral of a varying source.
- Dirichlet nodes must lie on the exterior boundary; interior nodes are refused.
