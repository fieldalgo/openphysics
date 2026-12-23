# Radiation exchange between surfaces (3D enclosures)

[한국어](../../locales/ko/pages/packages/galerkin/enclosure_radiation_3d.md)

`galerkin.thermal3d.solve_steady_heat_3d` takes `enclosure_radiation=`: exterior triangles of tagged
faces that exchange grey diffuse radiation with each other across the empty space of the mesh (a
cavity, the gap between two bodies) and with the surroundings through whatever they do not see of each
other. `galerkin.thermal3d.enclosure_view_factors_3d` returns the view factors it uses. This is the
steady 3D solve; the planar 2D counterpart is [radiation exchange between surfaces (2D
enclosures)](enclosure_radiation.md), and [surface radiation to the surroundings](thermal_radiation.md)
(`radiation=`) has no view factors.

## API and units

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal3d import enclosure_view_factors_3d, solve_steady_heat_3d

plate = box_mesh(0.1, 0.1, 0.01, 4, 4, 1)                  # two parallel plates 0.1 m apart, metres
shift = plate.num_nodes
mesh = Mesh3D(np.vstack([plate.nodes, plate.nodes + [0.0, 0.0, 0.11]]), np.vstack([plate.tets, plate.tets + shift]),
              tagged_faces={"lower_top": plate.tagged_faces["z1"], "upper_bottom": plate.tagged_faces["z0"] + shift})
fixed = {**{int(n): 800.0 for n in plate.boundary["z0"]},
         **{int(n) + shift: 320.0 for n in plate.boundary["z1"]}}

result = solve_steady_heat_3d(
    mesh, thermal_conductivity=3.0, prescribed_temperature=fixed,
    enclosure_radiation={"lower_top": (0.7, 320.0), "upper_bottom": (0.45, 320.0)},  # (emissivity, ambient K)
)
result.outward_enclosure_radiative_heat_rate   # W per node, positive leaves the body
result.newton_residuals                        # Newton convergence record

factors = enclosure_view_factors_3d(mesh, boundary_tags=["lower_top", "upper_bottom"])
factors.view_factor        # (F, F): row i = fraction of the radiation leaving face i that reaches face j first
factors.area               # (F,) face areas in m^2
factors.faces, factors.surfaces   # outward-wound node triples and the tag of each face
```

| Input | Contract |
| --- | --- |
| enclosure_radiation | Mapping exterior face tag (`mesh.tagged_faces`) to `(emissivity, ambient_temperature)`, constant scalars |
| emissivity | `0 <= emissivity <= 1`, dimensionless, grey and diffuse |
| ambient_temperature | Absolute K, `> 0`: the surroundings that the part of the face's view not taken by a listed face sees |
| Faces | Validated as `radiation` faces are: a nonempty exterior tag, no duplicate face within `enclosure_radiation`, not every triangle of a tag fully prescribed. A face may also carry `radiation`, `convection`, `natural_convection` and a flux |
| Combinations | One Newton solve with `radiation=`, `natural_convection=` and a [`ThermalConductivityModel`](thermal_nonlinear_conductivity.md) k(T) (W14 below); refused with `motion=` and thermal contact; NumPy values only |
| Size | At most 3000 listed faces (`ValueError`, naming the limit and the count, before any view factor is computed) |

Every exterior triangle of the mesh, listed or not, is opaque: the solid hides one surface from another.
A face emits on its outward side (out of the solid). Semitransparent media, spectral or directional
properties and specular reflection are not modelled.

## Formulation

Each listed triangle is a patch of constant radiosity J. With the patch emission E_k = sigma ⟨T⁴⟩_k
(Radon's seven-point rule, exact for the quartic of a linear face temperature), the irradiation and the
radiosity are

`G = F J + f sigma T_amb⁴`, `J = eps E + (1 − eps) G`,

where `f_i = 1 − sum_j F_ij` is the open fraction of face i, which reaches the surroundings at that face's
ambient temperature. The outward nodal rate is `integral(eps sigma T⁴ phi dA) − eps_k G_k
integral(phi dA)`. The algebra, the exact tangent (the sparse emission part and the dense coupling
through G), the Newton stopping rule, the error (`RadiationNewtonError`) and the heat balance (1e-10) are
those of the [2D enclosure solve](enclosure_radiation.md#formulation). A component held by enclosure
radiation alone is anchored at the ambient of its first radiating face.

## View factors

`A_i F_ij` is computed from face i, for each pair:

1. Each triangle is clipped exactly to the half-space in front of the other's plane.
2. The inner integral is exact: the factor from a point x with unit normal n to a polygon in front of it
   is `(1/2 pi) sum_k gamma_k n · u_k` over its edges (gamma_k the angle the edge subtends at x, u_k the unit
   normal of the plane through x and the edge).
3. The outer integral over the clipped source takes Radon's rule on an adaptive subdivision: a
   sub-triangle is split in four while its diameter exceeds 1/4 of its distance to the target, at most 6
   times (pairs that touch stop there).
4. Occlusion is ray-based. The candidate blockers of a pair are the exterior triangles that meet the
   capsule around the segment between the two clipped polygons and whose plane, and each of whose edge
   planes, does not leave both polygons on one side (both tests are exact). With candidates, each
   polygon is split into 16 pieces (32 for a clipped quadrilateral) and a ray joins every pair of piece
   centroids. If every ray is clear the pair keeps the unoccluded integral of step 3; otherwise the factor
   is the sum, over the source pieces (Radon's rule) and the visible target pieces, of the exact
   point-to-piece factors.

Both directions of a pair are computed independently; the solve uses the symmetrized `(A F + (A F)ᵀ)/2`,
so the exchange between listed faces conserves energy exactly. What a ray misses is the limit of step 4:
a blocker smaller than the spacing of the piece centroids can pass between rays, and a partly hidden
target piece counts as wholly visible or hidden. The row sums of hidden pairs converge at first order
in the face size (W7).

## Balance of a closed enclosure

In a closed enclosure every row sum is 1 and no heat reaches `ambient_temperature`. Where one surface hides part of
another the row sums miss 1 by the error of step 4, and the solve takes the difference as a view of the ambient, so the
enclosure loses heat to it, or takes heat from it where a row sum exceeds 1. The error does not depend on how much the
surfaces exchange, so it is worst when they are close in temperature and far from the ambient. A black cube of side 0.5
in a unit cube, n x n squares (2 n² triangles) a wall, 1000 K inside and an ambient of 300 K; error of the net heat into
the outer wall against sigma (T1⁴ − T2⁴) A1, which is exact here:

| Outer wall | n = 1 | n = 2 | n = 3 |
| --- | --- | --- | --- |
| Row sums | 0.9913 to 1 | 0.9974 to 1 | 0.9983 to 1.0050 |
| 990 K | −84 % (warned) | −14 % (warned) | +5.0 % (warned) |
| 900 K | −6.6 % (warned) | −1.1 % | +0.4 % |
| 600 K | −0.5 % | −0.1 % | < 0.1 % |

Two icospheres (0.5 and 1.0 m, emissivity 0.8, 1000 and 990 K) lose 39 % of their exchange to the ambient at level 0 and
15 % at level 1.

A narrow gap is worse than its open fraction suggests: at 1000 and 950 K a gap of 0.05 (side 0.9) gives −42 % at n = 1 and
+7.3 % at n = 2; a gap of 0.02 gives −37 % at n = 1 and 2 and −1.3 % at n = 3 (black
cube centred in the unit cube, ambient 300 K, error of the heat into the outer wall; at 350, 300 and 280 K −2.4 % at n = 1 and 2, silent).

`solve_steady_heat_3d` then gives an `EnclosureBalanceWarning` (a `UserWarning`, in `galerkin.thermal3d`); no result
changes. Faces are judged in groups that see each other. A group is warned about when all three hold:

1. it is closed: the exterior faces around the empty region it looks into are all listed and that region is bounded; or
   its open area fraction, `sum(A_i f_i) / sum(A_i)`, is at most 2 % (a negative one is impossible, so it counts too);
2. a row sum before symmetrization differs from 1 by more than 1e-6 (they agree to 1e-9 where nothing is hidden);
3. the heat between its faces and the ambient, netted per tag, exceeds 3 % of the heat the faces exchange with each
   other; or that of one tag exceeds 3 % of what the tag exchanges, if it exchanges at least 1 % of what it emits.

Closed is read from the mesh: faces joined by shared edges form surfaces, a surface of negative volume (wound out of the
solid) is the wall of a cavity, and any other lies in the smallest cavity around it or in open space. For the black cube
the first two heats in 3 are in the ratio of the error of the wall's heat, to the digits shown. If sigma T⁴ varies by less
than 1 % over the group (T by 0.25 %), its loss is compared with 1 % of its emission when it exchanges less: isothermal
surfaces exchange nothing, and are warned about when the loss exceeds 3e-4 of their emission. One warning is given a solve,
for the largest ratio; it names the tags and says how many other enclosures have the same problem.

**Faces that are not closed by the mesh may have a real opening**, so the message then asks: if there is one of up to
2 %, the heat through it is real and the warning can be ignored. Otherwise use smaller faces on and around the partly
hidden surfaces, no larger than a narrow gap is wide, or give an `ambient_temperature` close to the temperature of the
surfaces: with 990 K instead of 300 K the errors of the 990 K row are below 1e-9.

## Cost and size

The view factors take O(P²) pair work for P listed faces, plus ray tests for the pairs with candidate
blockers; the Newton tangent has a dense P × P block. Measured on one core of a 2.1 GHz Intel Xeon
(Linux), for the gap between two concentric icospheres (the W11 meshes):

| P listed faces | Mesh | View factors | Peak memory of the view factors | Newton tangent (one assembly) | Peak memory with the tangent |
| --- | --- | --- | --- | --- | --- |
| 160 | icosphere level 1 | 15 s | 171 MiB | 0.02 s | 171 MiB |
| 640 | icosphere level 2 | 164 s | 268 MiB | 0.30 s | 313 MiB |
| 2560 | icosphere level 3 | about 3100 s | not measured | not measured | not measured |

The view factors grow about as P^1.75 from 160 to 640 faces here; the 2560-face time is that of the heavy
test, which shared the machine with other runs. A closed cube of 192 and 768 faces (nothing hidden, many
touching pairs) took 9.1 s and 96 s.

More than 3000 listed faces are refused before any view factor is computed. Other CPUs and operating
systems were not measured.

## Validation

`tests/galerkin/test_enclosure_radiation3d.py` holds the gates registered before the implementation was
measured; the values below are the measured ones. Every reference is computed in the test
(`tests/galerkin/enclosure3d_cases.py`).

| Gate | Case and reference | Measured | Gate value |
| --- | --- | --- | --- |
| W1 | Equal parallel coaxial rectangles 1 x 0.7 m, 0.5 m apart, 24 triangles each, against Howell C-11 | 2.3e-10 | 1e-8 |
| W2 | Perpendicular rectangles with a common edge (1 x 0.6, 1 x 0.8 m) against C-14 | 1.4e-10 | 1e-5 (registered 1e-6, changed before the result) |
| W3 | Coaxial disks (radii 0.5, 0.4 m, 0.3 m apart) by inscribed N-gon fans, N = 16–128, against C-41 | 7.8e-3 → 1.2e-4; orders 2.018, 2.005, 2.001 | [1.6, 2.4]; finest 1e-3 |
| W4 | Row sums of the closed unit cube (2 x 2 per wall, 48 faces) | 2.2e-10 | 1e-8 |
| W5 | Reciprocity of the cube before symmetrization, relative to the largest A F | **4.08e-6, NOT MET** | 1e-8 |
| W6 | Concentric icospheres (0.5 m, 1.0 m), levels 1, 2: rows of the inner sphere (nothing hidden) | 2.0e-10, 8.6e-11 | 1e-8 |
| W7 | Rows of the outer sphere (hidden by the inner one); A2 times its self factor against A2 − A1 | 1.7e-3 → 4.0e-4; 1.2e-3 → 2.0e-4 | finest 5e-3, decreasing |
| W8 | Reciprocity of the icospheres before symmetrization | 2.2e-3, 1.7e-3 | 1e-2 |
| W9 | Black isothermal icospheres (900 K, 400 K) against sigma (T1⁴ − T2⁴) A1 with the polyhedral A1 | 2.5e-12, 2.2e-12 | 1e-6 |
| W10 | Grey (0.8, 0.3) and (0.1, 0.9) against the two-sphere formula with the spheres' areas | 7.1e-2 → **1.87e-2, 1.88e-2, NOT MET** (decreasing) | finest 1e-2, decreasing |
| W11 | Two shells (0.25–0.5 m at 1100 K inside, 1.0–1.3 m at 320 K outside, k = 3 W/(m K), emissivity 0.7 and 0.45, ambient 320 K) against the 1D radial solution; relative L2 of the rise | levels 1, 2: 7.00e-2, 1.84e-2; level 3 (heavy tier): 4.66e-3; orders 1.929, 1.980 | order of the last two levels [1.6, 2.4]; finest 2e-2 |
| W12 | Net exchange of W11, sum over sum of magnitudes | **1.11e-3 at level 1, NOT MET**; 1.95e-4 at level 2; 8.5e-5 at level 3 | 1e-3 |
| W13 | Newton on W11 | 7 iterations, orders 1.99 | ≥ 1.8; ≤ 20 |
| W14 | W11 with k = 3 exp(1e-3 (T − 300 K)) against the Kirchhoff-transform solution | 9.08e-2, **2.42e-2 at level 2, NOT MET**; 6.15e-3 at level 3 (heavy tier); orders 1.910, 1.974; exchange 1.14e-3 (**NOT MET**), 2.0e-4, 8.7e-5; 6 Newton iterations, order 2.0 | W11–W13 gates |
| W15 | Every emissivity 0; faces that see no listed face against `radiation=` | bit for bit; 8.1e-17 (temperature), 8.1e-16 (rate) | bit for bit; 1e-12 |
| W16 | 2D enclosure results and existing 3D results without the key, before and after the change | identical digests (2D rings, six 3D cases) | identical |
| X1–X3 | Fault injection: occlusion off; reciprocity broken (A_j for A_i, on a cube with walls of unequal faces); reflected part dropped | outer rows 0.25; 0.80; W10 0.48 | must exceed the gates |

**W5, W10, W12 at level 1 and W14's finest error in the default tier (level 2) are not met as registered.** With level 3 (`OPENPHYSICS_ENCLOSURE3D_GATES=1`) W14's finest error, 6.15e-3, is within the gate. The failing comparisons
are recorded in the test, not asserted. W5: the outer quadrature of a pair sharing an edge stops at the
depth limit, so the two directions differ there; the row sums pass. W10: the polyhedral areas differ from
the spheres' by O(h²), and the error falls at an order of about 1.9. W12: the open fraction of the
outer faces, which reaches the 320 K surroundings, is the first-order error of the hidden row sums (W7).

[`test_crosscheck_skfem_enclosure_radiation3d.py`](../../reference-comparisons.md) solves the W11 shells
(level 1) with scikit-fem's P1 forms and the radiosity and iteration written in the test, with galerkin's
view factor matrix as a shared input: temperatures agree to 4.0e-15 and exchanged rates to 1.4e-14 (gate
1e-9). It checks the conduction, the exchange and its Newton solve, not the view factors.

## Limits

- **Hidden faces beside a real opening above 2 %, or beside a face that is not listed, can be far off without a warning.** A black cube of side 0.9 in a
  unit cube, half of one outer wall not listed, 1000 and 950 K: the heat into the listed wall is 24.7 kW at n = 1 and 45.5 kW at n = 3. Compare two
  meshes in such an enclosure.
- Ray occlusion: a blocker smaller than the piece spacing of a pair can be missed, and partly hidden
  pieces count as wholly visible or hidden; hidden row sums converge at first order (W7).
- Pairs that share an edge or a vertex stop at the depth limit of the outer quadrature (W5).
- The radiosity is resolved per face, not per surface; patch-constant radiosity.
- A closed enclosure with hidden parts exchanges heat with the ambient temperature through the error of its row sums:
  −84 %, −14 % and +5 % of the net heat in the example [above](#balance-of-a-closed-enclosure).
  `EnclosureBalanceWarning` does not see:
  - an error under 3 % (a cube of side 0.35, off centre, 800 and 790 K, n = 2: +1.8 %);
  - surfaces within 0.25 % in temperature whose loss is under 3e-4 of their emission (the cube of side 0.5 at 300.7 and
    300 K, ambient 280 K, n = 3: +5.4 %);
  - bodies that touch without sharing nodes: their surfaces are not joined, so only the 2 % decides (the −42 % above is
    then silent);
  - errors that cancel within one tag, and a tag that exchanges less than 1 % of what it emits.

  With emissivities of 0.1 its ratio is a sign of a large error, not its size: 350 % where the heats are off by +180 % and
  −800 %. `enclosure_view_factors_3d` gives no warning.
- Steady 3D heat only: no transient solve, no participating medium, no spectral or directional
  properties, no specular reflection.
