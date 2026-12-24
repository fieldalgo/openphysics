# Radiation exchange between surfaces (2D enclosures)

[한국어](../../locales/ko/pages/packages/galerkin/enclosure_radiation.md)

`galerkin.thermal.solve_steady_heat` takes `enclosure_radiation=`: exterior edges that exchange
grey diffuse radiation with each other across the empty space of the mesh (a cavity, the gap
between two bodies) and with the surroundings through whatever they do not see of each other.
`galerkin.thermal.enclosure_view_factors` returns the view factors it uses. This is the planar 2D
steady solve only; [surface radiation to the surroundings](thermal_radiation.md) (`radiation=`)
has no view factors.

## API and units

```python
import numpy as np
from galerkin import Mesh, annulus_mesh
from galerkin.thermal import enclosure_view_factors, solve_steady_heat

# two tubes with a vacuum gap, metres
inner, outer = annulus_mesh(0.02, 0.03, 2, 16), annulus_mesh(0.05, 0.06, 2, 16)
shift = inner.num_nodes
mesh = Mesh(np.vstack([inner.nodes, outer.nodes]), np.vstack([inner.triangles, outer.triangles + shift]), {},
            {"inner_out": inner.boundary_edges["outer"], "outer_in": outer.boundary_edges["inner"] + shift})
fixed = {**{int(n): 800.0 for n in inner.boundary["inner"]},
         **{int(n) + shift: 300.0 for n in outer.boundary["outer"]}}

result = solve_steady_heat(
    mesh, thermal_conductivity=3.0, prescribed_temperature=fixed,
    enclosure_radiation={"inner_out": (0.7, 300.0), "outer_in": (0.45, 300.0)},  # (emissivity, ambient K)
)
result.outward_enclosure_radiative_heat_rate_per_depth   # W/m per node, positive leaves the body
result.newton_residuals                                  # Newton convergence record

factors = enclosure_view_factors(mesh, boundary_tags=["inner_out", "outer_in"])
factors.view_factor        # (E, E): row i = fraction of the radiation leaving edge i that reaches edge j first
factors.perimeter          # (E,) edge lengths in m
factors.edges, factors.surfaces   # node pairs and the tag of each edge
```

| Input | Contract |
| --- | --- |
| enclosure_radiation | Mapping exterior edge tag to `(emissivity, ambient_temperature)`, constant scalars |
| emissivity | `0 <= emissivity <= 1`, dimensionless, grey and diffuse |
| ambient_temperature | Absolute K, `> 0`: the surroundings that the part of the edge's view not taken by a listed edge sees |
| Edges | Validated as `radiation` edges are: exterior, one owner, no duplicate within `enclosure_radiation`, not between two prescribed nodes. An edge may also carry `radiation`, `convection`, `natural_convection` and a flux |
| Coordinates | Planar only (`coordinate_system="axisymmetric"` is refused); NumPy values only; refused with `motion=` |
| Conductivity | A constant, a region table, or a [`ThermalConductivityModel`](thermal_nonlinear_conductivity.md) k(T): the k(T) tangent and the exchange tangent are summed in one Newton solve (I1, I2 below) |

Every exterior edge of the mesh, listed or not, is opaque: the solid hides one surface from another.
An edge emits on its outward side (out of the solid). Semitransparent media, spectral or directional
properties and specular reflection are not modelled.

## Formulation

Each listed edge is a patch of constant radiosity J. With the patch emission E_k = sigma ⟨T⁴⟩_k (the
four-point Gauss rule, exact for the quartic of a linear edge temperature), the irradiation and the
radiosity are

`G = F J + f sigma T_amb⁴`, `J = eps E + (1 − eps) G`,

where `f_i = 1 − sum_j F_ij` is the open fraction of edge i, which reaches the surroundings at that
edge's ambient temperature (a closed enclosure has f = 0 up to rounding). The net outward flux of a
patch is `J − G = eps (E − G)`, and the outward nodal rate is

`integral(eps sigma T⁴ phi ds) − eps_k G_k integral(phi ds)`

(pointwise emission, patch-constant irradiation). When no listed edge sees another, G = sigma T_amb⁴
and the rate is that of `radiation=`. The solve is Newton's method on the exact tangent (the sparse
emission part and the dense coupling through G), with the stopping rule, the error
(`RadiationNewtonError`) and the component heat balance (1e-10) of the [radiation
solve](thermal_radiation.md#newton-solve). It starts from the solution with the exchange linearized at
the ambient temperatures. A component held by enclosure radiation alone is anchored at the ambient of
its first radiating edge; a closed enclosure that is the only support of its bodies has no absolute
temperature level and is not solvable.

## View factors

`L_i F_ij` is half the measure of the lines from edge i to edge j that meet no other exterior edge.
For each pair, each edge is first clipped (exactly) to the part in front of the other edge's line.

- If no other exterior edge enters the interior of the convex hull of the two clipped segments, `L_i
  F_ij` is Hottel's crossed-string expression (exact).
- Otherwise the source segment is split where the line through two event vertices crosses it (the
  ends of the target and of the blocking edges in the hull, every pair) and at the feet of the
  perpendiculars from those vertices; pieces longer than 1/8 of the segment are split evenly, and each
  piece takes a 16-point Gauss–Legendre rule. At each source point the view factor of the visible part
  of the target is exact: `(1/2) sum |sin a − sin b|` over its unshadowed angular ranges.

Both directions of a pair are computed independently, so `L_i F_ij = L_j F_ji` holds to the accuracy
of the rule (exactly where nothing hides); the solve uses the symmetrized `(L F + (L F)ᵀ)/2`, which
makes the exchange conserve energy exactly.

## Cost and size

The view factors take O(P² B) work for P listed edges and B exterior edges, and the Newton tangent
has a dense P × P block. More than 2000 listed edges are refused (`ValueError`, naming the limit and
the count given) before any view factor is computed. As a rough guide on one core: about 9 min and
0.5 GiB at P = 1000, about 50 min and 1.5 GiB at P = 2000. Measured on one core of a 2.3 GHz Intel
Xeon (Linux), for the gap between two concentric rings (P listed edges, 2P exterior
edges, every wall pair partly hidden by the inner ring):

| P | View factors | Peak memory of the view factors | Newton tangent (one assembly) | Peak memory with the tangent |
| --- | --- | --- | --- | --- |
| 250 | 24 s | 84 MiB | — | — |
| 500 | 105 s | 101 MiB | 0.05 s | 131 MiB |
| 1000 | 526 s | 186 MiB | 0.22 s | 310 MiB |
| 2000 | 3108 s | 527 MiB | 1.0 s | 1023 MiB |

The view factors grow about as P^2.5 on this case; a cavity whose pairs nothing hides costs far less (the
crossed strings only). Their rounding stays small: largest row-sum error 8.5e-13 and reciprocity error
4.7e-12 at P = 2000. The 250 and 500 runs shared the core with other work. Other CPUs and other
operating systems were not measured.

## Validation

`tests/galerkin/test_enclosure_radiation.py` holds the gates registered before the implementation was
measured; the values below are the measured ones. Every reference is computed in the test.

| Gate | Case and reference | Measured | Gate value |
| --- | --- | --- | --- |
| V1 | Rectangular cavity (2 x 1.2 m, 14 wall edges) against refsol `parallel_strips`; triangular cavity (sides 1.3, 0.9 m, 1.1 rad, 5 edges a side) against `wedge`; wall-to-wall factors | 3.9e-16; 3.3e-16 | 1e-10 |
| V2 | Row sums of closed cavities: the rectangle; the gap between concentric 24-gons; an L-shaped cavity | 1.3e-15; 2.7e-15; 1.3e-15 | 1e-10 (convex); 1e-6 (hidden pairs) |
| V3 | Reciprocity before symmetrization, relative to the largest L F, same cavities | 8.6e-16; 2.8e-15; 9.2e-16 | 1e-12 (convex); 1e-6 |
| V4 | Two opposed strips (2 m wide, 1.5 m apart, 12 edges each) with a square, a hexagon and an off-axis square between them, against the taut strings around the polygon written in the test | 9.7e-16 to 2.4e-15 | 1e-6 |
| V4 | Inscribed N-gons (N = 32 to 256) approaching refsol `strips_with_cylinder` | error 3.4e-4 → 5.1e-6; orders 2.055, 1.992, 2.013 | [1.6, 2.4] |
| V5 | A 10-gon off the centre of a 30-gon wall at 900 K and 400 K against `sigma (T1^4 - T2^4) L1 / (1/e1 + (L1/L2)(1/e2 - 1))` | (1, 1): 1.3e-16; **(0.8, 0.3): 2.60e-4 and (0.1, 0.9): 7.76e-6, NOT MET**; the exchange sums to zero within 4.2e-15 | 1e-10 |
| V6 | Two concentric rings (0.25–0.5 m at 1100 K inside, 1.0–1.3 m at 320 K outside, k = 3 W/(m K), emissivity 0.7 and 0.45) against the 1D radial solution; L2 of the rise | 1.58e-2, 4.04e-3, 1.02e-3, 2.55e-4 on 32–256 edges around; orders 1.966, 1.991, 1.998 | [1.6, 2.4]; finest 2e-3 |
| V7 | Net exchange of the closed V6 enclosure, sum over sum of magnitudes | ≤ 1.6e-14 | 1e-6 |
| V8 | Newton on V6 | 6 iterations; orders 1.90–1.99 | ≥ 1.8; ≤ 20 |
| V9 | Every emissivity 0; edges that see no listed edge against `radiation=` | bit for bit, zero rate; 0 | bit for bit; 1e-12 |
| V10 | Grey plates (emissivity 0.6, 0.8; gap g = 1 cm) open to 300 K, plate 1's net heat against a 256-point Nyström solution of the radiosity integral equation, 8–64 patches | w/g = 2, 4, 8: finest 1.0e-6, 3.6e-6, 8.4e-6, orders ≥ 1.92, Richardson ≤ 1.7e-8; **w/g = 16: orders 1.522, 1.926, 1.991, NOT MET** (finest 1.7e-5, Richardson 1.4e-7) | finest 2e-3; orders ≥ 1.8; Richardson 2e-4 |
| V11 | Black isothermal plates against the exact three-node network | ≤ 6.3e-16 | 1e-12 |
| X1–X3 | Fault injection: occlusion test off; reciprocity broken (L_j for L_i); reflected part dropped | row sum 0.5 and V4 0.29; reciprocity 0.36; V5 0.76 | must exceed the gates |

**V5 and V10 are not met as registered.** The failing comparisons are recorded in the test, not
asserted. After the results (post hoc):

- V5: the two-surface formula assumes a uniform radiosity on each surface. On the registered case the
  wall radiosity spreads by 4.1%, and the solve resolves it patch by patch, so the formula is not a valid
  check there (with emissivity 1 there is no reflection and it holds). A separate post-hoc test uses
  concentric regular polygons with the same number of sides, where symmetry makes each surface's radiosity
  uniform: 1.2e-16 to 8.1e-16 for N = 10 and 30 and all three emissivity pairs (gate 1e-10). X3 is also
  injected there (1.06), since the registered V5 case exceeds the gate without the fault.
- V10: the miss at w/g = 16 was already known from an earlier implementation with the same
  discretization (1.52, 1.93, 1.99) and was written into the registration before the run. The 8
  coarsest patches are 2g long, coarser than the kernel width g; 16–128 patches give orders 1.926, 1.991,
  1.998 (a post-hoc test that does not replace V10).

[`test_crosscheck_skfem_enclosure_radiation.py`](../../reference-comparisons.md) solves the V6 rings
(64 edges around) with scikit-fem's P1 forms and view factors, radiosity and iteration written in the
test (clipped crossed strings, taut strings around the inner polygon): temperatures agree to 1.7e-14 and
exchanged rates to 3.6e-14 (gate 1e-9).

`tests/galerkin/test_enclosure_radiation_conductivity_model.py` covers enclosure radiation with a
temperature-dependent conductivity:

| Gate | Case and reference | Measured | Gate value |
| --- | --- | --- | --- |
| I1 (post hoc) | A constant `ThermalConductivityModel` against the constant-k solve, V6 rings at 32 edges around | 2.1e-16 | 1e-12 |
| I2 | The V6 rings with k = 3 exp(1e-3 (T - 300 K)) W/(m K) against the 1D radial solution by the Kirchhoff transform (linear in log r in each ring, grey two-cylinder exchange across the gap); L2 of the rise, closed exchange, Newton | 1.07e-2, 2.70e-3, 6.77e-4, 1.69e-4; orders 1.991, 1.998, 1.999; exchange ≤ 1.6e-14; 6 iterations, orders 1.99–2.00 | V6–V8 gates unchanged |

I2 was written before its first run; I1's bound was set after a first run of the combination.

## Limits

- The radiosity is resolved per edge, not per surface: on a surface whose irradiation varies, the
  radiosity varies too, so the two-surface enclosure formula is not a valid check of non-uniform cases.
- Patch-constant radiosity converges at second order once the edges are shorter than the distances
  across the gap; much coarser edges are pre-asymptotic (V10 at w/g = 16).
- The view-factor rule is exact for pairs nothing hides; partly hidden pairs take the 16-point rule
  on the pieces above. Kinks of the integrand not on those lines (for example from two vertices of one
  non-convex boundary whose joining segment is free) are integrated without a split.
- Planar 2D steady heat only: no axisymmetric view factors, no transient solve; 3D faces are [their own page](enclosure_radiation_3d.md). No
  participating medium, no spectral or directional properties, no specular reflection.
