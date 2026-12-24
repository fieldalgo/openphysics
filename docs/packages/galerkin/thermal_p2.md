# Quadratic (P2) steady heat, straight-sided or curved

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thermal_p2.md)

`element_order=2` solves [steady heat](thermal_steady2d.md) with quadratic Lagrange
triangles, planar or [axisymmetric](thermal_axisymmetric.md). `curved_edges` makes the
triangles along circular boundaries (or interfaces) isoparametric, with the same
contract as [curved P2 electrostatics](electrostatics_p2.md#curved-edges). The default
`element_order=1` is the linear P1 solve and is unchanged bit for bit.

```python
from galerkin.mesh import annulus_mesh
from galerkin.thermal import solve_steady_heat

mesh = annulus_mesh(1.0, 3.0, 4, 24)                         # radii in m; the circles are "inner" and "outer"
result = solve_steady_heat(
    mesh, thermal_conductivity=2.0,
    prescribed_temperature={"inner": 400.0},                 # a boundary tag: nodes and edge midpoints
    convection={"outer": (50.0, 300.0)},
    element_order=2,
    curved_edges={"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)},
)
print(result.reaction_heat_rate_per_depth.sum())             # W/m into the body: 1130 exactly
```

## Scope

| | P2 (`element_order=2`) |
|---|---|
| Coordinates | `"cartesian"` and `"axisymmetric"` (the `2 pi r` measure inside every element and edge integral) |
| Conductivity | scalar or `{region name: k}` |
| Source | scalar, `{region name: Q}`, `ElementHeatSource`, or a callback evaluated at the 36 mapped quadrature points of every triangle |
| Boundary data | `prescribed_temperature`, `inward_heat_flux`, `convection` (scalars or callbacks `(points, outward_normals)`) |
| Refused | `radiation`, `natural_convection`, `enclosure_radiation`, a `ThermalConductivityModel`, `motion` and JAX or PyTorch values |

## Discretisation

- **Unknowns.** The mesh nodes and one per mesh edge (its midpoint). A curved edge's
  midpoint lies on its circle, at the angle bisecting its endpoints.
- **Elements.** Every triangle uses its quadratic map (affine for straight-sided ones). The
  stiffness and the source are integrated with the 6×6 Gauss–Duffy rule at the mapped points,
  with the Jacobian there; the solve refuses a triangle whose Jacobian is not positive at a
  quadrature point ("a curved edge folds its triangle").
- **Edges.** Flux and convection are integrated along the quadratic edge
  `x(s) = N_a x_a + N_b x_b + N_m x_m` with a 6-point Gauss–Legendre rule, weights `|x'(s)|`
  (times `2 pi r` when axisymmetric). Callbacks receive those points and the unit normal of
  `x'(s)`, pointing out of the body.
- **Prescribed temperatures.** Two forms, also mixed:
  - a node key `{node: K}`: an edge whose two endpoints are prescribed and that no tag lists
    is held at their mean (the data's linear interpolation), as in P2 electrostatics;
  - a tag key `{tag: K or callback(points) -> (Q,)}`: every node and every edge unknown of the
    tag's edges is held at the value at its point (the midpoint on the circle when curved).
    This is the form that keeps the order on curved boundaries.

  One unknown given two different values (beyond `1e-12` relative) is refused. Tag keys are
  also accepted with `element_order=1`, where they become node keys (the value at each node of
  the tag's edges, after the node keys); they are refused with `motion`.

## Results

The result classes and shapes are those of P1. `temperature` (N,) is the P2 field at the nodes;
`heat_flux` (M, 2) is `-k grad T` at each triangle's (mapped) centroid, where the gradient varies
inside the triangle. Every nodal heat rate (N,) splits each edge unknown's rate half to each
endpoint, so sums over nodes are exact: the balance
`generated + reaction - outward_prescribed - outward_convective = 0` holds as in P1.

## Validation

```sh
python -m pytest -q tests/galerkin/test_heat_p2_curved.py tests/galerkin/test_heat_p2_patch.py
```

The gates were registered before the results. Measured on Linux x86_64, Python 3.12,
NumPy 2.5.4, SciPy 1.18.1, one thread. Errors are relative L2 and `H^1`-seminorm errors over
the discrete domain (36 points per mapped triangle, the exact solution at the mapped points);
`n` divisions radially, `4n` around.

### Closed forms and a manufactured solution

| Case | Curved P2: L2 (n = 2, 4, 8, 16); orders | Curved H1 orders | Straight-sided P2: L2; orders |
|---|---|---|---|
| H-1a annulus 1..3, 300 K / 400 K (`ln r`) | 1.45e-3, 1.83e-4, 2.35e-5, 3.00e-6; 2.99, 2.96, 2.97 | 1.95, 1.95, 1.97 | 1.35e-2 … 2.00e-4; 2.04, 2.02, 2.01 |
| H-1b annulus, inward flux 1000 W/m² inside, convection (50, 300 K) outside | 4.99e-3 … 1.18e-5; 2.86, 2.91, 2.95 | 1.88, 1.93, 1.96 | 6.51e-2 … 9.46e-4; 2.05, 2.04, 2.02 |
| H-2 axisymmetric spherical shell 1..3, 400 K inside, convection (20, 300 K) outside (`A + B/rho`) | 1.71e-3 … 4.45e-6; 2.72, 2.90, 2.96 | 1.67, 1.87, 1.95 | 2.50e-3 … 4.32e-5; 1.95, 1.94, 1.97 |
| H-3 manufactured `2 + exp(0.3x) sin(0.7y)`: source callback, tag-callback temperature inside, convection outside | 3.85e-3 … 9.70e-6; 2.59, 3.00, 3.04 | 1.80, 2.11, 2.08 | 3.50e-3 … 1.43e-5; 2.64, 2.77, 2.52 |
| H-4 two layers k = 1 / 4, curved interface at r = 2 (n = 4, 8, 16) | 1.04e-4, 1.29e-5, 1.62e-6; 3.01, 2.99 | 2.01, 2.00 | 1.16e-2 … 1.71e-4; 2.07, 2.01, 2.00 |

| Gate | Threshold | Result |
|---|---|---|
| G-1 | curved: L2 order ≥ 2.7 and H1 order ≥ 1.8 over the last two level pairs, every case | met |
| G-2 | finest curved L2 ≤ 5e-5 and H1 ≤ 5e-3 | met (largest 1.18e-5 and 1.97e-3) |
| G-3 | H-1b, H-2, H-3: finest curved L2 at least 10 times below straight's and its last order 0.5 higher | met for H-1b (80 times; 2.95 against 2.02); **registered, not met** for the ratio of H-2 (9.7 times) and H-3 (1.5 times), whose order parts are met (2.96 against 1.97; 3.04 against 2.52) |
| G-9 | free residual ≤ 1e-9 of the largest applied rate; the heat balance within 1e-10 | balance met everywhere (at most 4.4e-13); free residual met where heat is applied; **registered, not met** for H-1a and H-4, which apply no heat (the bound is 0): their free residual is 2.2e-12 to 4.2e-11 W/m, at most 3.4e-12 of the largest reaction |

**G-3's ratio follows the level, not a defect of the curved element** (measured after the results). The ratio about doubles with
each level, and the level where it passes 10 depends on the case: one level further, at n = 32, H-2 reaches 19.4 times and H-3 2.6 times. In both, the curved
error is within 3 % of that of the P2 nodal interpolant of the exact temperature at n = 16 and 32, so the element does as well as P2 can.

The straight-sided H-3 solve takes its inner temperatures from the exact solution at the polygon's
own points, so only its outer convection data carries the polygon's error, and it converges faster
than order 2; the registration had predicted order 2. The registered two-layer mesh at `n = 2` has
45° curved interface edges that fold their triangles (smallest `det J / (2 × straight area)` −0.48);
the solve refuses it, so H-4's curved levels start at 4 (the gates use only the last two pairs).

### Patch, Jacobian, unchanged P1, refusals

| Gate | Threshold | Result |
|---|---|---|
| G-4 annulus, curved, n = 2, 4, 8: `T = 0.3 + 1.7x - 0.9y` by tag temperatures on both circles, by convection outside, by inward flux outside | every unknown within `1e-11 max|T|`, centroid flux within `1e-10 k|G|` | met: at most 1.4e-14 and 3.7e-14 |
| G-4 spherical shell, curved: `T = 0.4 + 1.3z + 0.2r` | as above | **registered, not met as written**: this field solves the axisymmetric equation only with the source `Q = -0.2 k / r`, which the registration did not list (without it the errors are 2.2e-2 to 2.1e-1 of max|T|). With that source, every unknown is within 1.8e-14 and the flux within 8.3e-14 (asserted, labelled an interpretation) |
| G-6 every curved triangle on the 231-point lattice, n = 2 to 16 | `det J > 0` | annulus 0.506, 0.804, 0.913, 0.959; shell 0.882, 0.952, 0.978, 0.990; two-layer annulus 0.334, 0.681, 0.843 for n = 4, 8, 16, **registered, not met** at n = 2 (−0.483, refused by the solve); a folded mesh (annulus 1..1.05, three 120° edges) is refused |
| G-7 `element_order=1` against the call without it | every result array equal | met (planar Dirichlet + source + convection, planar flux + convection callback, axisymmetric) |
| G-10 refusals | raise | met: the refused inputs above, `element_order` 0, 3, `True`, `2.0`, `"2"`, `curved_edges` with order 1 or malformed, two values for one unknown, a component without support |

Tag keys with `element_order=1` equal the node keys they expand to, bit for bit.

### Independent cross-check

Registered before the results, with the stored values produced before any galerkin value of the case:
scikit-fem 12.0.2 (BSD-3-Clause) `MeshTri2` isoparametric P2 solves of H-1b on the same meshes, curved
map, 36-point Duffy rule and 6-point edge rule, n = 2, 4, 8, 16, curved and straight-sided
(`tests/galerkin/test_crosscheck_skfem_heat_elasticity_p2_curved.py`, record
`curved_p2_heat_xh_annulus.json`). The meshes match first (counts, the triangle array's hash, coordinate
sums), then vertex temperatures within `1e-10` of their largest value and the energy `U^T (K + R) U` and
outer convection heat within `1e-10` relative: met at every level, at most 1.7e-14, 2.1e-15 and 2.0e-14.

## Limitations

- **Circles only.** Only circular arcs are curved; other curves stay polygonal.
- **Coarse curved meshes.** An edge subtending a large angle can fold its triangle when the triangle
  is thin across the curve; the solve refuses it. Refine along the curve.
- **Node keys on curves.** Node-key data along a curved boundary hold the edge unknowns at the
  endpoints' mean, which limits the order; use a tag key.
- **Linear only.** Nonlinear terms, shape derivatives and JAX/PyTorch inputs need `element_order=1`.

## Strong convection on coarse meshes

On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or radiating face is
the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine measured, with or without a
temperature out of bounds. This solve issues `galerkin.TemperatureBoundWarning` after the solve and records
`temperature_bounds` on its result; no number changes. The measured table, the advice (h dx/k of about 1 or less
near an edge where the surface temperature jumps), the causes and the limits are in
[Steady 2D boundary heat flux and convection](thermal_flux_robin.md).
