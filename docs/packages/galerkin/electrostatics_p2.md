# Quadratic (P2) electrostatics

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_p2.md)

`element_order=2` solves [electrostatics](electrostatics.md) with quadratic
Lagrange elements: planar, [axisymmetric](electrostatics_axisymmetric.md) and
[in open space](electrostatics_open_boundary.md), in `solve_electrostatics` and
`capacitance_matrix`. The default `element_order=1` is the linear P1 solve and
is unchanged.

```python
from galerkin.electrostatics import capacitance_matrix, solve_electrostatics
from galerkin.mesh import annulus_mesh

mesh = annulus_mesh(1e-3, 3e-3, 4, 24)                     # a coaxial line
inner, outer = mesh.boundary["inner"], mesh.boundary["outer"]
solve_electrostatics(mesh, relative_permittivity=2.1, conductors={"wire": (inner, 1.0)}, ground=outer, element_order=2)
capacitance_matrix(mesh, relative_permittivity=2.1, conductors={"wire": inner}, ground=outer, element_order=2)
```

## Discretisation

- **Unknowns.** The unknowns are the mesh nodes and one per mesh edge (its
  midpoint). Triangles are straight-sided: the mesh is the P1 mesh you pass, and
  no geometry is curved.
- **Exact element integrals.** They use the 6×6 Gauss–Duffy product rule. The
  stiffness integrand (degree 2, times the linear `2 pi r` when axisymmetric) and
  the load (`phi_i`, times `2 pi r`) are integrated exactly for a permittivity and
  a free charge density that are constant per triangle.
- **Conductors.** A conductor `{name: (node ids, volts)}` also holds every edge
  between two of its own nodes. A plain `{node: volts}` mapping is boundary data:
  an edge between two mapped nodes is held at their mean, which is the data's
  linear interpolation.
- **Open boundary.** The trace on the arc is quadratic per edge. The
  Dirichlet-to-Neumann projections use the quadratic edge shape functions, and
  degrees up to twice the number of arc edges are kept.

## Curved edges

`curved_edges={tag: (center, radius)}` (with `element_order=2` only) names, per tag
of `mesh.boundary_edges`, the circle in metres on which those edges lie: in (x, y),
or in (r, z) when axisymmetric. The nodes must lie on the circle to `1e-8` of the
radius, and every edge must subtend less than a half turn.

- Each such edge's midpoint node moves onto the circle, at the angle bisecting its
  endpoints. Every triangle then uses its quadratic (isoparametric) map: stiffness,
  load and the `2 pi r` measure are integrated with the Jacobian at the 36
  quadrature points, and the centroid field uses the Jacobian there.
- An open-boundary arc listed in `curved_edges` is integrated along the curved edges.
- A tag may also hold interior edges; both triangles that share a curved edge are
  curved.
- `curved_edges=None` (the default) keeps every triangle straight-sided, and its
  numbers are unchanged.

`curved_edges="from-mesh"` takes the circles from `mesh.boundary_curves` instead.
meshine records them for every boundary name that lies wholly on one input
`Circle` (`TriMesh.boundary_curves`), and `galerkin.from_mesher` carries them over.
The result is bit for bit that of the same circles given by hand
(`tests/galerkin/test_electrostatics_p2_from_mesh.py`). A mesh without them is
refused with `"from-mesh"`. Arcs (part of a loop) are not recorded: meshine
describes only whole circles, so an (r, z) meridian such as a sphere's half
annulus still needs its circles by hand.

## Results

Results keep their P1 shape and names.

| Output | P2 meaning |
|---|---|
| `electric_potential` (N,) | the P2 field at the mesh nodes |
| `electric_field`, `electric_flux_density` (M, 2) | the P2 gradient at each triangle's centroid; it varies linearly inside the triangle |
| applied, reaction and residual charges (N,) | each edge unknown's charge split half to each endpoint, so every sum over nodes is exact: the conductor charges, `free_charge` and the balance |
| stored energy | `U^T K U / 2` over all unknowns, nodes and edges |

The capacitance matrix's energy route uses every unknown. The charge route and
the energy route agree to `1e-10` as before.

## Validation

```sh
python -m pytest -q tests/galerkin/test_electrostatics_p2.py
```

References are closed forms in the test. Measured on Linux, Python 3.13.18,
NumPy 2.5.4, SciPy 1.18.1. Gates marked "after" were set after a first
measurement run.

### Observed orders

Axisymmetric coax, `a = 1`, `b = 3 mm`, `L = 2 mm`, `eps_r = 4`, n × n cells.
The boundaries `r = a, b` are straight in (r, z), so there is no geometric error.

| n | P1 C error | P2 C error | P1 max nodal V error | P2 max nodal V error |
|---|---|---|---|---|
| 2 | 2.98e-2 | 7.46e-4 | 1.09e-2 | 1.84e-3 |
| 4 | 8.11e-3 | 6.47e-5 | 4.32e-3 | 4.23e-4 |
| 8 | 2.09e-3 | 4.57e-6 | 1.21e-3 | 8.07e-5 |
| 16 | 5.25e-4 | 2.98e-7 | 3.12e-4 | 1.32e-5 |
| 32 | 1.32e-4 | 1.89e-8 | 7.91e-5 | 1.92e-6 |
| observed order | 1.88, 1.96, 1.99, 2.00 | 3.53, 3.82, 3.94, 3.98 | 1.33 → 1.98 | 2.12, 2.39, 2.61, 2.78 |

The capacitance is an energy, so P2 converges at order 4 (twice the order of the
`H^1` error); P1 at order 2. The maximum nodal potential error of P2 approaches
order 3.

At the same number of unknowns, `(n + 1)^2 = 289`, P1 (n = 16) errs by 5.25e-4
and P2 (n = 8) by 4.57e-6, about 115 times smaller (gate: 50 times).

### Other cases

| Case | Gate | Measured |
|---|---|---|
| Axisymmetric coax, P2, n = 2 to 16: C order; nodal V order | C: every order > 3.4 and finest < 5e-7; V: every order > 2.0, last > 2.5, finest < 2e-5 (after) | as in the table above; charge C = energy C = `capacitance_matrix` to 1e-12 |
| Layered axisymmetric coax `eps_r = 2.2 / 9.6` with a floating shell, 2 × 2 matrix, n = 2, 4 (8) | finest < 1e-4, order > 3.4 (after); symmetric, positive definite | P2 2.81e-5, 1.79e-6 (1.11e-7); P1 6.00e-3, 1.52e-3 (3.82e-4) |
| Planar uniform charge between grounded plates, `V = rho x (1 - x) / (2 eps)` | P2 potential and energy exact to 1e-12; P1 energy off by more than 1e-2 | P2: 5.4e-15 (potential), 4.7e-15 (energy); P1 energy −6.25e-2 |
| Planar coax on `annulus_mesh(1, 3, n, 8n)`, n = 4, 8, 16 | P2 order > 2.9 and 50 times below P1 (after) | P2 6.12e-4, 7.34e-5, 8.97e-6 (order 3.06, 3.03); P1 1.14e-2, 2.89e-3, 7.26e-4 |
| Isolated sphere in open space (DtN), `R = 2 a`, n = 4, 8, 16 | order > 1.9, finest < 5e-4 (after); charge balance with infinity; charge C = energy C | P2 6.08e-3, 1.56e-3, 3.96e-4 (order 2.0); P1 1.06e-3, 3.01e-4, 7.77e-5 |
| Plain `{node: volts}` data `V = x + 2y` on every boundary node | linear field reproduced to 1e-13 | passes |
| Lossy `eps_r = 4 + 0.08 i` (axisymmetric) | `Im C / Re C = 0.02` to 1e-12 | passes |
| JAX permittivity, with and without the open boundary | `dC/d eps_r = C / eps_r` to 1e-12 | passes |

The test file also checks that `element_order=1` gives the default solve bit for
bit, and that `element_order` values 0, 3, `True`, `2.0` and `"2"` raise
`ValueError`.

### Curved edges

Validated by `tests/galerkin/test_electrostatics_p2_curved.py`; the gates there
were set after a first measurement run.

| Case | Straight-sided P2 | Curved P2 | Gate (curved) |
|---|---|---|---|
| Isolated sphere `a = 1`, `eps_r = 2`, DtN arc `R = 2` and the sphere both curved, n = 2, 4, 8, 16 | 2.30e-2, 6.08e-3, 1.56e-3, 3.96e-4 (order 1.92 to 1.98) | 5.70e-4, 4.72e-5, 3.36e-6, 2.24e-7 (order 3.59, 3.81, 3.91) | order > 3.5, finest < 5e-7, 1000 times below straight |
| Planar coax on `annulus_mesh(1, 3, n, 4n)`, n = 2, 4, 8, 16 | 2.56e-2, 3.02e-3, 3.68e-4, 4.53e-5 (order 3.08, 3.04, 3.02) | 6.19e-3, 4.16e-4, 2.80e-5, 1.83e-6 (order 3.89, 3.89, 3.94) | order > 3.8, finest < 5e-6 |
| Annulus area by a uniform free charge, n = 2, 4, 8 | 9.97e-2, 2.55e-2, 6.41e-3 | 7.78e-4, 4.93e-5, 3.09e-6 | order > 3.6, finest < 5e-6 |

In every case charge C = energy C to `1e-12`, and the charges balance with infinity
to `1e-10`. The JAX derivative through a curved DtN solve passes. The refusals are
tested: `element_order=1`, an unknown tag, nodes off the circle, a malformed spec,
an empty mapping and a node pair that is not a mesh edge.

Gates registered before their results (with one amendment, also before the results), in
`tests/galerkin/test_electrostatics_p2_curved_patch.py`; the gates above are unchanged:

| Gate | Threshold | Measured |
|---|---|---|
| Planar patch: coax mesh, both circles curved, `u = 0.3 + 1.7x - 0.9y` on every boundary dof, n = 2, 4, 8 | dofs within `1e-11 max|u|`, centroid gradients within `1e-10` | at most `3.5e-15` and `2.9e-14` |
| Axisymmetric patch: a spherical-capacitor half annulus (`rho` 1 to 3, 2n polar divisions), `u = 0.4 + 1.3z` on both arcs, the axis natural | as above | at most `4.1e-15` and `3.8e-14` |
| Jacobian of every curved triangle on a 231-point barycentric lattice (the solve checks its 36 quadrature points), n = 2, 4, 8, 16 | `det J > 0` | smallest `det J / (2 straight area)` 0.506, 0.804, 0.913, 0.959 |
| A folded triangle (annulus 1 to 1.05, three angular divisions) | refused, and a lattice point with `det J <= 0` | refused |

The patch tests assemble the engine's P2 space and stiffness directly, since the public solve
holds conductors at constant potentials. Reported, not a gate: the coax with one radial and three
angular divisions is refused (a 120 degree edge folds its triangle).

**Independent cross-check** (registered before the results, compared in C/eps0;
`tests/galerkin/test_crosscheck_skfem_electrostatics_p2_curved.py`): stored scikit-fem MeshTri2 isoparametric
P2 solves of the same polar meshes, midpoint rule and 6 x 6 Gauss-Duffy rule, for a planar coax (1 to 3)
and an axisymmetric spherical capacitor (1 to 3), curved and straight-sided, n = 2, 4, 8, 16. The meshes
are the same (order-free hash at every level). Capacitance and vertex potentials agree within the 1e-10
gates at every straight-sided level and every curved level from n = 4 (at most 5.5e-14 and 7.4e-12 V);
the coarsest curved coax gives 8.8e-11 and 2.9e-11 V. Two registered gates are not met; they are
recorded with their numbers and not asserted, and the gates are unchanged:

- **Vertex-ordered mesh hash (H-ord)** — registered, not met at all 16 levels (curved and straight).
  galerkin turns every triangle counter-clockwise while the registered polar rule (and the stored
  records) list them clockwise, so the engine's element order is (0, 2, 1) of the registered one; the
  registration described the mesh builder's order, not the engine's. The stored H-ord equals the hash of
  the registered order at every level and the order-free hash matches, so the meshes are the same.
- **6 x 6 Gauss-Duffy rule** — the rule collapses at local vertex 1, so on curved triangles, whose
  integrand is rational, the two vertex orders sample different points. On the coarsest curved
  spherical capacitor (n = 2) only: registered, not met: capacitance 1.38e-10 > 1e-10 and vertex
  potential 2.3e-9 V > 1e-10 V. From n = 4 the same case gives 2.3e-15 and 7.4e-12 V, and
  straight-sided triangles (polynomial integrand) agree to rounding at every level.

## Limitations

- **Curved boundaries.** Without `curved_edges`, straight-sided P2 on a polygonal
  curved boundary keeps the polygon's `O(h^2)` geometric error. For the sphere that
  error dominates: P2 converges at order 2 and is less accurate than P1, whose
  discretisation and geometric errors partly cancel. Give the circles with
  `curved_edges` (order 4 above). Only circular arcs are described; other curves
  stay polygonal.
- **Data per triangle.** The free charge density and permittivity are constant per
  triangle, as in P1. A smoothly varying density is sampled at the centroids and
  limits the order to 2.
- **Singular corners.** Corner and edge singularities, such as a thin disk's rim,
  reduce both orders alike. Refine the mesh there.
- **Edges between conductor nodes.** Every edge whose endpoints are in the same
  conductor set is held at that conductor's potential, including an edge crossing
  the dielectric between two of its nodes. Mesh such a gap with an interior node.
