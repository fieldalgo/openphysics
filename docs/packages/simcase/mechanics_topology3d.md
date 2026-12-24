# Topology optimization of a 3D component (`mechanics.topology3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_topology3d.md)

[Documentation home](../../README.md)

`mechanics.topology3d` finds the stiffest layout of one solid material in one `3d` component of a version 1
geometry block: the minimum compliance under its loads with a prescribed volume fraction. It calls
[`galerkin.topology_optimization3d.optimize_compliance_3d`](../galerkin/topology_optimization3d.md) on P1
tetrahedra: the SIMP stiffness law, a density filter of fixed physical radius and the optimality-criteria
update. Geometry, mesh routes and boundary names are those of [`mechanics.elasticity3d`](mechanics_elasticity3d.md);
every meshed region is the design domain. Studio's 3D view sets, runs and shows this type
([Studio 3D](studio_3d.md#narrow-ducts-and-topology-optimization)).

The example [`examples/simcase/topology_cantilever3d.json`](../../../examples/simcase/topology_cantilever3d.json)
is a steel cantilever 3 × 1 × 0.5 m (E = 200 GPa, ν = 0.3), fixed on its left face and pulled down by 1 MPa on
its right face, with f = 0.3, r = 0.15 m, at most 60 updates and 0.1 m elements (17,415 tetrahedra, about
30 s). It stops at the iteration limit; the compliance falls from 10,544 J to 1,253.7 J. The thin members of the
layout are 8 to 10 % too stiff on this mesh ([limitations](#limitations)).

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/topology_cantilever3d.json"))
result.filtered_density           # (T,) one value per tetrahedron, 0 void to 1 solid
result.compliance                 # (n + 1,) J, at the start and after every update
result.summary()["reason"]        # "converged" or "iteration_limit"
```

**The example's mesh is coarse.** The run warns ([`W-P1-LOCKING`](#limitations)) for two reasons. Its elements are too stiff for
the thin members of the final design. And the starting shape has
5 elements across the 0.5 m thickness, fewer than [6](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending). The document accepts the warning and says how much each matters here: the load bends the
1 m depth, 10 elements, and the starting deflection is 1.6 % below that of 27-node cells. With 6 elements
across it the run takes over 90 s.

## Keys

`materials.<m>` gives `youngs_modulus` and `poisson_ratio`; every region names the same material (a second solid
material is refused at `materials`). `physics.<n>`:

| Key | Meaning |
|---|---|
| `supports` | required: `{boundary: "fixed"}`, zero displacement; a roller and `prescribed_displacement` are refused (the engine holds every component of a support at zero) |
| `accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) |
| `traction` | `{boundary: [x, y, z]}` in Pa, the total traction |
| `body_force_density` | `[x, y, z]` in N/m³, constant (not scaled by the density) |
| `volume_fraction` | required: in (0, 1), the volume-weighted mean of the filtered density every design keeps |
| `filter_radius` | required: a length > 0; use at least two element sizes. With fewer than one other tetrahedron within it on average, the filter is all but absent and the run warns (`W-FILTER-RADIUS`). Halving the element changed the compliance by 19 to 45 % whatever the radius, so no limit could be measured; one neighbour was chosen afterwards |
| `penalization_exponent` | p ≥ 1, default 3 |
| `minimum_stiffness_ratio` | default 1e-9 |
| `move_limit` | default 0.2; at or below `relative_tolerance` it is refused, because every update would count as converged |
| `relative_tolerance` | default 1e-2: the run stops when an update's largest design change is at most this |
| `iteration_limit` | 0 to 1000, default 200. A run that ends here instead of converging warns (`W-ITERATION-LIMIT`): its design is not an optimum |

A document needs a load (a traction or a body force; `E-KEY-MISSING` at `physics.<n>`). A load on a component a
support holds is refused in the engine's words. The study is `{"type": "single"}`; `mesh.element_size` is required.
`gauge_pressure`, `force`, `element_order` and the other `mechanics.elasticity3d` keys the engine does not take are
refused by name.

## Results

`fields.npz` holds the mesh, `design_density` and `filtered_density` (T,), `displacement` (N, 3) of the last design,
`compliance` and `volume_fraction` (n + 1,) and `relative_update` (n,). `summary.json` adds the optimizer's settings,
the iteration count, the `reason`, the initial and final compliance, the final volume fraction, the last relative
update, the final `optimality_residual` (0 at an optimum, with a sentence on its meaning) and the largest |u|. `simcase.solve_topology3d(doc, mesh)` solves on an existing mesh (the build result on
the meshloom route), and `simcase.check_topology3d(doc, mesh)` refuses as `run` does before the solve.

`converged` says only that the last update was small. Read the optimality residual, and judge convergence on the compliance history as well: the optimality-criteria update can keep changing gray
densities while the compliance has settled.

## Validation

In these checks "the example" is on a 0.125 m mesh with 100 updates, as when they were registered.

`tests/simcase/test_topology3d.py` holds the checks registered before implementation (2026-12-21). (t1) is the
example; (t2) is the bar of the engine's Q2/Q3 as a document: 2 × 0.5 × 0.5 m (a box feature), fixed on x0, an
axial body force, ν = 0, p = 1, f = 0.5, h = 0.05 m, r = 2h, relative tolerance 1e-3, 300 updates. Measured on
Linux, 2026-12-21:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| T1 | `simcase.run`, `solve_topology3d` on the run's mesh, the engine called with supports and tractions the test builds from the face tags, (t1) and (t2) | SHA-256 of every array identical | 6 of 6 arrays identical, both |
| T2 | (t2) against the bar's lower bound C_LB(V) and optimum C* = b²AL³/(4E₀f) | C ≥ C_LB(1 − 1e-12) at every iterate; \|C/C* − 1\| ≤ 1e-2; volume-weighted L1 of ρ against 2f(1 − x/L) ≤ 5e-2 | holds (closest 2.51e-5 above); 2.51e-5; 9.34e-4 (16 updates, converged, 22,727 tetrahedra) |
| T3 | (t1) invariants | \|V − f\| ≤ 1e-6 at every iterate; compliance never rises by more than 1e-9 relative | 1.11e-16; never rises (largest relative change −4.59e-5) |
| T4 | (t1) twice in one process and once in a fresh process | bit-identical | identical |
| T5 | refusals: roller, nonzero displacement, f = 0, 1, 1.2, r = 0, p < 1, iteration limit > 1000, two materials, no ν, a load on a held component, no load, a two-entry traction, a `2d` component | code and path | all 15 |

## Limitations

- Convergence of a design is the engine's: T checks the bar's optimum and the invariants, not the cantilever's
  converged shape (the engine's own page keeps its convergence checks Q6c and Q8 open).
- **Linear tetrahedra are stiff in bending, and a layout is made of thin members.** The solid block of the example is
  2.4 % too stiff at 0.125 m, its optimized layout 18 to 26 %. At the example's 0.1 m the layout is 8 to 10 % too
  stiff: the compliance of the same layout on ten-node tetrahedra is 1,391 J, not 1,253.7 J. The layout found at
  0.125 m has 1,570 J there, so the finer mesh finds a better design, not a smoother copy. Compare layouts of two
  mesh sizes before using one. From an estimated 3.75 % on the run [says so](mechanics_topology2d.md#what-a-run-says-about-its-design)
  (`W-P1-LOCKING`). The example is such a case, estimated at 3.9 %, and
  accepts the warning with its reason. A mesh of 0.08 m leaves 6 % and takes about four times as long. A [slender starting shape](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) with too few elements across
  gives the same warning before the optimization; a run gives one that holds both, and one `accept` covers both. The run also says when the design is still uniform (`W-DESIGN-UNIFORM`).
- One solid material, fixed supports, P1 tetrahedra, linear elasticity, compliance only.
