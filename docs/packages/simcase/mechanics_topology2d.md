# Topology optimization of a 2D component (`mechanics.topology2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_topology2d.md)

[Documentation home](../../README.md)

`mechanics.topology2d` finds the stiffest layout of one solid material in one `2d` component: the minimum compliance
under its loads with a prescribed volume fraction, in plane stress or plane strain. It calls
[`galerkin.topology_optimization.optimize_compliance`](../galerkin/topology_optimization.md) on P1 triangles, per metre
of depth. Every meshed region is the design domain; a void feature (`"material": null`) is a hole the design cannot
fill. It runs from Python, the command line and
Studio's [2D physics page](workspace.md#2d-physics-topology-optimization-and-periodic-cells). The 3D type is
[`mechanics.topology3d`](mechanics_topology3d.md).

The example [`topology_cantilever2d.json`](../../../examples/simcase/topology_cantilever2d.json) is a steel plate
200 × 100 × 5 mm with a 30 mm hole, clamped on the left and pulled down by 10 MPa on the right, with 40 % of the material
and a filter radius of 8 mm (4,599 triangles, about 2 s). It stops at its limit of 60 updates; the compliance falls from
3,089.6 to 569.67 J per metre of depth.

```sh
python -m simcase example topology_cantilever2d -o plate.json
python -m simcase run plate.json
```

```python
from simcase import Document, run

result = run(Document.load("plate.json"))
result.filtered_density          # (T,) one value per triangle, 0 void to 1 solid
result.compliance_per_depth      # (n + 1,) J/m, at the start and after every update
result.reason                    # "converged" or "iteration_limit"
```

## Keys

`materials.<m>` gives `youngs_modulus` and `poisson_ratio`; every region names the same material. `mesh.element_size` is
required. `physics.<n>`:

| Key | Meaning |
|---|---|
| `plane` | required: `"stress"` or `"strain"` |
| `prescribed_displacement` | required: the supports, `{boundary: {"x": "0 mm", "y": "0 mm"}}`. Every value is zero; one component alone is a roller or a symmetry line |
| `traction` | `{boundary: [x, y]}` in Pa |
| `body_force_density` | `[x, y]` in N/m³, constant (not scaled by the density) |
| `volume_fraction` | required: in (0, 1), the area-weighted mean of the filtered density every design keeps |
| `filter_radius` | required: a length > 0; use at least two element sizes (see below) |
| `penalization_exponent` | p ≥ 1, default 3 |
| `minimum_stiffness_ratio` | default 1e-9 |
| `move_limit` | default 0.2; at or below `relative_tolerance` it is refused, because every update would count as converged |
| `relative_tolerance` | default 1e-2: the run stops when an update's largest design change is at most this |
| `iteration_limit` | 0 to 1000, default 200. A run that ends here instead of converging warns (`W-ITERATION-LIMIT`): its design is not an optimum |

A document needs a load. `supports` (a 3D key), `gauge_pressure`, point loads, imposed motion and heat keys are refused
by name. The mesh may have 200,000 triangles (`E-MESH-COUNT`), and the filter may couple 2e7 pairs of triangles, which
are counted on the mesh (`E-DOMAIN` at `filter_radius`); that many take about 2.4 GB.

**Filter radius.** It sets the smallest member and keeps the design independent of the mesh, so it must span several
triangles. The example uses twice its element size. With 4 mm elements a radius of 1 mm reaches no neighbour at all: the
filter does nothing, and the compliance ends at 404 J/m instead of 570. When fewer than 3 other triangles lie within
the radius on average, the run warns (`W-FILTER-RADIUS`) and still returns the design. Compare compliances only at one
radius.

**A load or a support on part of a side.** Draw the part as a `segment` feature on the side and name it with
`boundary_tags`; the tag then takes a traction or a support like any side:

```json
"features": [{"name": "pad", "type": "segment", "points": [[0, 100], [5, 100]]}],
"boundary_tags": [{"tag": "load", "select": {"boundary": {"feature": "pad"}}}]
```

## Results

The run writes numbers, not a picture. To see the layout, draw the filtered density of a saved result:

```python
import matplotlib.pyplot as plt
import numpy as np

f = np.load("plate_results/fields.npz")
x, y = f["node_coordinates"].T * 1e3                          # mm
plt.tripcolor(x, y, f["triangles"], facecolors=f["filtered_density"], cmap="gray_r", vmin=0, vmax=1)
plt.gca().set_aspect("equal")
plt.savefig("plate.png", dpi=150)                             # black: material, white: empty
```

`fields.npz` holds the mesh, `design_density` and `filtered_density` (T,), `displacement` (N, 2) of the last design,
`compliance_per_depth` and `volume_fraction` (n + 1,), `relative_update` (n,) and `optimality_residual`
(n + 1,). `summary.json` adds the settings, the iteration count, the `reason`, the initial and final compliance per depth
and the final `optimality_residual`. With a component `depth` it also gives the
totals `initial_compliance` and `compliance` in J.

The reason `converged` says that the last update changed the design little, not that the design is the best one. The
`optimality_residual` says how far the final design is from the conditions of a best design: 0 at an optimum, larger
the further it is. Judge convergence on the compliance history as well: the optimality-criteria update can keep changing gray densities
while the compliance has settled.

## What a run says about its design

Neither warning changes the result; `"accept": {"<code>": "reason"}` in the physics entry acknowledges it. Both hold for
[`mechanics.topology3d`](mechanics_topology3d.md) too.

- **`W-P1-LOCKING`, at `mesh.element_size`: the elements are too stiff for the final design.** A layout is made of members a few elements wide,
  and linear elements hardly bend. The compliance then comes out too small, and the design is judged by it. The run
  [estimates](../galerkin/stress_recovery.md#a-design-of-varying-stiffness) how much from the strain jumps of the final design and warns from 3.75 % on;
  the true error is up to about twice the estimate. Use a smaller element size at the same `filter_radius`.
- **`W-DESIGN-UNIFORM`, at `physics.<n>.relative_tolerance`: the design is still almost uniform.** Every density is within 0.2 of the volume fraction although
  `penalization_exponent` is above 1. A part that is pulled evenly changes little in its first updates, less than the default
  `relative_tolerance`, and the run stops as `converged`: a strip of 300 × 100 mm after 3 updates, at 3.3 times the compliance that it reaches with 1e-3.
  A uniform design can also be about as stiff as any layout: of three such stops in the first sample, going on lowered the compliance by 69 %, 26 % and 0.3 %.
  Run it again with the `relative_tolerance` of the message (1e-3 from the default) and 400 updates, and compare the two compliances.

Random cantilevers, half beams and pulled plates, against second-order elements on the split mesh with the same densities. The rules were
registered on 2026-12-24 after a first sample of 50, which had 10 designs more than 10 % off, up to 66 % in 3D, without a word:

| Check on the second sample | Criterion | All 125 | 100 in 2D | 25 in 3D |
|---|---|---|---|---|
| Compliance more than 10 % off (up to 58 %): `W-P1-LOCKING` | ≥ 95 % | 26 of 26 | 9 of 9 | 17 of 17 |
| At most 5 % off: `W-P1-LOCKING` | ≤ 5 % | 0 of 67 | 0 of 62 | 0 of 5 |
| `converged`, and more than 10 % lower when carried on to 1e-3: `W-DESIGN-UNIFORM` | all | 2 of 2 | 1 of 1 | 1 of 1 |
| At most 5 % lower when carried on: `W-DESIGN-UNIFORM` | ≤ 5 % | 2 of 122 | 1 of 99 | 1 of 23 |

The first limit was 4 %. It missed one of the 26, a cantilever in plane strain at a Poisson's ratio of 0.489, 12 % off, and the shipped 3D example. 3.75 % was
then fixed before a third sample with new seeds: of 125 designs all 21 that were more than 10 % off were told, and none of the 67 within 5 %. Near a Poisson's ratio of 0.5 the estimate is too mild. The check takes 0.1 to 0.5 % of a run's time.

## Validation

Registered before the implementation (2026-12-23); tests in `tests/simcase/test_topology2d_documents.py` and
`tests/simcase/test_crosscheck_skfem_topology2d_documents.py`. Measured on Linux, Python 3.12.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| C1 | the example: `simcase.run`, the command line's `fields.npz` and the engine called by the test on the saved mesh; a half beam on component supports in plane strain | SHA-256 of every array identical | identical |
| C2 | the example twice in one process and once in a new one | bit-identical | identical |
| C3 | refusals by code and path, before any solve | all | all |
| T1 | a strip 2 × 0.5 m under its own axial body force (ν = 0, p = 1, f = 0.5, r = 2h), h = 0.05 and 0.025 m, against the lower bound C_LB(V) and the optimum C* = b²HL³/(4E₀f) | C ≥ C_LB(1 − 1e-12) at every iterate; \|C/C* − 1\| ≤ 1e-2, the finer error no larger; L1 of the density ≤ 5e-2 | holds; 4.2e-5, 2.1e-5; 8.7e-4, 3.1e-4 |
| T2 | no update: C against the external work W of the same plate as `mechanics.elasticity2d`, W / [ε + fᵖ(1 − ε)], at ε = 1e-9 and 0.1 | ≤ 1e-9 | 1.1e-14, 1.3e-13 |
| T3 | the example: volume at every iterate; the compliance never rises | \|V − f\| ≤ 1e-6; ≤ 1e-9 relative | 1.7e-16; always falls |
| T4 | the example at 4 mm and 2 mm with r fixed | final compliances within 5e-2 | 1.72e-2 |
| T5 | the example's final design against scikit-fem 12.0.2 on the saved mesh (its own assembly and solve; the filter rewritten from its definition) | ≤ 1e-9 | 4.3e-14 |

The limit of `W-FILTER-RADIUS` (rule registered before measuring, 2026-12-23): the smallest mean number of neighbours
from which halving the element at a fixed radius changes the final compliance by at most 5e-2, rounded up. On the example
and a half beam the change was 0.13 and 0.11 with no neighbour, 0.005 and 0.062 with 1.5, and at most 0.025 from 2.5 on, so
the limit is 3. The example has 44.

C1 needs the loaded edges in the order of the mesh's tag. The load adds edge by edge; another order changes its last bit
(1.2e-16 relative), and the updates carry that into every array (compliance 4e-13 relative).

## Limitations

- One solid material, zero displacements, P1 triangles, linear elasticity, compliance only, one load case. No projection
  to 0 and 1, no stress limit.
- Both runs of T4 stop at 60 updates, not at the design tolerance; the engine's own page keeps its convergence check open
  on a finer mesh.
- Not run on macOS or Windows.
