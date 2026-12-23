# Adaptive 2D linear elasticity (a posteriori error estimate and remeshing)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/adaptive_elasticity.md)

`galerkin.adaptive_elasticity` solves plane-stress or plane-strain linear elasticity on linear (P1) triangles and
refines the mesh where an error estimate says the error is: at corners, holes and material changes, without a mesh
size chosen by hand. It repeats solve, estimate, mark and remesh until the estimated relative energy error is small
enough or a node or iteration limit is reached.

```python
from meshine import Domain, generate
from galerkin.adaptive_elasticity import solve_elasticity_adaptive

def mesher(size_fn):
    domain = Domain(size=0.02)
    domain.add_region("bracket", [(0, 0), (0.2, 0), (0.2, 0.05), (0.05, 0.05), (0.05, 0.2), (0, 0.2)])
    return generate(domain, lambda p: "wall" if p[1] == 0.2 else "end" if p[0] == 0.2 else "free", size_fn=size_fn)

result = solve_elasticity_adaptive(mesher, youngs_modulus=2.1e11, poisson_ratio=0.3, plane="stress",
                                   prescribed_displacement={("wall", 0): 0.0, ("wall", 1): 0.0},
                                   traction={"end": (0.0, -1e6)}, relative_tolerance=0.2)
result.displacement               # (N, 2) m at result.mesh.nodes
result.stress                     # (M, 3) Pa: sxx, syy, sxy of each triangle
result.relative_error_estimate    # eta over the energy norm of the last solve
result.history                    # one AdaptiveIteration per solve
```

## Inputs

- `mesher(size_fn)`: the caller's mesher, with the contract of [adaptive heat](adaptive2d.md): called with `None`
  first, then with a function that returns target edge lengths in metres.
- `youngs_modulus` (Pa), `poisson_ratio`: numbers or `{region name: value}`. `plane`: `"stress"` or `"strain"`.
- `prescribed_displacement`: `{(boundary edge tag, component 0 or 1): metres}`, a number or a callback of (Q, 2)
  positions. Tags only: node numbers change with every mesh.
- `traction`: `{boundary edge tag: (2,) Pa}` or a callable `(points, outward_normals) -> (Q, 2)`. A pressure p is
  `lambda points, normals: -p*normals`. `body_force_density`: (2,) N/m^3 or a callable of positions.
- `relative_tolerance` (0.1), `node_count_limit` (50000), `iteration_limit` (30), `marking_fraction` (0.5),
  `on_iteration`: as in adaptive heat.

The solve is `galerkin.elasticity.solve_elasticity` with `element_order=1`, so its input checks apply. A `str` for a
quantity raises `TypeError`.

## Method

For triangle K with longest edge h_K and edges E of length h_E:

```
eta_K^2 = h_K^2/c_K ||f||_K^2
        + 1/2 sum over interior edges  h_E/c_E ||[[sigma_h n]]||_E^2                      (c_E the larger c)
        +     sum over exterior edges  h_E/c_K ||(t - sigma_h n) on the free components||_E^2
```

c = min(2 mu, 2 mu + 2 lambda), with the plane-stress or plane-strain lambda. A roller edge keeps the term of its free
component; t is zero where no traction is given. Marking, size function and stop rules are those of
[adaptive heat](adaptive2d.md#method). Each iteration solves afresh; nothing is transferred between meshes.

## Validation

Criteria were registered before any result, in the project's private research notes. Tests:
`tests/galerkin/test_adaptive_elasticity.py`, `test_crosscheck_skfem_adaptive_elasticity.py` and
`test_adaptive_elasticity_rates.py` (whose heavy rows run only with `OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`, 5.5 minutes). Exact
fields are closed forms from complex potentials (`tests/galerkin/adaptive_elasticity_exact.py`), checked by finite
differences without galerkin: a traction-free 3π/2 corner in mode I (exponent 0.5444837), Kirsch's plate with a hole,
the pressurized ring, and a stiffness jump with a smooth stress. N counts nodes, slopes are fitted to the solves with
N >= N_end/30, and I is the estimate over the true energy error.

| Criterion | Registered | Measured (Linux x86-64, Python 3.12, one thread) |
|---|---|---|
| A uniform strain; two layers; both planes | estimate <= 1e-10, displacement <= 1e-12 | met |
| B corner to 5e4 nodes, adaptive slope (optimal −0.5) | <= −0.45 | met: −0.512 strain, −0.515 stress |
| B corner, uniform slope (theory −0.272) | in [−0.32, −0.22] | met: −0.280, −0.279 |
| B corner, adaptive over uniform error at the same N | <= 0.35 | met: 0.167, 0.178 |
| B stiffness jump and ring, adaptive and uniform slopes | <= −0.45 | met: −0.502 to −0.511 |
| I, N >= 1000 | in [0.5, 20], max/min <= 2 in the window | met: corner 2.45–3.45, hole 3.62–3.88, ring 4.13–4.30, jump 7.35–7.75; max/min <= 1.05 |
| M contrast 1e2, 1e4, 1e6 against 1, same meshes | within a factor 2 | met: ratio 0.994–1.002 |
| S hole, 6.1e4 nodes: peak stress over the remote stress (exact 3) | within 0.09 | met: 3.0015 |
| S hole, energy error against a uniform mesh of 1.2e5 nodes | no larger | met: 0.0100 against 0.0137 |
| V loads and E times 1e9; 30° rotation; equivalent plane stress | indicators to 1e-10 | met |
| X scikit-fem 12.0.2 on five meshes, two materials 1:100 | displacement and each estimator part to 1e-10 | met |
| D two runs and a fresh process, 1e4 nodes | identical bytes | met |
| Z adaptive heat (2D and 3D) before and after this change | identical bytes | met |
| N near-incompressible ring, plane strain (reported) | — | I at nu 0.3, 0.45, 0.49, 0.499: 4.2, 7.2, 14.2, 36.4 |

The first scikit-fem record had an error in its own jump term at the material interface. It was found because galerkin
disagreed, confirmed by a third evaluation of the definition, and replaced, so the jump part of X is not a blind
comparison. Six injected estimator errors each make a registered criterion fail.

## Limits

- **A stress at a singular point does not converge.** At a re-entrant corner, a crack tip or a point load the exact
  stress is infinite: refinement makes the computed value grow. The energy error converges there; read stresses at a
  distance or on a rounded corner.
- The estimate is an indicator, not a bound. It was 2.5 to 7.8 times the true error above, so `relative_tolerance` is
  conservative.
- Near incompressibility (nu above about 0.49 in plane strain) the estimate loosens and P1 triangles lock.
- A singular material interface has no closed form here; it is covered only by the 1:100 comparison with scikit-fem.
- Curved boundaries are whatever polygon the caller's mesher returns.
- 2D, small strain, isotropic, P1, one static load. No P2, thermal strain, contact, plasticity, coarsening or
  derivatives. macOS and Windows have not been run.
