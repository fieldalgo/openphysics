# Large deformation of a Neo-Hookean 3D component (`mechanics.hyperelasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_hyperelasticity3d.md)

[Documentation home](../../README.md)

`mechanics.hyperelasticity3d` solves the static equilibrium of one `3d` component whose deformation is too large
for linear elasticity: rubber, silicone potting, gaskets, flexible substrates. The material is the compressible
Neo-Hookean law of [`galerkin.hyperelasticity3d.solve_neo_hookean_3d`](../galerkin/hyperelasticity3d.md), with
μ and λ from E and ν as in linear elasticity, on linear or ten-node tetrahedra. Loads are dead loads on the
reference configuration, applied in load steps. It is the kind `mechanics_nonlinear3d`, beside
[`mechanics.plasticity3d`](mechanics_plasticity3d.md), whose geometry, supports and `prescribed_displacement`
it shares. Studio does not open this kind.

```json
{
  "openphysics": "0.3",
  "name": "Rubber block stretched to 1.5 times its length",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "rubber", "thickness": 10, "material": "rubber"}]}]}}},
  "materials": {"rubber": {"youngs_modulus": "3 MPa", "poisson_ratio": 0.45}},
  "physics": {"stretch": {"type": "mechanics.hyperelasticity3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "prescribed_displacement": {"right": {"x": "10 mm"}},
    "load_steps": 10, "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

This is `examples/simcase/hyperelastic_block_stretch.json`.

```python
from simcase import Document, run
result = run(Document.load("hyperelastic_block_stretch.json"))
result.displacement, result.stress, result.volume_ratio      # at load factor 1: m, Pa (Cauchy), 1
result.solid.first_piola_kirchhoff_stress                    # (T, 3, 3) Pa
result.strain_energy                                         # J
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | E > 0 and −1 < ν < 0.5: μ = E/(2(1 + ν)), λ = Eν/((1 + ν)(1 − 2ν)) |
| `physics.<name>.supports`, `prescribed_displacement` | as [`mechanics.plasticity3d`](mechanics_plasticity3d.md#prescribed-displacements); the displacement is the one at load factor 1 |
| `physics.<name>.traction` | `{boundary: [x, y, z]}`: a **nominal** traction, Pa of reference area, that does not turn with the body |
| `physics.<name>.body_force_density` | `[x, y, z]` in N per m³ of reference volume |
| `physics.<name>.load_steps` | 1 to 200 equal steps to load factor 1; absent (with no `load_factors`): 10, the engine's default |
| `physics.<name>.load_factors` | instead of `load_steps`: 1 to 200 factors increasing from above 0 and ending at 1 |
| `physics.<name>.element_order` | `1` (the default) or `2` |
| `mesh.element_size` | required |

Refused by name: `gauge_pressure` ("a pressure follows the deforming face, which mechanics.hyperelasticity3d does
not model; give a nominal traction (Pa of reference area)"), `yield_stress` ("… is elastic; plasticity is
mechanics.plasticity3d"), E and ν on the physics entry, `force`, `gravitational_acceleration`, `plane`,
`absolute_pressure` (`E-ABSOLUTE-AS-LOAD`) and every heat key. `load_steps` and `load_factors` together are refused
(`E-CONTRACT` at `load_factors`); factors that do not increase from above 0 to 1 are `E-DOMAIN`.

`simcase.hyperelasticity3d_supports`, `simcase.check_hyperelasticity3d` and `simcase.solve_hyperelasticity3d` work
as the `mechanics.plasticity3d` helpers do.

## Run

The checks before the solve are those of `mechanics.plasticity3d`: the factored size bound (100,000 displacement
unknowns at order 1, 76,000 at order 2), the supports and prescribed displacements, the rigid-motion rule, the load
rules and the history bound (the load factors × (3 × nodes + 1) ≤ 5 × 10⁷ values). Then
`solve_neo_hookean_3d` is called with E and ν by region, the sorted prescribed displacement at factor 1, the
tractions by tag, the body force and `load_steps` (the count, or the factors). A document run and this direct call
give byte-identical arrays.

Refusals of the solve: galerkin's `HyperelasticConvergenceError` → `E-DOMAIN` at `physics.<name>.load_steps` (or
`.load_factors` when the document gives them), naming the last converged load factor; the path backstop of
`mechanics.plasticity3d` (a converged step whose free residual exceeds 10⁻⁶ of the forces) with the same code and
path; a result that is not finite → `E-DOMAIN`; any other `ValueError` → `E-CONTRACT` at `physics.<name>`. No
document was found whose solve galerkin refuses: a block compressed by a dead traction of 100 times its Young's
modulus in two steps converged to a volume ratio of 0.36. The mapping is checked with the engine replaced by one
that raises its errors.

## Results

`mechanics.hyperelasticity3d-result-v1`, layout `hyperelasticity3d-p1-node-tet-regions-v1` (or
`hyperelasticity3d-p2-node-tet-regions-v1`: node arrays over every ten-node dof, `tetrahedra` (T, 10)).

| Array | Shape | Unit | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | every converged factor, halved steps included |
| `displacement` | (K, N, 3) | m | at every converged factor (time axis `load_factor`); the last row is load factor 1 |
| `strain_energy` | (K,) | J | at every converged factor |
| `deformation_gradient` | (T, 3, 3) | 1 | F at load factor 1 |
| `volume_ratio` | (T,) | 1 | J = det F |
| `stress` | (T, 3, 3) | Pa | the Cauchy stress σ |
| `first_piola_kirchhoff_stress`, `second_piola_kirchhoff_stress` | (T, 3, 3) | Pa | P and S |
| `von_mises_stress` | (T,) | Pa | of the Cauchy stress |
| `strain_energy_density` | (T,) | J/m³ | per reference volume |
| `applied_force`, `reaction_force`, `residual_force` | (N, 3) | N | at load factor 1 |

Per-tetrahedron values are galerkin's: constant on linear tetrahedra, reference-volume means of the four points on
ten-node tetrahedra (the Cauchy stress mean too). The summary adds `load_steps`, `load_factors`, `strain_energy`,
`minimum_volume_ratio`, `maximum_volume_ratio`, the reactions by name at load factor 1 and `steps` (per converged
factor: its value, the Newton updates and the strain energy).

The example: 69 vertices, 385 ten-node dofs, 192 tetrahedra, 3 or 4 Newton updates per step, 0.7 s (one
thread); J = 1.0350 everywhere (a homogeneous stretch), reaction 107.6 N on `right`, strain energy 0.5916 J.

## Validation

Criteria were registered before the implementation (2026-12-19). Tests:
`tests/simcase/test_mechanics_hyperelasticity3d.py` (33 tests, about 8 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | the example (ten-node) and its P1 variant against `solve_neo_hookean_3d` called by the test with its own arguments; also on the `mesh3d_from_arrays` read-back | SHA-256 of every array equal | equal |
| I2 | the same body in mm and in m | ≤ 1e-10 relative | met |
| H-A1 | a dead uniaxial traction 4 × 10⁵ Pa (E = 1 MPa, ν = 0.3), P1 and P2: the stretches from a scalar root solve of P₁₁ = t, P₂₂ = P₃₃ = 0 written in the test; displacement, F, P, S, σ, J, energy | ≤ 1e-10 | met |
| H-A2 | stretch to 1.5 by a prescribed displacement, P1 and P2: the same fields and the reaction on `right` against P₁₁ A₀ | ≤ 1e-10 | met |
| H-A3 | equibiaxial stretch 1.3 × 1.3 and hydrostatic compression to 0.8, P1 and P2 | ≤ 1e-10 | met |
| L2 | a two-material cantilever at load scales 1e-4, 1e-3, 1e-2 against the `mechanics.elasticity3d` document: d = ‖u − u_lin‖/‖u_lin‖ | d(1e-4) ≤ 1e-3; consecutive ratios in [8, 12.5] | d = 2.57e-4, 2.57e-3, 2.57e-2; ratios 10.00, 10.02 |
| — | refusals by name and value, before the solve; the engine's errors mapped | code and path | met |

## Limitations

- The engine's limits apply ([Neo-Hookean](../galerkin/hyperelasticity3d.md#limits)): dead loads only (no follower
  pressure, hence no `gauge_pressure`), no contact, no path following through limit points, volumetric locking of
  linear tetrahedra as ν approaches 0.5 (prefer `element_order: 2`), one sparse LU per Newton update.
- The checks use homogeneous closed forms and the small-strain link to `mechanics.elasticity3d`; non-uniform
  convergence is the engine's (its manufactured solution, H2).
- **No new stored values of an independent tool.** This layer adds no numerics: I1 ties a document run to the
  engine, which is checked against stored scikit-fem 12.0.2 values on the same discretisation (H5).
