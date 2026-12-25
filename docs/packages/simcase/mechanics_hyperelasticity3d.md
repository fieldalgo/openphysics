# Large deformation of a hyperelastic 3D component (`mechanics.hyperelasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_hyperelasticity3d.md)

[Documentation home](../../README.md)

`mechanics.hyperelasticity3d` solves the static equilibrium of one `3d` component whose deformation is too large
for linear elasticity: rubber, silicone potting, gaskets, flexible substrates. The material is the compressible
Neo-Hookean law of [`galerkin.hyperelasticity3d.solve_neo_hookean_3d`](../galerkin/hyperelasticity3d.md), with
μ and λ from E and ν as in linear elasticity, on linear or ten-node tetrahedra; the `model` key chooses a
compressible Mooney–Rivlin or Ogden law instead ([Model](#model)). Loads are dead loads on the
reference configuration, applied in load steps. It is the kind `mechanics_nonlinear3d`, beside
[`mechanics.plasticity3d`](mechanics_plasticity3d.md), whose geometry, supports and `prescribed_displacement`
it shares. Studio's
[3D model](studio_3d.md#contact-plasticity-and-large-deformation) builds and runs models of this
kind, and **File › Open** opens a JSON document of it there.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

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
| `physics.<name>.model` | absent: the Neo-Hookean law; otherwise `{"type": "neo_hookean" \| "mooney_rivlin" \| "ogden", ...}` ([Model](#model)) |
| `mesh.element_size` | required |

Refused by name: `gauge_pressure` ("a pressure follows the deforming face, which mechanics.hyperelasticity3d does
not model; give a nominal traction (Pa of reference area)"), `yield_stress` ("… is elastic; plasticity is
mechanics.plasticity3d"), E and ν on the physics entry, `force`, `gravitational_acceleration`, `plane`,
`absolute_pressure` (`E-ABSOLUTE-AS-LOAD`) and every heat key. `load_steps` and `load_factors` together are refused
(`E-CONTRACT` at `load_factors`); factors that do not increase from above 0 to 1 are `E-DOMAIN`.

`simcase.hyperelasticity3d_supports`, `simcase.check_hyperelasticity3d` and `simcase.solve_hyperelasticity3d` work
as the `mechanics.plasticity3d` helpers do.

## Model

`model` chooses one law for the whole component. Every law is stress free at F = I and linearises to the material's
E and ν, so E and ν stay the material keys; the model's numbers are dimensionless and written as bare numbers.

```json
"model": {"type": "mooney_rivlin", "c01_fraction": 0.3}
"model": {"type": "ogden", "terms": [{"weight": 1.0, "exponent": 1.3},
                                     {"weight": 0.0019, "exponent": 5.0},
                                     {"weight": -0.0159, "exponent": -2.0}]}
```

| `type` | Keys | Law ([galerkin](../galerkin/hyperelasticity3d.md#mooneyrivlin-and-ogden-models)) |
|---|---|---|
| `neo_hookean` | none | the default law; the same as giving no `model` |
| `mooney_rivlin` | `c01_fraction` r in [0, 1], required | `MooneyRivlin(c01_fraction=r)`: C10 = (1 − r) μ/2, C01 = r μ/2, λ' = λ − 4 C01; every material must have ν ≥ r/(1 + 2r) |
| `ogden` | `terms`: 1 to 6 objects `{"weight": m_p, "exponent": a_p}`, a_p ≠ 0 and m_p a_p > 0 | `Ogden(((m_p, a_p), ...))` in document order: μ_p = 2 m_p μ / Σ m_q a_q |

Without `model` the run calls `solve_neo_hookean_3d` exactly as before the key existed. With `model` (any type,
`neo_hookean` included) it calls `solve_hyperelastic_3d` with `model=None`, `MooneyRivlin` or `Ogden`; for
`neo_hookean` the arrays are bit-identical to the document without the key. The summary gives `model` only when
the document gives it.

Refused before meshing: an unknown `type` (`E-VALUE-FORM` at `model.type`); `mooney_rivlin` without
`c01_fraction` or `ogden` without `terms` (`E-KEY-MISSING`); `c01_fraction` outside [0, 1] (`E-DOMAIN`); a
material whose ν is below r/(1 + 2r) (`E-DOMAIN` at `model.c01_fraction`, naming the material); 0 or more than 6
terms (`E-DOMAIN` at `model.terms`); a term with a zero exponent or m_p a_p ≤ 0 (`E-DOMAIN` at `model.terms[k]`);
a key of another type (`c01_fraction` with `ogden`, `terms` with `mooney_rivlin`, either with `neo_hookean`:
`E-CONTRACT` at the key). A `ValueError` of galerkin naming `MooneyRivlin` during the solve is `E-DOMAIN` at
`model.c01_fraction`.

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

**`W-P1-LOCKING`.** At `element_order: 1` the run judges its own stress after the solve, and warns at `mesh.element_size` when the linear
tetrahedra are too stiff: in bending on few elements, or with ν near 0.5
([estimate and limits](../galerkin/stress_recovery.md#in-documents)). It takes the second Piola–Kirchhoff stress on the reference mesh, so a
large rotation or an even stretch does not trigger it. Of 63 random bars and blocks more than 10 % too stiff it reported 60; the three it
missed, 12 to 26 % off, were just past its limits. None of 29 right within 2 % was reported. A bending
beside a strong pull can go unnoticed ([why](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff)). Use `element_order: 2`. That order is not judged: with one element through a
bending thickness and ν above 0.45 it was up to 14 % too stiff.

**`W-UNSTABLE-EQUILIBRIUM`** (a warning, at `physics.<name>`). The shape at load factor 1 is in equilibrium, but a real body would not stay
in it: a column pressed past its buckling load comes out straight. Displacements, stresses and reactions of the shape it takes instead can be
very different. The arrays are the engine's as before. Add a small load to the side it would bend to, or solve a smaller load
([how it is judged, and what it does not see](../galerkin/hyperelasticity3d.md#is-the-equilibrium-stable)). The summary's
`equilibrium_stability` is `stable`, `unstable`, or `not checked`; `equilibrium_stability_unknown` and the log then
say why: the memory or the accuracy of the factor did not suffice, or the state is within rounding of a critical load.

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
`minimum_volume_ratio`, `maximum_volume_ratio`, `equilibrium_stability`, the reactions by name at load factor 1 and `steps` (per converged
factor: its value, the Newton updates and the strain energy).

The example: 69 vertices, 385 ten-node dofs, 192 tetrahedra, 3 or 4 Newton updates per step, 0.7 s (one
thread); J = 1.0350 everywhere (a homogeneous stretch), reaction 107.6 N on `right`, strain energy 0.5916 J.

## Validation

Criteria were registered before the implementation (2026-12-19), those of `model` before its implementation the
same day. Tests: `tests/simcase/test_mechanics_hyperelasticity3d.py` (57 tests, about 21 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | the example (ten-node) and its P1 variant against `solve_neo_hookean_3d` called by the test with its own arguments; also on the `mesh3d_from_arrays` read-back | SHA-256 of every array equal | equal |
| I2 | the same body in mm and in m | ≤ 1e-10 relative | met |
| H-A1 | a dead uniaxial traction 4 × 10⁵ Pa (E = 1 MPa, ν = 0.3), P1 and P2: the stretches from a scalar root solve of P₁₁ = t, P₂₂ = P₃₃ = 0 written in the test; displacement, F, P, S, σ, J, energy | ≤ 1e-10 | met |
| H-A2 | stretch to 1.5 by a prescribed displacement, P1 and P2: the same fields and the reaction on `right` against P₁₁ A₀ | ≤ 1e-10 | met |
| H-A3 | equibiaxial stretch 1.3 × 1.3 and hydrostatic compression to 0.8, P1 and P2 | ≤ 1e-10 | met |
| L2 | a two-material cantilever at load scales 1e-4, 1e-3, 1e-2 against the `mechanics.elasticity3d` document: d = ‖u − u_lin‖/‖u_lin‖ | d(1e-4) ≤ 1e-3; consecutive ratios in [8, 12.5] | d = 2.57e-4, 2.57e-3, 2.57e-2; ratios 10.00, 10.02 |
| — | refusals by name and value, before the solve; the engine's errors mapped | code and path | met |
| H-I1 | `mooney_rivlin` (r = 0.3) and `ogden` (the terms above) variants of the example, P1 and P2, against `solve_hyperelastic_3d` called by the test; also on the read-back | SHA-256 of every array equal | equal |
| H-I0 | `"model": {"type": "neo_hookean"}` against no `model` | every array bit-identical | identical |
| H-A1 | the four homogeneous states of H-A1 to H-A3 with `mooney_rivlin` r = 0.3, P1 and P2, against the principal-stretch law written in the test, P_i = 2 C10 λ_i + 2 C01 λ_i (I1 − λ_i²) − 2 (C10 + 2 C01)/λ_i + λ' ln J/λ_i; also the reaction | ≤ 1e-10 | 8.3e-14 |
| H-A2 | the same with `ogden`, against P_i = Σ μ_p λ_i^(a_p − 1) − M/λ_i + λ ln J/λ_i | ≤ 1e-10 | 3.4e-13 |
| H-L1 | `mooney_rivlin` r = 0, and one Ogden term (1, 2), against no `model` (displacement) | ≤ 1e-12; ≤ 1e-9 | 0 (identical); 1.7e-16 |
| — | documents without `model`: every array and the summary of 26 runs against the code before the key | SHA-256 equal | 26/26, with the Haswell and SkylakeX OpenBLAS kernels |
| — | `simcase fix` writes `"c01_fraction": "0.3"` as `0.3` (the fixed document runs bit-identical); `simcase explain` lists `c01_fraction` and each term's `weight` and `exponent` (not `model.type`: explain listed quantity inputs only; since 2026-12-20 it lists enum inputs too, `model.type` among them) | | met |

## Limitations

- One law for the whole component; a law per material or region is not offered (the engine takes one model).

- The engine's limits apply ([Neo-Hookean](../galerkin/hyperelasticity3d.md#limits)): dead loads only (no follower
  pressure, hence no `gauge_pressure`), no contact, no path following through limit points, volumetric locking of
  linear tetrahedra as ν approaches 0.5 (prefer `element_order: 2`), one sparse LU per Newton update.
- The checks use homogeneous closed forms and the small-strain link to `mechanics.elasticity3d`; non-uniform
  convergence is the engine's (its manufactured solution, H2).
- **No new stored values of an independent tool.** This layer adds no numerics: I1 ties a document run to the
  engine, which is checked against stored scikit-fem 12.0.2 values on the same discretisation (H5).
