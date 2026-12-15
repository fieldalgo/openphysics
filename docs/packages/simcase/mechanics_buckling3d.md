# Linear buckling of a supported 3D component (`mechanics.buckling3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_buckling3d.md)

[Documentation home](../../README.md)

`mechanics.buckling3d` finds the lowest positive linear buckling load factors and their mode shapes
of one supported `3d` component of a version 1 geometry block. The prestress σ₀ is the static
solution of the given loads, and the load factors λ solve (K + λ K_σ(σ₀)) φ = 0 on linear
tetrahedra. A load factor multiplies every given load: λ = 4 means the body buckles at four times the
loads in the document. It is the third type of the kind `mechanics3d`, beside
[`mechanics.elasticity3d`](mechanics_elasticity3d.md) and [`mechanics.modes3d`](mechanics_modes3d.md).
Geometry, mesh routes, boundary names, supports and loads are those of `mechanics.elasticity3d`. The
solve is [`galerkin.buckling3d.solve_linear_buckling_3d`](../galerkin/buckling3d.md). Studio does not
open this type.

The example [`examples/simcase/buckling_column.json`](../../../examples/simcase/buckling_column.json) is a
20 × 20 × 200 mm steel column held at its base with a 100 MPa pressure on its top face:

```json
{
  "openphysics": "0.3",
  "name": "Steel column, linear buckling",
  "geometry": {"version": 1, "components": {"column": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 200},
    "background": {"material": null},
    "features": [{"name": "column", "type": "layers", "z0": 0,
                  "layers": [{"name": "column", "thickness": 200, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
  "physics": {"buckling": {"type": "mechanics.buckling3d", "supports": {"z0": "fixed"},
                           "gauge_pressure": {"z1": "100 MPa"}, "mode_count": 2}},
  "mesh": {"element_size": "5 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/buckling_column.json"))
result.load_factor                 # (2,), ascending, positive
result.buckling_displacement       # (2, N, 3), each mode scaled to max |u| = 1
result.summary()["modes"]          # [{"index": 1, "load_factor": {"value": ..., "unit": "1"}, ...}, ...]
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio` | as in `mechanics.elasticity3d` |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | the loads, as in `mechanics.elasticity3d`; at least one is required |
| `physics.<name>.mode_count` | required: how many of the lowest positive load factors, a whole number from 1 to 100 |
| `mesh.element_size` | required |

A document with no load is refused before the solve: "physics.buckling: a buckling study needs a
load: give a traction, a gauge_pressure or a body_force_density (each load factor multiplies them
all)" (`E-KEY-MISSING` at `physics.<name>`). A `mode_count` below 1 or above 100 is `E-DOMAIN` at its
path, and so is one above the free displacement components of the mesh, before the solve.
`prescribed_displacement`, `gravitational_acceleration`, `force`, `absolute_pressure` and `plane` are
refused by name as in `mechanics.elasticity3d`; E, ν and ρ on the physics entry are refused ("takes
it from materials.<m>"); `mass_density` in a material is not read. The heat keys
(`stress_free_temperature`, `linear_expansion_coefficient`, `prescribed_temperature`,
`inward_heat_flux`, `convection`, `heat_source_density`) are refused: "mechanics.buckling3d takes no
thermal prestress yet (a temperature field needs a coupled heat solve); give mechanical loads".

## Supports and run

The supports, their refusals, the rigid-motion rule and the load checks (a load on a component a
support holds, two loads on one face, a pressure on a face that is not one plane) are those of
[`mechanics.elasticity3d`](mechanics_elasticity3d.md#supports). Before the solve the runner applies the
size bound of the factored 3D mechanics types (100,000 displacement unknowns, `E-MESH-COUNT`), the
supports, the rigid-motion rule, the loads and the mode count. It then calls the engine with E and ν
by region, `prescribed_displacement = {(node, component): 0.0}`, the face tractions (a gauge pressure p
as the traction −p n on its plane face) and the body force. A run and this direct call give
byte-identical arrays. `simcase.solve_buckling3d(doc, mesh)` solves on an existing mesh or its
read-back; `simcase.buckling3d_supports` and `simcase.check_buckling3d` mirror the modes helpers.

The engine's refusals reach `run` at a path: fewer positive load factors than `mode_count` (for
example a column in tension, which has none) is `E-DOMAIN` at `physics.<name>.mode_count` with the
engine's sentence ("… no positive load factor: the prestress does not compress any mode"); a zero or
non-finite prestress is `E-DOMAIN` at `physics.<name>`; any other engine refusal is `E-CONTRACT` at
`physics.<name>` ("… the buckling solve failed: …").

## Results

The result format is `mechanics.buckling3d-result-v1`, layout `buckling3d-p1-node-regions-v1`.
`fields.npz` holds the mesh, `load_factor` (modes,), `buckling_displacement` (modes, nodes, 3),
`relative_residual` (modes,) and the held components. Each mode is scaled to max |u| = 1 with its
largest-magnitude component positive; its size has no meaning. `summary.json` has the envelope, field
maps, route, regions, materials, mesh and echoed supports of the 3D mechanics kinds, the loads as
given (SI), and:

| Summary key | Meaning |
|---|---|
| `mode_count` | the count asked |
| `modes` | `[{"index": 1, "load_factor": {"value": …, "unit": "1"}, "relative_residual": …}, …]`, ascending |
| `maximum_relative_residual` | the largest eigen-residual |

Export to other formats refuses this layout as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_mechanics_buckling3d.py` holds the checks fixed before implementation
(2026-12-15). The type adds no physics of its own, so the checks are on the connection from the
document to the engine; the engine's physics is checked by its own tests
([buckling](../galerkin/buckling3d.md)). Measured on Linux, 2026-12-15:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| B1 | The example through `simcase.run`, against `solve_linear_buckling_3d` called directly with arguments the test builds from the mesh (z0 held, a traction [0, 0, −p] on z1); also `solve_buckling3d` on the `mesh3d_from_arrays` read-back | SHA-256 of load factors, modes, residuals identical | identical |
| B2 | The pressure × 2; the body written in m and in mm | every factor ÷ 2 within 1e-12; equal within 1e-10 | passes |
| B3 | A traction [0, 0, −p] and a gauge pressure p on z1 | bit-identical | identical |
| B4 | Refused keys, no load, no supports, a rigid motion, `mode_count` 0, 101 and above the free components, a load on a held component | code and path, before any solve, the path written once | all |
| B5 | A column in tension | `E-DOMAIN` at `mode_count` | passes |
| B6, B7 | The helpers on the read-back mesh, each refusing the other types; the saved files | exact | all |

## Limitations

- **Linear tetrahedra lock in bending, so the load factors of slender members come out high.** On the
  example column (slenderness of the fixed-free column about 69) against the Euler load
  π²EI/(4L²) (λ = 4.1123 at 100 MPa), the first load factor on the extrude route is (recorded, not
  gated):

  | `element_size` | Nodes | Tetrahedra | First load factor | Above Euler |
  |---|---|---|---|---|
  | 10 mm | 273 | 960 | 7.1041 | +72.8 % |
  | 5 mm | 1,681 | 7,680 | 4.9101 | +19.4 % |
  | 2.5 mm | 11,745 | 61,440 | 4.3117 | +4.85 % |

  Refine through the thickness until the first factor stops falling before trusting it. The engine
  takes ten-node tetrahedra, which do not lock; simcase's 3D mechanics meshes are linear only.
- **No thermal prestress.** The engine takes a temperature field, but a document would need that
  field from a heat solve on the same mesh (a coupled multiphysics document), which this type does
  not set up yet. Mechanical loads only.
- Supports hold their components at zero; the prestress is solved on the same supports. Only the
  lowest positive load factors; a negative factor is a positive one of the reversed loads and is not
  listed. Small strain, constant isotropic materials, bonded at every interface; no imperfections or
  post-buckling path.
- The size bound is 100,000 displacement unknowns, as for `mechanics.modes3d`: the solve factorizes
  the stiffness.
- Headless only: Studio's validate answers it, Studio's mesh and run refuse it as they refuse
  `mechanics.modes3d`, and the results are not exported to other formats.
