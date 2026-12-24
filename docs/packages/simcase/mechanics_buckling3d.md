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
prestress may also be thermal: the [steady heat of `mechanics.thermoelastic3d`](#thermal-prestress), solved on
the same mesh first. Linear tetrahedra by default; `element_order: 2` solves on ten-node tetrahedra, which do
not lock in bending ([element order](#element-order)). The solve is
[`galerkin.buckling3d.solve_linear_buckling_3d`](../galerkin/buckling3d.md). Studio does not open this type.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

The example [`examples/simcase/buckling_column.json`](../../../examples/simcase/buckling_column.json) is a
20 × 20 × 200 mm steel column held at its base with a 100 MPa pressure on its top face, on ten-node
tetrahedra. Its first load factor is 4.1079; the shear-corrected column gives 4.0866 (BT5):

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
                           "gauge_pressure": {"z1": "100 MPa"}, "mode_count": 2, "element_order": 2}},
  "mesh": {"element_size": "10 mm"},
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

**The example's mesh is coarse, so the run warns** ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)), and `simcase run --strict` exits 3. It has 4 elements across the column, and its load factors are 19 % high ([Limitations](#limitations)); 3.3 mm gives 4.505 without the warning, 9.6 % high, in about 8 s, and `element_order: 2` is better still.

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio` | as in `mechanics.elasticity3d` |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}` |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) (`W-P1-LOCKING` and `W-P2-THIN-PLATE`) |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | the loads, as in `mechanics.elasticity3d`; at least one is required |
| `physics.<name>.mode_count` | required: how many of the lowest positive load factors, a whole number from 1 to 100 |
| `physics.<name>.stress_free_temperature` and the heat keys `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | a [thermal prestress](#thermal-prestress), as in `mechanics.thermoelastic3d`; they come together |
| `materials.<m>.thermal_conductivity`, `.linear_expansion_coefficient` | required for every region when a thermal prestress is given |
| `physics.<name>.element_order` | `1` (the default when absent) or `2`: [element order](#element-order) |
| `mesh.element_size` | required |

A document with no load is refused before the solve: "physics.buckling: a buckling study needs a
load: give a traction, a gauge_pressure, a body_force_density or a thermal prestress
(stress_free_temperature with prescribed_temperature, inward_heat_flux, convection or
heat_source_density); each load factor multiplies them all" (`E-KEY-MISSING` at `physics.<name>`). A `mode_count` below 1 or above 100 is `E-DOMAIN` at its
path, and so is one above the free displacement components of the mesh, before the solve.
`prescribed_displacement`, `gravitational_acceleration`, `force`, `absolute_pressure` and `plane` are
refused by name as in `mechanics.elasticity3d`; E, ν and ρ on the physics entry are refused ("takes
it from materials.<m>"); `mass_density` in a material is not read. `linear_expansion_coefficient` on the physics entry is refused
("takes linear_expansion_coefficient from materials.<m> (a thermal prestress reads it there)").

## Thermal prestress

`stress_free_temperature` with at least one heat key gives a thermal prestress. The run solves the steady
heat exactly as [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#keys) does (the same keys, names,
checks and refusals; every region gives `thermal_conductivity` and `linear_expansion_coefficient`), then passes
the nodal temperature to the engine, whose prestress is the static solution of the mechanical loads together
with the thermal strain α (T − T₀). **A load factor λ multiplies every mechanical load and the temperature rise
T − T₀ together**: λ = 170 for a rise of 1 K means the body buckles at a rise of 170 K. The summary says so in
`load_factor_scope`. With a thermal prestress alone the factor is a critical temperature rise per unit of the
given one; with mechanical loads as well, both grow together.

The two halves come together. Before the slots are read: `stress_free_temperature` without a heat key is
refused at its path ("… a thermal prestress needs a temperature field besides stress_free_temperature …",
`E-CONTRACT`), and a heat key without `stress_free_temperature` at the heat key ("… needs
stress_free_temperature …", `E-KEY-MISSING`). A temperature equal to the stress-free one everywhere and no
mechanical load is refused by the engine as a zero prestress (`E-DOMAIN` at `physics.<name>`); cooling a
restrained body puts it in tension, which has no positive factor (`E-DOMAIN` at `mode_count`). The prestress is
solved on the buckling supports. The result adds `temperature` (K, per node) to `fields.npz` and
`stress_free_temperature`, the heat inputs, `minimum_temperature`, `maximum_temperature` and
`load_factor_scope` to the summary.

## Element order

`element_order: 2` solves the heat (when given) and the buckling on galerkin's ten-node `QuadraticMesh3D` of
the mesh, holding every vertex and edge node of a support's faces (as
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#element-order) does). The geometric stiffness is
integrated exactly for the quadratic prestress. The modes hold every ten-node dof (layout
`buckling3d-p2-node-regions-v1`, `tetrahedra` (T, 10)); the summary adds `element_order` and
`mesh.quadratic_nodes`. The size bound is the ten-node factored bound, 76,000 unknowns, since the eigensolve
factors. Absent or `1`, a document runs as before, to the bit.

At order 1 the run reports `W-P1-LOCKING` when a mode's linear tetrahedra are too stiff: the body then buckles below the load computed,
up to 3.9 times below in columns with one element through the thickness ([estimate and limits](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff)).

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
engine's sentence ("… no positive load factor up to s, the load at which the prestress reaches Young's modulus: …"; see [refusals](../galerkin/buckling3d.md#refusals)); a zero or
non-finite prestress is `E-DOMAIN` at `physics.<name>`; any other engine refusal is `E-CONTRACT` at
`physics.<name>` ("… the buckling solve failed: …").

## Results

The result format is `mechanics.buckling3d-result-v1`, layout `buckling3d-p1-node-regions-v1`
(`buckling3d-p2-node-regions-v1` at `element_order: 2`).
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

In these checks "the example" is on a linear 5 mm mesh, as when they were registered.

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

The thermal prestress and `element_order` were fixed before their implementation (2026-12-15) in
`tests/simcase/test_mechanics_buckling3d_thermal.py`, `tests/simcase/test_mechanics_buckling3d_p2_column.py`,
`tests/simcase/test_crosscheck_skfem_buckling3d_thermal.py` and the study
[`studies/buckling3d_thermal.py`](../../../studies/buckling3d_thermal.py). The thermal column is a 10 mm square steel
bar (α 12 ppm/K), stress free at 300 K, 301 K on both ends with the other faces insulated (T = 301 K exactly),
z0 fixed and z1 roller, so it buckles clamped–guided: ΔT_cr = π²b²/(12αL²) with Engesser's shear correction
(Cowper κ = 0.84967) gives λ_ref = 170.276 at L/b = 20 and 42.7695 at L/b = 40. Measured on Linux, 2026-12-15:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| BT0 | The example and the existing tests before and after the change; `element_order` absent and `1` | SHA-256 of load factors, modes, residuals identical | identical |
| BT1 | The thermal column (L/b 20, 5 mm) through `simcase.run` against `solve_steady_heat_3d` and `solve_linear_buckling_3d(temperature=…)` called directly, and the read-back, orders 1 and 2 | identical bytes | identical |
| BT2 | The thermal column, extrude route, `element_order: 2`: L/b 40 at 5 mm (test) and L/b 20 at 2.5 mm (study, 70,035 unknowns, 90 s) | \|λ₁/λ_ref − 1\| ≤ 1.0 % | −0.254 %; −0.612 % |
| BT3 | A rise of 2 K; 301/300 K against 351/350 K, orders 1 and 2 | λ halved within 1e-12; equal within 1e-9 | passes |
| BT4 | A nonuniform temperature (a source of 1e7 W/m³, ends at 300 K, stress free at 290 K) on the same 533-node mesh, against scikit-fem 12.0.2's own heat, prestress, K_σ and eigensolve (the reference values were stored before the change) | three lowest λ within 1e-8 relative | P1 ≤ 1.4e-10; P2 ≤ 7.0e-11 |
| BT5 | The example column at `element_order: 2`, 5 mm, against Engesser's clamped–free column | \|λ₁/λ_E − 1\| ≤ 1.0 % | +0.323 % (4.09982 against 4.08662) |
| BT6 | The two halves alone; a region without `thermal_conductivity` or `linear_expansion_coefficient`; `element_order` 3; a P2 mesh over the bound; no load at all; no rise; cooling | code and path, before any solve | all |

Recorded, not gated (the BT2 ladder at L/b 20): the second factor (the other lateral direction) is within 1.4e-5 of
the first at `element_order: 2`; linear tetrahedra lock, at +69.8 %, +37.2 % and +18.4 % above λ_ref at 5, 3.33 and
2.5 mm, against −0.595 %, −0.627 % and −0.612 % for ten-node tetrahedra. The ten-node values sit below the
reference by about the unmodelled restraint of the lateral Poisson expansion at the fixed base.

Each injected fault was checked against these gates: the rise doubled before the engine (caught by BT2 and BT4),
ten-node buckling given the vertex temperatures only (BT4), ten-node supports on the vertices only (BT1, BT2, BT4,
BT5). **The mechanical loads dropped when a thermal prestress is given failed none of them** (registered, not met:
no registered gate combines the two). A check added after that result (post hoc) runs the BT4 column with a 1 K
rise and a body force of −1e7 N/m³ along z together against scikit-fem: within 1.5e-10 (P1) and 8.0e-11 (P2), and it
catches that fault.

## Limitations

- **Linear tetrahedra lock in bending, so the load factors of slender members come out high.** On the
  example column at `element_order: 1` (slenderness of the fixed-free column about 69) against the Euler load
  π²EI/(4L²) (λ = 4.1123 at 100 MPa), the first load factor on the extrude route is (recorded, not
  gated):

  | `element_size` | Nodes | Tetrahedra | First load factor | Above Euler |
  |---|---|---|---|---|
  | 10 mm | 273 | 960 | 7.1041 | +72.8 % |
  | 5 mm | 1,681 | 7,680 | 4.9101 | +19.4 % |
  | 2.5 mm | 11,745 | 61,440 | 4.3117 | +4.85 % |

  Refine through the thickness until the first factor stops falling before trusting it, or use
  `element_order: 2`, as the example does: the same column is 0.32 % above the shear-corrected column at 5 mm
  (BT5) and 0.52 % above it at the example's 10 mm.
- A thermal prestress is one-way and steady: constant, temperature-independent materials, no thermal
  buckling of a transient state ([`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md)
  gives a stress history, not its buckling).
- Supports hold their components at zero; the prestress is solved on the same supports. Only the
  lowest positive load factors; a negative factor is a positive one of the reversed loads and is not
  listed. Small strain, constant isotropic materials, bonded at every interface; no imperfections or
  post-buckling path.
- The size bound is 100,000 displacement unknowns, as for `mechanics.modes3d`: the solve factorizes
  the stiffness (76,000 at `element_order: 2`).
- Headless only: Studio's validate answers it, Studio's mesh and run refuse it as they refuse
  `mechanics.modes3d`, and the results are not exported to other formats.
