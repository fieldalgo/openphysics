# Steady Joule heating on a 3D component (`joule.steady3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/joule_steady3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](joule3d_tutorial.md).

`joule.steady3d` solves steady DC conduction, −∇·(σ∇V) = 0, and then steady heat conduction,
−∇·(k∇T) = J·E, on one `3d` component of a version 1 geometry block, in format 0.3 documents.
The Joule power density J·E of each tetrahedron heats the heat solve. With constant σ the coupling
is one-way; with a `linear_resistivity` model σ(T) the two solves are iterated
([temperature-dependent conductivity](#temperature-dependent-conductivity)). The geometry, the mesh routes and the boundary names
are those of [`thermal.steady3d`](thermal_steady3d.md); the electric keys are those of
[`joule.steady2d`](electric_joule.md#material-regions-steady-joule-heating). The solves are
[`galerkin.solve_steady_electric_3d`](../galerkin/electric_steady3d.md) and
`galerkin.solve_steady_heat_3d` on the same mesh. Studio's 3D view draws and meshes its geometry but does
not run it. The conduction alone, with no heat solve, is [`electric.steady3d`](electric_steady3d.md).

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Copper via through a slab (3D Joule)",
  "materials": {
    "slab": {"electrical_conductivity": "1 S/m", "thermal_conductivity": "1 W/(m K)"},
    "copper": {"electrical_conductivity": "100 S/m", "thermal_conductivity": "100 W/(m K)"}
  },
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": -1, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 1},
    "background": {"material": "slab"},
    "features": [{"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3,
                  "zmin": 0, "zmax": 1, "material": "copper"}]}}},
  "physics": {"joule": {
    "type": "joule.steady3d",
    "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
    "prescribed_temperature": {"z0": "300 K"},
    "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}}},
  "mesh": {"element_size": "0.1 m"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via3d.json"))
result.electric_potential, result.temperature     # per node, V and K
result.inward_current                             # {"z0": A, "z1": A}, positive into the model
result.balance()["resistance"]                    # ohm, with two fixed-potential keys
result.save("out/")                               # summary.json, fields.npz, model.json, log.txt
```

`simcase.build_joule3d_mesh(document)` makes the mesh the kind solves on (the mesh of
`build_thermal3d_mesh`, bit for bit), and `simcase.solve_joule3d(doc, mesh)` solves on it or
on its `mesh3d_from_arrays` read-back and returns the result `simcase.run` returns, bit for
bit, with no mesh time ([on an existing mesh](thermal_steady3d.md#on-an-existing-mesh)).

## Keys

| Key | Meaning |
|---|---|
| `physics.<name>.prescribed_electric_potential` | `{boundary name: potential}` in V. Required: at least one. |
| `physics.<name>.prescribed_temperature` | `{boundary name: temperature}` in K |
| `physics.<name>.inward_heat_flux` | `{boundary name: flux}` in W/m², positive into the model |
| `physics.<name>.convection` | `{boundary name: {"heat_transfer_coefficient", "ambient_temperature"}}` |
| `materials.<m>.electrical_conductivity` | one constant value in S/m, more than zero, for every region whose material is `m`; or a `linear_resistivity` model ([below](#temperature-dependent-conductivity)); or a physmat sigma(T) table, `"physmat:copper_vs_temperature"` (read as in [`joule.temperature2d`](electric_joule.md), 1/sigma linear, not extrapolated) |
| `physics.<name>.initial_temperature` | K, where the Picard iteration starts; required with a conductivity model and taken only then |
| `physics.<name>.iteration` | `temperature_tolerance` (required), `relative_tolerance` (1e-10), `iteration_limit` (100), `relaxation_factor` (0.5, in (0, 1]; Picard only), `method` (`"picard"` by default, or `"newton"`); required with a conductivity model and taken only then |
| `physics.<name>.preconditioner` | `"diagonal"` or `"amg"`: solve a large model by iteration, whatever its shape. [Below](#large-models-by-iteration) |
| `materials.<m>.thermal_conductivity` | in W/(m K), for every region whose material is `m` |
| `physics.<name>.accept` | `{code: reason}`: acknowledges the `W-SOURCE-RESOLUTION`, `W-CONDUCTIVITY-RESOLUTION`, `W-CONTACT-WITHOUT-AREA`, `W-CURRENT-RESOLUTION` and `W-THERMAL-RUNAWAY` warnings of the run, so that `run --strict` passes them |
| `mesh.element_size` | required, as for `thermal.steady3d` |

A boundary name is what `thermal.steady3d` takes for `prescribed_temperature` on the route:
a tag on the extrude route; a tag, a named boundary selection, a provenance name or a feature
id on the meshloom route; a tag, an exterior part or a feature id on the builder route. Every
outer face without a fixed potential is electrically insulating, and every outer face without
a heat condition is thermally insulated; each default tag left unnamed is reported as
`I-DEFAULT-BOUNDARY`, once for the electric solve and once for the heat solve. The heat solve
needs a prescribed temperature or a positive convection coefficient. The mesh's diagnostics are
those of [`thermal.steady3d`](thermal_steady3d.md#keys), `I-THIN-LAYER` on the meshloom and extrude routes included.

Refused, in words, with a code and a path:

| Case | Code, path | Words |
|---|---|---|
| a fixed potential on an inner face | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential.<name>` | `Fixed potential needs an outer face; via.z1 is inside.` |
| two fixed-potential names whose faces share a node (checked on the mesh, at the run) | `E-CONTRACT`, the second name | `physics.<n>.prescribed_electric_potential.left: z0 and left share nodes; choose faces that do not touch.` |
| a material without `electrical_conductivity` | `E-PROPERTY-MISSING`, `materials.<m>.electrical_conductivity` | `Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).` |
| a group of connected tetrahedra with no fixed potential (at the run) | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential` | `physics.<n>.prescribed_electric_potential: the connected group of regions via has no fixed potential.` |
| a separate body with no fixed temperature and no convection with a positive coefficient (on the mesh, before any solve) | `E-CONTRACT`, `physics.<n>.prescribed_temperature` | `physics.<n>.prescribed_temperature: b is a separate body with no fixed temperature and no convection, so its temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it by a face to a body that has one.` (the words of the thermal-stress kind; several bodies are named in one message) |
| `heat_source_density` | `E-CONTRACT`, `physics.<n>.heat_source_density` | a Joule document is heated by its current only |
| a heat flux or convection name on faces, all or some, that a fixed temperature holds, under that name or another (checked on the mesh, at the run, before two names on one face) | `E-CONTRACT`, `physics.<n>.<inward_heat_flux or convection>.<name>` | `<path>: domain.z1 names faces that z1 holds at a fixed temperature; a heat flux cannot act on a fully prescribed-temperature face` |

The held refusal names the first fixed-temperature name, in document order, that holds one of the
faces.
The shared refusal names the first name read before it, heat-flux names in document order and then
convection names, so a document that lists convection first still gets the flux name.

Also refused: two `inward_heat_flux` or `convection` names on one face (`E-CONTRACT`, the same words as [3D transient heat](thermal_transient3d.md#keys), from the same checks),
`electrical_conductivity` or `thermal_conductivity` on the physics entry,
`inward_current_density` and `inward_current` (not taken yet), `outward_heat_flux`, a `2d`
component, any study other than `{"type": "single"}` and `results.plots`.

A solve that cannot use the document's values is refused at `physics.<n>`. With `E-DOMAIN`, in the
words of its class, when galerkin's sentence says
- a value must be finite and positive (`the joule.steady3d solve needs a finite positive value here
  (electrical_conductivity['…'] must be a finite positive number); check the material values.`);
- the values go beyond the floating-point range (`the joule.steady3d solve goes beyond the
  floating-point range with these values (electric solution or Joule power exceeds floating-point
  range); check the material and boundary values for very large or very small numbers.`);
- a balance was not met (`the joule.steady3d solve does not balance within its tolerance with these
  values (electric solve failed discrete power balance); check the material and boundary values for
  numbers far apart in size.`).

With `E-CONTRACT` for any other refusal of the solve (`physics.<n>: the joule.steady3d solve cannot
use these inputs (<galerkin's sentence>).`). A flux or convection name whose every face has its three nodes fixed through neighbouring
fixed faces (a side face of a bar one cell long) is refused this way (`E-CONTRACT`). A name with only
some such faces (a corner triangle where two fixed faces meet it) is solved: those faces enter the
reactions.

Equal fixed potentials are a valid problem with a trivial answer: the run solves with no current
and no Joule heat, and reports `I-NO-CURRENT` at `physics.<n>.prescribed_electric_potential`
(`Every fixed potential is 1 V: no current flows and nothing is heated.`). Both Joule 3D kinds
take it the same way, so a voltage sweep through zero runs.

## Temperature-dependent conductivity

A material may give `electrical_conductivity` as the `linear_resistivity` model of
[`joule.temperature2d`](electric_joule.md): σ(T) = σ0 / (1 + α (T − T0)), with the same keys and
checks (`reference_resistivity` refused by name, positivity over `valid.temperature`). The document
then needs `initial_temperature` and `iteration` (keys above), and the run solves with
[`galerkin.solve_steady_temperature_joule_heat_3d`](../galerkin/steady_joule_heat3d.md): relaxed
Picard iteration, σ on each tetrahedron's mean nodal temperature, stopped when
|H(T_i) − T_i| ≤ `temperature_tolerance` + `relative_tolerance` max(|T_i|, |H(T_i)|) at every node and
the largest relative σ change is at most `relative_tolerance` (the stopping test of
`joule.temperature2d`). The result holds the electric solve at σ(T_i) and the heat H(T_i).
`iteration.method: "newton"` solves the same equations by
[Newton's method](../galerkin/steady_joule_heat3d.md#newton-method) (as `joule.temperature2d` does): the
same stopping test, so the same bounds and accuracy, usually in a few states; it takes no
`relaxation_factor` (an authored one is refused by name, and the default is not reported). A Newton
summary adds `"iteration_method": "newton"` before `iterations`, one record per accepted state; a Picard
summary is unchanged. A document whose conductivities are all constant
runs as before and its result is unchanged byte for byte (measured against main on four documents).

Refused (2026-12-07), with a conductivity model:

| Case | Code, path |
|---|---|
| no `iteration` / no `initial_temperature` | `E-KEY-MISSING`, `physics.<n>.iteration` / `physics.<n>.initial_temperature` |
| `iteration` or `initial_temperature` with constant conductivities only | `E-CONTRACT` at that key |
| an initial, fixed or ambient temperature outside a model's `valid.temperature` | `E-OUTSIDE-VALID` at that value |
| a trial temperature of the iteration outside a model's range | `E-OUTSIDE-VALID`, `materials.<m>.electrical_conductivity.valid.temperature` (`In Picard iteration 1 the temperature of material cu reached 350 K, outside the conductivity model's valid range [250, 320] K; …`) |
| `iteration.relaxation_factor` above 1 | `E-DOMAIN` at it |
| `iteration.method` other than `"picard"` or `"newton"` | refused at it |
| `iteration.relaxation_factor` written with `method: "newton"` | `E-CONTRACT` at it |
| no convergence within `iteration_limit` | galerkin's `JouleConvergenceError` with its records, as `joule.temperature2d` raises it |

The fixed and ambient temperatures are checked against every model's range, not only the regions
they touch (as `joule.temperature2d`'s one rectangle does).

**Validation** (pre-registered 2026-12-07, `tests/simcase/test_joule_steady3d_temperature.py`). With one
material, both electrodes held at T0 = the reference temperature and every other face insulated,
the Kohlrausch relation (k/σ0)(θ + αθ²/2) = φ (V − φ)/2, θ = T − T0, holds at every point of any shape.
A bar 1 × 1 × 10 mm, k = 400 W/(m K), σ0 = 5.8e7 S/m, α = 0.004 1/K, V for θ_max = 50 K:

| Gate | Threshold | Measured | |
|---|---|---|---|
| G-K1 extrude route, h = 1.25, 0.625, 0.3125 mm | max \|θ_h − θ_K(φ_h)\| ≤ 1e-3 θ_max at the finest h, order ≥ 1.8 | 4.1e-5; orders 1.98, 2.01 | passed |
| G-K2 extrude route, the current against A/L ∫σ(T(φ))dφ | ≤ 1e-3, order ≥ 1.8 | 1.2e-4; orders 2.00, 2.00 | passed |
| G-K1 meshloom route (a box) | as G-K1 | 8.6e-4; orders 1.49, 1.91 | **registered, not met: 1.49 < 1.8** (first order; not asserted) |
| G-K2 meshloom route | as G-K2 | 9.0e-5; orders 1.32, 1.81 | **registered, not met: 1.32 < 1.8** (first order; not asserted) |
| G-K3 a 4 × 4 × 2 mm block with a void hole, h = 0.5, 0.25 mm | decreasing; ≤ 5e-3 θ_max at 0.25 mm | 1.6e-2, 6.92e-3 | **registered, not met: 6.92e-3 > 5e-3** (not asserted) |
| G-2D against `joule.temperature2d` (10 × 1 mm, 64 × 8) | current and θ_max ≤ 2e-3 | 9.4e-5, 3.4e-5 | passed |
| G-α0 α = 0 against constant σ | V and T ≤ 1e-12; ≤ 2 iterations | equal exactly; 2 Picard iterations, at first 32 (relaxation 0.5) | passed, the iterations since 2026-12-24 |
| G-reg constant σ unchanged | byte for byte | four documents identical; the existing Joule tests pass | passed |

The tests run the passing gates at their thresholds; the failures are recorded here, not tested.
G-α0's iteration count is a Picard criterion: it was registered and measured with the Picard iteration
(`relaxation_factor` 0.5). At first each iteration halved the start's 50 K defect. Since 2026-12-24 a conductivity that
does not change between T and H(T) is not relaxed, and the count is 2 at any `relaxation_factor`; a conductivity that
changes gives the same results and iterations as before, bit for bit.
Observed after the results, not gates: G-K3 at h = 0.125 mm gives 2.9e-3. On
the meshloom route the first pair (h = 1.25 mm on a 1 mm cross-section) looks pre-asymptotic (a guess).

**Newton** (pre-registered 2026-12-07 after the Picard results above were seen;
`tests/simcase/test_joule_steady3d_newton.py`
and [the engine's tests](../galerkin/steady_joule_heat3d.md#validation)). Newton solves the same discrete
equations, so its accuracy is inherited from the Picard results through the agreement gate, the
verdicts above included: the gates that failed for Picard fail for Newton as well.

| Gate | Threshold | Measured | |
|---|---|---|---|
| N-P Newton against Picard (both 1e-9 K, 1e-12): G-K1 extrude 0.3125 mm, meshloom 0.3125 mm, G-K3 0.25 mm | ≤ 1e-7 K | 3.6e-12, 3.9e-12, 3.4e-12 K (Picard's observed contraction 0.498, 0.497, 0.496); 4 states against 36 | passed |
| N-Q exact dσ/dT, G-K1 extrude finest and G-K3 0.25 mm | order ≥ 1.8 over the last three states above 2.2e-13; last ratio ≤ 1e-2 | defects 0.18, 1.3e-3, 1.3e-7, 1.1e-15 and 0.18, 1.3e-3, 1.3e-7, 1.3e-15; orders 1.84, 1.85 | passed |
| N-α0 α = 0 against constant σ | ≤ 1e-12; ≤ 2 states | equal; 2 states | passed |

Report only (not gates): the Picard validation's analytic gates measured with Newton give the same numbers (G-K1 extrude 6.6e-4,
1.7e-4, 4.1e-5; meshloom 9.1e-3, 3.2e-3, 8.6e-4, orders 1.49, 1.91; G-K2 meshloom orders 1.32, 1.81; G-K3
1.6e-2, 6.9e-3). Strong feedback at 2 V and 3 V of the bar (h 0.625 mm, valid range widened to 2000 K):
Newton 5 states, Picard 31 and 32 iterations, the same maximum temperature (465.3 K, 606.8 K).

## Large models by iteration

An electric system of more than 10,000 free potentials is solved by galerkin's
[accepted iteration](../galerkin/electric_steady3d.md#solving-by-iteration), and factorized when the iteration is not accepted or its result
fails the power balance. Without `preconditioner` this holds only where the factorization would take longer, which galerkin
[counts on the mesh](../galerkin/electric_steady3d.md#solving-by-iteration): a sheet or a wire, coiled or folded too, and a problem of many terminals are
factorized, faster than they are iterated. Their memory is then that of the factorization. With
`"diagonal"` or `"amg"` the shape is not looked at. The heat solve takes the key too, as in
[`thermal.steady3d`](thermal_steady3d.md#large-models-and-the-amg-preconditioner). `"amg"` needs the optional PyAMG
(`galerkin[amg]`); without it the document is refused before meshing.

A 10 mm cube of two metals, on one thread of a 4-core Linux x86-64 machine: the document with its files at 73,955 nodes (three runs each),
and the electric solve alone at the larger sizes (one run each):

| Nodes | Factorized | `"diagonal"` | `"amg"` |
|---|---|---|---|
| 73,955 | 21 to 23 s, 1.1 GiB | 9 to 11 s, 0.35 GiB | 9 s, 0.4 GiB |
| 215,475, electric solve | 119 s | 11 s | 8 s |
| 565,794 with a film 0.02 mm thin, electric solve | not run | 163 s | 49 s |

The summary of a document that gives the key says in `solver` what was `requested` and, for the `electric` and the `heat` solve, the
`preconditioner` its iteration used (null when it was factorized without one), `iterations` and `factorized`; with a conductivity model, of
the last pass. A document without the key has no `solver`; when its electric system was iterated, `log.txt` says so in the line "electric solve: 1155
iteration(s), preconditioner diagonal". The steps of `method: "newton"` are factorized, with their electric solves, and do not take the key. Neither does
`joule.transient3d`, whose electric solves follow the rule of a document without it, each interval and pass by itself.

Until 2026-12-31 a document without the key was factorized at every size. Large ones now answer differently by rounding: at most 2e-12 of
the largest value in every field of the 16 that were compared, with the same number of Picard passes.

## Results

`summary.json` has `result_format` `joule.steady3d-result-v2` (v1 before shared edges were split; [3D steady heat](thermal_steady3d.md#heat-rate-per-fixed-temperature-name)) and `field_layout`
`joule3d-p1-node-tet-regions-v1`, with the shared envelope of format 0.3 results, `mesh_route`,
the regions (material, tetrahedra, volume, `electrical_conductivity`, `thermal_conductivity`),
the materials, the boundary values as given, and `balance`, in value objects. With a conductivity
model a region's `electrical_conductivity` is the record (SI) and the summary adds `iterations`, one
record per Picard iteration or accepted Newton state (`iteration_count`, `temperature_change`,
`relative_electrical_conductivity_change`, `minimum_temperature`, `maximum_temperature`,
`joule_power`, `inward_electric_power`), and `fields.npz` adds `evaluation_temperature` (N,) K, the
T_i σ was evaluated at:

| Key | Unit | Meaning |
|---|---|---|
| `inward_current` | A | per fixed-potential name, positive into the model |
| `current_imbalance` | A | the sum of `inward_current` |
| `potential_difference`, `resistance` | V, Ω | with exactly two fixed-potential names only: ΔV = V(first) − V(second) in document order, R = ΔV / `inward_current`(first), left out when the two potentials are equal (no current flows) or that current is zero (an open circuit: the two names on bodies that do not touch) |
| `inward_electric_power` | W | Σ V_k I_k, the power the terminals supply |
| `joule_power` | W | ∫ J·E dV over the tetrahedra |
| `electric_power_imbalance` | W | `inward_electric_power` − `joule_power` |
| `generated_heat_rate` | W | the nodal Joule load the heat solve received |
| `outward_reaction_heat_rate`, `outward_convective_heat_rate`, `applied_heat_rate` | W | out through fixed temperatures, out by convection, in by `inward_heat_flux` |
| `outward_heat_rate`, `heat_rate_imbalance`, `relative_conservation_residual` | W, W, 1 | reaction + convective − applied; minus `generated_heat_rate`; galerkin's normalized balance (it can exceed 1e-10 on a large mesh: [the rounding floor](../galerkin/thermal3d.md)) |
| `reaction_heat_rate_by_boundary` | W | per `prescribed_temperature` name, as in [`thermal.steady3d`](thermal_steady3d.md#heat-rate-per-fixed-temperature-name) (the same rule; measured there) |
| `minimum_temperature`, `maximum_temperature`, `minimum_electric_potential`, `maximum_electric_potential` | K, V | extremes over the nodes |

`fields.npz` holds:

| Array | Shape | Unit | Location |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | nodes |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | — | tetrahedra |
| `electric_potential` | (N,) | V | nodes |
| `electric_field`, `current_density` | (T, 3) | V/m, A/m² | tetrahedron centroids |
| `electrical_conductivity`, `joule_power_density` | (T,) | S/m, W/m³ | tetrahedron centroids |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | fixed-potential nodes |
| `temperature` | (N,) | K | nodes |
| `heat_flux` | (T, 3) | W/m² | tetrahedron centroids |
| `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`, `outward_convective_heat_rate` | (N,) | W | nodes |
| `thermal_prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | fixed-temperature nodes |

`simcase export` does not take this layout yet (refused as an unsupported layout); read `fields.npz`.

## Validation

Pre-registered checks JH1 to JH6 (`tests/simcase/test_joule_steady3d.py`), measured on Linux
x86-64 with the pinned environment (2026-11-29). The measured column is an observation; each
check's gate is its threshold:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| JH1 bit identity | the document above (card 2 as a Joule document, builder route, 23,427 tetrahedra) through `simcase.run`, against `solve_steady_electric_3d` + `solve_steady_heat_3d` called directly; and `solve_joule3d` on the `mesh3d_from_arrays` read-back | the same SHA-256 of V, J·E, T, the terminal currents and the reaction heat rate | the same, on both |
| JH2 three layers in series | σ = 1, 0.01, 0.5 S/m, 1, 0.5, 1 mm thick, 1 V across `z0`–`z1`, extrude route, h = 0.8 and 0.4 mm | max nodal \|V_h − V\| ≤ 1e-10 V against the piecewise-linear potential; I against ΔV / Σ d_i/(σ_i A) ≤ 1e-9 relative | passed at both sizes |
| JH3a one shared assembly | card 2, σ_via = 100, σ_slab = 1 S/m, 1 V, against `thermal.steady3d` with k = σ and ΔT = 1 K on the same mesh | ≤ 1e-10 relative | V against T − 300 K: 2.8e-14 (relative to 1 V); I against the heat rate: 0 (31.7514735245815 A and W) |
| JH3b parallel formula | the same current against ΔV/L (σ_via πr² + σ_slab (A − πr²)) = 31.99 A | e_I ≤ 1e-2 at h = 0.1 m | 7.5e-3 (31.75 A; the faceted via; guarded at 1 %) |
| JH4 powered bar | 0.05 × 0.05 × 0.2 m along z, 2 V, σ = 10 S/m, k = 2 W/(m K), `z0` at 300 K, `z1` convecting at h = 20 W/(m² K) to 300 K ([reference](../galerkin/electrothermomechanical_3d.md#independent-reference)); h = 0.02, 0.01, 0.005 m | I = 0.25 A and P = 0.5 W ≤ 1e-9 relative; max nodal temperature error over the largest rise ≤ 2 % at the finest size, decreasing | I and P passed at all three sizes; 2.0e-3, 5.9e-4, 1.8e-4 (guarded at 1 %) |
| JH5 power balance | the three bars and card 2 | Σ V_k I_k, ∫ J·E dV, generated heat and outward heat agree ≤ 1e-9 relative | largest spread 1.8e-13 (the finest bar), an observation under the asserted bound |
| JH6 refusals | the four refusals above and a Joule document with its own heat source | the words, code and path | 5/5 |

An insulator next to a conductor. Each terminal's current comes from a solve with the datum at
that terminal (galerkin, 2026-11-29), so the current stays exact where the potentials of a good
conductor cannot resolve its own drop. The datum terminal is the one holding the lowest-numbered
fixed-potential node, not a choice of the user (a test renumbers the nodes and checks that the
datum follows).

Gated to 1e14, by test (pre-registered): the current at each terminal within 1e-12 of the series
formula and the electric power balance within 1e-10, at conductivity ratios 1e7, 1e10 and 1e14 on
every geometry below, the rod also at 1e5 and 1e6. 1e14 is the limit of what is checked, not a
physical limit.

Measured beyond, an observation (Linux x86-64, two processor settings, 2026-12-24): the three-layer stack at h = 0.8, 0.5 and 0.4 mm and the
two-layer rod (10 S/m and an oxide, 0.1 m each) with the oxide at either end, at every ratio from 1e14 to 1e29 in steps of ten. All run, and each
terminal's current is within 1e-12 of the series formula. The rod with the oxide away from the datum terminal runs at 1e100 too; the others
were refused at 1e60, and some at 1e30; since 2026-12-25 the stack at 0.8 mm and the other rod run at 1e60 too. Until 2026-12-24 the power balance refused them from 1e19 to 1e21 on. A solution that it
refuses is now [corrected from its potential differences](../galerkin/electric_steady3d.md#conductors-that-no-terminal-touches).

A conductor that no terminal touches is solved at any ratio (checked to 1e300). A failed balance is refused at `physics.<n>`
in the words of its class above (`E-DOMAIN`, `… does not balance within its tolerance with these
values (electric solve failed discrete power balance); …`). The tests check that the stack runs
at core 1e-2 to 1e-10 and at 1e-22 S/m with the current within 1e-12 of the series formula; that a uniform
1e-12 S/m stack, about 4e-14 W of Joule heat near 300 K, runs with its power balance within the
JH5 bound, measured 3.3e-15; through `joule.transient3d`, that the rod runs at a ratio of 1e21; and that a box of 1e20 S/m that no
terminal touches runs in both, with the current of one of 1e12 S/m (refused until 2026-12-25).

## Limits

- A refusal of the solve quotes galerkin's sentence as galerkin gives it. That sentence may name
  the solver's arguments and regions rather than the document's paths and materials (for example
  `electrical_conductivity['background']` for the material of the component's background).
- The heat stage above 10,000 free temperature unknowns is solved by the iteration of
  [3D steady heat](thermal_steady3d.md#limits), with the direct solve when it is not accepted; the
  electric stage does the same, but for a body that is [quicker to factorize](#large-models-by-iteration).
- σ(T) is the `linear_resistivity` model or a physmat table (`"physmat:<record>"`) only, by Picard or Newton; thermal conductivity is
  constant. On the meshloom route and around a hole the measured order is below the registered 1.8
  (Validation above).
- No terminal current or current density input: every outer face without a fixed potential
  is insulating. A fixed potential needs a group of faces that touches no other.
- **Coarse meshes** warn with `W-SOURCE-RESOLUTION` and `W-CONDUCTIVITY-RESOLUTION`
  ([when and how well](electric_joule.md#meshes-too-coarse-for-the-heat-of-the-current)), and with `W-CURRENT-RESOLUTION` where
  [the current turns too fast for them](electric_steady3d.md#a-mesh-too-coarse-for-the-current).
- **Conductors that meet along an edge or at a point only** let a current through that depends on the mesh;
  `W-CONTACT-WITHOUT-AREA` [tells of it](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point), and [of heat](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point) that passes so.
- **No steady state**: a voltage beyond thermal runaway can still return an answer on a coarse mesh; `W-THERMAL-RUNAWAY`
  [tells of it](electric_joule.md#no-steady-state-thermal-runaway).
- **An insulator next to a conductor**: conductivity ratios up to 1e14 are checked to run with
  the series current (see the measurement above; the stack and the rod run beyond, to 1e18 to
  1e23 by geometry and mesh). Above that the run can fail galerkin's electric power balance and is
  refused (`E-DOMAIN`, the words above). Give an insulating region a conductivity within 1e14 of
  its neighbours (a void region in series leaves no conducting path).
- The meshloom and builder routes are experimental, as for `thermal.steady3d`. Studio's 3D view
  draws and meshes the geometry but does not run the kind, and `simcase export` refuses the layout.

[Published problems as documents](published_problems.md) compares this page's documents with published values.
