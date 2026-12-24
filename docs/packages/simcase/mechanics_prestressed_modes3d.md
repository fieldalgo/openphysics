# Natural frequencies of a 3D component under static load (`mechanics.prestressed_modes3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_prestressed_modes3d.md)

[Documentation home](../../README.md)

`mechanics.prestressed_modes3d` finds the lowest natural frequencies and mode shapes of one supported `3d`
component that carries the stress of static loads: a bolt under tension, a plate pressed by its frame, a warm bar
between rigid walls. Tension raises bending frequencies, compression lowers them, and the lowest one reaches zero
at the buckling load. [`galerkin.prestressed_modes3d.solve_prestressed_modes_3d`](../galerkin/prestressed_modes3d.md)
holds the method and its limits. Geometry, mesh routes, boundary names, loads and the thermal prestress are those of
[`mechanics.buckling3d`](mechanics_buckling3d.md). [Studio](studio_3d.md#natural-frequencies-under-load)
runs this type on its 3D page.
The response of the same body to harmonic loads is
[`mechanics.prestressed_harmonic3d`](mechanics_prestressed_harmonic3d.md).

The example [`prestressed_modes_tension_bar.json`](../../../examples/simcase/prestressed_modes_tension_bar.json) is a
10 × 10 × 200 mm steel bar pulled at 100 MPa and then held at both ends:

```json
{
  "openphysics": "0.3",
  "name": "Steel bar, pulled and then held at both ends",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 200},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "bar", "thickness": 200, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"bar": {
    "type": "mechanics.prestressed_modes3d",
    "supports": {"z0": "fixed", "z1": "fixed"},
    "prestress_supports": {"z0": "fixed"},
    "traction": {"z1": ["0 Pa", "0 Pa", "100 MPa"]},
    "mode_count": 4,
    "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

```sh
python -m simcase run examples/simcase/prestressed_modes_tension_bar.json -o bar
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/prestressed_modes_tension_bar.json"))
result.frequency                        # (4,) Hz: 1322.5, 1322.5, 3520.3, 3520.3
result.mass_normalized_displacement     # (4, N, 3), 1/kg^(1/2)
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in [`mechanics.modes3d`](mechanics_modes3d.md) |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`, what holds the vibrating body; this key or the next is required |
| `physics.<name>.prescribed_displacement` | [single components](mechanics_modes3d.md#holding-single-components) that hold the vibrating body, such as `{"x0": {"y": "0 mm"}}`; only the value 0 |
| `physics.<name>.prestress_supports`, `.prestress_displacement` | what holds the body in the static solve: whole faces, and single components. With neither, the static solve has the supports of the vibration. With either, the two together **replace** those and add nothing to them |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | the static loads, as in `mechanics.buckling3d` |
| `physics.<name>.stress_free_temperature` and the heat keys `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | a [thermal prestress](mechanics_buckling3d.md#thermal-prestress): the steady heat is solved first. They come together |
| `materials.<m>.thermal_conductivity`, `.linear_expansion_coefficient` | required for every region with a thermal prestress |
| `physics.<name>.mode_count` | required: how many of the lowest modes, 1 to 100 |
| `physics.<name>.element_order` | required: `1` (four-node tetrahedra) or `2` (ten-node tetrahedra) |
| `physics.<name>.accept` | `{"W-PRESTRESS-UNSTABLE": "reason"}` or `W-PRESTRESS-SUPPORT-RELEASED`: acknowledges a warning below; `W-P1-LOCKING` and `W-P2-THIN-PLATE`, of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending), likewise |
| `mesh.element_size` | required |

At least one load is required, mechanical or thermal; without one use `mechanics.modes3d`.

**`element_order` has no default.** Linear tetrahedra lock in bending and give frequencies that are too high; use `2`
for slender or thin parts.

**Two sets of supports.** A bar pulled by a load on its end cannot be held axially at that end while it is pulled, but it
may be held there when it vibrates. Loads are therefore checked against the static supports: a load on a face that only
`supports` holds is accepted, and one on a component that the static supports hold is refused. Each set alone must
prevent every rigid motion.

Two warnings concern the difference between the two sets. With `--strict` an unacknowledged one gives exit code 3.

- **`W-PRESTRESS-UNSTABLE`: the loads already buckle the body on the static supports.** The linear static stress is then
  not a state that the body can keep, and the frequencies belong to no real one. The example's bar pressed at 600 MPa
  gives 1023 Hz, but as the cantilever that the static solve holds it buckles at 103 MPa. The summary's
  `unstable_static_modes` counts the unstable modes. A `mechanics.buckling3d` document whose `supports` are the static ones
  gives the load at which this starts.
- **`W-PRESTRESS-SUPPORT-RELEASED`: the static solve holds something that the vibration does not.** It names the faces and
  the components: `x`, `y`, `z`, or `normal` and `tangential` where one side is only a word. The static solution has
  a reaction there, and the answer holds only if that reaction stays on as a constant load when the hold is let go. A bar
  warmed between two walls and then freed at one of them has lost its stress, unless something keeps pushing with the
  wall's force. The comparison goes by the name of the face: a component of an edge that another face still holds is
  named too. When a face is a roller in one solve and has components in the other, the warning comes with the mesh, not
  with `validate`.

### A bar on two pinned ends

`{"x0": {"y": "0 mm", "z": "0 mm"}}` holds an end across the bar and lets it turn. With both ends held like that the bar
slides along its axis, and the document is refused with the name of that motion. Holding x on an end face would stop
that end from turning. So solve **half of the length** and hold x on the middle face:

```json
"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}, "x1": {"x": "0 mm"}}
```

**This model has only the modes that are symmetric about the middle.** The second, fourth, … bending frequencies of the
whole bar are missing from the result, and nothing in the list of frequencies shows the gap. The static load must be symmetric about
the middle too: half a model cannot hold any other load.

**What the load changed.** The result holds the loaded frequencies only. Run the same document with
`"body_force_density": ["0 N/m^3", "0 N/m^3", "0 N/m^3"]` as its only load for the unloaded ones (1284.5 Hz in the
example). At `element_order: 1` `mechanics.modes3d` gives the same; it has linear tetrahedra only, so do not compare it
with a result of `element_order: 2`.

Loads at or above the buckling load are refused after the solve (`E-DOMAIN` at `physics.<name>`): an undamped frequency
does not exist there. `mechanics.buckling3d` with the same loads and supports gives the buckling load. Where the engine
cannot tell a buckling load from a numerically singular stiffness, the message names both.

`excitation_direction`, `rotation`, `gravitational_acceleration`, `prescribed_displacement`, `force`,
`absolute_pressure` and `plane` are refused by name.

## Results

The result format is `mechanics.prestressed_modes3d-result-v1`, layout `prestressed-modes3d-p1-node-regions-v1`
(`…-p2-node-regions-v1` at `element_order: 2`). `fields.npz` holds the mesh, `frequency` (modes,),
`mass_normalized_displacement` (modes, nodes, 3), `relative_residual` (modes,), the components held in the vibration
(`prescribed_node_ids`, `prescribed_components`) and in the static solve (`prestress_prescribed_…`), and `temperature`
with a thermal prestress. At `element_order: 2` the nodal arrays are on the ten-node mesh.

`summary.json` has the envelope, field maps, route, regions, materials and mesh of the 3D mechanics types, both sets of
supports, the loads as given (SI), `element_order`, `modes` (index, frequency, residual), `maximum_relative_residual`,
`close_pairs` (consecutive modes within 1e-4, whose shapes are any basis of their space), `unstable_static_modes` and `unloaded_frequencies`, the
note above.

The static solution that gives the stress is saved too: `static_displacement` (nodes, 3) and `static_stress`
(tetrahedra, 3, 3), the volume mean of each element at `element_order: 2`. `static_state` in the summary gives the
largest displacement and von Mises stress and where they are. They are those of a
[`mechanics.elasticity3d`](mechanics_elasticity3d.md) or [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)
document with the same loads and the static supports (within 1e-12 where these types take the document). The mode shapes
have no size, so they have no stress.

A run and the direct engine call on the same mesh give identical arrays.
`simcase.solve_prestressed_modes3d(doc, mesh)` solves on an existing mesh or its read-back, and
`simcase.check_prestressed_modes3d` refuses what `run` refuses before the solves. Export to other formats refuses this
layout; read `fields.npz`.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

Fixed before implementation (2026-12-23), in `tests/simcase/test_mechanics_prestressed_modes3d.py` and
`tests/simcase/test_crosscheck_skfem_prestressed_modes3d_documents.py`. Measured on Linux, Python 3.12, one OpenBLAS
thread. All are met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| PM1 | The example, and two materials with heat, a traction, a pressure, a body force and other static supports, at both element orders, against engine calls with SI inputs written in the test; also on a read-back mesh and as saved | every array identical | identical |
| PM2 | A bar of L/b = 20, ν = 0, held at both ends after an axial load of 2, −0.5 and −0.9 times the buckling force, ten-node tetrahedra of b/2: four ω² against a clamped Timoshenko beam under axial force, relative to the unloaded ω² | ≤ 1 % | ≤ 0.19 % |
| PM3 | The same at b, b/2, b/4 | falling, finest ≤ 1 % | at most 1.43 %, 0.19 %, 0.07 % |
| PM4 | A bar held axially by rollers and warmed by 40 K, against the same axial stress as a traction, ω² | ≤ 1e-6 | 6.3e-13 |
| PM5 | Loads just below and above the factor of a `mechanics.buckling3d` document (×(1 ∓ 1e-6)), both element orders: lowest ω² over the unloaded one | ≤ 2e-6; refused above | 1.09e-6; refused |
| PM6 | A zero body force, `element_order: 1`, against `mechanics.modes3d` | ≤ 1e-9 | 2.2e-13 |
| PM7 | The document of PM1 with every load against scikit-fem 12.0.2 on the saved mesh (its own heat, static stress, K, K_σ and M), six modes | frequencies ≤ 1e-8, shapes ≤ 1e-8 | 1.6e-11, 1.8e-15 |
| PM8 | The example written in mm and GPa, or m and MPa | ≤ 1e-9 | identical |
| PM9 | Existing 3D elasticity, modes, buckling and harmonic documents before and after the change, compared once by hand; no test repeats it | every array identical | identical |
| P6 | A square shaft (20 × 20 × 400 mm, ν = 0) on two pinned ends, half of it, under 50 MPa of tension: what the tension adds to the square of its first frequency, against P k²/(ρA) | ≤ 2 % | 8e-8 |

P6 belongs to the supports by component, registered later the same day; its other checks are in
`tests/simcase/test_mechanics_prestress_component_supports3d.py`. PM5 and PM6 check consistency, not accuracy. Sixteen deliberate mistakes were tried, among them the static supports
ignored, the two sets swapped, a load dropped or reversed, and wrong labels in the summary. Fifteen made the test file
fail; an empty `close_pairs` did not, and a check for it was added afterwards.

The two warnings were added after an independent review, with thresholds fixed before they were written: a bar pressed at 0.99
and 1.01 times the load that `mechanics.buckling3d` gives for the static supports is silent and reported, at both element
orders. The count of unstable modes equals that of a dense eigensolve ([engine page](../galerkin/prestressed_modes3d.md#validation)).

## Limitations

- A support of the static solve that is let go is taken to leave its reaction behind as a constant load
  (`W-PRESTRESS-SUPPORT-RELEASED`); the redistribution of the stress on release is not solved.
- Undamped, small vibrations about the undeformed shape, with the stress of linear statics: no large static
  displacements, contact or rotation ([`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md) spins the body). A pressure keeps its direction and does not follow the deformation.
- Supports hold every node of a face. A bar on [two pinned ends](#a-bar-on-two-pinned-ends) can only be solved for its
  symmetric modes.
- The size bound is 100,000 displacement unknowns, or 76,000 at `element_order: 2`.
- Constant isotropic materials, bonded at every interface. Verified on Linux.
