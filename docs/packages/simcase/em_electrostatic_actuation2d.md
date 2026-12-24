# Electrostatic actuation documents (`em.electrostatic_actuation2d`)

[한국어](../../locales/ko/pages/packages/simcase/em_electrostatic_actuation2d.md)

`em.electrostatic_actuation2d` answers one question first: **up to which voltage does this elastic electrode hold?** It
then gives the displacement, the electric force and the charge at the voltages the document asks for. The solve is
galerkin's [electrostatic actuation](../galerkin/electrostatic_actuation.md), per metre of depth, on one `2d` component.

```json
{
  "openphysics": "0.3",
  "name": "Clamped beam over an electrode",
  "geometry": {"version": 1, "components": {"switch": {
    "dimension": "2d", "length_unit": "um", "depth": "20 um",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 3},
    "background": {"material": "physmat:vacuum"},
    "features": [{"name": "beam", "type": "rect", "x": 0, "y": 1, "w": 100, "h": 2, "material": "silicon"}]}}},
  "materials": {"silicon": {"youngs_modulus": "169 GPa", "poisson_ratio": 0.22}},
  "physics": {"actuator": {
    "type": "em.electrostatic_actuation2d", "solid_regions": ["beam"], "ground": ["bottom"],
    "prescribed_displacement": {"left": {"x": "0 um", "y": "0 um"}, "right": {"x": "0 um", "y": "0 um"}},
    "prescribed_electric_potential": {"unit": "V", "values": [50, 100, 150]}, "maximum_travel": 0.45}},
  "mesh": {"element_size": "1 um"}
}
```

This is `examples/simcase/em_actuated_beam.json`. `em_rippling_layer.json` is a soft layer that fails before pull-in.

## Read the limit first

The summary starts with `stability`:

| Key | Meaning |
|---|---|
| `usable_limit` | the voltage up to which the solid is stable, with its `travel` and `reason` |
| `usable_limit.reason` | `pull_in`: the voltage has its maximum there. `another_mode_before_the_voltage_maximum`: something else gives way first, such as surface ripples of a soft, thick layer or a plate that tilts on its post, and the run warns with `W-ACTUATION-EARLY-INSTABILITY` |
| `voltage_maximum` | the largest voltage on the curve. **It is not a safe limit unless `reason` is `pull_in`**; only then is it also given as `pull_in_electric_potential` |
| `usable_limit_over_voltage_maximum`, `stable_up_to_the_voltage_maximum` | how far the two are apart |
| `limited_by` | the engine's finer reason: `pull_in`, `resolved_motions` or `short_waves` |
| `limit_of_all_mesh_motions` | the limit when single-element motions count too, and its ratio to `usable_limit`: how wrong this mesh is for short ripples |
| `surface_edge_count`, `surface_edges_near_corners`, `ripples_note` | what the ripple limit leaves out, or that it judged no edge at all: points near corners; no independent reference for nonuniform states |
| `symmetry_note` | with a `sliding_boundary`, or a side of the solid held in one direction only: "stable" means stable within that symmetry. **Motions without it, such as tilting, are not judged and may come at a lower voltage**; check the whole structure. Otherwise null |
| `unjudged_motion_electric_potential` | the voltage from which a motion has lost its stiffness that this mesh resolves too poorly to judge, with the warning `W-ACTUATION-UNJUDGED-MOTION`: **it may be a tilt, and the limit too high**. Refine the mesh. Usually null |
| `curve_end` | where the search ended. `reason` is `maximum_travel`, or `solver_stopped` with the message in `detail` when the solver could not go on after the limit had been found. When no limit was found up to `maximum_travel`, `usable_limit` is null, never a large number; a solver that stops before any limit is an error |
| `located_within_travel`, `mesh_error`, `gap_element_layers`, `solid_element_layers`, `surface_element_edge_over_gap`, `mesh_note` | how far the limit is known, see below |

Each entry of `voltages` has a `status`:

| `status` | Values |
|---|---|
| `stable` | `maximum_displacement` (of the solid's surface), `travel` (that over the gap), `electric_force_per_depth`, `charge_per_depth`, totals for the depth, `voltage_over_usable_limit`, `travel_sensitivity` |
| `no_stable_equilibrium` | at or above the usable limit: every value is null, with the warning `W-ACTUATION-ABOVE-LIMIT` |
| `beyond_the_end_of_the_curve` | no limit was found, but the curve ended below this voltage: null, the same warning; raise `maximum_travel` |

A run with such voltages still succeeds, because the limit is the answer. `--strict` turns the warnings into an exit code.

## How exact the limit is

- **Finding it on the curve: 1e-6 of the gap** (`located_within_travel`). This says nothing about the mesh.
- **The mesh: known only where the run compares two.** On the beam h/L = 1/20 with two elements through its thickness, the limit is 0.11 %
  above that of a much finer mesh. A short, thin beam is another matter, see [`W-ACTUATION-MESH`](#a-mesh-too-coarse-for-the-limit). Compare two meshes.
- **Ripples** shorter than the mesh resolves are judged point by point, not by the mesh. For a layer as thick as the gap the limit
  is 0.8715 of the voltage maximum; the meshes tried gave 0.866 to 0.8715, the low ones with a gap much coarser than the solid. The limit of all motions of the mesh, given next to it, was 0.822 to 0.904.
  A coarse mesh can still put the limit too high, **on the unsafe side**: where long ripples decide it (a gap of 0.5 to 0.7 of the
  thickness) by up to 0.5 % in a uniform layer without corners. With corners the error is not bounded, see below. The summary says so (`mesh_note`), also when no ripples were found, with fewer than 8 element layers
  across the gap or 4 in the solid, or when elements at the surface are longer than half the gap.
- **Corners of soft solids.** The field at a sharp corner is singular, and the limit of a soft solid can keep falling as the mesh is
  refined: 1440, 1055, 1013, 919 V for a 10 µm square of 1 MPa with elements of 5, 2.5, 1.7, 1.25 µm. The run warns,
  `W-ACTUATION-CORNERS`, when the surface has corners and εV²/(2g²E) is above 1e-3 (0.05 here, 5e-7 for the silicon beam above).
  The limit may then be too high by an unknown amount: halve the element size and compare.
- **Near the limit everything is amplified.** `travel_sensitivity` is the relative change of the displacement per relative
  change of the voltage: 2 at small voltages, 2.2 at half the pull-in voltage of a column, 26 at 0.999 of it. Errors of the
  mesh, the gap and the material grow likewise. Above 10 the run warns, `W-ACTUATION-NEAR-LIMIT`.

## A mesh too coarse for the limit

**`W-ACTUATION-MESH`** (`physics.<n>`): the same curve on the mesh with every triangle split in four has a limit more than 1.5 % lower, or
the document's mesh found no limit and the split one does. The message gives both voltages. The first is on the unsafe side, and the real limit may
be lower than both: halve `mesh.element_size` and compare the two limits yourself.

- **Why.** One or two elements through a beam give its bending well enough for pull-in, but not the stress at its supports. There a thin, short
  beam gives way to short waves first. The coarse mesh misses that and calls its limit `pull_in`.
- **What is compared:** meshes with at most two element layers in the solid, and those of at most 250 nodes where `limited_by` is `short_waves`. On finer meshes with
  `short_waves`, only the triangles at the corners where a support meets the surface are split; if the curve stops there or finds no limit, those within one and then two elements of them. If it stops every time, `W-CHECK-FAILED` says that the limit was not checked. Finer meshes with `pull_in` are not compared, so **a warning that goes away proves nothing**: of 72 warned beams whose elements were halved until it went, 7 were still 5 to 40 % too high, with 4 to 6 layers.
- **Short waves need not converge.** They are judged from the stress at single points of the surface, which keeps growing towards a clamped corner. The
  limit of one beam was 24,731, 20,509, 19,699 and 18,619 V on ever finer meshes.
- **No limit found is no proof of stability.** `usable_limit` null means that this mesh found none up to `maximum_travel`. In an independent review of 90 beams, 5 had no limit on
  their own mesh nor on the split one, and gave way to short waves on a finer mesh, at a voltage 6 to 20 % below the end of the coarse curve. No warning names these: a stricter
  comparison that did also named 2 of 11 beams that were right. Compare a finer mesh before you rely on a missing limit.
- **Cost.** The curve is followed a second time on four times as many triangles: 2.2 s more in the median beam below, up to 52 s, and 2.5 times the first run. The shipped layer `em_rippling_layer` takes
  about half a minute longer; the shipped beam has four layers and is not compared. No value of the result changes.

## Natural frequencies

With `mode_count` in the physics entry and `mass_density` in the solid's material, the run also gives the frequencies of small
undamped vibration at each stable voltage:

```json
"materials": {"silicon": {"youngs_modulus": "169 GPa", "poisson_ratio": 0.22, "mass_density": "2329 kg/m^3"}},
"physics": {"actuator": {"type": "em.electrostatic_actuation2d", "mode_count": 3, "...": "as above"}}
```

The summary gains `vibration` (`unbiased_natural_frequencies` at zero voltage and what the numbers mean) and, per voltage,
`natural_frequencies`, `frequency_over_unbiased` (first mode, f/f₀), `unresolved_fraction` and `frequency_status`:

| `frequency_status` | Meaning |
|---|---|
| `computed` | numbers |
| `mesh_unstable` | null: the solid is stable, but the voltage is above `limit_of_all_mesh_motions`, where single elements have given way and the lowest modes would be errors of the mesh. `W-ACTUATION-MESH-MODES`; the static values are still given |
| `no_stable_equilibrium`, `beyond_the_end_of_the_curve` | null, as for the other values |

`W-ACTUATION-MESH-MODES` also names a computed mode that moves single elements (`unresolved_fraction` above 0.1).

- The source holds the voltage. At a fixed charge the frequencies differ; they are not computed.
- The frequency need not fall with the voltage: stretching stiffens a clamped beam. See
  [natural frequencies](../galerkin/electrostatic_actuation.md#natural-frequencies).
- No damping and no dynamic pull-in: a voltage applied at once can pull the electrode in below `usable_limit`.
- For slender beams rounding limits the frequency, see the engine's page.

## Input

- **Geometry**: one version 1 `2d` component. Every region with a material belongs to the solid or to the gap; a void
  feature is a hole. `mesh.element_size`, `minimum_angle` and `controls` as in the other region documents.
- **`solid_regions`**: the regions of the conducting solid, one uniform material with `youngs_modulus` and
  `poisson_ratio`. The voltage is on all of its surface that borders the gap.
- **The gap**: every other region, one real `relative_permittivity` (1 for `"physmat:vacuum"`).
- **`ground`**: boundary names of the grounded electrode; they border the gap only.
- **`prescribed_displacement`**: supports, `{boundary: {"x": "0 um", "y": "0 um"}}`, zero only. On a side that borders both,
  only the solid's part is held. Together they must stop every rigid motion.
- **`sliding_boundary`**: straight gap walls along which the gap's mesh slides, as on the side of a periodic cell or at a plane of symmetry (see `symmetry_note`). Other gap
  walls are insulated and stay in place (`I-DEFAULT-BOUNDARY`).
- **`prescribed_electric_potential`** (optional): one voltage or `{"unit": "V", "values": [..]}`, >= 0, increasing.
- **`maximum_travel`** (0.6): the curve ends when the surface has moved this fraction of the gap; a voltage maximum found
  just past it is kept as the last state.
- **`mode_count`** (optional): 1 to 20 natural frequencies; the solid then needs `mass_density`.

Refused by name: mechanical loads, free charge, `plane` (always plane strain), an axisymmetric component, a moved support,
a study other than single, plots. Studio opens these documents on its
[2D physics page](workspace.md#2d-physics-electrostatic-actuation).

## Results

`fields.npz` (`field_layout` `em-electrostatic-actuation2d-p2-v1`): the mesh; `electric_potential` (K,) and `displacement`
(K, N, 2) of the stable voltages at the mesh nodes (in the gap, the motion of the mesh); and the curve, `curve_electric_potential`,
`curve_travel`, `curve_charge_per_depth`, `curve_electric_force_per_depth`, `curve_unstable_modes`, `curve_stable`.
With `mode_count` also `unbiased_frequency` (m,), `modal_electric_potential` (J,), `modal_frequency` (J, m) and `mode_shape` (J, m, N, 2) of
the computed voltages, with unit generalized mass per metre of depth, zero in the gap.

The electric force is minus the reaction of the supports, so a sharp edge of the electrode does not spoil it.

## Validation

Registered before the code, except that D3's error had been seen in a probe; `tests/simcase/test_em_electrostatic_actuation2d.py`.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| D1, a run against a direct engine call with the test's own arguments | bit for bit | equal | met |
| D2, elastic column: displacement, force, charge and limit against its scalar equation | 1e-9 | within 1e-9 | met |
| D3, beam h/L = 1/20, two elements through the thickness, limit against the engine's finest graded mesh | 0.2 % | +0.11 % | met |
| D4, layer with g = H, 4 g wide, 8 or more element layers: usable limit over voltage maximum | 0.872 ± 0.01 | 0.8715 with 8 layers (1099 nodes); first 0.851 | met since the ripple limit was changed; missed before |
| D5, voltages below the limit, between it and the maximum, above both | stable; null; null | as registered | met |
| D6, `travel_sensitivity` against the column's derivative at 0.5 and 0.999 of pull-in | 1 %; the second warns | 2.1781 (2.1781); 26.270 (26.276) | met |
| D7, no limit up to the end of the curve | null, with the reason | as registered | met |
| D8, refusals by code and path, the engine not called | as registered | as registered | met |
| D9, the same shape in nm, um, mm and m | 1e-9 | within 1e-9 | met |
| D10, save, read back, refuse a second save | as registered | as registered | met |
| D11, seven injected faults | each caught | each caught | met |
| D12, the note on coarse meshes, also without ripples | below 8 layers in the gap, not above; after a review also below 4 in the solid or with long elements at the surface | as registered | met |

Natural frequencies, registered before the code, `tests/simcase/test_em_electrostatic_actuation2d_modes.py`. *Known*: chosen knowing a probe.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| M1, a run and the engine called with the same arguments | the same bits | the same | met |
| M2, beam h/L = 1/20, two elements through the thickness, (f/f₀)² against the beam equation, 0.25 to 0.99 of pull-in | 0.1 % *(known)* | 0.025 % | met |
| M3, elastic column, (2πf)² against its equation at 0, 0.3, 0.5, 0.9 of pull-in | 1e-4 | 3e-8 | met |
| M4, documents without `mode_count`: summary, log, arrays | the same as before, to the byte | the same (two examples) | met |
| M5, voltages below the mesh's limit, between it and the usable one, above both | `computed`; `mesh_unstable`; `no_stable_equilibrium`; the run succeeds | as registered | met |
| M6, no density, `mode_count` 0, 21, 1.5, more modes than motions | refused by code and path | as registered | met |
| M7, nm, mm, m | 1e-9 | below 1e-9 | met |
| M8, save and read back | the same values | the same | met |
| M9, five faults | each caught | each caught, two after the tests were strengthened | met |
| M10, new fast tests | ≤ 6 s | 10.5 s | **registered, not met** |

M10: the curve is followed once for most checks and that alone takes 4 s; no change is planned.

The warning on the mesh, registered before the run on new seeds (2026-12-24); `tests/simcase/test_actuation_mesh.py`. 140 clamped beams (100, and 40 more registered when one beam was missing to decide the second row), thickness 0.25 to
1.26 gaps, length 4.5 to 14 thicknesses, elements 0.5 to 4 times the smaller of gap and thickness. The reference is the same document with elements a third of the
size, or a third of the gap or thickness if smaller. 105 were compared. In 14 a solve failed, in 4 only one of the two meshes had a limit (in one the coarse mesh had none, and this was told; in three the reference had none), and in 17 the reference took too long.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| limits more than 5 % off that are not told; all 35 were too high, by up to 96 % | at most 5 % | 0 of 35 | met |
| limits within 1 % that are told | at most 5 % | 0 of 23 | met |
| warnings that go when the element size is halved, up to three times | at least 80 % | 72 of 72; 7 of them still more than 5 % off | met |
| the shipped beam and layer | quiet, the same arrays | quiet; the same to the last bit | met |
| time added, median | at most 5 s | 2.2 s | met |

In 11 of the 35 there was no other warning. The reference is not the true limit: short waves can take it lower still. Limits 1 to 5 % off were told in 37 of 47 beams.

The split at the held corners, on finer meshes limited by short waves (2026-12-25). An independent review had found 13 of 15 such limits 5 to 28 % too high without a word; all 15 are told
now. New short, thin beams, criteria registered first, against elements half as long. In the first round two were passed over because the second curve stopped; the wider splits and
`W-CHECK-FAILED` were added and other beams judged:

| Corner check | Registered | First round, 25 compared | Second round, 27 compared |
|---|---|---|---|
| limits more than 5 % too high that are not told | at most 5 % | 2 of 20: **registered, not met** | 0 of 18, up to 27 % too high: met |
| limits within 1 % that are told | at most 5 % | **registered, not decidable**: none was within 1 % | **registered, not decidable**: none was within 1 % |
| time added over that of the first run, median | at most 2 times | 2.12 times: **registered, not met** | 2.07 times: **registered, not met** |

It takes 44 s more in the median beam of the second round.

**D4.** The first version missed it: 0.851. The criterion was not changed; the cause was. The limit then counted all motions of the
mesh, and the critical ones are as short as its elements, where the electric field is not resolved. The layer's width was not the
reason: without a mesh the limit is 0.8715 for every width from 0.5 g to 8 g. The engine now judges those short waves point by
point, see [the ripple limit](../galerkin/electrostatic_actuation.md#the-ripple-limit).

Not verified: VTU export, installed wheels, macOS and Windows.
