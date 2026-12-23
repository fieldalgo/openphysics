# Fatigue life of a crack in a box (`results.crack_growth`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/crack_life.md)

[Documentation home](../../README.md)

`results.crack_growth` asks a [`mechanics.crack3d`](mechanics_crack3d.md) document how many passes of a load history grow its crack to a length you give. The run meshes and solves the box again at several crack lengths, takes the mean K_I along the front at each, and integrates the Paris law over that table with [`galerkin.crack_growth_life`](../galerkin/crack_growth.md).

```json
{
  "openphysics": "0.3",
  "name": "Edge crack in a strip, fatigue life",
  "geometry": {"version": 1, "components": {"strip": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2, "zmin": -40, "zmax": 40},
    "background": {"material": "steel"}}}},
  "materials": {"steel": {
    "youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
    "reference_growth_rate": "1e-8 m", "reference_stress_intensity_range": "10 MPa m^(1/2)", "paris_exponent": 3,
    "fracture_toughness": "60 MPa m^(1/2)"}},
  "physics": {"crack": {
    "type": "mechanics.crack3d",
    "crack": {"shape": "through", "normal": "z", "mouth_face": "x0", "mouth_position": ["0 mm", "0 mm", "0 mm"],
              "length": "4 mm"},
    "supports": {"y0": "roller", "y1": "roller"},
    "traction": {"z0": ["0 MPa", "0 MPa", "-100 MPa"], "z1": ["0 MPa", "0 MPa", "100 MPa"]}}},
  "mesh": {"element_size": "0.4 mm"},
  "results": {"crack_growth": {"final_crack_length": "10 mm", "load_factor": [0, 1], "periodic": true}}
}
```

The strip above is 20 mm wide, in plane strain, with a 4 mm edge crack under 0 to 100 MPa. The run takes about 25 s on one thread and ends with:

```text
crack growth: 46583.7 repeats of the history to the final length
  with the largest K_I on the front instead of the mean: 45948.1 repeats of the history to the final length
  assumed: the crack across the whole width keeps a straight front; K_I along the front differs by 1.4 % at most (refused above 5 %)
  without every other crack length the life changes by 2.1 %
```

The growth constants are for illustration only. physmat has no crack growth data, so take them from a source for your material and its environment.

## Which cracks, and what is assumed

One length describes a crack only while its front keeps its shape. Two kinds are taken:

| Crack | Its length | Assumed |
|---|---|---|
| `"through"`, across the whole width | `length` | the front stays straight |
| `"elliptical"` with equal `semi_axes`, inside the box (also half or a quarter by symmetry planes) | the radius | the circle stays a circle |

**The run checks the assumption** at every length. It stops when K_I along the front differs by more than 5 % of its mean (about 15 % in growth rate at m = 3), or when K_II or K_III reaches 5 % of it, which would turn the crack out of its plane. The largest difference is always in the log and the summary. Ends without a K (free surfaces, loaded sides) and the vertices next to them are left out of the mean and of the check.

**Surface cracks and ellipses are refused.** They grow at different rates in depth and along the surface, so they need two lengths. Without `results.crack_growth` the run still gives K along such a front: run it for each size you choose.

## Keys

| Key | Meaning |
|---|---|
| `results.crack_growth.final_crack_length` | required: the length or radius to reach, above the crack's own |
| `results.crack_growth.crack_length_count` | how many lengths are solved, 3 to 50, spaced by a constant ratio (default 6) |
| `results.crack_growth.load_factor` | required: the history as multipliers of the document's loads, in order, such as `[0, 1]` |
| `results.crack_growth.periodic` | required: `true` when the history repeats, `false` when it happens once |
| `materials.<m>.reference_growth_rate`, `reference_stress_intensity_range`, `paris_exponent` | v, ΔK_ref and m of da/dN = v (ΔK/ΔK_ref)^m, v per cycle |
| `materials.<m>.threshold_stress_intensity_range` | optional: a cycle at or below it does not grow the crack |
| `materials.<m>.fracture_toughness` | optional: growth ends where the largest K reaches it |
| `materials.<m>.walker_exponent` | optional: γ in (0, 1], the effect of the load ratio |

**Units.** K is read in `N/m^(3/2)`, `MPa m^(1/2)`, `N/mm^(3/2)`, `psi in^(1/2)` and `ksi in^(1/2)`. A published coefficient C goes in as v at ΔK_ref = 1 of its unit: C = 2e-10 for inches per cycle and ksi·√in is `"2e-10 in"` at `"1 ksi in^(1/2)"`. Other spellings such as `ksi√in` or `sqrt(in)` are refused with the right one.

**Loads below zero.** A negative load factor closes the crack, so only the part of a cycle above zero load counts: [−1, 1] gives the life of [0, 1]. The document's own loads must open the crack. If they give K_I ≤ 0, the run stops and asks you to turn them round and put the sign into the history.

**Mesh.** `mesh.element_size` is the size at the document's own length. At longer lengths it keeps its ratio to the smaller of the crack's length and the distance from its front to the nearest side. Every mesh is made before the first solve, so a final length the box or the size limit cannot take is refused at once. `integration_annulus_radii` is refused here: the tubes follow the crack.

## Results

`status` in the summary says how the growth ended:

| `status` | `repeats_to_end` |
|---|---|
| `final_length` | passes of the history to the final length |
| `fracture` | passes to the length where the largest K reaches the toughness |
| `arrested` | none (`null`): every cycle is at or below the threshold at `final_crack_length` |

`summary.json` gets `crack_growth` with these, the same life **from the largest K_I on the front**, the assumption, the largest variation along the front, the table, and `relative_change_without_every_other_length`. That last number is the change of the life when every other solved length is left out. If it is too large for you, raise `crack_length_count`. It says nothing about the mesh: halve `element_size` for that.

`fields.npz` gets `table_crack_length`, `table_mean_opening_stress_intensity_factor`, `table_largest_opening_stress_intensity_factor`, `life_crack_length` and `life_load_repeats` (the curve of length against passes). Everything else is of the document's own length and does not change. From Python, `result.growth.life.crack_length_after(load_repeats=n)` gives the length after n passes.

## Validation

Registered on 2026-12-23, before the implementation. Tests: `tests/simcase/test_crack_life.py`; ν = 0.3, m = 3, Linux, Python 3.12.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| L1 | the table against a separate document at each length, the life against `crack_growth_life` called by the test | identical | identical |
| L2 | circular crack, radius 1 to 2 in a box of half width 10, four lengths, h = a/5, against the closed form | 6.1 % | −0.79 % |
| L3 | crack across the width, a/b = 0.3 to 0.6, six lengths, h = a/20, against Tada's equation integrated | 4.6 % | +1.56 % |
| L4 | L3 with eleven lengths: the change of the life against the estimate of the six | below it | 0.63 % against 2.2 % |
| L5 | final length, fracture and arrest | right, and as the engine | holds |
| L6 | refusals by code and path; lengths out of the box before the first solve | all | all |
| L7 | lengths from 1e-9 to 1e3 m; constants in MPa·√m, N/mm^1.5, psi·√in and ksi·√in | 1e-9 | holds |
| L8 | [−1, 1] and [−3, 1] against [0, 1]; loads that close the crack | identical; refused | holds |

**The rule for the element size was changed after a first run.** The registered rule let the size grow with the crack's length alone. On a first coarse strip (h = a/5) the error of K rose from −2.5 % at a/b = 0.3 to −7.5 % at 0.6, because the elements grew while the uncracked part shrank. The rule above was written down before L3 was judged.

**The mesh decides the accuracy.** An error of x % in K gives about 3x % in the life. For the strip of L3 the life is 9.4 % too long at h = a/5, 4.1 % at a/10 and 1.6 % at a/20.

Each of these faults, put in on purpose, fails a test: the last length dropped, K multiplied by the load factor twice, the largest K used for the mean, the table reversed, the check of the front or of the other modes dropped, a closed crack or a surface crack taken, the vertices next to a free surface kept, an element size that does not follow the crack, meshes made only when needed, `periodic` turned round.

## Limits

- One planar crack that keeps its plane and its shape, in a box, one isotropic linear elastic material.
- No overload retardation, short-crack or environmental effect, and no crack closure beyond the cut at zero load.
- Not compared with an independent code or with a test. Not in Studio. Not run on macOS or Windows.

```sh
python -m pytest -q -m "not slow" tests/simcase/test_crack_life.py     # about 35 seconds
python -m pytest -q -s -m slow tests/simcase/test_crack_life.py        # about 4 minutes
```
