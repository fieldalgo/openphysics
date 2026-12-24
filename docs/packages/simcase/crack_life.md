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

Two kinds of crack are described by one length, as long as the front keeps its shape. A surface crack needs two and has [a section of its own](#surface-cracks).

| Crack | Its length | Assumed |
|---|---|---|
| `"through"`, across the whole width | `length` | the front stays straight |
| `"elliptical"` with equal `semi_axes`, inside the box (also half or a quarter by symmetry planes) | the radius | the circle stays a circle |

**The run checks the assumption** for these two at every length. It stops when K_I along the front differs by more than 5 % of its mean (about 15 % in growth rate at m = 3), or when K_II or K_III reaches 5 % of it, which would turn the crack out of its plane. The largest difference is always in the log and the summary. Ends without a K (free surfaces, loaded sides) and the vertices next to them are left out of the mean and of the check.

**Ellipses inside the box are refused**, because their shape changes as they grow. Without `results.crack_growth` the run still gives K along such a front: run it for each size you choose.

## Keys

| Key | Meaning |
|---|---|
| `results.crack_growth.final_crack_length` | required: the length, radius or depth to reach, above the crack's own |
| `results.crack_growth.surface_growth_ratio` | required for a surface crack, refused for the others: β, see [below](#surface-cracks) |
| `results.crack_growth.crack_length_count` | how many lengths are solved, 3 to 50, spaced by a constant ratio (default 6) |
| `results.crack_growth.load_factor` | required: the history as multipliers of the document's loads, in order, such as `[0, 1]`; more than three as `{"values": [0, 1, 0.5, 1]}` |
| `results.crack_growth.periodic` | required: `true` when the history repeats, `false` when it happens once |
| `materials.<m>.reference_growth_rate`, `reference_stress_intensity_range`, `paris_exponent` | v, ΔK_ref and m of da/dN = v (ΔK/ΔK_ref)^m, v per cycle |
| `materials.<m>.threshold_stress_intensity_range` | optional: a cycle at or below it does not grow the crack |
| `materials.<m>.fracture_toughness` | optional: growth ends where the largest K reaches it |
| `materials.<m>.walker_exponent` | optional: γ in (0, 1], the effect of the load ratio |

**Units.** K is read in `N/m^(3/2)`, `MPa m^(1/2)`, `N/mm^(3/2)`, `psi in^(1/2)` and `ksi in^(1/2)`. A published coefficient C goes in as v at ΔK_ref = 1 of its unit: C = 2e-10 for inches per cycle and ksi·√in is `"2e-10 in"` at `"1 ksi in^(1/2)"`. Other spellings such as `ksi√in` or `sqrt(in)` are refused with the right one.

**A value in another unit.** Where K and the material constants are too far apart, or one cycle grows the crack by more than a tenth of its length, the run warns once with `W-CRACK-GROWTH-SCALE` and names the values. The life is not changed. Give a reason under `accept` in the physics entry, `"accept": {"W-CRACK-GROWTH-SCALE": "a ceramic near its threshold"}`, when the values are meant; `run --strict` then takes it. The bounds, and the slips they miss, are in [Crack growth](../galerkin/crack_growth.md#when-a-value-looks-like-another-unit).

**Loads below zero.** A negative load factor closes the crack, so only the part of a cycle above zero load counts: [−1, 1] gives the life of [0, 1]. The document's own loads must open the crack. If they give K_I ≤ 0, the run stops and asks you to turn them round and put the sign into the history.

**Mesh.** `mesh.element_size` is the size at the document's own length. At longer lengths it keeps its ratio to the smaller of the crack's length and the distance from its front to the nearest side. Every mesh is made before the first solve, so a final length the box or the size limit cannot take is refused at once. `integration_annulus_radii` is refused here: the tubes follow the crack.

## Surface cracks

A surface crack grows in depth a and along the surface to a half length c, at rates of their own. The method is Newman and Raju's [1, 2]: the crack stays a semi-ellipse, and the Paris law holds separately at the deepest point A and where the front meets the surface, B:

    da/dN = v (ΔK_A / ΔK_ref)^m,     dc/dN = v (β ΔK_B / ΔK_ref)^m

`final_crack_length` is the depth to reach, at most 0.8 of the thickness. The half length is a result. The shape depends on dc/da = (β K_B / K_A)^m only, not on v or the size of the load.

**`surface_growth_ratio` is β, and you must give it.** A crack grows more slowly at the surface than K alone says. Newman and Raju use β = 0.9 for R ≤ 0 and 0.9 + 0.2 R² − 0.1 R⁴ for R ≥ 0 [2], R being the ratio of the lowest to the highest load. They fitted it to tests of aluminium alloys, so there is no default that would be right for every material. 1 means no correction. The summary also gives the life with 1.

**K_B is an extrapolation.** K has no value at a free surface. The run leaves out the vertex there and the one next to it, divides K_I at the others by (r² cos²φ + sin²φ)^(1/4) with r = a/c (φ is the parametric angle, 0 at the surface), fits a quadratic in sin φ and reads it at φ = 0. The form is that of Newman and Raju's equation. So agreement with their equation shows that K follows its shape and size. It is no independent evidence of K at the surface. The value also leans on one vertex: 1 % on K_I at the used vertex nearest to the surface moves K_B by about 3.4 % at h = a/10 and 1.8 % at a/14, which at m = 3 is 10 % and 5 % on the rate there. The log and the summary give this for your run, and the life with K_B 5 % lower and higher, both in the growth and against the toughness. For a whole crack K_B is the mean of its two ends. If the ends differ by more than 5 %, as they do when the crack is off the middle of the width, the run is refused; a smaller difference is told.

**How the path is found.** From each depth to the next the run solves twice (Heun's method). A crack deeper than it is wide (a/c above 1) grows many times faster along the surface than in depth at first. There the run shortens its steps, so that c changes by a factor of about e^0.5 = 1.65 at most, and solves more depths than `crack_length_count`. The depth may be up to 3 c at the start; deeper ones are refused. Three more solves with c 5 % longer, at the first, middle and last depth, measure how K depends on c. With these K the path and the life are integrated again in small steps, without more solves. The default of 6 depths takes 13 solves besides the first, so a run takes minutes: about 15 at h = a/10 on one thread. A deep narrow crack takes up to about twice as many. The run warns with `W-CRACK-LENGTHS` when leaving out every other solved depth, either half of them, changes the life or c by more than 1 %, or makes the life end in another way; raise `crack_length_count` then.

Not taken with a surface crack: `threshold_stress_intensity_range` (it could stop the crack at the surface and not in depth, and the shape would depend on the load) and `walker_exponent` (β already holds the load ratio), and histories whose cycles have different load ratios. A toughness ends the growth where the larger of K_A and K_B reaches it, and `ends_at` says at which point. If the crack reaches a side of the box along the surface, the run stops and names the depth.

`fields.npz` gets `table_crack_length` (a), `table_surface_half_length` (c), `table_deepest_` and `table_surface_opening_stress_intensity_factor` at the solved depths, and `life_crack_length`, `life_surface_half_length` and `life_load_repeats` along the path.

[1] J. C. Newman, Jr., I. S. Raju, *Analyses of Surface Cracks in Finite Plates Under Tension or Bending Loads*, NASA TP-1578 (1979), appendix A. [NTRS 19800005257](https://ntrs.nasa.gov/citations/19800005257)
[2] J. C. Newman, Jr., I. S. Raju, *Prediction of Fatigue Crack-Growth Patterns and Lives in Three-Dimensional Cracked Bodies*, NASA TM-85787 (1984), equations (3), (4) and (7). [NTRS 19840014911](https://ntrs.nasa.gov/citations/19840014911)
[3] J. C. Newman, Jr., I. S. Raju, *Stress-Intensity Factor Equations for Cracks in Three-Dimensional Finite Bodies*, NASA TM-83200 (1981), equations (2), (11), (13) and (22) to (25), used in the validation only.

## Results

`status` in the summary says how the growth ended:

| `status` | `repeats_to_end` |
|---|---|
| `final_length` | passes of the history to the final length |
| `fracture` | passes to the length where the largest K reaches the toughness |
| `arrested` | none (`null`): every cycle is at or below the threshold at `final_crack_length` |

`summary.json` gets `crack_growth` with these, the same life **from the largest K_I on the front**, the assumption, the largest variation along the front, the table, and `relative_change_without_every_other_length`. That last number is the change of the life when every other solved length is left out: the larger of two, because either the even or the odd ones can go. It is null when the life then ends in another way (fracture in place of the final length, say). The run warns with `W-CRACK-LENGTHS` in that case and above 5 % (a surface crack: above 1 %, because its shape is found from the same few solves and its default of 6 depths is that close); raise `crack_length_count` then. A reason under `accept` in the physics entry keeps the count. It says nothing about the mesh: halve `element_size` for that.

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

**How often too few lengths pass without a warning** (post hoc, 2026-12-24, with K from closed forms, not from meshes). An independent review took four courses of K(a), 250 lives for each count. Leaving out the even and the odd lengths, no life more than 2 % off passed with 6, 8 or 10 lengths, and 7 of 1,000 did with 4. Leaving out one of the two only, as before, let errors up to 27 % pass with 6.
For surface cracks, 240 random shapes with 4 to 8 depths and Newman and Raju's K were all within 1 %; 8 of the 60 with 4 depths are warned all the same.

**The rule for the element size was changed after a first run.** The registered rule let the size grow with the crack's length alone. On a first coarse strip (h = a/5) the error of K rose from −2.5 % at a/b = 0.3 to −7.5 % at 0.6, because the elements grew while the uncracked part shrank. The rule above was written down before L3 was judged. It changes the life little: from 9.7 to 9.4 % at h = a/5, from 4.3 to 4.1 % at a/10 and from 1.62 to 1.56 % at a/20, because most of the life is spent while the crack is short (measured by the independent review).

**The mesh decides the accuracy.** An error of x % in K gives about 3x % in the life. For the strip of L3 the life is 9.4 % too long at h = a/5, 4.1 % at a/10 and 1.6 % at a/20.

Each of these faults, put in on purpose, fails a test: the last length dropped, K multiplied by the load factor twice, the largest K used for the mean, the table reversed, the check of the front or of the other modes dropped, a closed crack or a surface crack taken, the vertices next to a free surface kept, an element size that does not follow the crack, meshes made only when needed, `periodic` turned round.

### Surface cracks: validation

Registered on 2026-12-23, before the implementation. Tests: `tests/simcase/test_surface_crack_life.py`; ν = 0.3, m = 3, β = 0.9.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| S1 | K_B follows the shape and size of Newman and Raju's equation; a/c, a/t = 1, 0.2; 0.6, 0.4; 0.4, 0.6; h = a/10 | 5 % | +0.57, −2.08, −2.61 % |
| S2 | the same at h = a/14 against a/10 | 2 % | 0.72, 0.51, 0.65 % |
| S3 | the path alone, with the equation's K, a/t 0.2 to 0.8 from a/c = 1 and 0.4, against `solve_ivp`, default 6 depths | c 0.5 %, life 1 % | 0.01 %, 0.04 % |
| S3 | the same with Heun's method alone, as registered | the same | **registered, not met**: c 1.0 and 2.3 %, life 0.85 and 2.0 % |
| S4 | the run against the path of the equation, a/c = 0.6 at the start, a/t 0.2 to 0.6, h = a/10 | c 5 %, life 16 % | +1.52 %, +1.58 % |
| S5 | a small semicircle in a thick, wide plate, a/t 0.1 to 0.2 | a/c 0.95 to 1.05 | 0.996 to 1.000 |
| S6 | the table against separate documents | identical | identical |
| S7 | twice the intervals (3 and 5 depths) against the estimate of the 3 | below it | life 0.07 % against 0.62 %, c 0.003 % against 0.012 % |
| S8 | refusals; the path from 1e-9 to 1e3 m | all; 1e-9 | holds |
| S9 | cracks across the width and circles are as before | identical | identical |
| S10 | with the equation's K, the life for K_B 5 % lower and higher and for β = 1, against direct integration | 10 % of the change | 4.0 % |
| S11 | the path alone for a/c = 1.7, 2.2 and 2.8 at the start, m = 3, 3.5 and 4, a/t from 0.15 and 0.3 to 0.8, β = 0.9 and 1 | as S3 | c 0.03 %, life 0.13 % |
| S12 | S10 where the surface reaches the toughness first, a/c = 0.8, 1 and 1.5 | 10 % of the change | 4.0 % |
| S13 | a whole crack whose ends differ by more than 5 % | refused | 0.02 and 3.8 % taken and told, 7.3 % refused |
| S14 | the run against the path of the equation, a/c = 2.5 at the start, a/t 0.25 to 0.7, m = 4, h = c/9 | c 5 %, life 22 % | c +3.2 %, life −0.7 % |

**Two rules were changed after the registration.** The first rule for K_B (a quadratic in φ up to π/8) was dropped before any K was computed: too few vertices lie there, and it misses even the equation's own values by up to 13 %. Integrating the path again on the solved K was added after S3 missed its threshold with Heun's method alone, and before S4 was run.

**S11 to S14 were added after an independent review**, and their thresholds were set before the corrected code was measured. Before, a crack with a/c = 2.5 and m = 4 was given a life up to 136 % too long, and the band for K_B left out that another K_B reaches the toughness at another depth. The equation of [3] that serves as K holds for a/c up to 2; beyond that S11 checks the integration only.

**S4 shows where K_B is weakest.** At the last depth, a/t = 0.6, it is 4.3 % above the equation. At the five before it is within 1.7 %.

Each of these faults, put in on purpose, fails a test: β left out or taken outside the power, K_A and K_B exchanged, c or a/c kept, the vertex next to the surface used, different load ratios or a depth above 0.8 of the thickness taken, K's dependence on c left out, a band of the wrong width or without the toughness, the toughness at the surface ignored, long steps left as they are, one end of a whole crack used for both, mixed modes taken, an estimate that is always zero.

## Limits

- **A thin plate with free sides gives a shorter life than a 2D formula**, 15 % shorter in a review, because its K in the middle of the thickness is above the 2D one. Paris constants are mostly measured with K from 2D formulas of the specimen, so part of this difference is already in the constants.
- One planar crack that keeps its plane, in a box, and its shape: a straight front, a circle or a semi-ellipse. No growth after a surface crack has passed 0.8 of the thickness. One isotropic linear elastic material.
- No overload retardation, short-crack or environmental effect, and no crack closure beyond the cut at zero load.
- Not compared with an independent code or with a test. Not in Studio. Not run on macOS or Windows.

```sh
python -m pytest -q -m "not slow" tests/simcase/test_crack_life.py     # about 25 seconds
python -m pytest -q -s -m slow tests/simcase/test_crack_life.py        # about 4 minutes
python -m pytest -q -m "not slow" tests/simcase/test_surface_crack_life.py     # about 25 seconds
python -m pytest -q -s -m slow tests/simcase/test_surface_crack_life.py        # about an hour
```
